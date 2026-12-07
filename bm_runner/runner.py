"""Fixed-version local runner for bulk two-group differential expression.

The runner is the only thing allowed to compute a differential table on the
client side. It refuses anything outside the frozen support matrix and writes
a provenance record that the server can check independently:

  * bulk RNA-seq counts: raw integer counts, or salmon/kallisto estimated
    counts summed per gene and rounded (declared in provenance)
  * two groups; unpaired ``~condition`` or donor-blocked
    ``~donor + condition`` when the sheet names a subject column
    (donor / subject_id / patient_id / …, see DONOR_COLUMNS); no batch
    adjustment
  * the D23 ``bulk_wald_poscounts_raw_v1`` engine profile, pydeseq2 0.5.4

Outputs, all under --out:
    de_table.tsv       the differential table (tab separated, NA for missing)
    gene_symbols.tsv   gene id -> display symbol used by pathway analysis
    figures/*.svg      volcano, PCA and heatmap rendered as deterministic SVG
    report.md          human-readable report quoting the digests above
    provenance.json    input digests, contrast, engine and dependency versions,
                       filter counts, timings, peak RSS and output digest
    run.log            human-readable log of what was read and produced
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import sys
import threading
import time
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import numpy as np
import pandas as pd

from . import de, figures, quant, report
from .errors import Refusal

RUNNER_VERSION = "2.4.1"
PINNED_ENGINE = {"pydeseq2": de.ENGINE_VERSION}
TRACKED_PACKAGES = ("pydeseq2", "pandas", "numpy", "anndata", "scipy", "psutil")
MAX_GENES = 70_000
MAX_SAMPLES = 200
SIGNIFICANCE = "finite(padj) and padj < alpha"

# Installer-written distribution truth.  The catalog-driven installer writes
# this file into the root of the runner venv only after the exact catalog
# wheel has been hash-verified, installed, and self-checked.  The runner reads
# it back conservatively: malformed, incomplete, or version-mismatched metadata
# is omitted from provenance rather than repaired or invented.
DISTRIBUTION_SCHEMA = "bm_runner_distribution_v1"
DISTRIBUTION_FILENAME = "bm_runner-distribution.json"
DISTRIBUTION_FACT_KEYS = (
    "engine_profile_id",
    "catalog_epoch",
    "catalog_sha256",
    "catalog_key_id",
    "wheel_filename",
    "wheel_sha256",
    "wheel_size_bytes",
)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _file_sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _version(pkg: str) -> str:
    try:
        return metadata.version(pkg)
    except metadata.PackageNotFoundError:
        return "MISSING"


def dependencies() -> dict[str, str]:
    return {pkg: _version(pkg) for pkg in TRACKED_PACKAGES}


def check_engine() -> None:
    have = dependencies()
    for pkg, want in PINNED_ENGINE.items():
        if have[pkg] != want:
            raise Refusal(
                "ENGINE_MISMATCH",
                f"{pkg} is {have[pkg]}, the frozen runner requires {want}",
                {"required": PINNED_ENGINE, "found": have})


def _hex64(value: object) -> bool:
    return (isinstance(value, str) and len(value) == 64
            and all(ch in "0123456789abcdef" for ch in value))


def _nonempty_text(value: object) -> bool:
    return (isinstance(value, str) and bool(value.strip())
            and not any(ord(ch) < 32 or ord(ch) == 127 for ch in value))


def _positive_int(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool) and value > 0


def _utc_iso(value: object) -> bool:
    if not isinstance(value, str) or not value.endswith("Z"):
        return False
    try:
        parsed = datetime.fromisoformat(value[:-1] + "+00:00")
    except ValueError:
        return False
    return parsed.tzinfo == timezone.utc


def _validate_distribution_document(document: object) -> list[str]:
    """Return validation problems for venv distribution metadata.

    This is intentionally a validator, not a repairer.  The server-required
    provenance facts are emitted only when the installer-written document is
    internally consistent and names this exact runner version.
    """
    if not isinstance(document, dict):
        return ["json_object"]
    problems: list[str] = []

    def problem(name: str) -> None:
        if name not in problems:
            problems.append(name)

    if document.get("schema") != DISTRIBUTION_SCHEMA:
        problem("schema")
    for key in ("engine_profile_id", "catalog_key_id"):
        if not _nonempty_text(document.get(key)):
            problem(key)
    if not _positive_int(document.get("catalog_epoch")):
        problem("catalog_epoch")
    for key in ("catalog_sha256", "wheel_sha256"):
        if not _hex64(document.get(key)):
            problem(key)
    wheel_version = document.get("wheel_version")
    if not _nonempty_text(wheel_version):
        problem("wheel_version")
    elif wheel_version != RUNNER_VERSION:
        problem("wheel_version_mismatch")
    filename = document.get("wheel_filename")
    if (not _nonempty_text(filename) or "/" in filename or "\\" in filename
            or not filename.endswith(".whl")):
        problem("wheel_filename")
    elif (_nonempty_text(wheel_version)
          and filename != f"bm_runner-{wheel_version}-py3-none-any.whl"):
        problem("wheel_filename_version_mismatch")
    if not _positive_int(document.get("wheel_size_bytes")):
        problem("wheel_size_bytes")
    if not _utc_iso(document.get("updated_at")):
        problem("updated_at")
    return problems


def load_distribution_metadata(
        prefix: str | Path | None = None) -> tuple[dict[str, object] | None,
                                                   dict[str, object]]:
    """Load installer-written distribution facts, or explain their absence.

    The metadata lives at ``sys.prefix/bm_runner-distribution.json`` inside a
    catalog-installed venv.  Missing, unreadable, malformed, or mismatched
    metadata never raises and never causes the runner to synthesize facts;
    callers receive ``None`` plus a machine-readable status instead.
    """
    root = Path(sys.prefix if prefix is None else prefix)
    path = root / DISTRIBUTION_FILENAME
    status: dict[str, object] = {
        "schema": DISTRIBUTION_SCHEMA,
        "file": DISTRIBUTION_FILENAME,
        "available": False,
        "state": "missing",
    }
    try:
        raw = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        return None, status
    except OSError:
        status["state"] = "unreadable"
        return None, status
    try:
        document = json.loads(raw)
    except json.JSONDecodeError:
        status["state"] = "invalid_json"
        return None, status

    problems = _validate_distribution_document(document)
    if problems:
        status["state"] = "invalid"
        status["problems"] = problems
        return None, status

    facts = {key: document[key] for key in DISTRIBUTION_FACT_KEYS}
    status["available"] = True
    status["state"] = "valid"
    status["facts"] = facts
    return facts, status


def distribution_status() -> dict[str, object]:
    """Additive self-check view of installer distribution metadata."""
    _facts, status = load_distribution_metadata()
    return status


def _read_tsv(path: Path, code: str) -> pd.DataFrame:
    """TSV read whose parser failures surface as a structured Refusal."""
    try:
        return pd.read_csv(path, sep="\t", dtype=str)
    except Refusal:
        raise
    except Exception as exc:
        raise Refusal(code, f"cannot parse {path.name}: {exc}") from exc


def _read_sheet(path: Path) -> pd.DataFrame:
    sheet = _read_tsv(path, "SHEET_INVALID")
    sheet.columns = [c.strip() for c in sheet.columns]
    for required in ("sample_id", "condition"):
        if required not in sheet.columns:
            raise Refusal("SHEET_INVALID", f"sheet must contain {required}")
    sheet["sample_id"] = sheet["sample_id"].astype(str).str.strip()
    sheet["condition"] = sheet["condition"].astype(str).str.strip()
    if sheet["sample_id"].duplicated().any():
        dupes = sorted(sheet["sample_id"][sheet["sample_id"].duplicated()].unique())
        raise Refusal("SHEET_INVALID", "duplicate sample ids in the sheet",
                      {"duplicates": dupes[:20]})
    if sheet["sample_id"].eq("").any() or sheet["condition"].eq("").any():
        raise Refusal("SHEET_INVALID", "blank sample_id or condition")
    return sheet


def _read_counts(path: Path,
                 sample_ids: list[str]) -> tuple[pd.DataFrame, pd.Series | None]:
    """Read a gene x sample table; return (samples x genes, symbols or None).

    The first column is the gene key. An optional ``gene_symbol`` column (also
    ``gene_name`` or ``symbol``) is kept as display metadata for pathway
    analysis and excluded from the count matrix.
    """
    raw = _read_tsv(path, "COUNTS_INVALID")
    if raw.shape[1] < 2:
        raise Refusal("COUNTS_INVALID", "counts table has no sample columns")
    raw.columns = [str(c).strip() for c in raw.columns]
    gene_ids = raw.iloc[:, 0].astype(str).str.strip()
    raw = raw.iloc[:, 1:]
    symbol_col = next(
        (c for c in ("gene_symbol", "gene_name", "symbol") if c in raw.columns),
        None)
    symbols = None
    if symbol_col is not None:
        symbols = raw[symbol_col].astype(str).str.strip()
        raw = raw.drop(columns=[symbol_col])
    symbols = None if symbols is None else symbols.set_axis(gene_ids, axis=0)
    raw.index = pd.Index(gene_ids, name="gene")

    if raw.index.duplicated().any():
        dupes = sorted(raw.index[raw.index.duplicated()].unique())
        raise Refusal("COUNTS_INVALID", "duplicate gene identifiers",
                      {"duplicates": dupes[:20]})
    if (raw.index == "").any():
        raise Refusal("COUNTS_INVALID", "blank gene identifier")
    if len(raw.index) > MAX_GENES:
        raise Refusal("INPUT_TOO_LARGE", f"more than {MAX_GENES} genes")
    if len(raw.columns) > MAX_SAMPLES:
        raise Refusal("INPUT_TOO_LARGE", f"more than {MAX_SAMPLES} samples")
    missing = sorted(set(sample_ids) - set(raw.columns))
    extra = sorted(set(raw.columns) - set(sample_ids))
    if missing or extra:
        raise Refusal(
            "SHEET_MISMATCH",
            "counts columns and sheet samples differ",
            {"missing_in_counts": missing, "missing_in_sheet": extra})
    # A permutation of the same sample ids is not safe input: matching by
    # position is what a reader of the two files would do, so refuse rather
    # than silently reorder the sheet to fit the counts.
    sheet_order = [str(s) for s in sample_ids]
    counts_order = [str(c) for c in raw.columns]
    if counts_order != sheet_order:
        raise Refusal(
            "SHEET_ORDER_MISMATCH",
            "counts sample columns are not in sheet order",
            {"sheet_order": sheet_order[:40], "counts_order": counts_order[:40]})
    numeric = raw.apply(pd.to_numeric, errors="coerce")
    if numeric.isna().any().any():
        rows, cols = numeric.isna().to_numpy().nonzero()
        culprit = f"{numeric.index[rows[0]]}/{numeric.columns[cols[0]]}"
        raise Refusal(
            "COUNTS_NOT_INTEGER",
            "counts contain values that are not numbers (TPM/FPKM or broken cells)",
            {"first_bad_cell": culprit})
    values = numeric.to_numpy(dtype=float)
    if (values < 0).any():
        raise Refusal("COUNTS_INVALID", "counts contain negative values")
    if not np.all(values == np.floor(values)):
        raise Refusal(
            "COUNTS_NOT_INTEGER",
            "counts must be raw integer counts; TPM/FPKM-style values are refused")
    return numeric.astype("int64").T, symbols  # samples x genes


# Subject-level keys that name the biological unit measured twice. A sheet
# carrying one of these columns declares a paired/donor-blocked design. A
# per-sample technical id in such a column cannot pair anything and is
# refused, so it can never degrade silently. Ported from the 2.2.0 product
# line (which mirrors the server's ``core/factor_matrix.py`` blocking keys).
DONOR_COLUMNS = tuple(sorted({
    "animal", "animal_id", "case_id", "donor", "donor_id", "individual",
    "individual_id", "patient", "patient_id", "person", "person_id",
    "subject", "subject_id", "participant", "participant_id", "pair_id",
    "mouse_id", "rat_id",
    # Cell-line wells: replicate blocking for paired replicate measurements.
    "replicate", "rep",
}))

# v2.4 design review: a paired fit needs at least 3 complete donor pairs so
# the residual degrees of freedom (n_pairs - 1) stay >= 2.
MIN_PAIRS = 3


def _donor_column(sheet: pd.DataFrame) -> str | None:
    return next((c for c in sheet.columns
                 if c.casefold() in DONOR_COLUMNS), None)


def _check_design(sheet: pd.DataFrame, numerator: str, denominator: str) -> dict:
    levels = sorted(sheet["condition"].unique())
    if len(levels) != 2:
        raise Refusal("DESIGN_UNSUPPORTED",
                      "exactly two condition levels are supported",
                      {"levels": levels})
    if numerator not in levels or denominator not in levels:
        raise Refusal("DESIGN_UNSUPPORTED",
                      "numerator and denominator must be the two conditions",
                      {"levels": levels})
    if numerator == denominator:
        raise Refusal("DESIGN_UNSUPPORTED", "numerator equals denominator")
    sizes = sheet["condition"].value_counts().to_dict()
    if sizes.get(numerator, 0) < 2 or sizes.get(denominator, 0) < 2:
        raise Refusal("DESIGN_UNSUPPORTED",
                      "each group needs at least two samples",
                      {"sizes": {k: int(v) for k, v in sizes.items()}})
    lowered = {c.casefold() for c in sheet.columns}
    if "batch" in lowered:
        batches = sorted(set(sheet["batch"].astype(str)))
        if len(batches) > 1:
            raise Refusal("DESIGN_UNSUPPORTED",
                          "batch adjustment is not supported — if this "
                          "column names the paired subject rather than a "
                          "technical batch, rename it to donor / subject_id "
                          "/ patient_id / individual so it is blocked "
                          "instead of dropped",
                          {"batches": batches[:10]})

    base = {"levels": levels, "sizes": {k: int(v) for k, v in sizes.items()},
            "paired": False, "design": "~condition", "donor_column": None}
    donor_col = _donor_column(sheet)
    if donor_col is None:
        return base

    # pandas turns an empty cell into NaN, and NaN.astype(str) is the string
    # "nan" — a donor called "nan" would silently become a real blocking
    # level. Catch missing cells before the cast.
    raw_donors = sheet[donor_col]
    blank = raw_donors.isna() | raw_donors.astype(str).str.strip().eq("")
    if blank.any():
        raise Refusal(
            "DESIGN_UNSUPPORTED",
            f"sheet has a {donor_col} column with blank values",
            {"column": donor_col,
             "blank_for": sorted(sheet["sample_id"][blank])[:20]})
    donors = raw_donors.astype(str).str.strip()
    per_donor = sheet.groupby(donors)["condition"].nunique()
    spanning = sorted(per_donor[per_donor >= 2].index)
    confined = sorted(per_donor[per_donor < 2].index)
    if confined:
        # A donor with samples in one condition only is confounded with that
        # condition: the donor term would swallow part of the effect. Refuse
        # rather than silently degrade to a partial pairing.
        raise Refusal(
            "DESIGN_UNSUPPORTED",
            "donor appears in only one condition, so it cannot be blocked",
            {"column": donor_col, "donors": confined[:20]})
    if len(spanning) < MIN_PAIRS:
        raise Refusal(
            "DESIGN_UNSUPPORTED",
            f"paired design needs at least {MIN_PAIRS} donors measured in "
            "both conditions (residual degrees of freedom would otherwise "
            "be too low for a meaningful fit)",
            {"column": donor_col, "n_donors": int(len(per_donor)),
             "n_spanning": int(len(spanning))})
    return {**base, "paired": True, "design": "~donor + condition",
            "donor_column": donor_col, "n_donors": int(len(spanning)),
            "n_pairs": int(len(spanning)),
            "samples_per_donor": {str(k): int(v) for k, v in
                                  donors.value_counts().sort_index().items()}}


class _RssSampler:
    """Sample this process's RSS while the engine runs and keep the maximum.

    A reading taken after the run is not a peak. ``resource`` provides a true
    high-water mark on POSIX but does not exist on Windows, so this samples
    ``psutil.Process().memory_info().rss`` on a short interval instead.
    """

    def __init__(self, interval: float = 0.2):
        self.interval = interval
        self.peak_mb: float | None = None
        self.error = ""
        self._process = None
        self._thread: threading.Thread | None = None
        self._stop = threading.Event()

    def __enter__(self) -> "_RssSampler":
        try:
            import psutil  # type: ignore
        except Exception as exc:  # noqa: BLE001 - optional dependency
            self.error = f"psutil unavailable: {exc}"
            return self
        try:
            self._process = psutil.Process(os.getpid())
        except Exception as exc:  # noqa: BLE001 - optional dependency
            self.error = f"psutil.Process failed: {exc}"
            return self
        self._thread = threading.Thread(target=self._run, name="bm-rss-sampler",
                                        daemon=True)
        self._thread.start()
        return self

    def __exit__(self, *exc_info) -> None:
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=5)

    def _run(self) -> None:
        try:
            while True:
                self._sample()
                if self._stop.wait(self.interval):
                    break
        except Exception as exc:  # noqa: BLE001 - sampling must never fail the run
            self.error = f"rss sampler stopped: {type(exc).__name__}: {exc}"

    def _sample(self) -> None:
        value = self._process.memory_info().rss / (1 << 20)
        self.peak_mb = max(self.peak_mb or 0.0, float(value))


def _resource_peak_mb() -> float | None:
    try:
        import resource  # type: ignore
        value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        divisor = 1024 if sys.platform != "darwin" else (1 << 20)
        return round(value / divisor, 1)
    except Exception:  # noqa: BLE001 - unavailable on Windows
        return None


def _peak_rss_mb(sampled_peak_mb: float | None = None,
                 sampler_error: str = "") -> tuple[float | None, str]:
    resource_peak = _resource_peak_mb()
    if sampled_peak_mb is not None:
        peak = sampled_peak_mb if resource_peak is None else max(sampled_peak_mb,
                                                                 resource_peak)
        return round(float(peak), 1), "sampled via psutil"
    if resource_peak is not None:
        return resource_peak, ""
    try:
        import psutil  # type: ignore
        return (round(psutil.Process(os.getpid()).memory_info().rss / (1 << 20), 1),
                "instantaneous rss; psutil sampler unavailable")
    except Exception:  # noqa: BLE001 - nothing else to measure with
        note = "peak RSS is unavailable on this platform"
        if sampler_error:
            note = f"{note}; {sampler_error}"
        return None, note


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def _resolve_n_cpus(params: dict | None) -> int:
    overrides = dict(params or {})
    unknown = sorted(set(overrides) - {"n_cpus"})
    if unknown:
        raise Refusal(
            "PARAMS_UNSUPPORTED",
            "the frozen engine profile accepts no parameter overrides except n_cpus",
            {"unsupported": unknown, "profile": de.PROFILE_ID})
    n_cpus = int(overrides.get("n_cpus", de.N_CPUS_DEFAULT))
    if not 1 <= n_cpus <= de.N_CPUS_MAX:
        raise Refusal("PARAMS_UNSUPPORTED",
                      f"n_cpus must be within 1..{de.N_CPUS_MAX}",
                      {"n_cpus": n_cpus})
    return n_cpus


def _write_gene_symbols(path: Path, genes: pd.Index,
                        symbols: pd.Series | None) -> str | None:
    if symbols is None:
        values = pd.Series(genes.astype(str), index=genes)
    else:
        values = symbols.reindex(genes).fillna(pd.Series(genes.astype(str), index=genes))
    frame = pd.DataFrame({"gene_id": genes.astype(str),
                          "gene_symbol": values.reindex(genes).astype(str)})
    frame.to_csv(path, sep="\t", index=False)
    return _file_sha(path)


def _write_counts(path: Path, counts: pd.DataFrame,
                  symbols: pd.Series | None) -> None:
    """Write a gene x sample table with an explicit gene_symbol column."""
    genes = counts.columns
    table = counts.T.copy()
    table.insert(0, "gene_symbol",
                 (symbols.reindex(genes).fillna(pd.Series(genes.astype(str),
                                                          index=genes))
                  if symbols is not None
                  else pd.Series(genes.astype(str), index=genes)).astype(str))
    table.index.name = "gene_id"
    table.to_csv(path, sep="\t", float_format="%.6f")


def run(counts_path: Path, sheet_path: Path, numerator: str,
        denominator: str, out_dir: Path, params: dict | None = None,
        *, input_transform: dict | None = None) -> dict:
    started = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    log_lines: list[str] = []

    def log(message: str) -> None:
        log_lines.append(message)

    check_engine()
    deps = dependencies()
    n_cpus = _resolve_n_cpus(params)
    profile = de.profile_record()
    frozen_params = {
        "profile_id": profile["profile_id"],
        "profile_version": profile["profile_version"],
        "engine": profile["engine"],
        "engine_version": profile["engine_version"],
        **profile["fit"],
        **profile["stats"],
        "gene_filter": profile["gene_filter"],
        "classification": profile["classification"],
        "shrinkage": profile["shrinkage"],
        "n_cpus": n_cpus,
        "batch": False,
        # T21x-008: the baseline is the semantic denominator, always — never
        # alphabetical. The old ``reference_level_first`` field name claimed
        # this while the implementation did the opposite; the policy field is
        # now named for what the engine actually does.
        "design_baseline_policy": "semantic_role_denominator_first",
        "significance": SIGNIFICANCE,
    }

    sheet = _read_sheet(sheet_path)
    counts, symbols = _read_counts(counts_path, sheet["sample_id"].tolist())
    design = _check_design(sheet, numerator, denominator)
    frozen_params["design"] = design["design"]
    frozen_params["paired"] = design["paired"]
    if design["paired"]:
        frozen_params["donor_column"] = design["donor_column"]
        frozen_params["n_pairs"] = design["n_pairs"]
    log(f"read {counts_path.name}: {counts.shape[1]} genes x {counts.shape[0]} samples")
    if input_transform:
        log(f"input transform: {input_transform.get('type', 'unknown')}")
    log(f"design: {numerator} vs {denominator}, groups {design['sizes']}")

    counts_sha = _file_sha(counts_path)
    sheet_sha = _file_sha(sheet_path)
    params_sha = _sha256_bytes(json.dumps(frozen_params, sort_keys=True,
                                         separators=(",", ":")).encode())

    indexed = sheet.set_index("sample_id")
    conditions = indexed.loc[counts.index, "condition"]
    donors = None
    if design["paired"]:
        donors = indexed.loc[counts.index, design["donor_column"]].astype(str).str.strip()
        log(f"paired design: donor-blocked on {design['donor_column']} "
            f"({design['n_pairs']} pairs)")

    sampler = _RssSampler()
    try:
        with sampler:
            fit = de.fit(counts, conditions, numerator, denominator,
                         n_cpus=n_cpus, donors=donors)
    except de.NoTestableGenes as exc:
        raise Refusal(
            "NO_TESTABLE_GENES",
            str(exc),
            exc.details or {"n_genes_input": int(counts.shape[1])})

    table = fit["table"]
    _filt = fit["filter"]
    if _filt.get("method") == "filterByExpr_cpm_floor":
        _fdesc = (f"filterByExpr CPM>={_filt.get('cpm_cutoff_effective')} "
                  f"in >= {_filt.get('min_samples')} samples")
    else:
        _fdesc = (f">= {_filt.get('min_counts')} counts in "
                  f">= {_filt.get('min_samples')} samples")
    log(f"gene filter: {_filt['n_genes_before']} -> "
        f"{_filt['n_genes_after']} genes ({_fdesc})")

    # D23: non-finite values serialize as null with a recorded reason.
    table = table.replace([np.inf, -np.inf], np.nan)
    table.index.name = "gene"
    table = table.reset_index()
    table = table.sort_values(["padj", "pvalue", "gene"],
                              na_position="last", kind="mergesort")
    table = table[["gene", "baseMean", "log2FoldChange", "lfcSE", "stat",
                   "pvalue", "padj"]]
    de_path = out_dir / "de_table.tsv"
    table.to_csv(de_path, sep="\t", index=False, na_rep="NA", float_format="%.10g")

    symbols_path = out_dir / "gene_symbols.tsv"
    symbols_sha = _write_gene_symbols(symbols_path, pd.Index(table["gene"]), symbols)

    counts_class = de.classify(table)
    log(f"wrote {de_path.name}: {len(table)} rows, "
        f"{counts_class['n_up']} up / {counts_class['n_down']} down at padj<{de.ALPHA}")

    log_counts, norm_report = figures.normalized_log(counts)
    fig_digests = figures.write_figures(
        out_dir, table, log_counts,
        sheet.set_index("sample_id").loc[counts.index, "condition"],
        norm_report, alpha=de.ALPHA, lfc_threshold=de.LFC_THRESHOLD,
        numerator=numerator, denominator=denominator)
    log("wrote figures: " + ", ".join(sorted(fig_digests)))
    output_info = {"de_table_sha256": _file_sha(de_path),
                   "gene_symbols_sha256": symbols_sha,
                   "n_rows": int(len(table)),
                   "n_significant": counts_class["n_significant"],
                   "n_up": counts_class["n_up"],
                   "n_down": counts_class["n_down"],
                   "n_effect_candidates": counts_class["n_effect_candidates"],
                   "n_effect_up": counts_class["n_effect_up"],
                   "n_effect_down": counts_class["n_effect_down"],
                   "n_tied_stat_values": counts_class["n_tied_stat_values"],
                   "max_tie_multiplicity": counts_class["max_tie_multiplicity"],
                   "n_duplicate_gene_symbols":
                       counts_class["n_duplicate_gene_symbols"],
                   "alpha": de.ALPHA,
                   "lfc_threshold": de.LFC_THRESHOLD,
                   "figures": fig_digests}
    report_path = out_dir / "report.md"
    report_md = report.render_markdown(
        contrast={"numerator": numerator, "denominator": denominator},
        design=design,
        input_info={"counts_filename": counts_path.name,
                    "counts_sha256": counts_sha,
                    "sheet_filename": sheet_path.name,
                    "sheet_sha256": sheet_sha,
                    "n_genes": int(counts.shape[1]),
                    "n_samples": int(counts.shape[0]),
                    "sample_ids": [str(s) for s in counts.index],
                    "input_transform": input_transform
                    or {"type": "raw_integer_counts"}},
        output_info=output_info, params={**frozen_params,
                                         "params_sha256": params_sha},
        effective=fit["effective"], gene_filter=fit["filter"],
        classification=counts_class,
        deps={**deps, "python": platform.python_version()},
        table=table, figures=fig_digests,
        runner_version=RUNNER_VERSION, norm_report=norm_report)
    report_path.write_text(report_md, encoding="utf-8", newline="\n")
    output_info["report_sha256"] = _file_sha(report_path)
    log(f"wrote {report_path.name}")

    elapsed = round(time.time() - started, 2)
    peak, peak_note = _peak_rss_mb(sampler.peak_mb, sampler.error)
    provenance = {
        "schema": "bm_local_result_v1",
        "runner_version": RUNNER_VERSION,
        "execution_origin": "local",
        "validation_status": "schema_validated",
        "engine": "pydeseq2",
        "engine_version": deps.get("pydeseq2", "MISSING"),
        "python_version": platform.python_version(),
        "platform": sys.platform,
        "dependencies": deps,
        "params": frozen_params,
        "engine_params_effective": fit["effective"],
        "gene_filter": fit["filter"],
        "nonfinite": fit["nonfinite"],
        "classification": counts_class,
        "params_sha256": params_sha,
        "contrast": {"numerator": numerator, "denominator": denominator,
                     "direction": f"{numerator}_vs_{denominator}"},
        "design": design,
        "input": {"counts_filename": counts_path.name,
                  "counts_sha256": counts_sha,
                  "sheet_filename": sheet_path.name,
                  "sheet_sha256": sheet_sha,
                  "n_genes": int(counts.shape[1]),
                  "n_samples": int(counts.shape[0]),
                  "sample_ids": [str(s) for s in counts.index],
                  "gene_symbol_source": "column" if symbols is not None else "gene_id",
                  "input_transform": input_transform or {"type": "raw_integer_counts"},
                  "gene_symbols_sha256": symbols_sha},
        "output": output_info,
        "metrics": {"exit_code": 0, "elapsed_s": elapsed,
                    "peak_rss_mb": peak, "peak_rss_note": peak_note,
                    "n_cpus": n_cpus},
        "created_at": _utcnow(),
    }
    distribution, _distribution_status = load_distribution_metadata()
    if distribution is not None:
        # Exactly the facts the server requires.  Installer bookkeeping fields
        # (schema, wheel_version, updated_at) stay in the venv metadata and in
        # self-check output; they are not copied into the publication evidence.
        provenance["distribution"] = distribution
    provenance_path = out_dir / "provenance.json"
    provenance_path.write_text(json.dumps(provenance, indent=2) + "\n",
                               encoding="utf-8")
    (out_dir / "run.log").write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    return provenance


def validate_inputs(quant_dir: Path | None, tx2gene_path: Path | None,
                    sheet_path: Path, numerator: str, denominator: str,
                    *, counts_path: Path | None = None) -> dict:
    """Read every input and report what a fit would see. Writes nothing.

    The same readers the run path uses parse the files here, so a pass
    means ``run`` will get past input handling and a refusal carries the
    same code the run would have raised.
    """
    sheet = _read_sheet(sheet_path)
    if quant_dir is not None:
        counts, symbols, transform = quant.build_counts(
            quant_dir, tx2gene_path, sheet["sample_id"].tolist())
        source = {"type": "quant_dir", "quant_dir": str(quant_dir),
                  "tx2gene": str(tx2gene_path),
                  "transform": transform}
    else:
        counts, symbols = _read_counts(
            counts_path, sheet["sample_id"].tolist())
        source = {"type": "counts", "counts": str(counts_path)}
    design = _check_design(sheet, numerator, denominator)
    conditions = sheet.set_index("sample_id").loc[counts.index, "condition"]
    filtered, filter_stats = de.filter_by_expr(counts, conditions)
    if filtered.shape[1] == 0:
        raise Refusal(
            "NO_TESTABLE_GENES",
            "no gene passed the expression filter",
            {"gene_filter": filter_stats,
             "n_genes_input": int(counts.shape[1])})
    return {"source": source,
            "sheet": {"sample_ids": [str(s) for s in sheet["sample_id"]],
                      "levels": design["levels"]},
            "counts": {"n_genes": int(counts.shape[1]),
                       "n_samples": int(counts.shape[0]),
                       "gene_symbol_source": "column"
                       if symbols is not None else "gene_id"},
            "design": {"numerator": numerator,
                       "denominator": denominator,
                       "sizes": design["sizes"]},
            "gene_filter": filter_stats,
            "n_genes_testable": int(filtered.shape[1])}


def run_quant(quant_dir: Path, tx2gene_path: Path, sheet_path: Path,
              numerator: str, denominator: str, out_dir: Path,
              params: dict | None = None) -> dict:
    """Convert salmon/kallisto output to integer gene counts and fit."""
    out_dir.mkdir(parents=True, exist_ok=True)
    sheet = _read_sheet(sheet_path)
    counts, symbols, report = quant.build_counts(
        quant_dir, tx2gene_path, sheet["sample_id"].tolist())
    counts_path = out_dir / "counts.tsv"
    _write_counts(counts_path, counts, symbols)
    transform = {"type": "salmon_kallisto_est_counts", **report}
    return run(counts_path, sheet_path, numerator, denominator, out_dir, params,
               input_transform=transform)
