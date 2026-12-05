"""Gold-standard regression on GSE225901 (human islets, dexamethasone vs vehicle).

Why this test exists
--------------------
Every headline gene of the source paper reproduces under *any* design, so
spot-checking ZBTB16 cannot detect a broken analysis. The sensitive signals
are recall against the paper's own significant set, effect-direction
concordance, and effect-size correlation: pairing on donor recovers ~1455 of
1473 paper genes with 100% direction concordance and r ≈ 0.998, while dropping
the donor term collapses recall to ~27% and r to ~0.81. Losing the pairing
must therefore make this test fail loudly.

Data: committed fixture, see tests/data/gse225901/FIXTURE.md for provenance,
pinned sha256, and input caveats (normalised-then-rounded counts, not raw).
Opt in with BIOMINER_REGRESSION=1 (two full pydeseq2 fits, a few minutes).

Denominators, stated precisely (they differ per metric):
- recall: paper significant genes found significant by us / 1473 paper genes
- concordance & r: the ~1456 paper genes with a comparable (non-NA) effect
  value on both sides — NOT the whole transcriptome
"""

from __future__ import annotations

import hashlib
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

RUNNER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RUNNER_DIR))

from bm_runner import runner as R  # noqa: E402

DATA = Path(__file__).resolve().parents[0] / "data" / "gse225901"
ZBTB16 = "ENSG00000109906"  # PLZF, the paper's headline dexamethasone target

COUNTS_SHA256 = "6d1fab6d0b26e60758a95081964c36b0e99c041ec30a554bb406e7f8d3876894"

_enabled = bool(os.environ.get("BIOMINER_REGRESSION"))

if _enabled and not (DATA / "counts.tsv").exists():
    # Explicitly opting in must never silently degrade to a skip: a green
    # run that never executed is exactly the failure mode this test exists
    # to prevent.
    raise RuntimeError(
        "BIOMINER_REGRESSION=1 but the fixture is incomplete: "
        f"{DATA / 'counts.tsv'} is missing. The fixture is committed — "
        "restore it (see tests/data/gse225901/FIXTURE.md) or regenerate with "
        "scripts/make_gse225901_fixture.py."
    )

pytestmark = pytest.mark.skipif(
    not _enabled,
    reason="set BIOMINER_REGRESSION=1 to run the gold-standard regression",
)


def _paper_genes() -> set[str]:
    text = (DATA / "paper_significant.txt").read_text(encoding="utf-8")
    return {line.strip() for line in text.splitlines() if line.strip()}


def _paper_effects() -> pd.DataFrame:
    return pd.read_csv(DATA / "paper_effects.tsv", sep="\t").set_index("gene")


def _run(tmp_path: Path, paired: bool) -> pd.DataFrame:
    out = tmp_path / ("paired" if paired else "unpaired") / "out"
    sheet = pd.read_csv(DATA / "sheet.tsv", sep="\t")
    sheet_path = tmp_path / "sheet.tsv"
    tmp_path.mkdir(parents=True, exist_ok=True)
    (sheet if paired else sheet.drop(columns="donor")).to_csv(
        sheet_path, sep="\t", index=False)
    R.run(DATA / "counts.tsv", sheet_path, "DEXA", "Ctrl", out)
    table = pd.read_csv(out / "de_table.tsv", sep="\t")
    return table.set_index("gene")


def _comparison(frame: pd.DataFrame) -> dict:
    """Metrics against the paper, each with its exact denominator."""
    paper = _paper_genes()
    sig = set(frame.index[frame["padj"].lt(0.05)])
    eff = _paper_effects()
    our_lfc = frame["log2FoldChange"].reindex(eff.index)
    mask = our_lfc.notna() & eff["paper_log2fc"].notna()
    cmp_lfc_ours = our_lfc[mask]
    cmp_lfc_paper = eff.loc[mask, "paper_log2fc"]
    return {
        "n_sig": len(sig),
        "recall": len(sig & paper) / len(paper),
        "n_extra": len(sig - paper),
        "n_comparable": int(mask.sum()),
        "concordance": float((np.sign(cmp_lfc_ours) == np.sign(cmp_lfc_paper)).mean()),
        "pearson_r": float(np.corrcoef(cmp_lfc_ours, cmp_lfc_paper)[0, 1]),
    }


def test_fixture_is_pinned():
    digest = hashlib.sha256((DATA / "counts.tsv").read_bytes()).hexdigest()
    assert digest == COUNTS_SHA256, (
        "counts.tsv content drifted — investigate before absorbing (FIXTURE.md)")


def test_paired_design_recovers_paper_signature(tmp_path: Path):
    frame = _run(tmp_path, paired=True)
    m = _comparison(frame)
    # Count ceiling: deterministic pipeline yields 2022 on this input. The
    # 567 calls beyond the paper's list are well-expressed genes with small
    # effect sizes and marginal padj — a profile consistent with genuine weak
    # effects past the paper's detection limit, not with low-count artifacts
    # (median baseMean 387, median |lfc| 0.30, padj all in [0.004, 0.05]).
    # The ceiling exists to catch catastrophic misbehaviour, not to enforce
    # agreement with the paper's own detection limit — hence observed +10%.
    assert 1200 <= m["n_sig"] <= 2200, f"unexpected significant count {m['n_sig']}"
    assert m["recall"] >= 0.95, f"recall against paper fell to {m['recall']:.1%}"
    # Direction and effect-size fidelity on the comparable subset. The
    # denominator guard matters: concordance on a shrunken subset would be
    # a hollow pass.
    assert m["n_comparable"] >= 1400, f"comparable denominator shrank to {m['n_comparable']}"
    assert m["concordance"] >= 0.99, f"direction concordance fell to {m['concordance']:.1%}"
    assert m["pearson_r"] >= 0.98, f"effect-size correlation fell to {m['pearson_r']}"


def test_zbtb16_effect_size_matches_paper(tmp_path: Path):
    frame = _run(tmp_path, paired=True)
    lfc = float(frame.loc[ZBTB16, "log2FoldChange"])
    assert 4.5 <= lfc <= 5.0, f"ZBTB16 log2FC drifted to {lfc}"


def test_unpaired_design_loses_most_of_the_signature(tmp_path: Path):
    frame = _run(tmp_path, paired=False)
    m = _comparison(frame)
    # Pinned as canaries: if these ever rise, the unpaired path has silently
    # become something other than the unpaired test it claims to be.
    assert m["recall"] <= 0.45, f"unpaired recall unexpectedly high: {m['recall']:.1%}"
    # Effect-size correlation collapses without blocking (observed ≈ 0.81
    # vs paired ≈ 0.998) — the quantitative signature of donor confounding.
    assert m["pearson_r"] <= 0.90, f"unpaired pearson r unexpectedly high: {m['pearson_r']}"
