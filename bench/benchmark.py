"""Full-chain black-box benchmark for bm_runner (the installed artifact).

Benchmark suite version: see BENCHMARK_VERSION. This harness exercises the
real artifact end-to-end, exactly as a user's machine would run it: CLI runs,
output artifacts, refusal matrix, paired/unpaired scientific behaviour,
validate command, SVG/report integrity.

Design philosophy
-----------------
1. BLACK BOX. We never ``import bm_runner`` here. The engine is invoked as a
   subprocess through ``python -m bm_runner`` against whatever interpreter
   runs this script — so test the installed wheel, not the source tree:

       /path/to/venv/bin/python bench/benchmark.py

2. PLANTED GROUND TRUTH. Synthetic count matrices are generated with known
   effects multiplied in by hand. Because the truth is manufactured, recovery
   is objectively scoreable — no expert judgement needed.

3. COUNTERFACTUAL CONTROL WITH TEETH. The paired chains plant *gene-specific*
   donor effects (each gene drifts by its own random factor per donor), which
   is the kind of confounding size-factor normalisation cannot absorb. The
   same counts are then re-fit with the donor column deleted — byte-identical
   input otherwise — and the benchmark asserts not merely that the fits
   differ, but that pairing recovers more of the planted truth, aligned by
   gene id, with pinned margins. A counterfactual subprocess that fails to
   run is scored as a BUG, never silently skipped.

4. HONEST REFUSALS, PARSED NOT GREPPED. Designs the engine must not analyse
   are fed in, and the refusal is verified structurally: nonzero exit, stdout
   parses as JSON, ``ok`` is false, the error code matches, the message names
   the actual reason. A "successful" run is a bug; so is a refusal with the
   wrong reason.

Exit code is non-zero if any BUG is found, so this script can gate a release:

    python bench/benchmark.py --out /tmp/bench-out && echo "benchmark green"

Changelog
---------
1.1.0  Synthetic donor effects are now gene-specific (in v1.0 all genes
       shared one scalar multiplier per donor, which size-factor
       normalisation largely absorbs — paired and unpaired both recovered
       24/24, so the counterfactual could not evidence a recovery
       advantage). Scenarios pinned from calibration: moderate sigma=0.8
       (observed gap 3/24), strong sigma=1.2 (observed gap 24/24).
       Refusal matrix now parses the JSON error envelope instead of
       substring-matching, and the few-pairs case constructs exactly two
       complete pairs (in v1.0 it accidentally triggered the
       donor-in-one-condition branch with a vacuous empty needle — the check
       had never tested anything).
1.0.0  First institutionalised version.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

BENCHMARK_VERSION = "1.1.0"

PY = os.environ.get("BM_PYTHON", sys.executable)

findings: list[tuple[str, str]] = []  # (severity, message)


def note(sev: str, msg: str) -> None:
    findings.append((sev, msg))
    print(f"[{sev}] {msg}")


def cli(*args: str, cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run([PY, "-m", "bm_runner", *args],
                          capture_output=True, text=True, cwd=cwd, timeout=600)


def make_unpaired(root: Path, n_genes=300, effect=24, down=12, seed=11):
    rng = np.random.default_rng(seed)
    samples = [f"S{i}" for i in range(6)]
    base = rng.negative_binomial(4, 0.3, size=(n_genes, 1)) + 6
    arr = np.repeat(base, 6, axis=1) + rng.integers(0, 3, size=(n_genes, 6))
    arr[:effect, 3:] = arr[:effect, 3:] * 5 + 20
    arr[effect:effect + down, 3:] = np.maximum(1, arr[effect:effect + down, 3:] // 4)
    counts = pd.DataFrame(arr.astype("int64"),
                          index=[f"G{i:04d}" for i in range(n_genes)], columns=samples)
    sheet = pd.DataFrame({"sample_id": samples,
                          "condition": ["control"] * 3 + ["treated"] * 3})
    root.mkdir(parents=True, exist_ok=True)
    counts.to_csv(root / "counts.tsv", sep="\t")
    sheet.to_csv(root / "sheet.tsv", sep="\t", index=False)
    return counts, sheet


def make_paired(root: Path, sigma_donor: float, n_genes=300, effect=24, seed=7):
    """4 donors x 2 conditions with GENE-SPECIFIC donor effects.

    z[gene, donor] ~ N(0, sigma_donor) multiplies each gene's counts in that
    donor's samples — per-gene per-donor drift, the confounding shape that
    size-factor normalisation cannot absorb (unlike the v1.0 scalar design).
    The paired GLM's donor term can absorb it exactly, because z is constant
    within each donor across both conditions.
    """
    rng = np.random.default_rng(seed)
    donors4 = ["d1", "d2", "d3", "d4"]
    samples, donors, conds = [], [], []
    for d in donors4:
        for c in ["control", "treated"]:
            samples.append(f"{d}_{c}")
            donors.append(d)
            conds.append(c)
    base = rng.negative_binomial(4, 0.3, size=(n_genes, 1)) + 8
    arr = np.repeat(base, 8, axis=1).astype("float64")
    z = rng.normal(0, sigma_donor, size=(n_genes, 4))
    for j, d in enumerate(donors):
        arr[:, j] = arr[:, j] * np.exp(z[:, donors4.index(d)])
    treated_cols = [j for j, c in enumerate(conds) if c == "treated"]
    arr[:effect, treated_cols] = arr[:effect, treated_cols] * 4 + 15
    arr += rng.integers(0, 3, size=arr.shape)
    counts = pd.DataFrame(arr.astype("int64"),
                          index=[f"G{i:04d}" for i in range(n_genes)], columns=samples)
    sheet = pd.DataFrame({"sample_id": samples, "condition": conds,
                          "subject_id": donors})
    root.mkdir(parents=True, exist_ok=True)
    counts.to_csv(root / "counts.tsv", sep="\t")
    sheet.to_csv(root / "sheet.tsv", sep="\t", index=False)
    return counts, sheet


def recovered(table: pd.DataFrame, planted: list[str]) -> int:
    return sum(1 for g in planted
               if table.loc[g, "padj"] < 0.05 and table.loc[g, "log2FoldChange"] > 0)


def check_outputs(out: Path, tag: str, expect_paired: bool) -> dict:
    """Inspect every artifact the run wrote; return provenance."""
    prov_path = out / "provenance.json"
    if not prov_path.exists():
        note("BUG", f"{tag}: provenance.json missing")
        return {}
    prov = json.loads(prov_path.read_text(encoding="utf-8"))

    for fname in ("de_table.tsv", "report.md", "run.log"):
        if not (out / fname).exists():
            note("BUG", f"{tag}: {fname} missing")
    for fig in ("volcano", "pca", "heatmap"):
        svg = out / "figures" / f"{fig}.svg"
        if not svg.exists():
            note("BUG", f"{tag}: figures/{fig}.svg missing")
            continue
        try:
            ET.parse(svg)
        except ET.ParseError as e:
            note("BUG", f"{tag}: figures/{fig}.svg not well-formed XML: {e}")
        if svg.stat().st_size < 500:
            note("WARN", f"{tag}: figures/{fig}.svg suspiciously small ({svg.stat().st_size}b)")

    table = pd.read_csv(out / "de_table.tsv", sep="\t")
    core = {"baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"}
    missing = core - set(table.columns)
    if missing:
        note("BUG", f"{tag}: de_table missing columns {missing}")

    paired = prov.get("params", {}).get("paired")
    if paired != expect_paired:
        note("BUG", f"{tag}: provenance paired={paired}, expected {expect_paired}")
    design = prov.get("params", {}).get("design")
    want = "~donor + condition" if expect_paired else "~condition"
    if design != want:
        note("BUG", f"{tag}: provenance design={design!r}, expected {want!r}")
    return prov


def run_fit(counts_path: Path, sheet: pd.DataFrame, out: Path, tag: str) -> pd.DataFrame | None:
    """Run one CLI fit; a failed counterfactual/fit is a BUG, not a skip."""
    sheet_path = counts_path.parent / "sheet_use.tsv"
    sheet.to_csv(sheet_path, sep="\t", index=False)
    r = cli("run", "--counts", str(counts_path), "--sheet", str(sheet_path),
            "--numerator", "treated", "--denominator", "control", "--out", str(out))
    if r.returncode != 0:
        note("BUG", f"{tag}: fit failed rc={r.returncode}: {(r.stderr + r.stdout)[-300:]}")
        return None
    return pd.read_csv(out / "de_table.tsv", sep="\t").set_index("gene")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=None,
                    help="scratch directory for inputs/outputs "
                         "(default: bench/out next to this script)")
    args = ap.parse_args()
    ROOT = Path(args.out) if args.out else Path(__file__).resolve().parent / "out"
    ROOT.mkdir(parents=True, exist_ok=True)
    planted = [f"G{i:04d}" for i in range(24)]

    print(f"benchmark suite v{BENCHMARK_VERSION} — interpreter: {PY}")
    print("=" * 70)
    print("CHAIN 1: unpaired end-to-end")
    print("=" * 70)
    d = ROOT / "unpaired"
    counts, sheet = make_unpaired(d)
    table = run_fit(d / "counts.tsv", sheet, d / "out", "unpaired")
    if table is not None:
        prov = check_outputs(d / "out", "unpaired", expect_paired=False)
        ups = table.iloc[:24]["log2FoldChange"]
        if (ups > 0).sum() < 20:
            note("BUG", f"unpaired: only {(ups > 0).sum()}/24 planted ups positive")
        else:
            note("OK", f"unpaired: {(ups > 0).sum()}/24 planted ups positive, direction contract holds")
        rep = (d / "out" / "report.md").read_text(encoding="utf-8")
        # mentions of pairing as a disclaimer ("no pairing adjustment") are
        # correct transparency; only the paired design formula itself is a
        # false claim in an unpaired report.
        if "~donor" in rep or "donor + condition" in rep:
            note("BUG", "unpaired: report states the paired design formula")
        print(f"  n_significant={prov.get('classification', {}).get('n_significant')}")

    print("=" * 70)
    print("CHAIN 2+3: paired scenarios with counterfactual recovery assertions")
    print("=" * 70)
    # Calibrated dose-response (seeded, deterministic): sigma=0.8 leaves the
    # unpaired fit most of its power (gap small), sigma=1.2 blinds it almost
    # completely. Both scenarios must show pairing ahead by the pinned margin.
    scenarios = [
        # (tag, sigma, min paired recall, max unpaired recall, min gap)
        ("moderate", 0.8, 20, 24, 2),
        ("strong", 1.2, 20, 8, 10),
    ]
    for tag, sigma, min_p, max_u, min_gap in scenarios:
        d = ROOT / f"paired-{tag}"
        counts, sheet = make_paired(d, sigma_donor=sigma)
        tp = run_fit(d / "counts.tsv", sheet, d / "out_p", f"{tag}/paired")
        if tp is None:
            continue
        if tag == "moderate":
            check_outputs(d / "out_p", f"{tag}", expect_paired=True)
            rep = (d / "out_p" / "report.md").read_text(encoding="utf-8")
            if "donor" not in rep.lower() and "paired" not in rep.lower():
                note("BUG", f"{tag}: report.md does not mention the pairing at all")
        rp = recovered(tp, planted)

        # Counterfactual: identical counts, donor column deleted, nothing else.
        sheet_u = sheet.drop(columns=["subject_id"])
        tu = run_fit(d / "counts.tsv", sheet_u, d / "out_u", f"{tag}/counterfactual")
        if tu is None:
            continue
        ru = recovered(tu, planted)

        same = np.allclose(tp["stat"].fillna(0), tu["stat"].fillna(0))
        if same:
            note("BUG", f"{tag}: paired and unpaired fits numerically identical — donor term inert")
            continue
        if rp < min_p:
            note("BUG", f"{tag}: paired recovered only {rp}/24 planted (need >= {min_p})")
        elif ru > max_u:
            note("BUG", f"{tag}: unpaired recovered {ru}/24 — confounding failed to bite, scenario toothless")
        elif rp - ru < min_gap:
            note("BUG", f"{tag}: recovery gap {rp - ru} below pinned margin {min_gap} "
                        f"(paired {rp}/24 vs unpaired {ru}/24)")
        else:
            note("OK", f"{tag}: paired {rp}/24 vs unpaired {ru}/24 — "
                       f"recovery advantage {rp - ru} aligned by gene id")

    print("=" * 70)
    print("CHAIN 4: refusal matrix (parsed JSON, exact reasons)")
    print("=" * 70)

    def expect_refusal(tag: str, counts_df: pd.DataFrame, sheet_df: pd.DataFrame,
                       code: str, needle: str):
        dd = ROOT / f"refuse-{tag}"
        dd.mkdir(parents=True, exist_ok=True)
        counts_df.to_csv(dd / "counts.tsv", sep="\t")
        sheet_df.to_csv(dd / "sheet.tsv", sep="\t", index=False)
        rr = cli("run", "--counts", str(dd / "counts.tsv"), "--sheet", str(dd / "sheet.tsv"),
                 "--numerator", "treated", "--denominator", "control", "--out", str(dd / "out"))
        if rr.returncode == 0:
            note("BUG", f"refusal[{tag}]: run SUCCEEDED, should have refused")
            return
        try:
            env = json.loads(rr.stdout)
        except json.JSONDecodeError:
            note("BUG", f"refusal[{tag}]: rc={rr.returncode} but stdout is not the JSON error "
                        f"envelope: {(rr.stdout + rr.stderr)[-200:]}")
            return
        if env.get("ok") is not False:
            note("BUG", f"refusal[{tag}]: envelope missing ok:false")
            return
        if env.get("code") != code:
            note("BUG", f"refusal[{tag}]: code {env.get('code')!r}, expected {code!r}")
            return
        if needle not in env.get("message", ""):
            note("BUG", f"refusal[{tag}]: message does not name the reason "
                        f"(missing {needle!r}): {env.get('message', '')[:140]!r}")
            return
        note("OK", f"refusal[{tag}]: {code} — {env['message'][:80]}")

    base6_counts, base6_sheet = make_unpaired(ROOT / "refuse-base")
    expect_refusal("multigroup", base6_counts, base6_sheet.assign(
        condition=["control", "control", "treated", "treated", "third", "third"]),
        "DESIGN_UNSUPPORTED", "two condition")
    expect_refusal("batch", base6_counts, base6_sheet.assign(batch=["b1", "b2"] * 3),
                   "DESIGN_UNSUPPORTED", "batch")
    expect_refusal("confined-donor", base6_counts, base6_sheet.assign(
        subject_id=["d1", "d2", "d3", "d4", "d5", "d6"]),
        "DESIGN_UNSUPPORTED", "only one condition")
    expect_refusal("blank-donor", base6_counts, base6_sheet.assign(
        subject_id=["d1", "d1", "d2", "d2", "", "d3"]),
        "DESIGN_UNSUPPORTED", "blank")
    # exactly two complete donor pairs — hits the >=3-donors rule and nothing else
    c4 = base6_counts.iloc[:, :4].copy()
    c4.columns = ["A", "B", "C", "D"]
    s4 = pd.DataFrame({"sample_id": ["A", "B", "C", "D"],
                       "condition": ["control", "treated", "control", "treated"],
                       "subject_id": ["d1", "d1", "d2", "d2"]})
    expect_refusal("few-pairs", c4, s4, "DESIGN_UNSUPPORTED", "at least 3 donors")

    print("=" * 70)
    print("CHAIN 5: validate command contract")
    print("=" * 70)
    d = ROOT / "unpaired"
    r = cli("validate", "--counts", str(d / "counts.tsv"), "--sheet", str(d / "sheet.tsv"),
            "--numerator", "treated", "--denominator", "control")
    if r.returncode != 0:
        note("BUG", f"validate exit={r.returncode}: {r.stderr[-300:]}")
    else:
        try:
            rep = json.loads(r.stdout)
            note("OK", f"validate: json report, genes={rep.get('counts', {}).get('n_genes')}")
        except json.JSONDecodeError:
            note("WARN", f"validate: stdout not json: {r.stdout[:150]}")
    d = ROOT / "paired-moderate"
    r = cli("validate", "--counts", str(d / "counts.tsv"), "--sheet", str(d / "sheet.tsv"),
            "--numerator", "treated", "--denominator", "control")
    if r.returncode != 0:
        note("BUG", f"validate on paired sheet refused: {r.stderr[-300:]}")
    else:
        note("OK", "validate: paired sheet accepted")

    print()
    print("=" * 70)
    n_bug = sum(1 for s, _ in findings if s == "BUG")
    n_warn = sum(1 for s, _ in findings if s == "WARN")
    n_ok = sum(1 for s, _ in findings if s == "OK")
    print(f"VERDICT: {n_bug} BUGs, {n_warn} warnings, {n_ok} passes")
    for sev, msg in findings:
        if sev == "BUG":
            print(f"  BUG: {msg}")
    return 1 if n_bug else 0


if __name__ == "__main__":
    sys.exit(main())
