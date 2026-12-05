"""Full-chain black-box benchmark for bm_runner (the installed artifact).

Benchmark suite version: see BENCHMARK_VERSION. This harness exercises the
real artifact end-to-end, exactly as a user's machine would run it: CLI runs,
output artifacts, refusal matrix, paired/unpaired scientific behavior,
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

3. COUNTERFACTUAL CONTROL. The paired-design chain re-runs the identical
   counts with the donor column deleted. If both fits are numerically
   identical, the blocking term is inert decoration — that is a BUG, and only
   a counterfactual can detect it.

4. HONEST REFUSALS. Several chains feed designs the engine must NOT analyse
   (multi-group, batch, broken pairing). A run that "succeeds" on those is a
   bug — silent garbage is worse than a loud refusal.

Exit code is non-zero if any BUG is found, so this script can gate a release:

    python bench/benchmark.py --out /tmp/bench-out && echo "benchmark green"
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

BENCHMARK_VERSION = "1.0.0"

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


def make_paired(root: Path, n_genes=300, effect=24, seed=7, donor_shift=2.0):
    rng = np.random.default_rng(seed)
    samples = [f"P{i}" for i in range(8)]
    donors = ["d1", "d1", "d2", "d2", "d3", "d3", "d4", "d4"]
    conds = ["control", "treated"] * 4
    base = rng.negative_binomial(4, 0.3, size=(n_genes, 1)) + 8
    arr = np.repeat(base, 8, axis=1).astype("float64")
    dfactor = {"d1": 1.0, "d2": 1.0 + donor_shift, "d3": 1.0 + donor_shift * 2,
               "d4": 1.0 + donor_shift * 3}
    for j, d in enumerate(donors):
        arr[:, j] = arr[:, j] * dfactor[d]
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=None,
                    help="scratch directory for inputs/outputs "
                         "(default: bench/out next to this script)")
    args = ap.parse_args()
    ROOT = Path(args.out) if args.out else Path(__file__).resolve().parent / "out"
    ROOT.mkdir(parents=True, exist_ok=True)

    print(f"benchmark suite v{BENCHMARK_VERSION} — interpreter: {PY}")
    print("=" * 70)
    print("CHAIN 1: unpaired end-to-end")
    print("=" * 70)
    d = ROOT / "unpaired"
    counts, sheet = make_unpaired(d)
    r = cli("run", "--counts", str(d / "counts.tsv"), "--sheet", str(d / "sheet.tsv"),
            "--numerator", "treated", "--denominator", "control", "--out", str(d / "out"))
    if r.returncode != 0:
        note("BUG", f"unpaired run exit={r.returncode}: {r.stderr[-400:]}")
    else:
        prov = check_outputs(d / "out", "unpaired", expect_paired=False)
        table = pd.read_csv(d / "out" / "de_table.tsv", sep="\t").set_index("gene")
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
    print("CHAIN 2: paired end-to-end (donor-confounded data)")
    print("=" * 70)
    d = ROOT / "paired"
    counts, sheet = make_paired(d)
    r = cli("run", "--counts", str(d / "counts.tsv"), "--sheet", str(d / "sheet.tsv"),
            "--numerator", "treated", "--denominator", "control", "--out", str(d / "out"))
    if r.returncode != 0:
        note("BUG", f"paired run exit={r.returncode}: {r.stderr[-400:]}")
    else:
        prov = check_outputs(d / "out", "paired", expect_paired=True)
        table = pd.read_csv(d / "out" / "de_table.tsv", sep="\t").set_index("gene")
        sig = table.iloc[:24]
        n_rec = int(((sig["padj"] < 0.05) & (sig["log2FoldChange"] > 0)).sum())
        note("OK" if n_rec >= 18 else "WARN",
             f"paired: recovered {n_rec}/24 planted effects under 3x donor shift")
        eff = prov.get("engine_params_effective", {})
        if eff.get("n_donors") != 4:
            note("BUG", f"paired: engine n_donors={eff.get('n_donors')}, expected 4")
        rep = (d / "out" / "report.md").read_text(encoding="utf-8")
        if "donor" not in rep.lower() and "paired" not in rep.lower():
            note("BUG", "paired: report.md does not mention the pairing at all")
        else:
            note("OK", "paired: report.md acknowledges the design")
        print(f"  n_significant={prov.get('classification', {}).get('n_significant')}")

    print("=" * 70)
    print("CHAIN 3: same data WITHOUT the donor column must differ (sanity)")
    print("=" * 70)
    d2 = ROOT / "paired-as-unpaired"
    d2.mkdir(parents=True, exist_ok=True)
    counts.to_csv(d2 / "counts.tsv", sep="\t")
    sheet.drop(columns=["subject_id"]).to_csv(d2 / "sheet.tsv", sep="\t", index=False)
    r = cli("run", "--counts", str(d2 / "counts.tsv"), "--sheet", str(d2 / "sheet.tsv"),
            "--numerator", "treated", "--denominator", "control", "--out", str(d2 / "out"))
    if r.returncode == 0:
        t_unpaired = pd.read_csv(d2 / "out" / "de_table.tsv", sep="\t").set_index("gene")
        t_paired = pd.read_csv(ROOT / "paired" / "out" / "de_table.tsv", sep="\t").set_index("gene")
        same = np.allclose(t_unpaired["stat"].fillna(0), t_paired["stat"].fillna(0))
        if same:
            note("BUG", "paired and unpaired fits are numerically identical — donor term inert?")
        else:
            sig_u = int(((t_unpaired.iloc[:24]["padj"] < 0.05) & (t_unpaired.iloc[:24]["log2FoldChange"] > 0)).sum())
            sig_p = int(((t_paired.iloc[:24]["padj"] < 0.05) & (t_paired.iloc[:24]["log2FoldChange"] > 0)).sum())
            note("OK", f"paired={sig_p}/24 vs unpaired={sig_u}/24 recovered — blocking changes the fit")

    print("=" * 70)
    print("CHAIN 4: refusal matrix (must all refuse loudly)")
    print("=" * 70)

    def expect_refusal(tag: str, sheet_mod, needle: str):
        dd = ROOT / f"refuse-{tag}"
        counts2, _ = make_unpaired(dd)
        sheet2 = sheet_mod()
        sheet2.to_csv(dd / "sheet.tsv", sep="\t", index=False)
        rr = cli("run", "--counts", str(dd / "counts.tsv"), "--sheet", str(dd / "sheet.tsv"),
                 "--numerator", "treated", "--denominator", "control", "--out", str(dd / "out"))
        text = (rr.stderr + rr.stdout)
        if rr.returncode == 0:
            note("BUG", f"refusal[{tag}]: run SUCCEEDED, should have refused")
        elif needle not in text:
            note("WARN", f"refusal[{tag}]: refused but missing {needle!r}: {text[-200:]}")
        else:
            note("OK", f"refusal[{tag}]: correct loud refusal")

    base_sheet = pd.DataFrame({"sample_id": [f"S{i}" for i in range(6)],
                               "condition": ["control"] * 3 + ["treated"] * 3})
    expect_refusal("multigroup", lambda: base_sheet.assign(
        condition=["control", "control", "treated", "treated", "third", "third"]), "two condition")
    expect_refusal("batch", lambda: base_sheet.assign(batch=["b1", "b2"] * 3), "batch")
    expect_refusal("confined-donor", lambda: base_sheet.assign(
        subject_id=["d1", "d2", "d3", "d4", "d5", "d6"]), "only one condition")
    expect_refusal("few-pairs", lambda: base_sheet.assign(
        subject_id=["d1", "d1", "d2", "d2", "x1", "x2"]), "")
    expect_refusal("blank-donor", lambda: base_sheet.assign(
        subject_id=["d1", "d1", "d2", "d2", "", "d3"]), "blank")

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
    d = ROOT / "paired"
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
