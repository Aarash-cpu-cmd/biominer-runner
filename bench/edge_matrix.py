"""Edge-case matrix for bm_runner — inputs the world will actually throw at it.

Companion to benchmark.py: where the benchmark scores scientific behaviour on
well-formed inputs, this matrix checks the messy edges — Windows line endings,
samples that disagree between counts and sheet, paths and labels containing
spaces. Every case asserts either "runs clean" or "refuses with the correct
structured error", never a crash, never a silent wrong answer.

Exit code is non-zero if any case deviates.

    /path/to/venv/bin/python bench/edge_matrix.py
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

PY = os.environ.get("BM_PYTHON", sys.executable)

failures: list[str] = []


def verdict(tag: str, ok: bool, detail: str) -> None:
    print(f"{'PASS' if ok else 'FAIL'} | {tag} | {detail}")
    if not ok:
        failures.append(tag)


def cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([PY, "-m", "bm_runner", *args],
                          capture_output=True, text=True, timeout=600)


def make_inputs(root: Path, crlf: bool = False) -> tuple[Path, Path]:
    rng = np.random.default_rng(3)
    samples = [f"S{i}" for i in range(6)]
    base = rng.negative_binomial(4, 0.3, size=(60, 1)) + 6
    arr = np.repeat(base, 6, axis=1) + rng.integers(0, 3, size=(60, 6))
    arr[:6, 3:] = arr[:6, 3:] * 5 + 20
    counts = pd.DataFrame(arr.astype("int64"),
                          index=[f"G{i:03d}" for i in range(60)], columns=samples)
    sheet = pd.DataFrame({"sample_id": samples,
                          "condition": ["control"] * 3 + ["treated"] * 3})
    root.mkdir(parents=True, exist_ok=True)
    counts.to_csv(root / "counts.tsv", sep="\t")
    sheet_text = sheet.to_csv(sep="\t", index=False)
    if crlf:
        sheet_text = sheet_text.replace("\n", "\r\n")
    (root / "sheet.tsv").write_text(sheet_text, encoding="utf-8", newline="")
    return root / "counts.tsv", root / "sheet.tsv"


def run_case(tag: str, counts: Path, sheet: Path, out: Path):
    return cli("run", "--counts", str(counts), "--sheet", str(sheet),
               "--numerator", "treated", "--denominator", "control", "--out", str(out))


def expects_structured_refusal(tag: str, r: subprocess.CompletedProcess, code: str) -> None:
    if r.returncode == 0:
        verdict(tag, False, "run SUCCEEDED, expected structured refusal")
        return
    try:
        env = json.loads(r.stdout)
    except json.JSONDecodeError:
        verdict(tag, False, f"rc={r.returncode} but stdout not the JSON envelope: {(r.stdout + r.stderr)[-160:]}")
        return
    if env.get("ok") is not False:
        verdict(tag, False, "envelope missing ok:false")
    elif env.get("code") != code:
        verdict(tag, False, f"code {env.get('code')!r}, expected {code!r}")
    elif not env.get("message"):
        verdict(tag, False, "envelope has empty message")
    else:
        verdict(tag, True, f"correct {code} refusal: {env['message'][:60]}")


def main() -> int:
    root = Path(tempfile.mkdtemp(prefix="bm-edge-"))
    print(f"edge matrix — scratch: {root}")

    # E1: CRLF line endings in the sample sheet must still run.
    d = root / "e1"
    counts, sheet = make_inputs(d, crlf=True)
    r = run_case("e1", counts, sheet, d / "out")
    verdict("E1 CRLF sheet", r.returncode == 0,
            "runs" if r.returncode == 0 else f"rc={r.returncode} {r.stderr[-120:]}")

    # E2: sheet lists a sample that is missing from counts -> SHEET_MISMATCH.
    d = root / "e2"
    counts, sheet = make_inputs(d)
    lines = sheet.read_text(encoding="utf-8").splitlines()
    sheet.write_text("\n".join(lines + ["S999\tcontrol"]) + "\n", encoding="utf-8")
    r = run_case("e2", counts, sheet, d / "out")
    expects_structured_refusal("E2 sheet extra samples", r, "SHEET_MISMATCH")

    # E3: counts has a column the sheet does not know -> SHEET_MISMATCH.
    d = root / "e3"
    counts, sheet = make_inputs(d)
    tbl = pd.read_csv(counts, sep="\t", index_col=0)
    tbl["S998"] = tbl.iloc[:, 0]
    tbl.to_csv(counts, sep="\t")
    r = run_case("e3", counts, sheet, d / "out")
    expects_structured_refusal("E3 counts extra sample", r, "SHEET_MISMATCH")

    # E4: input and output paths containing spaces must run (Windows reality).
    d = root / "e4 dir with spaces"
    counts, sheet = make_inputs(d)
    r = run_case("e4", counts, sheet, d / "out put")
    verdict("E4 paths with spaces", r.returncode == 0,
            "runs" if r.returncode == 0 else f"rc={r.returncode} {r.stderr[-120:]}")

    # E5: condition labels containing spaces must run.
    d = root / "e5"
    counts, sheet = make_inputs(d)
    tbl = pd.read_csv(sheet, sep="\t")
    tbl["condition"] = ["vehicle control"] * 3 + ["drug treated"] * 3
    tbl.to_csv(sheet, sep="\t", index=False)
    r = cli("run", "--counts", str(counts), "--sheet", str(sheet),
            "--numerator", "drug treated", "--denominator", "vehicle control",
            "--out", str(d / "out"))
    verdict("E5 space in label", r.returncode == 0,
            "runs" if r.returncode == 0 else f"rc={r.returncode} {r.stderr[-120:]}")

    print()
    if failures:
        print(f"EDGE VERDICT: {len(failures)} failures: {', '.join(failures)}")
        return 1
    print("EDGE VERDICT: all 5 cases pass")
    return 0


if __name__ == "__main__":
    sys.exit(main())
