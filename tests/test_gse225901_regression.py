"""Gold-standard regression on GSE225901 (human islets, dexamethasone vs vehicle).

Why this test exists
--------------------
Every headline gene of the source paper reproduces under *any* design, so
spot-checking ZBTB16 cannot detect a broken analysis. The only sensitive
signal is recall against the paper's own significant set: pairing on donor
recovers ~1460 of 1473 genes, dropping the donor term recovers ~390 of 1473.
Losing the pairing must therefore make this test fail loudly.

Data: derived from GEO GSE225901 + iScience 2023 Table S2 by
`scripts/make_gse225901_fixture.py` (not committed). Opt in with
BIOMINER_REGRESSION=1 (a full pydeseq2 fit on 8 samples, roughly a minute).
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pandas as pd
import pytest

RUNNER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RUNNER_DIR))

from bm_runner import runner as R  # noqa: E402

DATA = Path(__file__).resolve().parents[0] / "data" / "gse225901"
ZBTB16 = "ENSG00000109906"  # PLZF, the paper's headline dexamethasone target

pytestmark = pytest.mark.skipif(
    not os.environ.get("BIOMINER_REGRESSION") or not DATA.exists(),
    reason="set BIOMINER_REGRESSION=1 (and build the fixture) to run the "
           "gold-standard regression",
)


def _paper_genes() -> set[str]:
    text = (DATA / "paper_significant.txt").read_text(encoding="utf-8")
    return {line.strip() for line in text.splitlines() if line.strip()}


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


def test_paired_design_recovers_paper_signature(tmp_path: Path):
    frame = _run(tmp_path, paired=True)
    sig = set(frame.index[frame["padj"].lt(0.05)])
    paper = _paper_genes()
    recall = len(sig & paper) / len(paper)
    assert 1200 <= len(sig) <= 2000, f"unexpected significant count {len(sig)}"
    assert recall >= 0.95, f"recall against paper fell to {recall:.1%}"


def test_zbtb16_effect_size_matches_paper(tmp_path: Path):
    frame = _run(tmp_path, paired=True)
    lfc = float(frame.loc[ZBTB16, "log2FoldChange"])
    assert 4.5 <= lfc <= 5.0, f"ZBTB16 log2FC drifted to {lfc}"


def test_unpaired_design_loses_most_of_the_signature(tmp_path: Path):
    frame = _run(tmp_path, paired=False)
    sig = set(frame.index[frame["padj"].lt(0.05)])
    recall = len(sig & _paper_genes()) / len(_paper_genes())
    # Pinned as a canary: if this ever rises, the unpaired path has silently
    # become something other than the unpaired test it claims to be.
    assert recall <= 0.45, f"unpaired recall unexpectedly high: {recall:.1%}"