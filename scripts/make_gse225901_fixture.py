"""Build the GSE225901 regression fixture from the published deposit.

Input (not committed, download from the sources named below):
  counts_all.xlsx   GEO GSE225901 DESeq2-normalised counts, Human_Islets sheet
  mmc2.xlsx         iScience 2023 (PMC10214295) Table S2, Human_Islets sheet

Output (committed — cloning the repo is sufficient to run the regression;
regenerate only to verify the upstream deposits, then compare sha256 against
tests/data/gse225901/FIXTURE.md):
  tests/data/gse225901/counts.tsv               wide gene x sample matrix
  tests/data/gse225901/sheet.tsv                sample_id/condition/cohort/title/donor
  tests/data/gse225901/paper_significant.txt    Ensembl ids the paper calls DE
  tests/data/gse225901/paper_effects.tsv        paper log2FC/padj per significant gene

Run:  py scripts/make_gse225901_fixture.py --src <dir-with-xlsx>
Then: BIOMINER_REGRESSION=1 py -m pytest tests/test_gse225901_regression.py
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

SAMPLES = [
    ("Hislet_1_Ctrl", "Ctrl", "1"),
    ("Hislet_2_Ctrl", "Ctrl", "2"),
    ("Hislet_3_Ctrl", "Ctrl", "3"),
    ("Hislet_4_Ctrl", "Ctrl", "4"),
    ("Hislet_1_DEXA", "DEXA", "1"),
    ("Hislet_2_DEXA", "DEXA", "2"),
    ("Hislet_3_DEXA", "DEXA", "3"),
    ("Hislet_4_DEXA", "DEXA", "4"),
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--src", type=Path, required=True)
    parser.add_argument("--out", type=Path,
                        default=Path("tests/data/gse225901"))
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)

    counts = pd.read_excel(args.src / "counts_all.xlsx",
                           sheet_name="Human_Islets_NormCounts", index_col=0)
    counts = counts[[s for s, _, _ in SAMPLES]]
    counts.index.name = "gene"

    paper = pd.read_excel(args.src / "mmc2.xlsx", sheet_name="Human_Islets")
    paper.columns = [str(c).replace("\ufeff", "").strip() for c in paper.columns]
    sig = paper.loc[paper["padj"].lt(0.05), "Ensembl_Gene_ID"].astype(str).unique()

    effects = paper[["Ensembl_Gene_ID", "Gene_Name", "log2FoldChange", "padj"]].copy()
    effects.columns = ["gene", "gene_name", "paper_log2fc", "paper_padj"]
    effects = effects.sort_values("gene")
    effects.to_csv(args.out / "paper_effects.tsv", sep="\t", index=False)

    args.out.mkdir(parents=True, exist_ok=True)
    out_counts = counts.round().astype("int64")
    out_counts.to_csv(args.out / "counts.tsv", sep="\t")

    lines = ["sample_id\tcondition\tcohort\ttitle\tdonor"]
    for sample, condition, donor in SAMPLES:
        lines.append(f"{sample}\t{condition}\tislet\t{sample}\t{donor}")
    (args.out / "sheet.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    (args.out / "paper_significant.txt").write_text(
        "\n".join(sorted(sig)) + "\n", encoding="utf-8")

    print(f"genes={len(counts)} paper_sig={len(sig)} out={args.out}")


if __name__ == "__main__":
    main()