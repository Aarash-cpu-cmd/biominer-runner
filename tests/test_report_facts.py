"""Facts the report must state so downstream text cannot misread them."""

from __future__ import annotations

import pandas as pd

from bm_runner import de, report


def _table() -> pd.DataFrame:
    return pd.DataFrame({
        "gene": ["A", "B", "C", "D", "D"],
        "baseMean": [100.0, 90.0, 80.0, 70.0, 60.0],
        "log2FoldChange": [2.0, -2.0, 0.1, 0.2, -0.1],
        "lfcSE": [0.5, 0.5, 0.4, 0.4, 0.4],
        "stat": [4.0, -4.0, 0.25, 0.25, -0.25],
        "pvalue": [1e-4, 1e-4, 0.8, 0.8, 0.8],
        "padj": [1e-3, 1e-3, 0.9, 0.9, 0.9],
    })


def test_classify_counts_ties_and_duplicate_symbols():
    facts = de.classify(_table())
    assert facts["n_duplicate_gene_symbols"] == 1
    # 4.0, -4.0, 0.25, 0.25, -0.25 -> one value (0.25) occurs twice
    assert facts["n_tied_stat_values"] == 1
    assert facts["max_tie_multiplicity"] == 2


def test_report_states_untested_features_and_ties():
    table = _table()
    facts = de.classify(table)
    out = report.render_markdown(
        contrast={"numerator": "treated", "denominator": "control"},
        design={"sizes": {"treated": 2, "control": 2}},
        input_info={"counts_filename": "counts.tsv", "counts_sha256": "0" * 64,
                    "sheet_filename": "sheet.tsv", "sheet_sha256": "1" * 64,
                    "sample_ids": ["s1", "s2", "s3", "s4"],
                    "input_transform": {"type": "raw_integer_counts"}},
        output_info={"n_rows": len(table),
                     "n_tied_stat_values": facts["n_tied_stat_values"],
                     "max_tie_multiplicity": facts["max_tie_multiplicity"],
                     "n_duplicate_gene_symbols":
                         facts["n_duplicate_gene_symbols"]},
        params={"engine": "pydeseq2", "engine_version": "0.4.12",
                "profile_id": "bulk_wald_filterbyexpr_shrunk_v2",
                "profile_version": "2.0.0", "params_sha256": "2" * 64},
        effective={"fit_type_requested": "parametric",
                   "fit_type_effective": "parametric"},
        gene_filter={"method": "filterByExpr_cpm_floor",
                     "cpm_cutoff_effective": 0.63, "min_samples": 4,
                     "n_genes_before": 1000, "n_genes_after": 800},
        classification=facts,
        deps={"python": "3.11.15"},
        table=table,
        figures={},
        runner_version="2.3.0",
        norm_report={"method": "median_of_ratios", "n_reference_genes": 100},
    )
    assert "Features with no statistic (filtered out before testing): **200**" in out
    assert "state results as applying to the tested set only" in out
    assert "Tied Wald statistics: 1 feature(s)" in out
    assert "max multiplicity 2" in out
    assert "1 duplicate gene symbol(s)" in out
    assert "not of the data" in out