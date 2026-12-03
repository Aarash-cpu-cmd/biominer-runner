"""Text-layer audit: synthetic run artifacts, no engine needed.

The fixture mirrors the shape of a real run directory (``de/`` + ``gsea/`` +
``ora/``) so the audit, the prose linter and the report extension are all
exercised on the same files a reviewer would hold.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

RUNNER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RUNNER_DIR))

from bm_runner import textcheck as T  # noqa: E402

DE_ROWS = [
    ("ENSG00000141510", "TP53", "5318", "2.952", "1.187e-07"),
    ("ENSG00000274585", "RNU2-1", "10.48", "0.001359", "0.999"),
    ("ENSG00000212232", "SNORD17", "42.0", "0.31", "0.42"),
    ("ENSG00000238795", "SCARNA12", "7.5", "-0.2", "0.88"),
    ("ENSG00000210082", "MT-RNR2", "9000", "0.02", "0.99"),
]

OLD_TEXT = """
本研究报告全转录组水平的差异表达谱。
PC1 仅解释 7.2% 的方差，说明批次效应可忽略。
更换基因集库后，被检验的通路从 75 个增加到 16393 个，相当于富集能力 3.84 倍上调。
GSEA 采用表型置换 200000 次，结果稳健。
RNU2-1 在两组间未见差异，SNORD75 与 SCARNA5 亦无显著变化。
"""


def make_run(tmp: Path, *, pc1: str = "7.2", pc2: str = "5.1",
             n_features: int = 67186, n_tested: int = len(DE_ROWS),
             permutation_num: int = 1000) -> Path:
    de = tmp / "de"
    (de / "figures").mkdir(parents=True)
    (de / "provenance.json").write_text(json.dumps({
        "schema": "bm_local_result_v1",
        "runner_version": "2.1.0",
        "contrast": {"numerator": "case", "denominator": "ctrl"},
        "input": {"n_genes": n_features, "n_samples": 4},
        "output": {"n_rows": n_tested},
    }), encoding="utf-8")
    header = "gene\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\n"
    body = "".join(
        f"{g}\t{bm}\t{lfc}\t0.2\t1.0\t1e-3\t{padj}\n"
        for g, _sym, bm, lfc, padj in DE_ROWS)
    (de / "de_table.tsv").write_text(header + body, encoding="utf-8")
    (de / "gene_symbols.tsv").write_text(
        "gene_id\tgene_symbol\n" +
        "".join(f"{g}\t{sym}\n" for g, sym, *_ in DE_ROWS), encoding="utf-8")
    (de / "report.md").write_text("# DE report\n\n- Genes tested: 5\n",
                                  encoding="utf-8")
    (de / "figures" / "pca.svg").write_text(
        f'<svg><text>PC1 ({pc1}% variance)</text>'
        f'<text>PC2 ({pc2}% variance)</text></svg>', encoding="utf-8")

    gsea = tmp / "gsea"
    gsea.mkdir()
    (gsea / "provenance.json").write_text(json.dumps({
        "engine": "gseapy",
        "gene_set": {"manifest": {"library": "go_bp", "version": "2023"},
                     "n_terms": 5407},
        "params": {"permutation_num": permutation_num, "seed": 42},
        "output": {"n_terms": 2156, "n_significant_fdr_0_05": 225},
    }), encoding="utf-8")
    (gsea / "gsea_results.tsv").write_text(
        "Name\tTerm\tES\tNES\tNOM p-val\tFDR q-val\tFWER p-val\tTag %\t"
        "Gene %\tLead_genes\n"
        "prerank\tRibosome Biogenesis\t-0.63\t-2.95\t0\t0\t0\t1/2\t3%\tA;B\n"
        "prerank\tCell Cycle\t0.5\t1.9\t0.01\t0.05\t0.1\t1/2\t3%\tC;D\n",
        encoding="utf-8")

    ora = tmp / "ora"
    ora.mkdir()
    (ora / "ora_provenance.json").write_text(json.dumps({
        "engine": "hypergeometric",
        "gene_set": {"manifest": {"library": "go_bp", "version": "2023"},
                     "n_terms": 5407},
        "params": {"correction": "benjamini_hochberg", "lfc_threshold": 1.0},
        "output": {"n_terms": 10786, "n_significant_padj_0_05": 9,
                   "background_size": 10140},
    }), encoding="utf-8")
    (ora / "ora_results.tsv").write_text(
        "direction\tterm\toverlap\tset_size\tbackground_size\tquery_size\t"
        "fold_enrichment\tpvalue\tgenes\tpadj\n"
        "up\tCell Cycle\t5\t100\t10140\t50\t3.1\t1e-4\tA;B\t0.01\n"
        "down\tAxon Guidance\t4\t90\t10140\t40\t2.5\t2e-4\tC;D\t0.02\n",
        encoding="utf-8")
    return tmp


def test_audit_reads_scope_pca_pathways_and_noncoding(tmp_path):
    run = make_run(tmp_path)
    result = T.audit(run, claim_coverage=(75, 2156))

    assert result["schema"] == T.AUDIT_SCHEMA
    assert result["scope"]["n_features_input"] == 67186
    assert result["scope"]["n_tested"] == len(DE_ROWS)
    assert result["scope"]["retention"] < 0.001
    assert result["scope"]["transcriptome_wide_supportable"] is False

    assert result["pca"]["pc1_pct"] == 7.2
    assert result["pca"]["pc2_pct"] == 5.1
    assert result["pca"]["n_samples"] == 4
    assert result["pca"]["genes_used"] == T.PCA_GENE_LIMIT
    assert result["pca"]["batch_verdict_supportable"] is False

    gsea, ora = result["pathways"]
    assert gsea["library_terms"] == 5407
    assert gsea["n_tested"] == 2156
    assert gsea["permutation_num"] == 1000
    assert gsea["n_result_rows"] == 2
    assert ora["n_result_rows"] == 2 and ora["n_unique_terms"] == 2
    assert ora["background_size"] == 10140

    cov = result["coverage_claim"]
    assert cov["from"] == 75 and cov["to"] == 2156
    assert cov["ratio"] == round(2156 / 75, 2)

    nc = result["noncoding"]
    assert nc["n_detected"] == 4  # RNU2-1, SNORD17, SCARNA12, MT-RNR2
    assert nc["named"]["RNU2-1"]["padj"] == pytest.approx(0.999)


def test_coverage_arithmetic_rejects_the_384x_claim():
    cov = T.coverage_arithmetic(75, 16393)
    assert cov["ratio"] == 218.57
    assert cov["percent_change"] == 21757.3
    assert "16393" in cov["phrasing"] and "218.57" in cov["phrasing"]
    assert "上调" in cov["forbidden"]


@pytest.mark.parametrize("symbol,expected", [
    ("RNU2-1", "snRNA"),
    ("SNORD75", "snoRNA"),
    ("SCARNA5", "scaRNA"),
    ("MT-RNR2", "rRNA"),
    ("RNA5S1", "rRNA"),
    ("VTRNA1-1", "vaultRNA"),
    ("TP53", None),
    ("SPARCL1", None),
])
def test_classify_small_rna(symbol, expected):
    assert T.classify_small_rna(symbol) == expected


def test_lint_flags_all_five_reviewer_points(tmp_path):
    run = make_run(tmp_path)
    result = T.audit(run, claim_coverage=(75, 2156))
    codes = {f["code"] for f in T.lint(OLD_TEXT, result)}

    assert "TERM_SCOPE" in codes
    assert "PCA_OVERCLAIM" in codes
    assert "COUNT_AS_FOLDCHANGE" in codes
    assert "RATIO_MISMATCH" in codes
    assert "PERMUTATION_SCHEME" in codes
    assert "PERMUTATION_UNSUPPORTED" in codes
    assert "NONCODING_UNHANDLED" in codes
    assert "NONCODING_INTERPRETED" in codes
    # SNORD75 / SCARNA5 never entered the tested set, so any claim about them
    # has no statistic behind it at all.
    assert "NONCODING_NOT_TESTED" in codes


def test_revised_sections_pass_their_own_lint(tmp_path):
    run = make_run(tmp_path)
    result = T.audit(run, claim_coverage=(75, 2156))
    text = T.render_sections(result)

    assert "218" not in text  # no invented ratio when the audit says 28.75
    assert "基因标签置换" in text
    assert "不是批次效应检验" in text
    errors = [f for f in T.lint(text, result) if f["severity"] == "error"]
    assert errors == []


def test_lint_ignores_negated_mentions(tmp_path):
    run = make_run(tmp_path)
    result = T.audit(run)
    negated = ("本报告不使用「全转录组」指代该集合。"
               "PC1 的百分比不是批次效应检验，不能据此认为批次效应可忽略。")
    codes = {f["code"] for f in T.lint(negated, result)}
    assert "TERM_SCOPE" not in codes
    assert "PCA_OVERCLAIM" not in codes


def test_append_to_report_keeps_original_body(tmp_path):
    run = make_run(tmp_path)
    result = T.audit(run)
    target = T.append_to_report(run / "de" / "report.md", result)
    assert target.name == "report_revised.md"
    body = target.read_text(encoding="utf-8")
    assert body.startswith("# DE report")
    assert "文字层补遗" in body


def test_missing_provenance_is_a_structured_error(tmp_path):
    with pytest.raises(T.TextCheckError):
        T.audit(tmp_path)


def test_cli_writes_json_and_markdown(tmp_path):
    run = make_run(tmp_path)
    lint_file = tmp_path / "old.md"
    lint_file.write_text(OLD_TEXT, encoding="utf-8")
    json_out = tmp_path / "audit.json"
    md_out = tmp_path / "audit.md"
    code = T.main([str(run), "--claim-coverage", "75", "2156",
                   "--lint", str(lint_file), "--json", str(json_out),
                   "--markdown", str(md_out)])
    assert code == 1  # errors found in the old text
    payload = json.loads(json_out.read_text(encoding="utf-8"))
    assert payload["lint"]["findings"]
    assert "文字层补遗" in md_out.read_text(encoding="utf-8")