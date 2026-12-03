"""Read-only audit of the prose layer against a run's own artifacts.

A reviewer found five classes of error in a previous report text:

1. "全转录组" (transcriptome-wide) used for a matrix that had already been
   filtered, so most quantified features never entered the test;
2. PC1 = 7.2% read as a statement about batch effects;
3. a change in the number of *tested gene sets* written as "3.84x
   up-regulation" (a fold change is defined on expression, not on a
   hypothesis count, and the stated ratio did not match the counts);
4. "200000 phenotype permutations" with no permutation rows behind it;
5. RNU2-1 / SNORD75 / SCARNA5 (snRNA / snoRNA / scaRNA features) never
   handled even though they are in the tested table.

``audit()`` collects the numbers a correct text has to quote; ``lint()``
checks prose against those numbers; ``render_sections()`` writes the four
blocks that a report is missing when these five errors appear.  Nothing here
computes statistics: every number is read from ``provenance.json``, the DE
table, ``figures/pca.svg`` or the pathway outputs, so the audit can be
re-derived by anyone holding the same artifacts.
"""

from __future__ import annotations

import argparse
import json
import re
from datetime import datetime, timezone
from pathlib import Path

AUDIT_SCHEMA = "bm_report_text_audit_v1"

# figures.pca_svg() selects this many top-variance genes before the SVD.
PCA_GENE_LIMIT = 500

# How many feature names per class the Markdown block lists before "等 N 个".
MAX_LISTED_PER_CLASS = 6

# Prefix -> class.  Order matters only for the first match.
NONCODING_PREFIXES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("snoRNA", ("SNORD", "SNORA", "SNOPY")),
    ("scaRNA", ("SCARNA",)),
    ("snRNA", ("RNU", "RNVU")),
    ("rRNA", ("RNA5S", "RNA18S", "RNA28S", "RNA45S", "RNA5-8S", "RN7SL",
              "MT-RNR")),
    ("vaultRNA", ("VTRNA",)),
    ("Y RNA", ("Y_RNA", "RAY")),
    ("miRNA host", ("MIR",)),
)

NAMED_SMALL_RNA = ("RNU2-1", "SNORD75", "SCARNA5")

_CLAIM_VERBS = ("说明", "表明", "提示", "证明", "证实", "意味着", "可排除",
                "不存在", "不明显", "可忽略", "很小", "无显著", "排除",
                "suggests", "indicates", "shows that", "rules out")
_NEGATIONS = ("不使用", "不采用", "不宜", "不得", "不能", "无法", "并非",
              "不是", "不等于", "不可", "未做", "未检验", "不据以",
              "不足以", "不支持", "无法支持", "拒绝")
_BATCH_WORDS = ("批次", "batch")
_SENTENCE_SPLIT = re.compile(r"[。！？!?\n]+")
_FOLD = re.compile(r"(\d[\d,]*(?:\.\d+)?)\s*倍")
_PCA_LABEL = re.compile(r"PC(\d+)\s*\((\d+(?:\.\d+)?)%\s*variance\)")
_QC_MARKERS = ("非编码", "小 RNA", "小RNA", "snoRNA", "snRNA", "scaRNA",
               "质控", "QC", "特征类型", "生物型", "biotype")
# A heading alone is not a handling rule: the text has to say what was done.
_QC_SUBSTANCE = ("剔除", "不参与", "不作", "不计入", "多重检验", "影响",
                 "排除", "单独", "未纳入", "未使用")


class TextCheckError(RuntimeError):
    """Raised when the run directory does not hold the artifacts to audit."""


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace(
        "+00:00", "Z")


def _read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise TextCheckError(f"cannot read JSON {path}: {exc}") from exc


def _read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]
    if not rows:
        raise TextCheckError(f"empty TSV {path}")
    return rows[0], rows[1:]


def _float(value: str) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if number != number else number  # NaN -> None


def resolve_paths(run_dir: str | Path, *, gsea_dir: str | Path | None = None,
                  ora_dir: str | Path | None = None) -> dict[str, Path | None]:
    """Locate the DE, GSEA and ORA artifacts of one run.

    ``run_dir`` may be the DE output directory itself or a parent that holds
    ``de/`` next to ``gsea/`` and ``ora/`` (the client's layout).
    """
    run = Path(run_dir)
    if (run / "provenance.json").is_file():
        de = run
    elif (run / "de" / "provenance.json").is_file():
        de = run / "de"
    else:
        raise TextCheckError(f"no provenance.json under {run}")
    parent = de.parent

    def _pick(explicit: str | Path | None, name: str,
              marker: str) -> Path | None:
        if explicit is not None:
            path = Path(explicit)
            return path if (path / marker).is_file() else None
        candidate = parent / name
        return candidate if (candidate / marker).is_file() else None

    return {
        "de": de,
        "de_table": de / "de_table.tsv",
        "symbols": de / "gene_symbols.tsv",
        "pca": de / "figures" / "pca.svg",
        "report": de / "report.md",
        "gsea": _pick(gsea_dir, "gsea", "provenance.json"),
        "ora": _pick(ora_dir, "ora", "ora_provenance.json"),
    }


def parse_pca_variance(svg_text: str) -> dict:
    """Pull the PC axis labels out of the rendered PCA figure."""
    axes = {}
    for axis, share in _PCA_LABEL.findall(svg_text):
        axes[f"pc{axis}_pct"] = float(share)
    return axes


def classify_small_rna(symbol: str) -> str | None:
    upper = (symbol or "").strip().upper()
    if not upper:
        return None
    for label, prefixes in NONCODING_PREFIXES:
        if upper.startswith(prefixes):
            # MIR* also matches miRNA host genes spelled MIR1234; keep it, the
            # label is explicit about what it is.
            return label
    return None


def coverage_arithmetic(n_from: int, n_to: int) -> dict:
    """Arithmetic for a change in the number of tested gene sets.

    A hypothesis count is not an expression value: the only legal phrasing is
    "from A to B (ratio, +X%)".  The helper exists so a report can quote the
    ratio instead of inventing one.
    """
    if n_from <= 0 or n_to <= 0:
        raise TextCheckError("gene-set counts must be positive")
    ratio = n_to / n_from
    return {
        "from": int(n_from),
        "to": int(n_to),
        "delta": int(n_to - n_from),
        "ratio": round(ratio, 2),
        "percent_change": round((ratio - 1.0) * 100.0, 1),
        "phrasing": (f"检验集从 {n_from} 个变为 {n_to} 个"
                     f"（{ratio:.2f} 倍范围，{'+' if ratio >= 1 else ''}"
                     f"{(ratio - 1.0) * 100.0:.1f}%）"),
        "forbidden": "把检验集数量的变化写成「N 倍上调/下调」",
    }


def _pathway_block(kind: str, prov: dict, results: Path | None) -> dict:
    params = prov.get("params") or {}
    output = prov.get("output") or {}
    library = (prov.get("gene_set") or {}).get("manifest") or {}
    block = {
        "kind": kind,
        "engine": prov.get("engine"),
        "library": library.get("library"),
        "library_version": library.get("version"),
        "library_terms": (prov.get("gene_set") or {}).get("n_terms"),
        "n_tested": output.get("n_terms"),
        "n_sig_fdr_0_05": (output.get("n_significant_fdr_0_05")
                           if output.get("n_significant_fdr_0_05") is not None
                           else output.get("n_significant_padj_0_05")),
        "permutation_num": params.get("permutation_num"),
        "seed": params.get("seed"),
        "n_result_rows": None,
        "n_unique_terms": None,
        "lfc_threshold": params.get("lfc_threshold"),
        "background_size": output.get("background_size"),
    }
    if results is not None and results.is_file():
        header, rows = _read_tsv(results)
        block["n_result_rows"] = len(rows)
        if "Term" in header:
            idx = header.index("Term")
        elif "term" in header:
            idx = header.index("term")
        else:
            idx = None
        if idx is not None:
            block["n_unique_terms"] = len({r[idx] for r in rows if len(r) > idx})
    return block


def _noncoding_block(paths: dict) -> dict:
    symbols_path, table_path = paths["symbols"], paths["de_table"]
    if not symbols_path.is_file() or not table_path.is_file():
        return {"n_detected": 0, "genes": [], "named": {},
                "note": "gene_symbols.tsv or de_table.tsv missing"}
    _, sym_rows = _read_tsv(symbols_path)
    symbol_of = {row[0]: row[1] for row in sym_rows if len(row) >= 2}
    header, rows = _read_tsv(table_path)
    col = {name: i for i, name in enumerate(header)}
    hits = []
    for row in rows:
        gene = row[col["gene"]]
        symbol = symbol_of.get(gene, "")
        label = classify_small_rna(symbol)
        if label is None:
            continue
        hits.append({
            "gene": gene,
            "symbol": symbol,
            "class": label,
            "baseMean": _float(row[col["baseMean"]]) if "baseMean" in col else None,
            "log2FoldChange": (_float(row[col["log2FoldChange"]])
                               if "log2FoldChange" in col else None),
            "padj": _float(row[col["padj"]]) if "padj" in col else None,
        })
    hits.sort(key=lambda h: (h["class"], h["symbol"]))
    named = {name: next((h for h in hits if h["symbol"].upper() == name), None)
             for name in NAMED_SMALL_RNA}
    return {"n_detected": len(hits), "genes": hits, "named": named}


def audit(run_dir: str | Path, *, gsea_dir: str | Path | None = None,
          ora_dir: str | Path | None = None,
          claim_coverage: tuple[int, int] | None = None) -> dict:
    """Collect every number the report text is allowed to quote.

    ``claim_coverage`` is a (from, to) pair *quoted from the text under
    review* — a change in the number of tested gene sets that the report
    asserts.  It is kept separate from the run's own counts so the audit never
    presents a reviewer's claim as this run's measurement.
    """
    paths = resolve_paths(run_dir, gsea_dir=gsea_dir, ora_dir=ora_dir)
    prov = _read_json(paths["de"] / "provenance.json")

    input_info = prov.get("input") or {}
    output = prov.get("output") or {}
    n_features = input_info.get("n_genes")
    n_tested = output.get("n_rows")
    if n_tested is None and paths["de_table"].is_file():
        _, rows = _read_tsv(paths["de_table"])
        n_tested = len(rows)
    retention = (n_tested / n_features) if (n_features and n_tested) else None

    pca = {}
    if paths["pca"].is_file():
        pca = parse_pca_variance(paths["pca"].read_text(encoding="utf-8",
                                                        errors="replace"))
    pca.update({
        "n_samples": input_info.get("n_samples"),
        "genes_used": PCA_GENE_LIMIT,
        "basis": "log-CPM, top-variance genes, SVD",
        "batch_verdict_supportable": False,
    })

    pathways = []
    if paths["gsea"] is not None:
        prov_g = _read_json(paths["gsea"] / "provenance.json")
        pathways.append(_pathway_block("gsea", prov_g,
                                       paths["gsea"] / "gsea_results.tsv"))
    if paths["ora"] is not None:
        prov_o = _read_json(paths["ora"] / "ora_provenance.json")
        pathways.append(_pathway_block("ora", prov_o,
                                       paths["ora"] / "ora_results.tsv"))

    coverage = None
    if claim_coverage is not None:
        coverage = coverage_arithmetic(int(claim_coverage[0]),
                                       int(claim_coverage[1]))
        coverage["basis"] = "text under review"

    return {
        "schema": AUDIT_SCHEMA,
        "created_at": _utcnow(),
        "run_dir": str(Path(run_dir)),
        "contrast": prov.get("contrast"),
        "runner_version": prov.get("runner_version"),
        "scope": {
            "n_features_input": n_features,
            "n_tested": n_tested,
            "n_dropped": (n_features - n_tested)
            if (n_features and n_tested) else None,
            "retention": round(retention, 4) if retention is not None else None,
            "transcriptome_wide_supportable": bool(
                retention is not None and retention >= 0.95),
            "reason": ("filtered matrix: most quantified features are not "
                       "tested" if retention is not None and retention < 0.95
                       else "≥95% of quantified features tested"),
        },
        "pca": pca,
        "pathways": pathways,
        "coverage_claim": coverage,
        "noncoding": _noncoding_block(paths),
    }


def _sentences(text: str) -> list[str]:
    return [s.strip() for s in _SENTENCE_SPLIT.split(text) if s.strip()]


def _negated_before(sentence: str, index: int, window: int = 12) -> bool:
    """True when the clause right before ``index`` refuses the claim.

    A corrected report quotes the banned phrase in order to reject it
    ("本报告不使用「全转录组」"), so a linter that ignores negation would
    flag its own output.
    """
    head = sentence[max(0, index - window):index]
    return any(word in head for word in _NEGATIONS)


def lint(text: str, audit_result: dict) -> list[dict]:
    """Check prose against the audit.  Returns findings, never raises."""
    findings: list[dict] = []

    def add(code: str, severity: str, excerpt: str, why: str, fix: str) -> None:
        findings.append({"code": code, "severity": severity,
                         "excerpt": excerpt, "why": why, "fix": fix})

    scope = audit_result.get("scope") or {}
    pca = audit_result.get("pca") or {}
    coverage = audit_result.get("coverage_claim")
    noncoding = audit_result.get("noncoding") or {}
    pathways = audit_result.get("pathways") or []

    # 1) "transcriptome-wide" on a filtered matrix.
    term = re.compile(r"全转录组|全转录本|whole[- ]transcriptome|"
                      r"transcriptome[- ]wide", re.IGNORECASE)
    if not scope.get("transcriptome_wide_supportable", False):
        for sent in _sentences(text):
            for match in term.finditer(sent):
                if _negated_before(sent, match.start()):
                    continue
                add("TERM_SCOPE", "error", sent,
                    f"只有 {scope.get('n_tested')} / "
                    f"{scope.get('n_features_input')} 个特征进入检验"
                    f"（保留 {scope.get('retention')}），"
                    "其余特征的变化不在结论范围内",
                    "改写为「过滤后可检验的 N 个特征」，并给出索引/过滤条件")
                break

    # 2) PC1 variance read as a batch verdict.
    for sent in _sentences(text):
        if "PC1" not in sent and "pc1" not in sent.lower():
            continue
        if not any(w in sent for w in _BATCH_WORDS):
            continue
        if not any(v in sent for v in _CLAIM_VERBS):
            continue
        batch_at = min(sent.find(w) for w in _BATCH_WORDS if w in sent)
        if _negated_before(sent, batch_at) or any(n in sent for n in _NEGATIONS):
            continue
        add("PCA_OVERCLAIM", "error", sent,
            f"PC1={pca.get('pc1_pct')}% 是 log-CPM 下方差前 "
            f"{pca.get('genes_used')} 个基因、n={pca.get('n_samples')} 的"
            "主成分占比，不是批次效应检验",
            "只陈述百分比与作图口径；批次结论需 PC–批次关联检验或 PVCA/kBET")

    # 3) Hypothesis counts written as a fold change.
    fold_words = ("通路", "基因集", "term", "pathway", "检验集", "集合")
    for sent in _sentences(text):
        for raw in _FOLD.findall(sent):
            value = float(raw.replace(",", ""))
            targets_sets = any(w in sent for w in fold_words)
            if "范围" in sent or "比值" in sent:
                targets_sets = False
            if targets_sets:
                add("COUNT_AS_FOLDCHANGE", "error", sent,
                    f"句中出现 {value} 倍且对象是通路/基因集：倍数只能在表达量上"
                    "定义，检验集数量的变化只能写「从 A 个到 B 个」",
                    coverage["phrasing"] if coverage else
                    "改写为「从 A 个到 B 个（比值 R）」")
            if coverage and abs(value - coverage["ratio"]) / coverage["ratio"] > 0.05:
                add("RATIO_MISMATCH", "error", sent,
                    f"文中 {value} 倍与实测比值 "
                    f"{coverage['to']}/{coverage['from']}="
                    f"{coverage['ratio']} 不符",
                    f"改为 {coverage['ratio']} 倍范围")

    # 4) Permutation counts and their scheme.
    permutations = {p.get("permutation_num") for p in pathways
                    if p.get("permutation_num")}
    bundles = set()
    for p in pathways:
        if p.get("permutation_num") and p.get("n_tested"):
            bundles.add(int(p["permutation_num"]) * int(p["n_tested"]))
    allowed = {int(v) for v in permutations if v}
    if "表型置换" in text or "phenotype permutation" in text.lower():
        add("PERMUTATION_SCHEME", "error", "表型置换",
            "本流程用 gseapy prerank：置换对象是排序标签（基因标签），"
            "输入里没有表型矩阵可置换",
            "改为「基因标签置换（prerank）」；表型置换需要单独实现并记录")
    for sent in _sentences(text):
        claims = [int(m.group(1).replace(",", "")) for m in
                  re.finditer(r"置换[^0-9]{0,10}([\d,]+)", sent)]
        claims += [int(m.group(1).replace(",", "")) for m in
                   re.finditer(r"([\d,]+)\s*次[^。]{0,6}置换", sent)]
        for value in claims:
            if value in allowed or value in bundles:
                continue
            add("PERMUTATION_UNSUPPORTED", "error", sent,
                f"声明置换 {value} 次，但 provenance 里每集只有 "
                f"{sorted(allowed)} 次（seed 见记录），"
                "结果表也没有零分布行",
                "改报 provenance 里的 permutation_num/seed；"
                "若报累计次数，须写成「每集 N 次 × M 个集合」并给出两者")

    # 5) Small-RNA features left unhandled.
    if noncoding.get("n_detected"):
        handled = (any(marker in text for marker in _QC_MARKERS)
                   and any(word in text for word in _QC_SUBSTANCE))
        if not handled:
            add("NONCODING_UNHANDLED", "error",
                f"{noncoding['n_detected']} 个非编码特征进入检验",
                "snRNA/snoRNA/scaRNA/rRNA 来源的特征没有被说明，"
                "读者无法判断结论是否受其影响",
                "补一节「非编码小 RNA 特征」：命中清单、是否剔除、对解释的影响")
    named = noncoding.get("named") or {}
    for name in NAMED_SMALL_RNA:
        if name not in text:
            continue
        hit = named.get(name)
        if hit is None:
            add("NONCODING_NOT_TESTED", "error", name,
                f"文本对 {name} 下了差异结论，但它不在本次可检验集合内"
                "（gene_symbols.tsv 里没有该特征），该结论没有任何统计量支撑",
                "删除该结论，或先确认该特征是否通过过滤并给出其 padj/log2FC")
            continue
        for sent in _sentences(text):
            if name in sent and not any(m in sent for m in _QC_MARKERS):
                add("NONCODING_INTERPRETED", "warning", sent,
                    f"{name}（{hit['class']}）padj={hit['padj']}、"
                    f"log2FC={hit['log2FoldChange']}，"
                    "不是编码基因的表达证据",
                    "标注特征类型与统计量，或明确排除于生物学解释之外")
    return findings


def _fmt(value, digits: int = 4) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.{digits}g}"
    return str(value)


def render_sections(audit_result: dict) -> str:
    """The four blocks a report needs when the five errors are in play."""
    scope = audit_result.get("scope") or {}
    pca = audit_result.get("pca") or {}
    coverage = audit_result.get("coverage_claim")
    noncoding = audit_result.get("noncoding") or {}
    lines: list[str] = []
    a = lines.append

    a("## 文字层补遗（由 `bm_runner.textcheck` 从本次运行产物生成）")
    a("")
    a("### 1. 可检验范围与术语")
    a("")
    a(f"- 输入矩阵：{scope.get('n_features_input')} 个特征；"
      f"进入检验：{scope.get('n_tested')}"
      f"（保留率 {_fmt((scope.get('retention') or 0) * 100, 3)}%，"
      f"未检验 {scope.get('n_dropped')} 个）。")
    a("- 本报告不使用「全转录组」指代这一集合：它是过滤后的可检验特征集，"
      "未进入检验的特征不产生任何差异结论。")
    if scope.get("transcriptome_wide_supportable"):
        a("- 本次保留率 ≥95%；即便如此，仍须先确认输入未做生物型过滤，"
          "否则只能使用「可检验特征集」这一措辞。")
    else:
        a(f"- 保留率 {_fmt((scope.get('retention') or 0) * 100, 3)}% 不足以支持"
          "「全转录组」措辞。")
    a("")

    a("### 2. 结构轴（PCA）的解读边界")
    a("")
    a(f"- 图注数值：PC1 {pca.get('pc1_pct')}%，PC2 {pca.get('pc2_pct')}%，"
      f"基于 {pca.get('basis')}（{pca.get('genes_used')} 个基因）、"
      f"n={pca.get('n_samples')}。")
    a("- 该百分比描述的是所选基因集在样本间的主成分占比，不是批次效应检验，"
      "不能据此得出「批次效应可忽略」或「批次效应明显」。")
    a("- 本运行未做 PC–批次/设计变量关联检验，也未做 PVCA/kBET；"
      "因此报告不对批次作任何结论。")
    a("")

    a("### 3. 富集：检验集数量与置换记录")
    a("")
    for block in audit_result.get("pathways") or []:
        if block["kind"] == "gsea":
            a(f"- GSEA：库 `{block.get('library')}` {block.get('library_terms')} "
              f"个 term，过滤后检验 {block.get('n_tested')} 个，"
              f"FDR<0.05 {block.get('n_sig_fdr_0_05')} 个；"
              f"置换 {block.get('permutation_num')} 次/集（seed "
              f"{block.get('seed')}），置换对象是排序标签"
              f"（基因标签置换，prerank），结果表 {block.get('n_result_rows')} 行，"
              "未保留零分布表。")
        else:
            a(f"- ORA：库 `{block.get('library')}` {block.get('library_terms')} "
              f"个 term，结果 {block.get('n_result_rows')} 行"
              f"（{block.get('n_unique_terms')} 个 term × 方向），"
              f"背景 {block.get('background_size')}，"
              f"padj<0.05 {block.get('n_sig_fdr_0_05')} 个，"
              f"|log2FC|≥{block.get('lfc_threshold')} 作为入选界。")
    if coverage:
        label = ("文本声称的检验集数量变化" if coverage.get("basis")
                 else "检验集数量变化")
        a(f"- {label}：{coverage['phrasing']}。这是检验集覆盖的变化，"
          "不是表达量变化。")
    a("")

    a("### 4. 非编码小 RNA 特征")
    a("")
    if noncoding.get("n_detected"):
        by_class: dict[str, list[str]] = {}
        for hit in noncoding["genes"]:
            by_class.setdefault(hit["class"], []).append(
                f"{hit['symbol']}(padj={_fmt(hit['padj'])})")
        a(f"- 检出 {noncoding['n_detected']} 个非编码特征进入检验"
          "（完整清单见审计 JSON）：")
        for label in sorted(by_class):
            items = sorted(by_class[label])
            shown = ", ".join(items[:MAX_LISTED_PER_CLASS])
            more = (f" 等 {len(items)} 个" if len(items) > MAX_LISTED_PER_CLASS
                    else "")
            a(f"  - {label}: {shown}{more}")
        a("- 处理口径：这些特征未被剔除（剔除会改变多重检验的 padj），"
          "本报告只在特征层面记录它们，不对其作编码基因层面的表达解释；"
          "下游做通路富集时须在映射阶段确认它们是否进入具体基因集。")
        for name, hit in (noncoding.get("named") or {}).items():
            if hit:
                a(f"- {name}：{hit['class']}，log2FoldChange="
                  f"{_fmt(hit['log2FoldChange'])}，padj={_fmt(hit['padj'])}。")
    else:
        a("- 本次可检验特征中未检出 RNU/SNORD/SCARNA/rRNA 前缀的特征。")
    a("")
    return "\n".join(lines)


def append_to_report(report_path: str | Path, audit_result: dict,
                     out_path: str | Path | None = None) -> Path:
    """Write ``report.md`` + the four audit blocks to a new file."""
    source = Path(report_path)
    target = Path(out_path) if out_path else source.with_name(
        "report_revised.md")
    body = source.read_text(encoding="utf-8")
    target.write_text(body.rstrip("\n") + "\n\n" +
                      render_sections(audit_result) + "\n", encoding="utf-8")
    return target


def _print_human(result: dict, findings: list[dict]) -> None:
    scope = result["scope"]
    print(f"run: {result['run_dir']}")
    print(f"  features: {scope['n_features_input']} -> tested {scope['n_tested']}"
          f" (retention {scope['retention']})")
    pca = result["pca"]
    print(f"  PCA: PC1 {pca.get('pc1_pct')}% PC2 {pca.get('pc2_pct')}%"
          f" over {pca.get('genes_used')} genes, n={pca.get('n_samples')}")
    for block in result["pathways"]:
        print(f"  {block['kind']}: library {block['library_terms']} terms,"
              f" tested {block['n_tested']}, sig {block['n_sig_fdr_0_05']},"
              f" perms {block['permutation_num']}")
    print(f"  noncoding features tested: {result['noncoding']['n_detected']}")
    if findings:
        print(f"findings: {len(findings)}")
        for f in findings:
            print(f"  [{f['severity']}] {f['code']}: {f['excerpt'][:70]}")
    else:
        print("findings: none")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="bm_runner.textcheck",
        description="audit the prose layer against a run's artifacts")
    parser.add_argument("run", type=Path, help="DE output dir or run dir")
    parser.add_argument("--gsea", type=Path, help="GSEA output dir override")
    parser.add_argument("--ora", type=Path, help="ORA output dir override")
    parser.add_argument("--claim-coverage", type=int, nargs=2,
                        metavar=("FROM", "TO"),
                        help="a tested-set count change quoted in the text "
                             "under review, e.g. 75 16393")
    parser.add_argument("--lint", type=Path,
                        help="report text to lint against the audit")
    parser.add_argument("--json", type=Path, help="write the audit JSON here")
    parser.add_argument("--markdown", type=Path,
                        help="write the four audit blocks here")
    parser.add_argument("--revise-report", type=Path,
                        help="report.md to extend into report_revised.md")
    args = parser.parse_args(argv)

    try:
        result = audit(args.run, gsea_dir=args.gsea, ora_dir=args.ora,
                       claim_coverage=(tuple(args.claim_coverage)
                                       if args.claim_coverage else None))
    except TextCheckError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False))
        return 2

    findings: list[dict] = []
    if args.lint is not None:
        findings = lint(args.lint.read_text(encoding="utf-8"), result)
        result["lint"] = {"file": str(args.lint), "findings": findings}

    if args.json is not None:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2) +
                             "\n", encoding="utf-8")
    if args.markdown is not None:
        args.markdown.parent.mkdir(parents=True, exist_ok=True)
        args.markdown.write_text(render_sections(result) + "\n",
                                 encoding="utf-8")
    if args.revise_report is not None:
        target = append_to_report(args.revise_report, result)
        print(f"revised report: {target}")

    _print_human(result, findings)
    return 0 if not any(f["severity"] == "error" for f in findings) else 1


if __name__ == "__main__":
    raise SystemExit(main())