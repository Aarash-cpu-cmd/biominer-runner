# Differential expression report — treated vs control

Generated locally by the frozen BioMiner runner. Every input and output below is pinned by its SHA-256; the full provenance record is in `provenance.json`.

## Summary

- Contrast: **treated** (tested) vs **control** (reference), two unpaired groups
- Genes tested: 17199 (filter: 64102 -> 17199, >= 10 counts in >= 2 samples)
- Significant at padj < 0.05: **2796** (1594 up, 1202 down)
- With |log2 fold change| >= 1.0: 855 (466 up, 389 down)

## Engine

- Engine: pydeseq2 0.5.4 (frozen profile `bulk_wald_poscounts_raw_v1` v1.0.0)
- Runner: 2.1.0; python 3.11.0b5
- Dispersion fit requested: `parametric`; effective: `parametric`

- Normalization for figures: `median_of_ratios` (18870 reference genes)

## Design

- control: 4 sample(s)
- treated: 4 sample(s)

## Inputs

- counts: `counts.tsv` — sha256 `c15031803f4dffd580fc6edd61b258f06a301f9296dc3dae9fbbf42c13bb2a29`
- sheet: `sheet.tsv` — sha256 `5ae6735541c3814317bdeeb8be09e77f639eb9734ed6732980698b416fedb977`
- input transform: `raw_integer_counts`
- samples: SRR1039508, SRR1039509, SRR1039512, SRR1039513, SRR1039516, SRR1039517, SRR1039520, SRR1039521

## Figures

- `figures/heatmap.svg` — sha256 `01bc5ee3daefdc82a7f36413db089f625c17cd85e1dae1a4cad04ecf8ab41676`
- `figures/pca.svg` — sha256 `a6331b1575533c2616859be9092f80428064733f5a1a639a76c87ab9a59d483e`
- `figures/volcano.svg` — sha256 `495fc9c6c472afef620d8dfff74b6a19b93db80e9e029aa2eabe2e47937a2d5d`

## Top genes

| gene | baseMean | log2FoldChange | padj |
|---|---|---|---|
| ENSG00000152583 | 1002 | 4.602 | 1.55e-100 |
| ENSG00000148175 | 1.125e+04 | 1.451 | 1.707e-69 |
| ENSG00000134686 | 2751 | 1.386 | 5.704e-54 |
| ENSG00000179094 | 780.1 | 3.183 | 4.749e-53 |
| ENSG00000125148 | 3673 | 2.203 | 4.319e-49 |
| ENSG00000120129 | 3425 | 2.948 | 5.291e-45 |
| ENSG00000189221 | 2352 | 3.305 | 2.354e-44 |
| ENSG00000178695 | 2663 | -2.501 | 2.552e-42 |
| ENSG00000109906 | 386.9 | 7.173 | 8.679e-42 |
| ENSG00000101347 | 1.277e+04 | 3.857 | 2.429e-39 |
| ENSG00000162614 | 5419 | 2.029 | 2.277e-38 |
| ENSG00000196517 | 230.8 | -2.218 | 2.464e-38 |
| ENSG00000116584 | 2262 | -1.015 | 1.746e-37 |
| ENSG00000096060 | 2576 | 3.938 | 2.075e-36 |
| ENSG00000162616 | 1474 | 1.52 | 9.407e-34 |
| ENSG00000183044 | 501 | 1.157 | 3.443e-33 |
| ENSG00000166741 | 7466 | 2.161 | 5.488e-32 |
| ENSG00000144369 | 1310 | -1.351 | 1.873e-30 |
| ENSG00000164125 | 5623 | 1.124 | 7.908e-30 |
| ENSG00000108821 | 1.015e+05 | -1.301 | 3.987e-29 |

_…17179 further rows in `de_table.tsv`_

## Outputs

- `de_table.tsv` — sha256 `f3f5236cf1de95916d817d244afe59fc024fa2dd08c46068a944f29b804d5acc`

## Scope and limitations

- Two-group unpaired design only; no batch or pairing adjustment in this profile.
- This is a local computation (`execution_origin=local`, `validation_status=schema_validated`); it is not a server attempt, not a grant, and not a scientific qualification.
- Reproduce with the same runner version and the input digests above; the parameter digest is `ba126bd0aae58a891eb3641a73820850aa9616d9410985fb8ea65f2d6c812394`.

## 文字层补遗（由 `bm_runner.textcheck` 从本次运行产物生成）

### 1. 可检验范围与术语

- 输入矩阵：64102 个特征；进入检验：17199（保留率 26.8%，未检验 46903 个）。
- 本报告不使用「全转录组」指代这一集合：它是过滤后的可检验特征集，未进入检验的特征不产生任何差异结论。
- 保留率 26.8% 不足以支持「全转录组」措辞。

### 2. 结构轴（PCA）的解读边界

- 图注数值：PC1 30.9%，PC2 27.7%，基于 log-CPM, top-variance genes, SVD（500 个基因）、n=8。
- 该百分比描述的是所选基因集在样本间的主成分占比，不是批次效应检验，不能据此得出「批次效应可忽略」或「批次效应明显」。
- 本运行未做 PC–批次/设计变量关联检验，也未做 PVCA/kBET；因此报告不对批次作任何结论。

### 3. 富集：检验集数量与置换记录

- GSEA：库 `go_bp` 5407 个 term，过滤后检验 2096 个，FDR<0.05 24 个；置换 1000 次/集（seed 42），置换对象是排序标签（基因标签置换，prerank），结果表 2096 行，未保留零分布表。
- ORA：库 `go_bp` 5407 个 term，结果 10786 行（5393 个 term × 方向），背景 10140，padj<0.05 9 个，|log2FC|≥1.0 作为入选界。

### 4. 非编码小 RNA 特征

- 检出 58 个非编码特征进入检验（完整清单见审计 JSON）：
  - Y RNA: Y_RNA(padj=0.3995), Y_RNA(padj=0.53), Y_RNA(padj=0.7636), Y_RNA(padj=0.778), Y_RNA(padj=0.8376), Y_RNA(padj=0.8769) 等 7 个
  - miRNA host: MIR100HG(padj=0.06967), MIR137HG(padj=0.9045), MIR143HG(padj=0.5085), MIR155HG(padj=0.2382), MIR17HG(padj=0.429), MIR186(padj=0.8789) 等 27 个
  - rRNA: MT-RNR1(padj=0.8517), MT-RNR2(padj=0.9484), RN7SL417P(padj=0.1857), RN7SL4P(padj=0.9241), RN7SL5P(padj=NA), RN7SL689P(padj=0.5404) 等 9 个
  - snRNA: RNU1-1(padj=0.4643), RNU1-2(padj=0.3624), RNU1-27P(padj=0.508), RNU1-28P(padj=0.5729), RNU1-3(padj=0.4809), RNU1-4(padj=0.4809) 等 11 个
  - snoRNA: SNORA2(padj=0.409), SNORA33(padj=0.931), SNORA59A(padj=0.4181), SNORD17(padj=0.7554)
- 处理口径：这些特征未被剔除（剔除会改变多重检验的 padj），本报告只在特征层面记录它们，不对其作编码基因层面的表达解释；下游做通路富集时须在映射阶段确认它们是否进入具体基因集。

