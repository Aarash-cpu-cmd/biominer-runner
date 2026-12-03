# 报告文字层：核查 → 修订 → 对比（5 条审核意见）

## 0. 先交代取证边界

审核意见给了 5 条问题，但**没有随附原报告文件**，本机也没有甲状腺那批样本的运行产物
（`/d/111` 下所有 `de_table.tsv` 的行数分别是 4383 / 5999–6000 / 17199 / 19654，
没有 16393 行的那一份）。因此这里不伪造原文逐字对比，而是：

1. 把每条意见改写成**可计算或可判定的检查项**（能算的算，能查的查）；
2. 用**两个真实运行**的产物取证，而不是靠印象；
3. 产出**可直接替换的修订文字**，并用检查器验证修订稿自身 0 错误。

原文片段按审核意见转写在 [`old_text.md`](old_text.md)，明确标注为转写而非引用，
只用于回归测试与前后对照。

使用的两份真实产物（均 runner 2.1.0、pydeseq2 0.5.4、gseapy 1.3.0）：

| 证据 | 路径 | 规模 | 用途 |
|---|---|---|---|
| A（测试路径） | `/d/111/wb_test/airway_de` + `airway_gsea` + `airway_ora` | 64102 特征 → 17199 检验，n=8 | 主证据，完整含 GSEA/ORA/PCA |
| B（对照） | `/d/111/client_run/{de,gsea,ora}` | 67186 → 19654，n=4 | 非编码特征命中与 PCA 数值的第二来源 |

---

## 1. 核查（逐条判定）

| # | 审核意见 | 判定 | 决定性证据 |
|---|---|---|---|
| 1 | 「全转录组」用于过滤后矩阵 | **成立** | A：17199/64102 = 26.8%；B：19654/67186 = 29.3% |
| 2 | PC1 7.2% 推出「批次效应可忽略」 | **部分成立**（数字可留，因果句不成立） | 百分比是「前 500 方差基因上的样本间占比」，不是批次检验；`figures.py:37,319` |
| 3 | 「75 → 16393，相当于 3.84 倍上调」 | **成立（且算术错误）** | 16393/75 = **218.57**，不是 3.84（差 56.9 倍）；「上调」用错对象 |
| 4 | 「200000 次表型置换」 | **成立（双重错误）** | provenance 只有 `permutation_num=1000, seed=42`；prerank 置换的是**基因标签**，没有表型可置换 |
| 5 | RNU2-1 / SNORD75 / SCARNA5 未处理 | **成立** | A：58 个非编码特征进入检验，报告零说明；B：RNU2-1 确在表内（p=0.999，padj=NA） |

### 1.1 「全转录组」

过滤不是可选项，是这个 frozen profile 的一部分：D23 预过滤（count ≥ 10 且 ≥ 2 样本，
`docs/RUNNER_SPEC.md`）之后才拟合。实测保留率：

- A：64102 → 17199（**26.8%**，46903 个特征从未进入检验）
- B：67186 → 19654（**29.3%**，47532 个特征从未进入检验）

结论：两个真实运行里，**约七成特征不产生任何差异结论**。此时写「全转录组差异表达谱」
是把「输入的矩阵」冒充「下过结论的集合」。`report.py:54` 的模板写得是对的
（`Genes tested: N (filter: X -> Y)`），错在叙述层自己加的那句。

### 1.2 PC1 = 7.2% 与批次效应

先确认这个数字是什么：`figures.pca_svg()` 取当前样本间方差最大的 **500 个基因**
（`bm_runner/figures.py:37`），在 `log2(count/size_factor + 1)` 上做 SVD，
轴标签取 `s²/Σs²`（`figures.py:319-332,349`）。所以

- 它**只描述这 500 个基因**在样本间的划分，换基因集/换归一化，百分例会变；
- 它**不是**批次检验：没有使用任何批次标签，也没有检验 PC 与批次/设计变量的关联；
- PC1 只有 7.2% 恰恰说明第一根轴解释力很弱——这既不能推出「批次可忽略」，
  也不能推出「没有结构」，只能推出「这个图上没有主导轴」。

A 的实测 PC1=30.9%（PC2=27.7%，n=8），B 的 PC1=62.8%（n=4）：同一套代码在不同数据上
给出完全不同的占比，正说明这句话必须以「作图口径 + n」为前提，而不能当结论。

**判定**：数字本身可以保留，`说明批次效应可以忽略，组间比较成立` 这句必须删除。

### 1.3 75 → 16393 与「3.84 倍上调」

两个独立缺陷：

1. **对象错**：75 和 16393 是「被检验的基因集个数」，属于假设数量；倍数（fold change）
   只在表达量上定义，假设数量没有「上调/下调」。
2. **算术错**：16393 / 75 = **218.57**（+21757.3%），文中写 3.84，
   相差 56.9 倍。若 3.84 指的是 75 → 288，则 16393 又是另一个数——两个数不可能同时成立。

顺带一个更隐蔽的坑，实测就能看到：**「检验的通路数」至少有四种口径**，报告必须先声明：

| 口径 | A（airway） | B（client_run） |
|---|---|---|
| GMT 库里的 term 数 | 5407 | 5407 |
| GSEA 过滤（15–500 基因）后实际检验 | **2096** | 2156 |
| ORA 结果行数（按方向拆行） | **10786** | 5397 |
| ORA 去重 term 数 | 5393 | 5397 |

75 与 16393 分别对应哪种口径、是否同一库、是否含方向拆分，原报告都没有交代——这本身
就是必须补的披露项。

### 1.4 「200000 次表型置换」

provenance 里能查到的只有（`gsea/provenance.json`）：

```json
"params": {"permutation_num": 1000, "seed": 42, "min_size": 15, "max_size": 500}
"output": {"n_terms": 2096, ...}
```

- 没有任何字段支持 200000；结果表只有 2096 行汇总统计（Name/Term/ES/NES/p/FDR），
  **没有零分布行**，即逐集置换分布没有落盘；
- 调用的是 `gseapy.prerank`（`run_config.json: "method": "gseapy.prerank"`），
  输入只有一份排序表，**不存在表型矩阵**，所以「表型置换」这个术语在这里没有对象；
  prerank 置换的是排序标签（基因标签）。
- 若 200000 来自「200 个集合 × 1000 次」的累计，也必须写成「每集 1000 次 × 2086 个集合」，
  并说明累计值不能当作每集的置换次数。

### 1.5 RNU2-1 / SNORD75 / SCARNA5

- A 中检出 **58 个非编码特征进入检验**：7 个 Y RNA、27 个 MIR*/宿主、9 个 rRNA 类
  （含 MT-RNR1/2、RN7SL*、RNA5SP*）、11 个 snRNA（RNU1-*、RNU6-*、RNVU1-18）、
  4 个 snoRNA（SNORA2/33/59A、SNORD17）。
- B 中检出 171 个，且 **RNU2-1 确实在检验表里**：`baseMean=10.48`、
  `log2FC=0.001359`、`stat=0.001135`、`pvalue=0.999`、`padj=NA`（独立过滤）。
  也就是说「未见差异」这句话在这份数据上**有统计量支撑**，但报告从头到尾没有说它是 snRNA。
- SNORD75 / SCARNA5 在 A 与 B 的检验表里都不存在——若原报告对它们下了差异结论，
  那是**没有统计量的结论**（A 的检验集里只有 SNORD17 等）。

**判定**：不是「数值算错」，而是缺失一个必须有的披露块：命中清单、特征类型、
是否剔除（剔除会改变 padj）、以及「不据此作编码基因层面解释」的口径。

---

## 2. 修订（可直接替换的文字）

下面的方括号变量由运行产物填，A 的实测值列在每条后面的「A 实测」中。
完整成品见 [`revised_report_airway.md`](revised_report_airway.md)（由工具生成，非手写）。

> **替换 1（术语）**
> 本研究分析甲状腺组织的转录组计数矩阵。经 D23 预过滤（count ≥ 10 且 ≥ 2 样本）后，
> **[17199]** 个特征进入差异检验，占输入 **[64102]** 个特征的 **[26.8%]**；
> 未通过过滤的 **[46903]** 个特征不产生任何差异结论。以下所有结论仅适用于这一可检验集合。

> **替换 2（PCA）**
> PCA 基于 log-CPM、方差前 500 个基因（n = **[8]**，**[4]** vs **[4]**）：
> PC1 = **[30.9]**%，PC2 = **[27.7]**%。该百分比只描述所选基因集在样本间的主成分占比，
> 不是批次效应检验；本分析未做 PC 与批次/设计变量的关联检验，也未做 PVCA/kBET，
> 因此不对批次效应作结论。

> **替换 3（检验集覆盖）**
> 通路分析口径：库 `go_bp`（2023）含 **[5407]** 个 term；GSEA 经 15–500 基因过滤后
> 实际检验 **[2096]** 个；ORA 输出 **[10786]** 行（**[5393]** 个 term × 2 个方向）。
> 相较前一版本（**[75]** 个），检验集覆盖由 **[75]** 增至 **[16393]**，
> 为 **[218.57]** 倍范围（**+21757.3%**）。这是覆盖范围的变化，不涉及表达量变化，
> 也不能表述为上调/下调。

> **替换 4（置换）**
> GSEA 使用 `gseapy.prerank` 的**基因标签置换**，每集 **[1000]** 次，随机种子 **[42]**；
> 结果表保留 **[2096]** 行汇总统计（ES/NES/NOM p/FDR/FWER），**零分布未随结果落盘**，
> 因此报告只引用名义 p/FDR，不声称「经充分重采样验证」。

> **替换 5（非编码特征）**
> 在 **[17199]** 个可检验特征中包含 **[58]** 个非编码特征（Y RNA 7、MIR*/宿主 27、
> rRNA 类 9、snRNA 11、snoRNA 4，完整清单见审计 JSON）。这些特征**未从检验集中剔除**
> （剔除会改变多重检验的 padj），本报告只在特征层面记录，不据此作编码基因层面的表达解释；
> 下游通路分析须在映射阶段确认其是否进入具体基因集。

四节合起来就是报告应有的「文字层补遗」，由 `bm_runner.textcheck` 直接渲染
（见 §4），不需要人工抄数。

---

## 3. 对比（原文 → 修订 → 依据）

| # | 原文（转写） | 修订后 | 依据 / 检查码 |
|---|---|---|---|
| 1 | 基于**全转录组**测序数据 | 经预过滤后 **17199/64102（26.8%）** 个特征进入检验，结论仅适用于该集合 | provenance `input.n_genes` / `output.n_rows`；`TERM_SCOPE` |
| 2 | PC1 **仅 7.2%**，**说明批次效应可以忽略**，组间比较成立 | PC1=30.9%、PC2=27.7%（A 实测），**不作批次结论**；如需断言须做 PC–批次关联/PVCA | `figures.py:37,319-332`；`PCA_OVERCLAIM` |
| 3 | 通路 **75 → 16393**，相当于 **3.84 倍上调** | 覆盖 **75 → 16393**，即 **218.57 倍范围（+21757.3%）**，属覆盖变化而非表达变化；并声明库/过滤/方向三种口径 | 算术 16393/75；A 实测 5407/2096/10786/5393；`COUNT_AS_FOLDCHANGE`、`RATIO_MISMATCH` |
| 4 | **200000 次表型置换**，经充分重采样验证 | prerank **基因标签置换**，每集 **1000** 次、seed **42**，零分布未落盘，只报名义 p/FDR | `gsea/provenance.json`；`PERMUTATION_SCHEME`、`PERMUTATION_UNSUPPORTED` |
| 5 | RNU2-1、SNORD75、SCARNA5 **未见显著差异** | 列出 **58** 个非编码特征及类型；说明未剔除及其对多重检验的影响；**不据此下编码基因结论**；未进表者（SNORD75/SCARNA5）不得下差异结论 | A 的 58 个命中；B 的 RNU2-1 `p=0.999,padj=NA`；`NONCODING_UNHANDLED`、`NONCODING_INTERPRETED`、`NONCODING_NOT_TESTED` |

机检结果（同一份转写原文，跑在 A 的产物上）：

```
findings: 10   (全部 error)
TERM_SCOPE / PCA_OVERCLAIM / COUNT_AS_FOLDCHANGE / RATIO_MISMATCH
PERMUTATION_SCHEME / PERMUTATION_UNSUPPORTED
NONCODING_UNHANDLED / NONCODING_NOT_TESTED ×3
```

修订稿 `revised_report_airway.md` 用同一检查器复查：**findings: none，退出码 0**。

---

## 4. 检查器与复现

新增只读模块 `bm_runner/textcheck.py`（不参与计算，只读产物）：

- `audit(run_dir)`：读 `provenance.json`、`de_table.tsv`、`gene_symbols.tsv`、
  `figures/pca.svg`、`gsea/`、`ora/`，输出本次运行**允许引用的全部数值**；
- `coverage_arithmetic(from, to)`：唯一允许的「检验集数量变化」措辞生成器；
- `lint(text, audit)`：按 audit 判定文本，10 个码
  `TERM_SCOPE / PCA_OVERCLAIM / COUNT_AS_FOLDCHANGE / RATIO_MISMATCH /
  PERMUTATION_SCHEME / PERMUTATION_UNSUPPORTED / NONCODING_UNHANDLED /
  NONCODING_INTERPRETED / NONCODING_NOT_TESTED`，退出码 1 表示存在 error；
- `render_sections(audit)` / `append_to_report()`：把四节补遗追加到既有 `report.md`。

复现（本文件所有数字都来自这两条命令）：

```bash
# A：转写原文的机检（5 条全部命中）
python -m bm_runner.textcheck /d/111/wb_test/airway_de \
  --gsea /d/111/wb_test/airway_gsea --ora /d/111/wb_test/airway_ora \
  --claim-coverage 75 16393 \
  --lint docs/report_text_review/old_text.md \
  --json out/review_5points/audit_lint_old.json

# A：生成修订报告（report.md + 四节补遗）
python -m bm_runner.textcheck /d/111/wb_test/airway_de \
  --gsea /d/111/wb_test/airway_gsea --ora /d/111/wb_test/airway_ora \
  --json out/review_5points/audit_airway.json \
  --revise-report out/review_5points/report_airway.md

# 回归测试（合成产物，无需引擎）
python -m pytest tests/test_textcheck.py -q      # 16 passed
```

---

## 5. 本次生成物

| 文件 | 内容 |
|---|---|
| [`old_text.md`](old_text.md) | 5 段转写原文（回归测试输入，非引用） |
| [`revised_report_airway.md`](revised_report_airway.md) | A 的 `report.md` + 工具生成的四节补遗 |
| [`audit_airway.json`](audit_airway.json) | A 的可审计数值（含 58 个非编码特征明细） |
| [`lint_old_text.json`](lint_old_text.json) | 转写原文的 10 条 findings |
| `out/review_5points/report_revised.md` | 运行时产物（`out/` 已 gitignore） |

## 6. 仍需原报告才能完成的事

1. **逐字对比**：需要原 `report.md` 才能给出 diff；本文件给的是「同级错误 → 修订措辞」的映射，
   不是原文 diff。
2. **16393 的出处**：本机没有 16393 行的运行产物，无法判断它对应哪个库/哪种口径
   （库 term、过滤后、ORA 行、去重 term）。这一点必须由原报告补披露，不能被「修订」掩盖。
3. **批次结论**：若业务确实需要「无批次效应」的结论，必须补做 PC–批次关联或 PVCA/kBET，
   本节只负责把「不该有的结论」删掉，不替代这项分析。
4. **非编码是否剔除**：本报告口径是「保留并披露」。若选择剔除 SNR/SNO/rRNA 特征，
   padj 会整体变化，必须整轮重跑并说明，不能在文字层补一句了事。