> **历史设计文档**：本文记录 2.4.0 设计过程。2.4.0 的依赖 pin 后被证明包含公开 PyPI 不存在的版本，不能作为有效发行版；实际可安装基线是 bm-runner 2.4.1（pydeseq2 0.5.2）。版本和验收口径以 README、RUNNER_SPEC 与 bench/README 为准。

# 方案：D2 设计缺口补齐（配对 / 批次协变量 / 输入转换诊断）

目标版本：`bm-runner 2.4.0`（profile 仍为 `bulk_wald_filterbyexpr_shrunk_v2`，引擎 pydeseq2 0.5.4 不变）
状态：待评审（本文件只做方案，不含代码改动）
涉及仓库：`bm_runner/`（本仓库）+ 服务端 `core/deseq.py` parity 调用点（另一仓库，需同步）

---

## 1. 结论摘要

三个缺口的处置：

| 缺口 | 现状 | 本方案处置 |
|------|------|-----------|
| 配对设计被硬拒 | `runner.py:197` 见到 `subject_id`/`pair_id` 直接 `Refusal` | **支持**：`~subject + condition`，完整配对强校验，不完整配对拒绝而非静默退化 |
| 批次协变量被硬拒 | `runner.py:200` `batch` 列多水平即拒绝 | **支持**：`~batch + condition`，批次×条件混杂拒绝；配对+批次组合一并支持 |
| 输入转换不透明 | `runner.py:165,173` 一律 `COUNTS_NOT_INTEGER`，无诊断 | **不改数值语义**：保留拒绝，但给出结构化诊断（`detected_scale`/`hint`）+ 新增 `--input-transform` 声明位；明确**不做** TPM→counts 的任何自动换算 |

一句话立场：**能加协变量的做进冻结 profile 并全程披露；不能诚实地算的（TPM/FPKM/CPM 直接进 DESeq2）继续拒绝，但拒绝要可诊断、可指引。**

---

## 2. 现状取证

- `runner.py:361-365`：`frozen_params` 写死 `"design": "~condition"`, `"paired": False`, `"batch": False`，且 `"reference_level_first": True`。后者是**字段名撒谎**：`de.py:265` 实际把两个条件按字母序做内部基线（`levels = sorted(...)`），不是"分母在前"。这是可被审计者抓到的溯源不实，必须顺手修正（改名 `canonical_baseline: "alphabetical"`，见 D-C6）。
- `runner.py:197-205`：配对/批次的拒绝是"看到列名就拒"，完全不看结构（列名 `subject`、`patient_id`、`donor_id` 甚至不触发）。
- `runner.py:370` 与 `runner.py:529`：`run` 与 `validate_inputs` **各自**调用 `_check_design`，设计规则两份实现，是漂移源。
- `de.py:268-291`：`meta` 只有 `condition` 一列，`design="~condition"` 写死；`de.py:315` 收缩系数名 `condition[T.{canon_num}]`。
- `de.py:317-318`：`except Exception: shrink_applied = False` 静默吞掉收缩失败。协变量模式下这是危险模式（"看起来做了校正，实际悄悄退化成别的模型"），必须 fail-closed 并记录原因。
- `report.py:127`：报告固定写 "Two-group unpaired design only; no batch or pairing adjustment"。
- `docs/RUNNER_SPEC.md:13,23-31`：支持矩阵与拒绝清单需同步改写。
- `tests/test_runner.py:196-223`：现有测试**断言配对/批次必须被拒**（`DESIGN_UNSUPPORTED`），本次要改写为"合法结构通过 / 非法结构拒绝"的矩阵。

---

## 3. 范围与非目标

**做**
1. `designs.py`：唯一设计解析器（run / validate 共用），返回 `DesignSpec`。
2. `de.fit_core` 接受协变量、可变公式、可变收缩系数名；新增设计矩阵秩校验与收缩失败显式化。
3. provenance / report / params digest 覆盖设计（`params_sha256` 必须随设计变化）。
4. `--design` / `--subject-col` / `--batch-col` / `--input-transform` CLI。
5. `COUNTS_NOT_INTEGER` 详情增强 + `--input-transform` 白名单标注（纯元数据，不动数值）。
6. 测试矩阵、门禁、文档。

**不做（并说明理由，见 §9）**
- 任何 TPM/FPKM→counts 的自动/隐式换算；
- `removeBatchEffect` 式事后校正 DE 表；
- 引入 limma-voom / edgeR 第二引擎；
- 连续型协变量（age/BMI）与交互项；
- `~subject` 随机效应 / 混合模型。

---

## 4. 关键设计决策（预注册，评审通过后不再改）

### D-C1 公式与因子顺序
- 无协变量：**公式与 `meta` 与今天逐字节相同** → `"~condition"`，`meta` 只含 `condition` 一列。
- 仅批次：`"~batch + condition"`。
- 仅配对：`"~subject + condition"`。
- 配对+批次：`"~batch + subject + condition"`。
- 协变量列按固定顺序 `[batch, subject]` 组装，条件恒为最后一列；因子水平一律 `pd.Categorical(categories=sorted(unique))`（与 `de.py:265` 的字母序基线一致，保证样本行置换/主体重命名不改变数值）。
- 协变量列名不得为 `condition`、不得重名、不得含制表符/控制字符；冲突 → `DESIGN_UNSUPPORTED`。

### D-C2 配对合法性（不完整就拒绝，不静默退化）
| 规则 | 违反时 |
|------|--------|
| 每主体恰有 2 个样本，且分属两个条件（同一条件重复 → 技术重复，不是配对） | `DESIGN_PAIRS_INCOMPLETE`（details: `incomplete_subjects`, `duplicated_subjects`） |
| 完全配对数 `n_pairs >= 3` | `DESIGN_TOO_FEW`（details: `n_pairs`, `min_pairs=3`, `residual_df`） |
| 残差自由度 `df = n - (1 + 1 + (n_batches-1) + (n_pairs-1)) >= 2` | `DESIGN_TOO_FEW` |
| 主体数 < 样本数（否则 `subject` 是逐样本 ID，等价于无配对但会吃掉全部自由度） | `DESIGN_PAIRS_INCOMPLETE`（details `n_subjects == n_samples`） |
| 主体跨批次（配对+批次情形） | `DESIGN_CONFOUNDED` |

理由：`n_pairs=3` → 残差 df=2，是离散度收缩仍可用的统计下限；当 `n_pairs < 7` 时 `min_replicates=7` 的 Cook 离群替换本就不触发，不额外处理（冻结值不动）。

### D-C3 批次合法性
- `batch` 水平数 `2 <= b`；单水平批次列 = 无信息 → 不用于公式，`design.dropped_covariates: ["batch(single_level)"]` 记录并写报告一行（不允许"静默用了等于没用"）。
- 每个批次必须同时含两个条件；否则批次与条件完全/部分混杂 → `DESIGN_CONFOUNDED`（details: `batch_condition_table`）。
- 每个 (batch, condition) 单元至少 2 个样本 → 否则 `DESIGN_TOO_FEW`。
- 最多 20 个批次水平（超过 → `DESIGN_UNSUPPORTED`，防止把样本 ID 误当批次）。

### D-C4 默认行为：`--design auto`（安全优先）
- `auto` = 若 sheet 中存在**唯一**的配对候选列（`subject_id|subject|pair_id|patient_id|donor_id|donor`，大小写不敏感）且结构**完全合法** → 用配对并在 provenance 记 `mode="paired_auto"`；
- 若存在候选列但结构不合法（缺一个条件/重复） → **拒绝**（`DESIGN_PAIRS_INCOMPLETE`），而不是退回非配对；
- 若存在 ≥2 个候选列 → `DESIGN_COLUMN_AMBIGUOUS`，要求 `--subject-col`；
- `auto` 对批次**不自动启用**（批次列名字太泛，`lane`/`batch` 常被当注释用），需显式 `--design batch|paired_batch` 或 `--batch-col`；
- 显式 `--design unpaired` 时若存在配对列 → 继续运行，但记 `design.pairing_ignored: true` + 报告限制段一行"检测到 `subject_id` 但按未配对分析，统计效能与批次效应未校正"（诚实披露，不阻断）。
- 任何 `auto` 触发的模式都在 `provenance.params.design_mode = "paired_auto"` 中可追溯，`report.md` 的 Design 段落写明"由列 `subject_id` 自动识别"。

### D-C5 `params_sha256` 兼容策略
`frozen_params` 规则：
- 非配对非批次：**dict 不变**（键集合、值、序列化顺序全部与 2.3.0 相同）→ `params_sha256` 与 2.3.0 逐字节相同（门禁 G2 用捕获常量校验）。
- 协变量模式：`"design": "~batch + condition"`（替换原字符串值），`"paired": true`，`"batch": true`，并**新增** `"n_pairs"` / `"n_batches"` / `"subject_column"` / `"batch_column"`。
- 新增键只在协变量模式出现 → 老任务 digest 不复算、不变。
- 顺带修正 `"reference_level_first": True` → `"canonical_baseline": "alphabetical"`。**这会改变老 digest**，因此：仅在 2.4.0 里做一次，并在 `docs/RUNNER_SPEC.md` 记录"2.4.0 起 `params_sha256` 的口径修正与重新基线"，同时 `provenance.runner_version="2.4.0"` 可区分。若评审要求绝对不破坏旧 digest，则退回：保留旧键（值固定 `true`）并追加 `canonical_baseline` 新键——**二选一，需评审拍板**（推荐前者，因为假字段比 digest 变动更伤可信度）。

### D-C6 溯源与报告必须诚实的四件事
1. `design` 块字段：`mode, formula, paired, batch, subject_column, batch_column, n_pairs, n_batches, sizes, levels, residuals_df, design_matrix_rank, batch_condition_table, pairing_ignored, dropped_covariates, design_mode_source("auto"|"explicit")`。
2. `engine_params_effective` 增 `design_formula`, `design_matrix_rank`, `n_coefficients`, `residual_df`。
3. `report.md` 新 "Design" 段：公式、配对表（主体数/每主体样本数）、批次×条件交叉表、自由度；限制段改写为按模式生成（不再是"只支持两两未配对"）。附图说明："figures/PCA 与 heatmap 未做协变量校正，仅用于显示样本水平结构"（`figures.normalized_log` 仍是参考基因归一化，不改数值）。
4. 收缩失败：`except Exception` 改为捕获后写 `effective["shrinkage_error"] = f"{type}: {msg}"`，**协变量模式下直接 `Refusal("ENGINE_SILENT_FALLBACK")`**（不产出"参数说收缩、实际没收缩"的表）；非协变量模式保持现状 + 记录原因（避免改动老路径）。

### D-C7 设计矩阵秩校验（fail-closed）
在 `fit_core` 内、`dds.deseq2()` 前：
```python
X = dds.obsm["design_matrix"]  # 或 formulaic 构建的同一矩阵
rank = int(np.linalg.matrix_rank(X.to_numpy(dtype="float64")))
if rank < X.shape[1]:
    raise DesignSingular(...)  # runner 转 Refusal("DESIGN_CONFOUNDED", details={"rank":..., "columns":...})
```
理由：`formulaic` 对秩亏设计不会报错，pydeseq2 会用伪逆继续算，结果无意义。这条是配对+批次组合（`P < b + 2`）的实质防线。

### D-C8 输入转换：拒绝要可诊断，不做隐式换算
- 保留代码 `COUNTS_NOT_INTEGER`（服务端已解析，不改），`details` 增：
  - `detected_scale`：`"tpm_like"`（各列和 ≈1e6，±0.5%）/`"cpm_like"`（≈1e6 且最大值 <1000）/`"log_like"`（含负值分支走 `COUNTS_INVALID`）/`"fractional_unknown"`；
  - `column_sums`（前 5 列，四舍五入 3 位）、`n_fractional_cells`、`max_abs_fraction`；
  - `hint`: 固定文案，指向 `--quant-dir`（salmon/kallisto est_counts）与"DESeq2 负二项方差模型不接受 TPM/FPKM"的规范段落链接。
- 新增 `--input-transform {raw_integer_counts,salmon_kallisto_est_counts,featurecounts,htseq}`（默认 `raw_integer_counts`），**只影响 `input.input_transform` 字段**，不改数值、不进 `params_sha256`。声明 `salmon_kallisto_est_counts` 时允许 `|x - round(x)| <= 1e-6` 的浮点 est_counts 按 half-up 取整，并记 `input.rounded: true, max_abs_deviation`（今天 `1234.0000001` 这种写法会被误判成非整数）。
- `validate` 子命令同样输出 `detected_scale` 诊断（这是用户最先跑的命令）。
- **明确不做**：TPM→counts（反解有效文库长度不可验证）、CPM→counts（丢文库大小）、四舍五入后直接跑（当 TPM 列和=1e6 时取整会得到全 0/全 1 的垃圾矩阵）。

---

## 5. 接口契约

### 5.1 CLI
```
run/validate:
  --design {auto,unpaired,paired,batch,paired_batch}   default auto
  --subject-col NAME        # 显式指定，覆盖 auto 探测
  --batch-col NAME          # 显式指定；给了即等价于 --design batch(+paired)
  --input-transform NAME    # run only（validate 也接受，用于报告推演）
```
`run --design paired` 但 sheet 无配对列 → `DESIGN_UNSUPPORTED`（details: `candidates: []`, `columns: [...]`）。
`--params` 语义不变（仍只允许 `n_cpus`）。

### 5.2 退出码
不变：0 / 2（拒绝，结构化 JSON）/ 1（内部错误）。新拒绝码全部走 2。

### 5.3 新拒绝码（服务端需加白名单）
`DESIGN_COLUMN_AMBIGUOUS`、`DESIGN_PAIRS_INCOMPLETE`、`DESIGN_CONFOUNDED`、`DESIGN_TOO_FEW`、`ENGINE_SILENT_FALLBACK`。
`DESIGN_UNSUPPORTED` 保留给"结构不成立/列名冲突/水平过多"。

### 5.4 provenance `design` 块（additive，`schema` 仍为 `bm_local_result_v1`）
见 D-C6.1；`report_markdown(design=...)` 直接消费扩展后的 dict。

---

## 6. 实施步骤

**Step 0（先冻结，不可跳过）**
1. 用当前 2.3.0 构建跑固定 fixture（`tests/test_runner.py::make_counts()` 默认参数、`SHEET`），把 `de_table_sha256`、`params_sha256`、`report_sha256`、`figures/*` 四个 digest 写入 `tests/fixtures/baseline_2_3_0.json`。
2. 在 `tests/fixtures/design_gates.json` 预注册 G3/G4 的合成构造参数与数值阈值（先写门槛，后写实现——沿用本仓库既有做法）。

**Step 1 `bm_runner/designs.py`（新，无第三方依赖，可被 run/validate/服务端共用）**
```python
CANDIDATE_SUBJECT = ("subject_id","subject","pair_id","patient_id","donor_id","donor")
CANDIDATE_BATCH   = ("batch","batch_id")
MIN_PAIRS, MIN_RESIDUAL_DF, MAX_BATCH_LEVELS = 3, 2, 20

@dataclass(frozen=True)
class DesignSpec:
    mode: str; formula: str
    numerator: str; denominator: str
    sizes: dict; levels: dict
    subject_column: str | None; batch_column: str | None
    n_pairs: int | None; n_batches: int | None
    residual_df: int; rank_expected: int
    dropped_covariates: tuple[str, ...]; pairing_ignored: bool
    mode_source: str            # "auto" | "explicit"
    batch_condition_table: dict | None
    def covariates(self, sheet) -> pd.DataFrame | None   # 只有 batch/subject 列，Categorical(sorted)
    def frozen_params_fields(self) -> dict               # 仅协变量模式新增的键

def resolve(sheet, numerator, denominator, *, mode="auto",
            subject_col=None, batch_col=None) -> DesignSpec   # 抛 Refusal
```
`_check_design` 保留为薄 wrapper（`resolve(..., mode="unpaired")`）供 bench/服务端旧调用点，行为不变。

**Step 2 `de.py`**
- `fit_core(..., covariates: pd.DataFrame | None = None, design_formula: str = "~condition", shrink_coeff: str | None = None)`。
- 无协变量时走与今天**完全相同**的分支（`meta` 构造代码保持原样，只在 `covariates is not None` 时 `meta = meta.join(covariates)` 并替换公式）→ G2 的字节一致靠这一点。
- 秩校验（D-C7）→ `DesignSingular`。
- `shrink_coeff` 默认仍为 `condition[T.{canon_num}]`（协变量不改变该系数名，需在 Step 4 用真实配对矩阵断言 `coeff in dds.varm["LFC"].columns`，并给 `KeyError` 时的明确 `Refusal` 而非静默 False）。
- `effective` 增加 `design_formula / residual_df / n_coefficients / shrinkage_error`。

**Step 3 `runner.py`**
- `run(..., design_mode="auto", subject_col=None, batch_col=None, input_transform=...)`：
  `sheet → designs.resolve → _read_counts(..., transform) → de.fit(..., covariates=spec.covariates(sheet).loc[counts.index], design_formula=spec.formula)`。
- `frozen_params`：`"design": spec.formula`, `"paired"/"batch"`, 条件性新增键（D-C5）。
- `provenance["design"] = dataclasses.asdict(spec)` + `input.input_transform` 合并 CLI 声明。
- `_read_counts(..., declared_transform=None)`：实现 D-C8 的容差取整与诊断 details。
- `validate_inputs(...)` 改为复用 `designs.resolve` + 同一 `_read_counts`，输出 `design` 推演（含 `residual_df`）——消灭两份实现。

**Step 4 `report.py`**
- Design 段改为按 `mode` 渲染（公式、配对结构、批次交叉表、自由度、`pairing_ignored` 披露）。
- 限制段 + 图表脚注（协变量未校正）。
- 用 `tests/test_runner.py:292`（fallback 披露）同样的"有则写、无则不写"风格，保证报告仍是输入的纯函数。

**Step 5 `__main__.py`**
- 新参数 + `run_quant` 透传（quant 路径本身已产出整数 est_counts，`input_transform` 保持 `salmon_kallisto_est_counts`）。

**Step 6 文档**
- `docs/RUNNER_SPEC.md`：支持矩阵加"配对（完整配对，≥3 对）/ 批次（≥2 水平，无混杂）"，拒绝清单改写，`COUNTS_NOT_INTEGER` 诊断字段说明，2.4.0 digest 口径说明。
- `README.md:12,16` 一句话能力说明 + 局限。
- `docs/LOCAL_WORKFLOW.md` 加一段"什么时候该用 `--design paired`"。

---

## 7. 测试计划

**A. 结构矩阵（`tests/test_designs.py`，纯 pandas，毫秒级）**
1. 合法：unpaired / batch(2×2×2) / paired(4 对) / paired_batch(5 对 × 2 批) → 各自 `mode/formula/residual_df/rank`。
2. 拒绝矩阵（每个码一条，断言 `code` + `details` 键）：缺配对一半、同条件重复、`n_pairs=2`、`subject` 逐样本唯一、批次单侧条件、单批次列被丢弃并披露、批次 21 水平、两个候选列歧义、`--subject-col` 指向不存在列、列名 `condition` 冲突、`P < b + 2`。
3. 因子水平确定性：打乱 sheet 行序 / 把 `subject` 改名 `S1→ZZ1` → `formula` 与 `covariates()` 的 categories 不变、列序不变。

**B. 引擎层（`tests/test_runner.py` 扩展，真跑 pydeseq2）**
4. G3 配对增益：合成 5 对，主体基线偏移 ±3×、条件内效应 1.3×（`design_gates.json` 预注册 seed/幅度）→ `unpaired.padj > 0.2` 且 `paired.padj < 0.01` 对该基因成立；同时断言无假阳（未处理基因在两模式下均不显著）。
5. G4 批次校正：8 样本 2 批，构造组成偏移（500 基因在 b2 里 8×）使 median-of-ratios 尺度错位，测一个真零效应探针基因：`unpaired |lfc| > 0.5` → `batch |lfc| < 0.2`；若未达数值阈值，测试退化为方向断言并在 docstring 记录实测值（不允许调阈值迁就实现）。
6. 收缩系数存在性：配对/批次模式下 `effective["shrinkage_applied"] is True`；monkeypatch `lfc_shrink` 抛异常 → 协变量模式得 `ENGINE_SILENT_FALLBACK` 拒绝（不得产出表）。
7. 秩亏：手工构造 `subject`×`batch` 共线表 → `DESIGN_CONFOUNDED`（或解析层 `DESIGN_TOO_FEW`），且**不写出任何文件**。

**C. 恒等式/变形（沿用本仓库 F_C2 文化）**
8. 配对模式：样本行置换（sheet 同步置换）→ `de_table_sha256` 与 `report_sha256` 完全相同。
9. 配对模式：`numerator/denominator` 互换 → `log2FoldChange`/`stat` 精确取反、其余列逐位相同。
10. 配对模式：`subject` 重命名为任意双射（`P1..P5 → Q7..`）→ digest 不变（验证 categorical sorted 归一化）。
11. 确定性：配对/批次各跑两遍 → 全部 sha256 相同（含 `figures/`）。

**D. 兼容性与拒绝**
12. G2：默认 fixture 的四个 digest == `tests/fixtures/baseline_2_3_0.json`。
13. `COUNTS_NOT_INTEGER` details 含 `detected_scale="tpm_like"`（构造列和=1e6 的矩阵）与 `hint`；`--input-transform salmon_kallisto_est_counts` + `1234.0000001` → 通过且 `input.rounded is True`。
14. `validate` 与 `run` 对同一输入给出同一 `mode/formula` 与同一拒绝码（表驱动，防止又出现两份实现）。
15. `validate` 仍只读：目录里不新增任何文件（复用 `tests/test_runner.py:318` 的断言风格）。

**E. 报告**
16. Design 段出现公式与"自动识别"标记；`pairing_ignored` 情形出现披露行；协变量模式出现"figures 未校正"脚注；无协变量时报告不出现这些行（报告仍是纯函数，`report_sha256` 可复现）。

---

## 8. 硬验收门（全部通过才发 2.4.0）

| 门 | 判据 |
|----|------|
| G1 确定性 | 配对/批次各 2 次运行，`de_table/report/figures/provenance(除 elapsed,peak,created_at)` 全同 |
| G2 零回归 | 默认 fixture 四个 digest == 2.3.0 捕获值；现有 55 条测试除"必须拒绝配对/批次"三条改向外全绿 |
| G3 配对有效 | 预注册构造上 `paired.padj < 0.01` 且 `unpaired.padj > 0.2`（同一基因、同 seed） |
| G4 批次有效 | 组成偏移探针基因 `\|lfc\|` 从 >0.5 降到 <0.2；未达则**只宣称方向性**并写入报告局限，不得调阈值 |
| G5 拒绝完整 | 11 条拒绝分支各有用例，`details` 键名与 §4 一致，跑完不写文件 |
| G6 无静默退化 | 秩亏、收缩失败、单水平批次三类情形均有 `provenance` 或 `Refusal` 证据，不存在"字段说校正、实际没校正"的产物 |
| G7 变形不变 | 行置换 / 方向互换 / 主体重命名 三条恒等式在配对模式成立（sha 相等或精确取反） |
| G8 run/validate 一致 | 表驱动 15 条输入，`mode/formula/拒绝码` 完全一致 |
| G9 文档一致 | `RUNNER_SPEC.md` 支持矩阵、README、`report.md` 限制段三处口径一致（人工核对 + 测试断言关键句） |

---

## 9. 被拒绝的替代方案（评审需知）

| 方案 | 拒绝理由 |
|------|---------|
| TPM/FPKM 自动转 counts 后跑 DESeq2 | 反解有效文库长度不可验证；负二项方差模型对 TPM 不成立，会给出看起来专业但无意义的 p 值。宁可拒绝并指引 `--quant-dir` |
| 用 `limma::removeBatchEffect` 对表达矩阵事后校正再跑 DE | 校正后矩阵方差失真，p 值无定义；批次必须在模型内 |
| 引入 voom/edgeR 作为第二引擎 | 破坏"单一冻结 profile 可核验"的立身之本；如需，另立 `PROFILE_ID` 的新 profile，属独立提案 |
| 配对改用"配对差值 t 检验" | 丢弃离散度收缩/独立过滤，与 profile 其他部分不可比，且小样本功效差 |
| 静默忽略不合法配对（退回 unpaired） | 用户以为做了配对，实际没有——比拒绝更坏 |
| 连续协变量 / 随机效应 | 需要 spline 或 lme4 级引擎，超出 pydeseq2 冻结能力，且会打开"模型搜索"的口子 |

---

## 10. 风险与回滚

| 风险 | 缓解 |
|------|------|
| pydeseq2 0.5.4 在协变量下 `lfc_shrink(coeff=...)` 行为与 `~condition` 不同（apeglm 对多列设计收缩交互） | Step 4 先写一个"系数名存在 + 收缩后 `\|lfc\|` 有界"的冒烟断言，落不了地则协变量模式记为 `shrinkage_applied=False` 并在 `params` 里同时写 `shrinkage_effective`（不静默） |
| `formulaic` 对 `Categorical` 目标水平顺序敏感 → 数值抖动 | 已在 `de.py:249-266` 用 canonical 排序规避；协变量同样 sorted，并由 G7 恒等式兜住 |
| 旧 `params_sha256` 因 `reference_level_first` 改名而变 | 明确版本化重基线（D-C5）；如评审否决则保留旧键 |
| 服务端 `core/deseq.py` 不接受新 `design` 块/新 codes | 发布顺序：服务端先加白名单并加 `design` 可选解析 → 再放 wheel；见下 |
| 用户把 `batch` 列当注释写（每样本唯一） | 20 水平上限 + 单水平丢弃 + `DESIGN_TOO_FEW`(每单元 ≥2) 三重拦截 |
| bench_v1 里的 `common.fit_capture` 依赖 `de.fit` 签名 | 保持 `fit(...)` 位置参数兼容，新参数全部 keyword-only 且有默认值 |

**回滚**：`designs.resolve(mode="unpaired")` 恒可用；`--design` 默认值改回 `unpaired` 一次提交即可恢复 2.3.0 行为，无需回退引擎改动（`de.py` 新分支全部以 `covariates is None` 短路）。

---

## 11. 发布协调与工作量

- 服务端（另一仓库）：`core/deseq.py` 加 `design` 参数 parity（同公式、同 `n_cpus`），新拒绝码白名单，catalog 引擎契约字段加 `designs: ["unpaired","paired","batch","paired_batch"]`。前端把配对/批次做成"已识别/需确认"的两态提示。
- 版本：`pyproject.toml:9` → `2.4.0`；profile 版本不动（方法未变），`RUNNER_VERSION` 同步。
- 工作量：设计器+单测 1.5d；引擎/runner 1.5d；报告/文档 0.5d；合成构造与门禁 1.5d；全量复测+parity 1d ≈ **6 人日**（不含服务端）。
- 顺序：Step 0 → Step 1(评审 gate，只交 designs.py + A 类测试) → Step 2/3 → Step 4/5 → Step 6 → 全门复跑 → 服务端 parity → 发版。

---

## 12. 待评审拍板的两点

1. **D-C5**：`reference_level_first` 改名（更诚实、但旧 `params_sha256` 变）还是保留旧键加新键（digest 不变、字段继续撒谎）？建议改为 `canonical_baseline` 并做一次版本化重基线。
2. **D-C4**：`auto` 是否默认启用配对？（本方案建议启用并要求结构完整，不完整即拒绝。）若产品担心"用户 sheet 里带 subject 列被自动切换分析"，可改为 `auto` 但**拒绝并要求显式 `--design paired`**——两种都是诚实行为，取用户心智负担小的那种。