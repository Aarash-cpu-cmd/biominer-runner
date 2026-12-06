# bm_runner — fixed-version local differential-expression runner

The runner is the only component allowed to compute a differential table on the
client side. It refuses anything outside the frozen support matrix, fits the
`bulk_wald_filterbyexpr_shrunk_v2` profile, and writes a provenance record the
server can verify independently.

## Supported in the 2.4.x line

| Item | Frozen value |
|------|--------------|
| Data | bulk RNA-seq counts: raw integers, or salmon/kallisto estimated counts summed per gene and rounded |
| Design | exactly two condition groups; unpaired `~condition`, or donor-blocked `~donor + condition` when a recognised subject column is present |
| Pairing rule | at least 3 donors, every donor measured in both conditions, no blank donor cells |
| Batch | multi-level batch adjustment is not supported and is refused |
| Engine | pydeseq2 **0.5.2** |
| Baseline | the user-selected denominator is the semantic reference level; positive log2FC means up in the numerator |
| Filter | filterByExpr-framework filtering: `min_count=10`, CPM floor `>=1`, smallest-group sample rule, no high-total rescue |
| Parameters | alpha 0.05, parametric fit, **poscounts** size factors, `low_memory=true`, cooks + independent filtering on |
| Shrinkage | apeglm LFC shrinkage on by default; Wald `pvalue`/`padj` are retained and `stat` is recomputed from shrunken LFC/lfcSE |
| Significance | finite `padj < 0.05`; effect candidates add finite shrunken `\|log2FC\| >= 1.0` |
| Threads | 1 by default, `--params '{"n_cpus": N}'` accepts 1..4 |
| Gene cap | 70,000 |
| Sample cap | 200 |

The legacy `bulk_wald_poscounts_raw_v1` behaviour (count >= 10 in >= 2 samples,
no shrinkage) is retained only for historical reproduction through the internal
`legacy=True` path. It is not the default analysis profile.

Recognised donor columns include donor/subject/patient/participant/individual/
case/pair/animal/mouse/rat/replicate variants listed in `bm_runner.runner.DONOR_COLUMNS`.
A sheet with one of these columns declares a paired design; malformed pairing is
refused rather than silently degraded.

Refused with a structured code: more or fewer than two conditions, numerator or
denominator outside the sheet conditions, groups with fewer than two samples,
multi-level batch columns, blank donor values, donors confined to one condition,
fewer than three donors spanning both conditions, negative or non-integer counts
(TPM/FPKM), duplicate gene identifiers or sample ids, mismatched sample sets,
counts whose sample columns are not in the same order as the sheet `sample_id`
column (`SHEET_ORDER_MISMATCH` — a permutation of otherwise matching ids is
refused, not silently reordered), more than 70,000 genes or 200 samples, zero
genes surviving the expression filter (`NO_TESTABLE_GENES`, no fit is attempted),
unsupported parameter overrides, and any environment whose pydeseq2 is not 0.5.2.

A run that finds zero significant genes is a **legal result**, not a failure.

## Usage

```bash
pip install -r requirements.lock.txt
python -m bm_runner self-check
python -m bm_runner run \
  --counts counts.tsv --sheet sheet.tsv \
  --numerator treated --denominator control \
  --out out/
```

Quantified input (salmon or kallisto):

```bash
python -m bm_runner run \
  --quant-dir quant/ --tx2gene tx2gene.tsv \
  --sheet sheet.tsv --numerator treated --denominator control \
  --out out/
```

`quant/` contains one subdirectory per sample (`quant/GSM1/quant.sf` or
`quant/GSM1/abundance.tsv`); sample identity comes from the directory name.
Transcript estimated counts are summed per gene and rounded half-up; the
transform and the unrounded digest are recorded in provenance.

Pathway analysis (human only in the current line):

```bash
python -m bm_runner gsea \
  --de-table out/de_table.tsv --gene-symbols out/gene_symbols.tsv \
  --gene-sets library.gmt --gene-set-manifest manifest.json \
  --out out/gsea

python -m bm_runner ora \
  --de-table out/de_table.tsv --gene-symbols out/gene_symbols.tsv \
  --gene-sets library.gmt --gene-set-manifest manifest.json \
  --out out/ora
```

GSEA freezes gseapy 1.3.0 prerank, Wald `stat` ranking, 1000 permutations,
seed 42, set size 15..500, one thread. ORA uses a one-sided hypergeometric
test over effect-filtered DEGs (padj < 0.05 and |log2FC| >= 1), up and down
separately, Benjamini-Hochberg within each direction, with the testable
post-filter genes as background. Both verify the GMT SHA-256 against the
manifest when one is supplied, and both write `bm_local_pathway_v1`
provenance. Mouse is refused with `SPECIES_UNSUPPORTED` until a future line.

Inputs:

* `counts.tsv` — first column is a gene identifier (Ensembl or symbol), an
  optional `gene_symbol` column carries the display symbol used by pathway
  analysis, remaining columns are samples with non-negative integer values.
* `sheet.tsv` — at minimum `sample_id` and `condition`; a recognised donor
  column declares the donor-blocked design.

Outputs in `--out`:

| File | Contents |
|------|----------|
| `de_table.tsv` | gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj (NA for non-finite) |
| `gene_symbols.tsv` | `gene_id`, `gene_symbol` used by pathway analysis |
| `figures/*.svg` | deterministic volcano, PCA and heatmap figures |
| `report.md` | human-readable report quoting input, parameter and output digests |
| `provenance.json` | schema `bm_local_result_v1`: input/params/output digests, active profile, effective fit type, filter counts, contrast, design, engine and dependency versions, runner version, exit code, elapsed seconds, peak RSS, group sizes |
| `run.log` | what was read and produced |

Pathway outputs add `gsea_results.tsv` + `ranking.tsv` + `run_config.json` +
`gene_set_provenance.json` + `mapping_report.json` + `provenance.json` (GSEA),
or `ora_results.tsv` + `ora_provenance.json` (ORA).

Exit codes: `0` success, `2` refused input (structured JSON on stdout, nothing
written), `1` internal error.

## What the provenance does and does not claim

It claims: these bytes, this contrast, this design, this engine version, these
parameters, this filter, this machine, this duration. It does **not** claim
scientific validity, and it is not a server attempt or an execution grant. The
server stores it with `execution_origin=local` and `validation_status=schema_validated`.
