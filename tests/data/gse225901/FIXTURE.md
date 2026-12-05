# GSE225901 regression fixture — provenance and verification

Derived from public deposits. Committed in full: cloning this repository is
sufficient to run the regression offline, no assembly step required.

## Sources

| Input | Origin | Notes |
|---|---|---|
| `counts_all.xlsx` (Human_Islets_NormCounts sheet) | GEO GSE225901 supplementary | **DESeq2-normalised counts, rounded to integers** — see caveats |
| `mmc2.xlsx` (Human_Islets sheet) | iScience 2023, PMC10214295, Table S2 — <https://ars.els-cdn.com/content/image/1-s2.0-S2589004223006326-mmc2.xlsx> | the paper's own significant-gene table, 1473 rows |

## Committed artifacts and pinned sha256

| file | sha256 |
|---|---|
| `counts.tsv` (57964 genes × 8 samples) | `6d1fab6d0b26e60758a95081964c36b0e99c041ec30a554bb406e7f8d3876894` |
| `sheet.tsv` | `c69b4590134259937eecae40aaddad82e4eed62ade29a0680ed171d61950e626` |
| `paper_significant.txt` (1473 Ensembl ids) | `5ce6daec4489628cbe613f176eac571cb3ccfd845d2e52f0fe3b95f6a078763e` |
| `paper_effects.tsv` (1473 rows: gene, name, paper log2FC, paper padj) | `b2f5f963d49fc140915cde0fd49d84e136a2a29398c4b1c492671781b60d55a4` |

## Regeneration

```
python scripts/make_gse225901_fixture.py --src <dir with counts_all.xlsx + mmc2.xlsx>
```

The script reads the two xlsx deposits and rewrites all four artifacts
deterministically (row order fixed by the deposit; sample order fixed in the
script). After regenerating, verify the hashes above — a mismatch means the
upstream deposit changed or the script did, either of which must be
investigated, not silently absorbed.

## Running the regression

```
BIOMINER_REGRESSION=1 python -m pytest tests/test_gse225901_regression.py -v
```

Roughly two full DESeq2 fits (paired + the unpaired counterfactual), a few
minutes total.

## Input caveats (read before citing numbers from this fixture)

1. **The input is not raw sequencing counts.** GEO distributes DESeq2-
   normalised counts for this dataset; the fixture rounds them to integers.
   DESeq2 is designed for raw counts, so dispersion estimation here operates
   on an approximation. Results reproduce the paper closely, but "how much of
   the remaining delta is input degradation vs methodology" is not separable
   without the raw deposit.
2. **The paper's Table S2 lists only its 1473 significant genes.** Nothing is
   published about genes the paper did not call significant, so extra calls
   on our side can be neither confirmed nor refuted from the paper alone.
3. The amplitude gap on shared genes (mean |log2FC| ours ≈ 0.72 vs paper
   ≈ 0.78) is **consistent with** apeglm shrinkage but has not been isolated
   with a shrinkage-off control on identical input.
