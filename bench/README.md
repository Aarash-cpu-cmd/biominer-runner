# BioMiner Benchmark Suite

**Suite version 1.0.0** — the acceptance gate every bm_runner release must
pass before it is signed into the distribution catalog.

This is not a unit-test suite. It is a black-box verdict on the artifact
users actually install, designed around four principles documented in
[`docs/VALIDATION.md`](../docs/VALIDATION.md):

1. **Black box** — the engine is only ever invoked as `python -m bm_runner`
   in a subprocess, never imported. What ships is what gets tested.
2. **Planted ground truth** — synthetic data with effects multiplied in by
   hand, so recovery is objectively scoreable.
3. **Counterfactual control** — identical data re-run without the donor
   column must produce a *different* fit, proving the pairing term is real.
4. **Honest refusals** — designs the engine cannot analyse correctly must be
   rejected loudly; a "successful" run on them is scored as a bug.

## Running it

Install bm_runner into a clean environment first (the benchmark tests the
installation, so use the interpreter of the environment under test):

```bash
python -m venv /tmp/bmtest
/tmp/bmtest/bin/pip install dist/bm_runner-*.whl   # or: pip install bm_runner

# full-chain benchmark (~4-6 minutes: DESeq2 fits + figures)
/tmp/bmtest/bin/python bench/benchmark.py

# edge-case matrix (~2 minutes)
/tmp/bmtest/bin/python bench/edge_matrix.py
```

Both scripts exit non-zero if any check fails, so they compose into a gate:

```bash
python bench/benchmark.py && python bench/edge_matrix.py && echo "cleared for release"
```

`BM_PYTHON` env var overrides which interpreter invokes the engine, if you
need to drive a different installation than the one running the script.

## Gold-standard regression (real data)

Beyond synthetics, `tests/test_gse225901_regression.py` reproduces the
published dexamethasone response in human islets (GSE225901, iScience 2023)
against the paper's own significant gene set — 1473 genes. The fixture lives
in `tests/data/gse225901/` and the test is opt-in because it runs a full
8-sample DESeq2 fit:

```bash
BIOMINER_REGRESSION=1 python -m pytest tests/test_gse225901_regression.py -v
```

Expected outcome with pairing enabled: recall ≈ 1455/1473 (99%), direction
concordance 100%, log2FC Pearson r ≈ 0.998 versus the paper. Without the
donor term recall collapses to roughly a quarter — which is exactly the
sensitivity that makes this test a tripwire for broken pairing.

## Versioning

The suite itself is versioned (`BENCHMARK_VERSION` in `benchmark.py`).
Rules:

- **New checks** that a previously-released engine would fail → minor bump,
  and the release notes must say which engine version first passes.
- **Tightened thresholds** on existing checks → minor bump, documented.
- **Removed checks** are forbidden without a major bump and a written reason.

A bm_runner version may only be signed into the distribution catalog with
the benchmark green at the suite version current at signing time. The
verdict output (version line + VERDICT line) should be pasted into the
release notes.
