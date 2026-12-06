# BioMiner Benchmark Suite

**Suite version 1.1.0** — the acceptance gate every bm_runner release must
pass before it is signed into the distribution catalog.

This is not a unit-test suite. It is a black-box verdict on the artifact
users actually install, designed around four principles documented in
[`docs/VALIDATION.md`](../docs/VALIDATION.md):

1. **Black box** — the engine is only ever invoked as `python -m bm_runner`
   in a subprocess, never imported. What ships is what gets tested.
2. **Planted ground truth** — synthetic data with effects multiplied in by
   hand, so recovery is objectively scoreable.
3. **Counterfactual control with teeth** — identical data re-run without the
   donor column must not merely produce a *different* fit but a *worse* one,
   with the recovery gap aligned by gene id against pinned margins.
4. **Honest refusals, parsed not grepped** — refusal is verified structurally
   from the JSON error envelope: exit code, error code, and the named reason.

## The hard acceptance standard

A release is green **only when all three gates pass on the same wheel**, and
the wheel's sha256 is recorded with the verdict in the release notes:

### Gate A — full-chain benchmark (`bench/benchmark.py`)

| chain | hard assertions |
|---|---|
| 1. unpaired end-to-end | run succeeds; all artifacts present (de_table/report/run.log/3 valid SVGs); ≥20/24 planted ups positive; provenance design `~condition`; report never states the paired formula |
| 2. paired, two donor-confounding scenarios | gene-specific donor effects at sigma 0.8 (moderate) and 1.2 (strong); provenance design `~donor + condition`; report acknowledges pairing |
| 3. counterfactual per scenario | same counts, donor column deleted: subprocess failure = BUG; fits must differ numerically; **paired recall ≥ 20/24 in both scenarios**; strong scenario **unpaired ≤ 8/24 and gap ≥ 10**; moderate gap ≥ 2 (calibrated observations: 3 and 24 — margins guard dependency drift, not re-tuned per release) |
| 4. refusal matrix | five poisonous designs; each must fail with nonzero exit AND a stdout JSON envelope with `ok:false`, code `DESIGN_UNSUPPORTED`, and a message naming the specific reason (multi-group / batch / donor-in-one-condition / blank donor / fewer than 3 spanning donors). The few-pairs case is exactly two complete pairs |
| 5. validate contract | JSON report on stdout for valid inputs, paired sheet accepted |

### Gate B — edge matrix (`bench/edge_matrix.py`)

CRLF sheets run; sheet/counts sample disagreement refuses with parsed
`SHEET_MISMATCH` envelope; paths with spaces run; labels with spaces run.

### Gate C — gold-standard regression (`tests/test_gse225901_regression.py`)

Opt-in (`BIOMINER_REGRESSION=1`), committed fixture with pinned sha256
(`tests/data/gse225901/FIXTURE.md`). Asserts on engine 2.4.1-calibrated
values:

| assertion | pinned | observed on 2.4.1 |
|---|---|---|
| fixture sha256 | exact match | — |
| significant count | 1200–2200 | 2022 |
| recall vs paper list | ≥ 0.95 | 0.988 (1455/1473) |
| comparable denominator | ≥ 1400 genes | 1456 |
| direction concordance | ≥ 0.99 | 1.000 |
| effect-size Pearson r | ≥ 0.98 | 0.9981 |
| ZBTB16 log2FC | 4.5–5.0 | within |
| unpaired recall (counterfactual canary) | ≤ 0.45 | 0.270 |
| unpaired Pearson r (canary) | ≤ 0.90 | 0.811 |

Opting in with a missing fixture is a hard error, never a skip — a green run
that never executed is the exact failure mode this gate exists to prevent.
If your run reports *skipped*, the environment variable did not reach the
process (WSL→Windows interop is known to drop it); green means *passed*.

### What green does not mean

Gate A synthetics are manufactured truth — they cannot represent biological
diversity. Gate C is one dataset with input caveats documented in FIXTURE.md
(normalised-then-rounded counts). Green means: this wheel, on these
tripwires, shows no evidence of breakage. It is a release necessary
condition, not a proof of universal correctness.

## Running it

Install bm_runner into a clean environment first (the benchmark tests the
installation, so use the interpreter of the environment under test):

```bash
python -m venv /tmp/bmtest
/tmp/bmtest/bin/pip install dist/bm_runner-*.whl   # or: pip install bm_runner

# full-chain benchmark (~5-8 minutes: DESeq2 fits + figures)
/tmp/bmtest/bin/python bench/benchmark.py

# edge-case matrix (~2 minutes)
/tmp/bmtest/bin/python bench/edge_matrix.py

# gold-standard regression (~4-6 minutes, two full fits)
BIOMINER_REGRESSION=1 /tmp/bmtest/bin/python -m pytest tests/test_gse225901_regression.py -v
```

All three exit non-zero on failure. CI runs exactly this sequence on every
push (`.github/workflows/tests.yml`, job `acceptance`).

`BM_PYTHON` env var overrides which interpreter invokes the engine, if you
need to drive a different installation than the one running the script.

## Versioning

The suite itself is versioned (`BENCHMARK_VERSION` in `benchmark.py`,
changelog in its module docstring). Rules:

- **New checks** that a previously-released engine would fail → minor bump,
  and the release notes must say which engine version first passes.
- **Tightened thresholds** on existing checks → minor bump, documented with
  the evidence — never to force a failing release green, never loosened
  without written justification.
- **Removed checks** are forbidden without a major bump and a written reason.

A bm_runner version may only be signed into the distribution catalog with
the benchmark green at the suite version current at signing time. The
verdict output (version line + VERDICT line) plus the wheel sha256 should be
pasted into the release notes.
