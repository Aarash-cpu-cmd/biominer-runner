# How We Validate a Differential-Expression Engine

*A validation methodology for scientific software that has to be right, not
just runnable. Written for bm_runner, applicable to any analysis engine whose
output people will publish.*

Most scientific software is "tested" the way it is run: feed it inputs, check
that nothing crashes, eyeball a plot. That protocol cannot distinguish a
correct engine from a broken one — a differential-expression tool with its
contrast inverted produces beautiful volcano plots and a confident report,
and every number in them is backwards.

bm_runner takes a different approach, built on one uncomfortable question:
**how do you score correctness when nobody knows the right answer?** This
document is the full answer, as four principles and one regression. The
executable form lives in [`bench/`](../bench/) and runs against every
release before it is signed for distribution.

---

## Principle 1 — Test the artifact, not the source

Unit tests import the package from the source tree. Users don't. Between the
two lie packaging defects, missing data files, broken entry points, and
dependency skew — the exact class of bug that "worked on my machine" is
famous for.

So the benchmark never imports bm_runner. It drives the installed engine as
a subprocess through its CLI, exactly as a user's machine would, in a fresh
virtual environment built from the actual wheel. If the wheel forgot to
include a module, the benchmark fails — even though every unit test in the
source tree is green.

The corollary: because the harness is interpreter-parameterised, the same
script validates any installation — dev checkout, release candidate, or the
version a user reports a bug against.

## Principle 2 — Manufacture the ground truth

You cannot score an engine against real data, because for real data nobody
knows the truth. So we invert the problem: instead of looking for data with
known answers, we generate data and *plant* the answers in it.

The synthetic generator draws counts from a negative binomial distribution —
the noise model RNA-seq actually follows — then multiplies hand-chosen
effects into exactly 24 genes: these are the positives. Another block is
planted downregulated. The remaining hundreds of genes are deliberately flat:
they are the negative controls. After the engine runs, scoring requires no
expert judgement:

- of the 24 planted ups, how many are reported up? (**recall**)
- are their directions correct? (**direction contract**)
- do flat genes stay quiet? (**specificity**)

Because the truth was injected, deviations are objective facts, not opinions.

## Principle 3 — The counterfactual proves the mechanism

Here is a nasty failure mode: a feature is wired up, documented, and
inert. An engine can claim "paired analysis", accept a donor column, emit a
design string of `~donor + condition` in its report — and never actually use
the term. Every plausible-sounding check passes. Nothing but a counterfactual
catches it.

So the benchmark runs the same count matrix twice. Once with the donor
column present, once with it deleted — byte-identical input otherwise. The
two fits **must differ numerically**, and the paired fit must recover more of
the planted truth. If the fits are identical, the blocking term is decorative
and the benchmark reports a bug, full stop.

The paired chain also rigs the experiment honestly: donor baseline shifts of
3x/5x/7x are planted, dwarfing the 4x treatment effect. This mirrors reality,
where inter-donor variation in human samples routinely exceeds treatment
effects. An engine that cannot block on donor drowns the signal in exactly
the way real unpaired analyses do.

Generalised, the principle is: *for every mechanism the software claims, there
must exist an input pair differing only in that mechanism's precondition, and
the outputs must differ in the direction the mechanism predicts.*

## Principle 4 — Score the honesty of refusal

A tool that silently produces wrong answers is worse than one that cannot run
at all. The second costs an afternoon; the first costs a retraction. So
refusal quality is part of correctness, and the benchmark scores it with a
refusal matrix — inputs the engine must decline:

| Input | Why it must refuse |
|---|---|
| three condition groups | multi-group DE is a different model; answering would be a different analysis than asked |
| a batch column | unsupported covariates must not be silently ignored |
| donor column where no donor crosses both conditions | the pairing is degenerate; any result is garbage |
| fewer than three valid pairs | below the statistical noise floor |
| blank cells in the donor column | ambiguous design input |

For each row, a *successful* run is scored as a bug. A refusal is only
accepted if it is loud and structured — a machine-readable error code the
calling agent can act on, not a traceback.

## The gold standard — one real dataset with a published answer

Synthetics are necessary but not sufficient: they are too clean. Real data
has library sizes spanning orders of magnitude, outlier samples, and biology
that never signed your noise model. So the final layer pins the engine
against nature:

**GSE225901** — human pancreatic islets, dexamethasone versus vehicle,
four donors, paired. The publication (iScience 2023) reports 1473 significant
genes. That list is as close to ground truth as observational science gets,
and — critically — the pairing is what makes the signal visible at all:
without donor blocking the same analysis recovers only about a quarter of
the set.

The regression test runs the engine's real pipeline on the real data and
scores it against the paper. Current standing for engine 2.4.0:

- recall **1455/1473 (99%)** of the paper's significant set
- direction concordance **100%** — not one gene flipped
- log2 fold-change correlation **Pearson r = 0.998** against the paper's values
- remaining amplitude shrinkage (mean |log2FC| 0.78 vs 0.72) is the expected,
  documented behaviour of apeglm shrinkage — a feature, not a deviation

One dataset is a start, not a proof — we say so openly. The fixture format
is documented in `tests/data/gse225901/`, and the methodology is designed so
additional published datasets can be pinned the same way. Contributions of
further validated fixtures are explicitly welcome.

## What this does not cover

Honesty cuts both ways. Known gaps in the current suite:

- **Report narrative.** Tables and figures are checked against the contract,
  but the prose of the report is not yet verified numerically against the
  table contents (a dedicated lint tool exists in-tree; wiring it into the
  gate is planned).
- **Scale.** Synthetics use hundreds of genes; the gold standard uses real-
  scale data but only one dataset of it. There is no dedicated performance
  regression yet.
- **Thresholds are engineering judgement.** "at least 18 of 24 recovered" is
  a calibrated tripwire, not a statistical guarantee. Where a threshold is
  arbitrary, the benchmark says so in the check itself.

## Using this methodology elsewhere

Nothing here is specific to RNA-seq. The transfer recipe:

1. identify your engine's *correctness claims* — the things users will rely on;
2. build a generator that plants those truths in realistic noise;
3. for every claimed mechanism, construct the counterfactual input pair;
4. enumerate what your engine must refuse, and score the quality of refusal;
5. pin at least one real-world artifact with a published answer;
6. make the whole thing a black-box gate between "built" and "shipped".

The benchmark is Apache-2.0 like the rest of the repository. If you adapt it
for your own engine, we would like to hear about it.
