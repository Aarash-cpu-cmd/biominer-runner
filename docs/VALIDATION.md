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
two fits must differ numerically — **and, the part that actually carries
evidence, the paired fit must recover more of the planted truth**, aligned
by gene id, beyond pinned margins. If the fits are identical, the blocking
term is decorative; if the recovery gap vanishes, the pairing has no power
advantage; both are bugs, full stop. A counterfactual subprocess that fails
to run is scored as a bug too — never silently skipped.

The paired chain also rigs the experiment honestly, in a way that took one
revision to get right. Donor effects are planted **gene-specifically**: each
gene drifts by its own random factor within each donor. That distinction
matters — a uniform per-donor multiplier (the suite's first design) is
exactly what size-factor normalisation absorbs, so the unpaired fit barely
feels it and the counterfactual cannot evidence any recovery advantage.
Gene-specific donor drift survives normalisation, mirrors reality — human
inter-donor variation is gene-heterogeneous and routinely exceeds treatment
effects — and produces a clean dose-response the suite pins as scenarios:
at moderate heterogeneity the unpaired fit keeps most of its power (gap 3/24
planted effects), at strong heterogeneity it is blind (0/24) while the
paired fit still recovers everything.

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
genes — its own detection limit, not ground truth in the strict sense, and
we treat it accordingly below.

The regression runs the engine's real pipeline on the real data. Results for
engine 2.4.0, **each metric with its exact denominator** (they differ, and
conflating them overstates the case):

| metric | value | denominator |
|---|---|---|
| recall of the paper's list | **1455/1473 (98.8%)** | all 1473 paper-significant genes |
| direction concordance | **1456/1456 (100%)** | paper genes with a comparable non-NA effect value on both sides — 17 of 1473 are not in this set |
| effect-size correlation | **Pearson r = 0.9981** | same 1456-gene subset, not the whole transcriptome |
| significant calls | **2022** | whole transcriptome |

Three honest caveats, each of which qualifies the numbers above:

1. **567 of our significant calls are not on the paper's list.** They cannot
   be called false positives — the paper published nothing about genes it did
   not call, so neither confirmation nor refutation is possible from the
   paper alone. Their profile is informative though: well-expressed genes
   (median baseMean ≈ 387), small effect sizes (median |log2FC| ≈ 0.30),
   marginally significant padj. That is the signature of genuine weak effects
   beyond the paper's detection limit — and inconsistent with low-count
   noise artifacts — but we cannot prove it from this dataset.
2. **The input is GEO's DESeq2-normalised counts rounded to integers, not
   raw sequencing counts.** DESeq2 expects raw counts; what this input
   degradation costs is not separable from methodology differences without
   the raw deposit.
3. The amplitude gap on shared genes (mean |log2FC| ≈ 0.72 ours vs ≈ 0.78
   paper) is consistent with apeglm shrinkage but has **not** been isolated
   with a shrinkage-off control on identical input. Weakened claim, honestly
   labelled.

**The counterfactual is the actual evidence for pairing.** Same input matrix,
same implementation, donor column deleted: recall collapses from 98.8%
(1455/1473) to **27.0% (398/1473)**, and effect-size correlation from 0.998
to 0.81 — while direction concordance on the shared subset stays 100% in both
designs. What separates the designs on this dataset is therefore recall and
quantitative accuracy, not direction. This is one four-donor dataset: it
shows pairing *can* be decisive, not that every dataset benefits.

One dataset is a start, not a proof. The fixture, its pinned sha256, its
input caveats, and the exact commands live in
`tests/data/gse225901/FIXTURE.md`; the regression test asserts recall,
concordance, correlation, and the unpaired collapse — a green run means all
of them, not a cherry-picked subset. Contributions of further validated
fixtures are explicitly welcome.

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
