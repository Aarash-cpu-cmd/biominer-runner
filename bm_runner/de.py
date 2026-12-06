"""D23 bulk-Wald DE profile, vendored for the local runner.

Active profile: ``bulk_wald_filterbyexpr_shrunk_v2``. The legacy
``bulk_wald_poscounts_raw_v1`` path is retained only for historical
reproduction. Every value here is frozen compatibility policy, not a tuned choice. The
server keeps its own call site (``core.deseq._run_pydeseq2``); the parity
test fits the same synthetic matrix through both and compares the six core
columns, so the two implementations cannot drift unnoticed.

This module is deliberately free of server imports: the runner ships as a
standalone wheel.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

PROFILE_ID = "bulk_wald_filterbyexpr_shrunk_v2"
PROFILE_VERSION = "2.0.0"  # P0: filterByExpr-framework filtering (CPM floor) + apeglm shrinkage
LEGACY_PROFILE_ID = "bulk_wald_poscounts_raw_v1"
LEGACY_PROFILE_VERSION = "1.1.0"  # fix round: canonical reduction order + stable MAP inference (F_C2)
ENGINE = "pydeseq2"
ENGINE_VERSION = "0.5.2"
# Legacy (v1) ad-hoc prefilter — retained ONLY for reproducibility of old results.
MIN_COUNTS = 10
MIN_SAMPLES = 2
# v2 standard filtering: filterByExpr framework (Chen et al. 2016, edgeR) with a
# CPM floor. The pure filterByExpr default (min.count=10) yields a data-adaptive
# CPM cutoff = min.count / median_lib * 1e6, which for large libraries (~60M) is
# ~0.15 CPM and too lenient — it admits low-expression noise that masquerades as
# significant up-regulation (benchmark P0: 1510 up, 42% with baseMean<20). A
# CPM>=1 floor in >= smallest-group-size samples is a defensible, field-common
# rule that removes that noise (0% low-expression up). The exact DEG count is
# NOT tuned to any single paper (papers use varying tools/thresholds); the
# guarantee is a recognized method + disclosure + sensitivity, not paper-matching.
FILTER_MIN_COUNT = 10      # filterByExpr min.count (sets data-adaptive CPM cutoff)
FILTER_CPM_FLOOR = 1.0     # CPM下限：大文库下防止默认门槛过松放进噪声
FILTER_MIN_TOTAL = 15      # filterByExpr min.total.count (high-total rescue, off by default in v2)
FILTER_LARGE_N = 10
FILTER_MIN_PROP = 0.7
SHRINKAGE_DEFAULT = True   # apeglm LFC shrinkage (Zhu et al. 2019) on by default
ALPHA = 0.05
LFC_THRESHOLD = 1.0
N_CPUS_DEFAULT = 1
N_CPUS_MAX = 4
CORE_COLUMNS = ("baseMean", "log2FoldChange", "lfcSE", "stat",
                "pvalue", "padj")
FIT_DEFAULTS = {
    "fit_type": "parametric",
    "size_factors_fit_type": "poscounts",
    "refit_cooks": True,
    "low_memory": True,
    "min_replicates": 7,
    "min_mu": 0.5,
    "min_disp": 1e-8,
    "max_disp": 10.0,
    "beta_tol": 1e-8,
    "control_genes": None,
}
STATS_DEFAULTS = {
    "alpha": ALPHA,
    "cooks_filter": True,
    "independent_filter": True,
    "prior_LFC_var": None,
    "lfc_null": 0.0,
}


class NoTestableGenes(Exception):
    """Every gene failed the D23 prefilter; the engine must not run."""

    def __init__(self, message: str, details: dict | None = None):
        self.details = details or {}
        super().__init__(message)


def prefilter(counts: pd.DataFrame, *, min_counts: int = MIN_COUNTS,
              min_samples: int = MIN_SAMPLES) -> tuple[pd.DataFrame, dict]:
    """Apply ``count >= min_counts`` in ``>= min_samples`` samples.

    ``counts`` is samples x genes. Feature order is preserved.
    """
    keep = (counts >= min_counts).sum(axis=0) >= min_samples
    filtered = counts.loc[:, keep]
    stats = {
        "min_counts": int(min_counts),
        "min_samples": int(min_samples),
        "predicate": "sum(counts >= min_counts over samples) >= min_samples",
        "n_genes_before": int(counts.shape[1]),
        "n_genes_after": int(filtered.shape[1]),
        "n_genes_removed": int(counts.shape[1] - filtered.shape[1]),
        "feature_order_preserved": True,
    }
    return filtered, stats


def filter_by_expr(counts: pd.DataFrame, conditions: pd.Series, *,
                   min_count: int = FILTER_MIN_COUNT,
                   cpm_floor: float = FILTER_CPM_FLOOR,
                   large_n: int = FILTER_LARGE_N,
                   min_prop: float = FILTER_MIN_PROP) -> tuple[pd.DataFrame, dict]:
    """filterByExpr-framework filtering (edgeR, Chen et al. 2016) with a CPM floor.

    Keep a gene if its CPM >= cutoff in >= ``min_samples`` samples, where
    ``cutoff = max(min_count / median_lib_size * 1e6, cpm_floor)`` and
    ``min_samples`` is the smallest group size (relaxed toward ``min_prop`` for
    large groups, per edgeR). ``counts`` is samples x genes; feature order is
    preserved. The CPM floor prevents the data-adaptive cutoff from becoming
    too lenient on large libraries (the P0 noise-inflation root cause).

    Unlike edgeR's default, the high-total-count rescue (``min.total.count``) is
    NOT applied: on deep libraries it re-admits the low-expression noise the
    CPM-in-samples rule is meant to exclude.
    """
    lib = counts.sum(axis=1).to_numpy(dtype="float64")
    med_lib = float(np.median(lib))
    adaptive_cut = (min_count / med_lib * 1e6) if med_lib > 0 else float(min_count)
    cpm_cut = max(adaptive_cut, float(cpm_floor))
    group_sizes = conditions.astype(str).value_counts()
    min_samples = int(group_sizes.min()) if len(group_sizes) else 1
    if min_samples > large_n:
        min_samples = int(np.ceil(large_n + (min_samples - large_n) * min_prop))
    min_samples = max(min_samples, 1)
    cpm = counts.to_numpy(dtype="float64") / lib[:, None] * 1e6
    keep = (cpm >= cpm_cut).sum(axis=0) >= min_samples
    filtered = counts.loc[:, keep]
    stats = {
        "method": "filterByExpr_cpm_floor",
        "min_count": int(min_count),
        "cpm_floor": float(cpm_floor),
        "cpm_cutoff_adaptive": round(adaptive_cut, 4),
        "cpm_cutoff_effective": round(cpm_cut, 4),
        "median_library_size": med_lib,
        "min_samples": int(min_samples),
        "group_sizes": {str(k): int(v) for k, v in group_sizes.items()},
        "predicate": "sum(CPM >= cpm_cutoff over samples) >= min_samples",
        "high_total_rescue": False,
        "n_genes_before": int(counts.shape[1]),
        "n_genes_after": int(filtered.shape[1]),
        "n_genes_removed": int(counts.shape[1] - filtered.shape[1]),
        "feature_order_preserved": True,
    }
    return filtered, stats


def _make_inference(n_cpus: int):
    """Noise-robust deterministic MAP inference (benchmark finding F_C2 fix).

    pydeseq2 0.5.x's ``DefaultInference.alpha_mle`` delegates to
    ``utils.fit_alpha_mle`` (scipy L-BFGS-B on the log-alpha NB posterior).
    L-BFGS-B's line search is sensitive to ~1e-16 input noise: a benign
    relabel that changes the design-matrix reduction order can flip its
    convergence flag (7 genes on airway) and move the MAP estimate by ~1e-3,
    cascading into lfc/pvalue/padj (findings F_C2 / I5-I7 failures).

    This subclass keeps the EXACT same objective as ``utils.fit_alpha_mle.loss``
    (nb_nll + Cox-Reid ``0.5*slogdet(X'WX)`` + log-residual prior
    ``(log_a-log_alpha_hat)^2/(2*prior_disp_var)``) but minimizes it with a
    deterministic bounded Brent search (``minimize_scalar(method="bounded",
    xatol=1e-10)``) per gene. Brent stops on interval width, not on a
    line-search gradient test, so ~1e-16 noise cannot move the result beyond
    xatol and the convergence flag is stable. Genes are independent and
    assembled in order (joblib), preserving gene-order determinism. The
    ``grid_fit_alpha`` fallback is retained for the rare non-convergent case.
    """
    from joblib import Parallel, delayed, parallel_backend
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.utils import grid_fit_alpha, nb_nll
    from scipy.optimize import minimize_scalar

    def _map_one_gene(counts, design_matrix, mu, alpha_hat, min_disp, max_disp,
                      prior_disp_var, cr_reg, prior_reg):
        log_alpha_hat = np.log(alpha_hat)
        lo, hi = np.log(min_disp), np.log(max_disp)

        def loss(log_alpha):
            alpha = np.exp(log_alpha)
            reg = 0.0
            if cr_reg:
                W = mu / (1 + mu * alpha)
                reg += 0.5 * np.linalg.slogdet((design_matrix.T * W) @ design_matrix)[1]
            if prior_reg:
                reg += (log_alpha - log_alpha_hat) ** 2 / (2 * prior_disp_var)
            return float(nb_nll(counts, mu, alpha)) + reg

        res = minimize_scalar(loss, bounds=(lo, hi), method="bounded",
                              options={"xatol": 1e-10, "maxiter": 500})
        if res.success:
            return float(np.exp(res.x)), True
        return float(np.exp(grid_fit_alpha(counts, design_matrix, mu, alpha_hat,
                                           min_disp, max_disp))), False

    class _StableInference(DefaultInference):
        def alpha_mle(self, counts, design_matrix, mu, alpha_hat, min_disp, max_disp,
                      prior_disp_var=None, cr_reg=True, prior_reg=False,
                      optimizer="L-BFGS-B"):
            with parallel_backend(self._backend, inner_max_num_threads=1):
                res = Parallel(n_jobs=self.n_cpus, verbose=self._joblib_verbosity,
                               batch_size=self._batch_size)(
                    delayed(_map_one_gene)(
                        counts[:, i], design_matrix, mu[:, i], alpha_hat[i],
                        min_disp, max_disp, prior_disp_var, cr_reg, prior_reg)
                    for i in range(counts.shape[1]))
            res = zip(*res, strict=False)
            dispersions_, converged_ = (np.array(m) for m in res)
            return dispersions_, converged_

    return _StableInference(n_cpus=int(n_cpus))


def fit_core(counts: pd.DataFrame, conditions: pd.Series, numerator: str,
             denominator: str, *, n_cpus: int = N_CPUS_DEFAULT,
             legacy: bool = False, shrink: bool = SHRINKAGE_DEFAULT,
             donors: pd.Series | None = None):
    """Shared frozen fit: canonical reduction order + stable MAP inference.

    Returns ``(table, dds, stats, filter_stats, effective, nonfinite)``.
    ``de.fit`` wraps this with the runner's result contract; the benchmark's
    ``common.fit_capture`` calls the SAME core so the metamorphic/identity
    tests exercise the shipped engine, not a divergent copy.

    v2 (default): filterByExpr-framework filtering with a CPM floor + apeglm LFC
    shrinkage. ``legacy=True`` reproduces the v1 ad-hoc prefilter (count>=10 in
    >=2 samples) without shrinkage, for reproducibility of historical results.

    F_C2 fix — canonical reduction order: genes (columns) are sorted by ID and
    samples (rows) by name before fitting, so every order-dependent float
    reduction (the dispersion-trend gamma-GLM ``nanmean`` over genes, the NB
    score sums over samples) sees a canonical operand order. A pure relabel or
    row permutation therefore cannot inject ~1e-16 trend noise. The result
    table is restored to the original post-prefilter gene order, so feature
    order is preserved.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    if not 1 <= int(n_cpus) <= N_CPUS_MAX:
        raise ValueError(f"n_cpus must be within 1..{N_CPUS_MAX}")
    if legacy:
        filtered, filter_stats = prefilter(counts)
    else:
        filtered, filter_stats = filter_by_expr(counts, conditions)
    if filtered.shape[1] == 0:
        raise NoTestableGenes(
            "no gene passed the expression filter",
            {"gene_filter": filter_stats, "n_genes_input": int(counts.shape[1])})

    # F_C2 fix: canonical reduction order (genes by ID, samples by name).
    orig_genes = filtered.columns
    gene_order = np.argsort(orig_genes.to_numpy(), kind="stable")
    sample_order = np.argsort(filtered.index.to_numpy(), kind="stable")
    canon = filtered.iloc[sample_order, gene_order]

    # T21x-008 fix (2.4.x): semantic-role baseline. The design parameterization
    # uses the DENOMINATOR as the reference level regardless of how the labels
    # are spelled, because the denominator is the semantic reference the user
    # asked for. The previous alphabetical-canonical ordering made the internal
    # baseline depend on label SPELLING, so the same experiment relabelled
    # ("control" vs "untreated") could flip the parameterization and produce
    # different significant-gene counts (bench evidence: 93 vs 179). With the
    # semantic-role baseline the parameterization is invariant under relabelling,
    # and the coefficient direction is numerator-vs-denominator by construction
    # (positive log2FoldChange = up in the numerator), so no sign flip is needed.
    # Trade-off accepted by owner decision: a numerator/denominator SWAP now
    # reparameterizes the fit, so swap-invariance is approximate rather than
    # bit-exact — a swap is a different scientific question, while a relabel
    # is the same one. formulaic uses the first categorical level as baseline.
    canon_den, canon_num = str(denominator), str(numerator)
    cond = conditions.loc[canon.index]
    columns: dict[str, pd.Categorical] = {
        "condition": pd.Categorical(
            cond.astype(str),
            categories=[canon_den, canon_num],
        )
    }
    design = "~condition"
    if donors is not None:
        donor_values = donors.loc[canon.index].astype(str)
        if donor_values.nunique() < 2:
            raise ValueError("paired fit needs at least two donors")
        # Donor labels carry no semantic role, so sorted categories give the
        # canonical ordering: sample reordering or donor renaming cannot change
        # the model matrix parameterization.
        columns["donor"] = pd.Categorical(
            donor_values, categories=sorted(donor_values.unique()))
        design = "~donor + condition"
    meta = pd.DataFrame(columns, index=cond.index)

    inference = _make_inference(n_cpus)
    dds = DeseqDataSet(
        counts=canon,
        metadata=meta,
        design=design,
        refit_cooks=bool(FIT_DEFAULTS["refit_cooks"]),
        size_factors_fit_type=FIT_DEFAULTS["size_factors_fit_type"],
        low_memory=bool(FIT_DEFAULTS["low_memory"]),
        min_replicates=int(FIT_DEFAULTS["min_replicates"]),
        min_mu=float(FIT_DEFAULTS["min_mu"]),
        min_disp=float(FIT_DEFAULTS["min_disp"]),
        max_disp=float(FIT_DEFAULTS["max_disp"]),
        beta_tol=float(FIT_DEFAULTS["beta_tol"]),
        control_genes=FIT_DEFAULTS["control_genes"],
        inference=inference,
        quiet=True,
    )
    dds.deseq2()

    stats = DeseqStats(
        dds,
        contrast=["condition", canon_num, canon_den],
        alpha=float(STATS_DEFAULTS["alpha"]),
        cooks_filter=bool(STATS_DEFAULTS["cooks_filter"]),
        independent_filter=bool(STATS_DEFAULTS["independent_filter"]),
        prior_LFC_var=STATS_DEFAULTS["prior_LFC_var"],
        lfc_null=float(STATS_DEFAULTS["lfc_null"]),
        inference=inference,
        quiet=True,
    )
    stats.summary()
    # v2: apeglm LFC shrinkage (Zhu et al. 2019) tames unreliable extreme
    # fold-changes from low-count genes. Applied to the canonical contrast coeff;
    # the requested-direction sign flip below still holds (shrinkage is
    # direction-symmetric). pvalue/padj remain from the Wald test; log2FoldChange
    # and lfcSE become the shrunken posterior estimates, and stat is recomputed
    # as LFC/lfcSE for internal consistency.
    shrink_applied = False
    if shrink and not legacy:
        try:
            stats.lfc_shrink(coeff=f"condition[T.{canon_num}]")
            shrink_applied = True
        except Exception:
            shrink_applied = False
    # Restore the original post-prefilter gene order (canonical sort was
    # internal only); copy so the six columns stay independent of results_df.
    table = stats.results_df.copy()[list(CORE_COLUMNS)].reindex(orig_genes)
    if shrink_applied:
        lfcSE = pd.to_numeric(table["lfcSE"], errors="coerce")
        lfc = pd.to_numeric(table["log2FoldChange"], errors="coerce")
        table["stat"] = lfc / lfcSE.replace(0, np.nan)
    # Direction contract: with the semantic-role baseline (T21x-008 fix) the
    # coefficient is numerator-vs-denominator by construction — positive
    # log2FoldChange means up in the numerator. No sign flip is ever applied.

    requested_fit = getattr(dds, "fit_type", None)
    effective_fit = dds.uns.get("disp_function_type") or requested_fit
    effective = {
        "fit_type_requested": requested_fit,
        "fit_type_effective": effective_fit,
        "dispersion_trend_fallback": bool(
            requested_fit == "parametric" and effective_fit != "parametric"),
        "size_factors_fit_type": getattr(dds, "size_factors_fit_type", None),
        "n_samples_used": int(filtered.shape[0]),
        "n_genes_used": int(filtered.shape[1]),
        "shrinkage_applied": bool(shrink_applied),
        "shrinkage_method": "apeglm" if shrink_applied else None,
        "filter_method": filter_stats.get("method", "legacy_count_prefilter"),
        "design": design,
        "n_donors": 0 if donors is None else int(donors.astype(str).nunique()),
        "design_baseline_policy": "semantic_role_denominator_first",
    }

    nonfinite = {}
    for column in CORE_COLUMNS:
        values = table[column].to_numpy(dtype="float64")
        nonfinite[column] = {
            "n_nan": int(np.isnan(values).sum()),
            "n_infinite": int(np.isinf(values).sum()),
        }
    return table, dds, stats, filter_stats, effective, nonfinite


def fit(counts: pd.DataFrame, conditions: pd.Series, numerator: str,
        denominator: str, *, n_cpus: int = N_CPUS_DEFAULT,
        legacy: bool = False, shrink: bool = SHRINKAGE_DEFAULT,
        donors: pd.Series | None = None) -> dict:
    """Fit the profile and return the raw result table plus details.

    ``counts`` is samples x genes (integer); ``conditions`` is indexed by the
    same sample ids. ``numerator`` is the tested level and ``denominator`` is
    the reference level. Default (v2): filterByExpr-framework filtering + apeglm
    shrinkage. ``legacy=True`` reproduces the v1 ad-hoc prefilter, no shrinkage.
    When ``donors`` is given (indexed like ``conditions``) the donor is modelled
    as a blocking factor (``~donor + condition``): paired samples share a donor
    and the donor baseline is removed before the condition effect is estimated.
    """
    table, _dds, _stats, filter_stats, effective, nonfinite = fit_core(
        counts, conditions, numerator, denominator, n_cpus=n_cpus,
        legacy=legacy, shrink=shrink, donors=donors)
    return {
        "table": table,
        "filter": filter_stats,
        "effective": effective,
        "nonfinite": nonfinite,
    }


def classify(table: pd.DataFrame, *, alpha: float = ALPHA,
             lfc_threshold: float = LFC_THRESHOLD) -> dict:
    """Apply the D23 raw-value significance and effect rules."""
    padj = pd.to_numeric(table["padj"], errors="coerce").to_numpy(dtype="float64")
    lfc = pd.to_numeric(table["log2FoldChange"], errors="coerce").to_numpy(dtype="float64")
    significant = np.isfinite(padj) & (padj < alpha)
    effect = significant & np.isfinite(lfc) & (np.abs(lfc) >= lfc_threshold)
    stat = pd.to_numeric(table["stat"], errors="coerce").to_numpy(dtype="float64")
    finite_stat = np.isfinite(stat)
    if finite_stat.any():
        _vals, _counts = np.unique(np.round(stat[finite_stat], 9),
                                   return_counts=True)
        n_tied = int(finite_stat.sum() - len(_vals))
        max_tie = int(_counts.max())
    else:
        n_tied, max_tie = 0, 0
    genes = table["gene"].astype(str)
    n_dup_symbols = int(len(genes) - genes.nunique())
    return {
        "n_significant": int(significant.sum()),
        "n_up": int((significant & (lfc > 0)).sum()),
        "n_down": int((significant & (lfc < 0)).sum()),
        "n_effect_candidates": int(effect.sum()),
        "n_effect_up": int((effect & (lfc > 0)).sum()),
        "n_effect_down": int((effect & (lfc < 0)).sum()),
        "n_tied_stat_values": n_tied,
        "max_tie_multiplicity": max_tie,
        "n_duplicate_gene_symbols": n_dup_symbols,
        "alpha": float(alpha),
        "lfc_threshold": float(lfc_threshold),
    }


def profile_record() -> dict:
    """The active profile as plain data, written into provenance."""
    return {
        "profile_id": PROFILE_ID,
        "profile_version": PROFILE_VERSION,
        "engine": ENGINE,
        "engine_version": ENGINE_VERSION,
        "gene_filter": {
            "method": "filterByExpr_cpm_floor",
            "min_count": FILTER_MIN_COUNT,
            "cpm_floor": FILTER_CPM_FLOOR,
            "min_samples_rule": "smallest_group_size (edgeR large_n/min_prop relaxation)",
            "high_total_rescue": False,
            "reference": "filterByExpr framework, Chen et al. 2016 (edgeR), with CPM>=1 floor",
        },
        "fit": dict(FIT_DEFAULTS),
        "stats": dict(STATS_DEFAULTS),
        "classification": {"padj_threshold": ALPHA,
                           "lfc_threshold": LFC_THRESHOLD,
                           "lfc_basis": "shrunken_apeglm"},
        "shrinkage": SHRINKAGE_DEFAULT,
        "shrinkage_method": "apeglm (Zhu et al. 2019)" if SHRINKAGE_DEFAULT else None,
        "map_optimizer": "brent_bounded (xatol=1e-10, maxiter=500; grid_fit_alpha fallback)",
        "canonical_reduction_order": True,
        "fix_round": "F_C2: canonical gene/sample reduction order + noise-robust deterministic MAP",
        "p0_fix": "filterByExpr-framework filtering (CPM floor) + apeglm shrinkage; removes low-expression up-regulation noise",
        "legacy_profile": {"profile_id": LEGACY_PROFILE_ID,
                           "profile_version": LEGACY_PROFILE_VERSION,
                           "gene_filter": {"min_counts": MIN_COUNTS, "min_samples": MIN_SAMPLES},
                           "shrinkage": False,
                           "reproducible_via": "fit(..., legacy=True)"},
        "n_cpus": {"default": N_CPUS_DEFAULT, "max": N_CPUS_MAX},
    }
