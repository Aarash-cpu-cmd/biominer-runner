"""Paired/donor-blocked design support (2.4.0) and T21x-008 relabel invariance.

The pairing validation matrix follows the v2.4 design review: a sheet naming a
subject column declares ``~donor + condition``; broken pairings refuse loudly
rather than degrade silently. The relabel-invariance tests pin the T21x-008 fix:
the internal baseline is the semantic denominator, so respelling the labels of
the SAME experiment can never change the numbers.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

RUNNER_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RUNNER_DIR))

from bm_runner import de  # noqa: E402
from bm_runner import runner as R  # noqa: E402

PAIRED_SAMPLES = [f"S{i}" for i in range(8)]
# 4 donors x 2 conditions, donor order interleaved so row order is not the
# pairing structure.
PAIRED_SHEET = pd.DataFrame({
    "sample_id": PAIRED_SAMPLES,
    "condition": ["control", "treated"] * 4,
    "subject_id": ["d1", "d1", "d2", "d2", "d3", "d3", "d4", "d4"],
})


def make_paired_counts(n_genes: int = 200, effect: int = 20, seed: int = 7,
                       donor_shift: float = 30.0) -> pd.DataFrame:
    """Paired counts with a LARGE donor effect and a moderate condition effect.

    Donor baselines differ multiplicatively; the condition effect is a
    consistent fold change within each donor. This is the structure where
    unpaired analysis leaks donor variance into the residual.
    """
    rng = np.random.default_rng(seed)
    base = rng.negative_binomial(4, 0.3, size=(n_genes, 1)) + 8
    counts = np.repeat(base, len(PAIRED_SAMPLES), axis=1).astype("float64")
    donor_factor = {"d1": 1.0, "d2": 1.0 + donor_shift / 30.0,
                    "d3": 1.0 + donor_shift / 15.0, "d4": 1.0 + donor_shift / 10.0}
    donors = PAIRED_SHEET["subject_id"].tolist()
    for j, d in enumerate(donors):
        counts[:, j] = counts[:, j] * donor_factor[d]
    if effect:
        treated_cols = [j for j, c in enumerate(PAIRED_SHEET["condition"])
                        if c == "treated"]
        counts[:effect, treated_cols] = counts[:effect, treated_cols] * 4 + 15
    counts += rng.integers(0, 3, size=counts.shape)
    return pd.DataFrame(counts.astype("int64"),
                        index=[f"G{i:04d}" for i in range(n_genes)],
                        columns=PAIRED_SAMPLES)


def write_inputs(tmp: Path, counts: pd.DataFrame,
                 sheet: pd.DataFrame) -> tuple[Path, Path]:
    counts_path = tmp / "counts.tsv"
    sheet_path = tmp / "sheet.tsv"
    counts.to_csv(counts_path, sep="\t")
    sheet.to_csv(sheet_path, sep="\t", index=False)
    return counts_path, sheet_path


# ----------------------------------------------------------- validation ----

def test_donor_column_whitelist_detection():
    for name in ("donor", "subject_id", "patient_id", "replicate", "pair_id"):
        sheet = PAIRED_SHEET.rename(columns={"subject_id": name})
        design = R._check_design(sheet, "treated", "control")
        assert design["paired"] is True, name
        assert design["design"] == "~donor + condition"


def test_blank_donor_refused(tmp_path):
    sheet = PAIRED_SHEET.copy()
    sheet.loc[3, "subject_id"] = ""
    with pytest.raises(R.Refusal) as exc:
        R._check_design(sheet, "treated", "control")
    assert exc.value.code == "DESIGN_UNSUPPORTED"
    assert "blank" in exc.value.message


def test_confined_donor_refused(tmp_path):
    """A donor measured in only one condition is confounded — refuse."""
    sheet = PAIRED_SHEET.copy()
    # donor d4 only appears in control now
    sheet.loc[3, "condition"] = "control"
    sheet.loc[2, "condition"] = "control"
    # two treated samples became control; donor d2/d4 structure broken.
    # construct explicitly: drop the treated rows of one donor by relabeling
    sheet = PAIRED_SHEET.copy()
    mask = (sheet["subject_id"] == "d4") & (sheet["condition"] == "treated")
    sheet.loc[mask, "subject_id"] = "d5"  # d5 now exists only in treated
    with pytest.raises(R.Refusal) as exc:
        R._check_design(sheet, "treated", "control")
    assert exc.value.code == "DESIGN_UNSUPPORTED"
    assert "only one condition" in exc.value.message


def test_too_few_pairs_refused():
    sheet = PAIRED_SHEET.iloc[:4].copy()  # donors d1, d2 only = 2 pairs
    with pytest.raises(R.Refusal) as exc:
        R._check_design(sheet, "treated", "control")
    assert exc.value.code == "DESIGN_UNSUPPORTED"
    assert "at least" in exc.value.message


def test_unpaired_sheet_still_unpaired():
    sheet = PAIRED_SHEET.drop(columns=["subject_id"])
    design = R._check_design(sheet, "treated", "control")
    assert design["paired"] is False
    assert design["design"] == "~condition"
    assert design["donor_column"] is None


# -------------------------------------------------------------- execution --

def test_paired_run_provenance(tmp_path):
    counts = make_paired_counts()
    counts_path, sheet_path = write_inputs(tmp_path, counts, PAIRED_SHEET)
    prov = R.run(counts_path, sheet_path, "treated", "control", tmp_path / "out")
    assert prov["params"]["paired"] is True
    assert prov["params"]["design"] == "~donor + condition"
    assert prov["params"]["donor_column"] == "subject_id"
    assert prov["params"]["n_pairs"] == 4
    eff = prov["engine_params_effective"]
    assert eff["design"] == "~donor + condition"
    assert eff["n_donors"] == 4


def test_paired_fit_recovers_condition_effect():
    """With strong donor shifts the blocked design must still call the effect."""
    counts = make_paired_counts(effect=20)
    conditions = PAIRED_SHEET.set_index("sample_id")["condition"]
    donors = PAIRED_SHEET.set_index("sample_id")["subject_id"]
    res = de.fit(counts.T, conditions, "treated", "control",
                 n_cpus=1, donors=donors)
    table = res["table"]
    effect_genes = table.iloc[:20]
    # the majority of planted effect genes are significant and up
    sig_up = ((effect_genes["padj"] < 0.05) & (effect_genes["log2FoldChange"] > 0)).sum()
    assert sig_up >= 15, f"paired fit recovered only {sig_up}/20 planted effects"


# ------------------------------------------------- T21x-008 invariance -----

def _relabel_pair(tmp: Path, labels_a: tuple[str, str],
                  labels_b: tuple[str, str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run the SAME experiment under two label spellings; return both tables.

    labels_* are (denominator_spelling, numerator_spelling); the sample
    assignment is identical in both runs — only the strings differ.
    """
    samples = [f"S{i}" for i in range(6)]
    rng = np.random.default_rng(11)
    base = rng.negative_binomial(4, 0.3, size=(200, 1)) + 6
    arr = np.repeat(base, 6, axis=1) + rng.integers(0, 3, size=(200, 6))
    arr[:24, 3:] = arr[:24, 3:] * 5 + 20
    counts = pd.DataFrame(arr.astype("int64"),
                          index=[f"G{i:04d}" for i in range(200)], columns=samples)
    tables = []
    for tag, (den, num) in (("a", labels_a), ("b", labels_b)):
        sheet = pd.DataFrame({"sample_id": samples,
                              "condition": [den] * 3 + [num] * 3})
        (tmp / tag).mkdir(exist_ok=True)
        cpath, spath = write_inputs(tmp / tag, counts, sheet)
        R.run(cpath, spath, num, den, tmp / tag / "out")
        tables.append(pd.read_csv(tmp / tag / "out" / "de_table.tsv",
                                  sep="\t").set_index("gene"))
    return tables[0], tables[1]


def test_relabel_invariance_t21x008(tmp_path):
    """T21x-008: respelling labels must not change the numbers.

    The killer pair: (control, treated) — alphabetical order agrees with the
    semantic roles — vs (untreated, treated) — alphabetical order INVERTS the
    semantic baseline ('treated' < 'untreated'). Under the old alphabetical
    baseline these produced different fits (bench: 93 vs 179 significant).
    """
    ta, tb = _relabel_pair(tmp_path,
                           ("control", "treated"),
                           ("untreated", "treated"))
    for col in ("log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "baseMean"):
        a = ta[col].to_numpy(dtype="float64")
        b = tb[col].to_numpy(dtype="float64")
        both_nan = np.isnan(a) & np.isnan(b)
        np.testing.assert_allclose(
            a[~both_nan], b[~both_nan], rtol=0, atol=0,
            err_msg=f"column {col} differs under relabelling")
        assert both_nan.all() or (np.isnan(a) == np.isnan(b)).all()


def test_direction_contract_positive_means_up_in_numerator(tmp_path):
    counts = make_paired_counts(effect=20)
    # unpaired sheet variant of the same data for a quick direct check
    sheet = PAIRED_SHEET.drop(columns=["subject_id"])
    counts_path, sheet_path = write_inputs(tmp_path, counts, sheet)
    R.run(counts_path, sheet_path, "treated", "control", tmp_path / "out")
    table = pd.read_csv(tmp_path / "out" / "de_table.tsv", sep="\t").set_index("gene")
    # planted effect genes are UP in treated (the numerator) — must be positive
    assert (table.iloc[:20]["log2FoldChange"] > 0).sum() >= 15
