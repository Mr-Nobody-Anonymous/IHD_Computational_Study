"""Tests for the exhaustive solution search.

The load-bearing claims are negative: no regimen in the evidence space is a cure,
plaque reversal and remuscularisation never reach the bar, and randomised proof never
co-occurs with durable driver control or risk normalisation. A counterfactual uplift
is a specification, never evidence.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from ihd_solutions.catalog import validate_combination
from ihd_solutions.evidence import CreditMode
from ihd_solutions.solution_search import (
    CRITERIA,
    DEFAULT_POPULATION_EXCLUSIONS,
    DISCLAIMER,
    TAG,
    THRESHOLD,
    build_regimen_space,
    criterion_cooccurrence,
    distance_to_cure,
    population_best,
    restoration_lvef_equivalent,
    run_solution_study,
    score_regimen,
    search,
    summary_table,
    uplift_counterfactual,
)

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "solution_search"


@pytest.fixture(scope="module")
def space(catalog):
    return build_regimen_space(catalog, max_optional=1)


@pytest.fixture(scope="module")
def small_search(catalog, anchors, populations, days):
    return search(
        population_ids=("stable_ccs", "secondary_post_mi"),
        modes=(CreditMode.STRICT, CreditMode.SURROGATE),
        max_optional=1,
        catalog=catalog,
        anchors=anchors,
        populations=populations,
    )


# --------------------------------------------------------------------------
# Regimen space
# --------------------------------------------------------------------------


def test_space_includes_backbone_monotherapy_and_regenerative(space, catalog):
    ids = {regimen.therapy_ids for regimen in space}
    assert len(ids) == len(space), "duplicate regimens in the search space"
    assert ("aspirin_secondary_prevention", "statin_high_intensity") in ids
    assert ("statin_high_intensity",) in ids
    assert any(
        catalog[therapy_id].therapy_class.value == "REGENERATIVE"
        for regimen in space
        for therapy_id in regimen.therapy_ids
    )
    for regimen in space:
        validate_combination(catalog, regimen.therapy_ids)


def test_space_rejects_negative_budget(catalog):
    with pytest.raises(ValueError):
        build_regimen_space(catalog, max_optional=-1)


# --------------------------------------------------------------------------
# Scoring rules
# --------------------------------------------------------------------------


def test_combination_proof_is_zero_by_rule(catalog, anchors, population, days):
    combination = validate_combination(catalog, ("statin_high_intensity", "ezetimibe"))
    score = score_regimen(combination, catalog, anchors, population, days)
    assert score.scores["randomised_proof"] == 0.0
    assert "does not transfer" in score.proof_reason


def test_monotherapy_can_carry_proof(catalog, anchors, population, days):
    statin = validate_combination(catalog, ("statin_high_intensity",))
    score = score_regimen(statin, catalog, anchors, population, days)
    assert score.scores["randomised_proof"] == 1.0
    assert score.scores["durable_driver_control"] < THRESHOLD


def test_editing_supplies_durable_driver_control(catalog, anchors, population, days):
    editing = validate_combination(catalog, ("verve102_base_editing",))
    score = score_regimen(editing, catalog, anchors, population, days)
    assert score.scores["durable_driver_control"] == 1.0


def test_evidence_caps_are_never_exceeded(catalog, anchors, population, days):
    regimen = validate_combination(
        catalog,
        (
            "aspirin_secondary_prevention",
            "biovat_hf_patch",
            "ezetimibe",
            "statin_high_intensity",
            "verve102_base_editing",
        ),
    )
    score = score_regimen(regimen, catalog, anchors, population, days)
    assert score.scores["burden_reversal"] <= 0.60
    assert score.scores["myocardial_restoration"] <= 0.50
    assert 0.0 <= score.scores["risk_normalisation"] <= 1.0
    assert not score.is_cure


def test_regimen_score_rejects_missing_criteria():
    from ihd_solutions.solution_search import RegimenScore

    with pytest.raises(ValueError):
        RegimenScore(
            population_id="p",
            mode="strict",
            regimen="r",
            therapy_ids=("r",),
            n_components=1,
            baseline_risk=0.1,
            treated_risk=0.05,
            rrr=0.5,
            scores={"burden_reversal": 0.0},
            proof_reason="x",
        )


# --------------------------------------------------------------------------
# Exhaustive search and the upper bound
# --------------------------------------------------------------------------


def test_exhaustive_search_finds_no_cure_and_respects_caps(small_search):
    assert not small_search.empty
    assert small_search["is_cure"].sum() == 0
    assert small_search["criteria_met"].max() <= 2
    assert small_search["burden_reversal"].max() <= 0.60
    assert small_search["myocardial_restoration"].max() <= 0.50
    assert (small_search["burden_reversal"] < THRESHOLD).all()
    assert (small_search["myocardial_restoration"] < THRESHOLD).all()


def test_summary_and_population_best_are_consistent(small_search):
    summary = summary_table(small_search)
    assert set(summary["cures"]) == {0}
    assert summary["max_criteria_met"].max() == small_search["criteria_met"].max()
    best = population_best(small_search)
    assert len(best) == 4  # 2 populations x 2 modes
    assert (best["criteria_met"] == best["criteria_met"].max()).any()
    assert best["is_cure"].eq(False).all()
    assert (best["status"] == TAG).all()


def test_never_satisfied_criteria_and_incompatible_pairs(small_search):
    matrix = criterion_cooccurrence(small_search)
    assert len(matrix) == len(CRITERIA) ** 2
    for criterion in ("burden_reversal", "myocardial_restoration"):
        rows = matrix.loc[matrix["criterion_a"] == criterion]
        assert not rows["a_ever_satisfied"].any()
    incompatible = matrix.loc[matrix["incompatible"].fillna(False)]
    pairs = set(zip(incompatible["criterion_a"], incompatible["criterion_b"], strict=True))
    for left, right in pairs:
        assert (right, left) in pairs
    assert ("durable_driver_control", "randomised_proof") in pairs
    # Risk normalisation may be unreachable at this tiny two-agent budget; when it is
    # reachable, proof is still structurally incompatible with it.
    if matrix.loc[matrix["criterion_a"] == "risk_normalisation", "a_ever_satisfied"].iloc[0]:
        assert ("risk_normalisation", "randomised_proof") in pairs


def test_distance_to_cure_measures_the_gap(small_search):
    distance = distance_to_cure(small_search)
    distance = distance[distance["mode"] == "strict"].set_index("criterion")
    assert not bool(distance.loc["burden_reversal", "attainable_in_this_evidence_space"])
    assert distance.loc["myocardial_restoration", "shortfall"] == pytest.approx(0.30)
    assert distance.loc["burden_reversal", "shortfall"] == pytest.approx(0.20)
    assert distance.loc["durable_driver_control", "best_score_in_search"] >= THRESHOLD


# --------------------------------------------------------------------------
# Counterfactual specification (never evidence)
# --------------------------------------------------------------------------


def _two_best_rows() -> pd.DataFrame:
    rows = []
    for population_id, risk, proof, met in (
        ("with_risk", 0.95, 0.0, 2),
        ("without_risk", 0.50, 0.0, 1),
    ):
        rows.append(
            {
                "population_id": population_id,
                "mode": "strict",
                "regimen": "test regimen",
                "criteria_met": met,
                "durable_driver_control": 1.0,
                "burden_reversal": 0.60,
                "myocardial_restoration": 0.50,
                "risk_normalisation": risk,
                "randomised_proof": proof,
            }
        )
    return pd.DataFrame(rows)


def test_no_single_uplift_closes_the_gap_and_all_three_can():
    uplift = uplift_counterfactual(_two_best_rows()).set_index("population_id")
    for column in (
        "criteria_if_burden_fixed",
        "criteria_if_restoration_fixed",
        "criteria_if_proof_granted",
    ):
        assert uplift.loc["with_risk", column] == 3
    assert uplift.loc["with_risk", "criteria_if_all_three"] == 5
    assert uplift.loc["without_risk", "criteria_if_all_three"] == 4


def test_restoration_lvef_equivalent_is_labelled_scaling():
    payload = restoration_lvef_equivalent(0.8)
    assert payload["implied_lvef_points"] == pytest.approx(6.24)
    assert payload["additional_lvef_points"] == pytest.approx(2.34)
    assert payload["multiple_of_anchor"] == pytest.approx(1.60)


# --------------------------------------------------------------------------
# Study writer and CLI
# --------------------------------------------------------------------------


def test_run_study_writes_tagged_artefacts(tmp_path):
    summary = run_solution_study(
        tmp_path,
        population_ids=("stable_ccs",),
        modes=(CreditMode.STRICT,),
        max_optional=0,
        include_full_scores=True,
    )
    assert summary["cures"] == 0
    assert summary["max_criteria_met"] <= 2
    assert (tmp_path / "DISCLAIMER.txt").read_text().startswith("SOLUTION-SEARCH SCENARIO")
    assert (tmp_path / "reports" / "solution_report.txt").is_file()
    payload = json.loads((tmp_path / "reports" / "solution_summary.json").read_text())
    assert payload["status"] == TAG
    assert payload["search"]["cures"] == 0
    assert payload["search"]["max_criteria_met"] <= 2
    assert set(payload["distance"]) == set(CRITERIA)
    for path in sorted((tmp_path / "tables").glob("*.csv")):
        frame = pd.read_csv(path)
        assert (frame["status"] == TAG).all(), path.name
    report = (tmp_path / "reports" / "solution_report.txt").read_text()
    assert "no regimen in this evidence space is a cure" in report
    assert "never satisfied" in report


def test_default_exclusions_keep_non_cohorts_out(catalog, anchors, populations, days):
    frame = search(
        modes=(CreditMode.STRICT,),
        max_optional=0,
        catalog=catalog,
        anchors=anchors,
        populations=populations,
    )
    assert not set(DEFAULT_POPULATION_EXCLUSIONS) & set(frame["population_id"])
    assert frame["population_id"].nunique() == len(populations) - len(DEFAULT_POPULATION_EXCLUSIONS)


def test_cli_solve_runs_and_refuses_a_cure(tmp_path, capsys):
    from ihd_solutions.cli import main

    code = main(
        [
            "solve",
            "--output-dir",
            str(tmp_path),
            "--populations",
            "stable_ccs",
            "--modes",
            "strict",
            "--max-optional",
            "0",
        ]
    )
    assert code == 0
    output = capsys.readouterr().out
    assert "Maximum criteria met anywhere in the search" in output
    assert "Cures (all five criteria): 0" in output
    assert (tmp_path / "reports" / "solution_report.txt").is_file()


# --------------------------------------------------------------------------
# Guards and defensive branches
# --------------------------------------------------------------------------


def test_private_risk_score_returns_zero_when_baseline_is_at_reference():
    from ihd_solutions.solution_search import _risk_score

    assert _risk_score(0.005, 0.0198, 0.0198) == 0.0
    assert _risk_score(0.0, 0.05, 0.0198) == 1.0


def test_regimen_score_rejects_bad_component_count_and_risk():
    from ihd_solutions.solution_search import RegimenScore

    scores = dict.fromkeys(CRITERIA, 0.0)
    with pytest.raises(ValueError, match="at least one component"):
        RegimenScore("p", "strict", "r", ("r",), 0, 0.1, 0.05, 0.5, scores, "x")
    with pytest.raises(ValueError, match="fractions"):
        RegimenScore("p", "strict", "r", ("r",), 1, 1.5, 0.05, 0.5, scores, "x")


def test_search_rejects_unknown_populations_and_empty_modes(catalog, anchors):
    with pytest.raises(ValueError, match="unknown populations"):
        search(population_ids=("nope",), catalog=catalog, anchors=anchors)
    with pytest.raises(ValueError, match="at least one credit mode"):
        search(population_ids=("stable_ccs",), modes=(), catalog=catalog, anchors=anchors)


def test_search_max_components_filters_the_space(catalog, anchors, populations):
    frame = search(
        population_ids=("stable_ccs",),
        modes=(CreditMode.STRICT,),
        max_optional=1,
        max_components=1,
        catalog=catalog,
        anchors=anchors,
        populations=populations,
    )
    assert frame["n_components"].max() == 1


def test_empty_frames_are_rejected():
    empty = pd.DataFrame()
    for function in (
        summary_table,
        population_best,
        criterion_cooccurrence,
        distance_to_cure,
        uplift_counterfactual,
    ):
        with pytest.raises(ValueError, match="empty"):
            function(empty)


# --------------------------------------------------------------------------
# Committed results (skipped until generated)
# --------------------------------------------------------------------------


@pytest.mark.skipif(
    not (RESULTS / "tables" / "search_summary.csv").exists(),
    reason="solution-search outputs not generated; run `python run_solutions.py solve`",
)
def test_committed_solution_search_declares_no_cure():
    summary = pd.read_csv(RESULTS / "tables" / "search_summary.csv")
    assert summary["cures"].eq(0).all()
    assert summary["max_criteria_met"].le(2).all()
    assert summary["max_burden_reversal"].le(0.60).all()
    assert summary["max_myocardial_restoration"].le(0.50).all()
    assert summary["status"].eq(TAG).all()

    distance = pd.read_csv(RESULTS / "tables" / "distance_to_cure.csv")
    assert distance["status"].eq(TAG).all()
    assert not distance.loc[
        distance["criterion"].isin(["burden_reversal", "myocardial_restoration"]),
        "attainable_in_this_evidence_space",
    ].any()

    report = (RESULTS / "reports" / "solution_report.txt").read_text()
    assert DISCLAIMER.split(".")[0] in report
    assert "no regimen in this evidence space is a cure" in report
    assert "Cures (all five criteria): 0" in report
