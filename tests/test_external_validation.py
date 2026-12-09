"""Tests for the external validation harness and anti-leakage guards."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.special import expit, logit

from ihd_solutions import external_validation as EV
from ihd_solutions.inflammation import (
    InflammatoryIntervention,
    SeparatedCascadeParameters,
    simulate_separated_cascade,
)
from ihd_solutions.validation import EXTERNAL


def test_leakage_guard_rejects_trials_already_in_anchors_and_provenance():
    for study_id, trial_id, url in (
        ("FOURIER", "NCT01764633", "https://pubmed.ncbi.nlm.nih.gov/28304224/"),
        ("GLAGOV", "GLAGOV", "https://example.org/glagov"),
        (
            "REVIVED-BCIS2",
            "NCT01920048",
            "https://jamanetwork.com/journals/jamacardiology/fullarticle/2810727",
        ),
        ("BioVAT-HF", "NCT04396899", "https://doi.org/10.1056/NEJMoa2513525"),
    ):
        audit = EV.check_data_leakage(
            [{"study_id": study_id, "trial_id": trial_id, "source_url": url}]
        )
        assert audit.passed is False
        assert study_id in audit.overlapping_studies
        with pytest.raises(ValueError, match="data leakage detected"):
            EV.assert_no_data_leakage(
                [{"study_id": study_id, "trial_id": trial_id, "source_url": url}]
            )


def test_leakage_guard_rejects_explicit_fitting_flag():
    with pytest.raises(ValueError, match="used_in_model_fitting"):
        EV.assert_no_data_leakage(
            [
                {
                    "study_id": "INDEPENDENT-STUDY",
                    "trial_id": "NCT99999999",
                    "source_url": "https://example.org/independent",
                    "used_in_model_fitting": True,
                }
            ]
        )


def test_leakage_guard_accepts_disjoint_held_out_studies():
    audit = EV.assert_no_data_leakage(
        [
            {
                "study_id": "INDEPENDENT-TRIAL-A",
                "trial_id": "NCT00000001",
                "source_url": "https://example.org/trial-a",
                "doi": "10.1000/independent.a",
            }
        ]
    )
    assert audit.passed is True
    assert audit.overlapping_studies == ()
    assert audit.n_development_tokens > 20


def test_probability_calibration_recovers_known_citl_and_slope():
    preds = np.array([0.08, 0.14, 0.22, 0.34, 0.45])
    trials = np.array([2000, 2000, 2000, 2000, 2000], dtype=float)
    true_alpha = 0.25
    true_beta = 0.80
    obs_probs = expit(true_alpha + true_beta * logit(preds))
    events = trials * obs_probs

    metrics = EV.evaluate_probability_calibration(events, trials, preds)
    assert metrics.calibration_slope == pytest.approx(true_beta, abs=1e-4)
    assert metrics.slope_ci_low < true_beta < metrics.slope_ci_high
    assert metrics.mae > 0.0
    assert metrics.brier_score > 0.0

    # Zero-shift, unit-slope synthetic target should yield CITL=0, slope=1, O/E=1.
    exact = EV.evaluate_probability_calibration(trials * preds, trials, preds)
    assert exact.calibration_in_the_large == pytest.approx(0.0, abs=1e-8)
    assert exact.calibration_slope == pytest.approx(1.0, abs=1e-8)
    assert exact.oe_ratio == pytest.approx(1.0, abs=1e-8)
    assert exact.rmse == pytest.approx(0.0, abs=1e-12)


def test_probability_calibration_handles_constant_predictions_gracefully():
    metrics = EV.evaluate_probability_calibration([20, 30], [100, 100], [0.25, 0.25])
    assert metrics.calibration_in_the_large == pytest.approx(0.0, abs=1e-6)
    assert metrics.calibration_slope is None
    assert metrics.slope_se is None


def test_probability_calibration_rejects_invalid_inputs():
    with pytest.raises(ValueError, match="observed_events"):
        EV.evaluate_probability_calibration([110], [100], [0.2])
    with pytest.raises(ValueError, match="strictly in"):
        EV.evaluate_probability_calibration([10], [100], [1.0])


def test_effect_calibration_recovers_exact_parameters_and_coverage():
    pred_hr = np.array([0.65, 0.75, 0.85, 0.90])
    obs_hr = np.array([0.65, 0.75, 0.85, 0.90])
    ci_low = obs_hr * 0.85
    ci_high = obs_hr * 1.15
    metrics = EV.evaluate_effect_calibration(obs_hr, ci_low, ci_high, pred_hr)
    assert metrics.citl_log_hr == pytest.approx(0.0, abs=1e-12)
    assert metrics.calibration_slope_log_hr == pytest.approx(1.0, abs=1e-9)
    assert metrics.within_95_ci_fraction == pytest.approx(1.0)
    assert metrics.cochran_q == pytest.approx(0.0, abs=1e-12)
    assert metrics.hr_rmse == pytest.approx(0.0, abs=1e-12)


def test_effect_calibration_rejects_non_bracketing_ci():
    with pytest.raises(ValueError, match="bracket"):
        EV.evaluate_effect_calibration([0.70], [0.75], [0.90], [0.72])


def test_ctt_predictor_is_monotone_in_ldl_reduction():
    low_drop = EV.predict_ctt_trial_record(
        control_events=200,
        control_n=1000,
        treated_events=170,
        treated_n=1000,
        followup_years=4.0,
        ldl_reduction_mmol_l=0.5,
    )
    high_drop = EV.predict_ctt_trial_record(
        control_events=200,
        control_n=1000,
        treated_events=130,
        treated_n=1000,
        followup_years=4.0,
        ldl_reduction_mmol_l=1.5,
    )
    assert high_drop["predicted_hr_ramped"] < low_drop["predicted_hr_ramped"]
    assert high_drop["predicted_treated_risk"] < low_drop["predicted_treated_risk"]
    assert high_drop["predicted_arr"] > low_drop["predicted_arr"]
    # First-year ramp attenuates benefit relative to un-ramped steady-state CTT HR.
    assert high_drop["predicted_hr_ramped"] > high_drop["predicted_hr_unramped"]


def test_validate_held_out_ctt_trials_end_to_end():
    synthetic_trials = pd.DataFrame(
        [
            {
                "study_id": "SYNTH-A",
                "trial_id": "NCT00000101",
                "source_url": "https://example.org/synth-a",
                "control_events": 250,
                "control_n": 1000,
                "treated_events": 195,
                "treated_n": 1000,
                "followup_years": 5.0,
                "ldl_reduction_mmol_l": 1.0,
                "observed_hr": 0.78,
                "ci_low": 0.68,
                "ci_high": 0.89,
            },
            {
                "study_id": "SYNTH-B",
                "trial_id": "NCT00000102",
                "source_url": "https://example.org/synth-b",
                "control_events": 180,
                "control_n": 1500,
                "treated_events": 122,
                "treated_n": 1500,
                "followup_years": 4.0,
                "ldl_reduction_mmol_l": 1.5,
                "observed_hr": 0.68,
                "ci_low": 0.58,
                "ci_high": 0.80,
            },
        ]
    )
    result = EV.validate_held_out_ctt_trials(synthetic_trials)
    assert result["leakage_audit"].passed is True
    assert result["evidence_claim"].claimed == EXTERNAL
    assert result["probability_calibration"].n_studies == 2
    assert result["effect_calibration"].n_studies == 2
    assert result["effect_calibration"].within_95_ci_fraction == pytest.approx(1.0)


def test_time_course_validation_recovers_exact_trajectory():
    params = SeparatedCascadeParameters()
    intervention = InflammatoryIntervention("statin_test", oxldl_reduction=0.5)
    sim = simulate_separated_cascade(
        intervention=intervention,
        params=params,
        days=60.0,
        step_days=0.25,
        start_at_equilibrium=True,
    )
    probe_days = np.array([0.0, 3.0, 7.0, 14.0, 28.0, 60.0])
    obs_values = np.interp(probe_days, sim["day"].to_numpy(), sim["hsCRP"].to_numpy()) * 2.0
    obs_frame = pd.DataFrame(
        {
            "study_id": "SYNTH-TC-1",
            "trial_id": "NCT00000201",
            "day": probe_days,
            "species": "hsCRP",
            "observed_value": obs_values,
            "source_url": "https://example.org/tc-1",
        }
    )
    result = EV.validate_held_out_time_course(obs_frame, intervention, params=params, days=60.0)
    metrics = result["time_course_calibration"]
    assert metrics.calibration_in_the_large == pytest.approx(0.0, abs=1e-9)
    assert metrics.calibration_slope == pytest.approx(1.0, abs=1e-9)
    assert metrics.rmse == pytest.approx(0.0, abs=1e-9)
    assert metrics.peak_day_error == pytest.approx(0.0)


def test_real_held_out_rct_trials_pass_leakage_and_ctt_calibration():
    result = EV.run_ctt_external_validation()
    core = result["core"]
    stress = result["with_stress_test"]
    assert core["leakage_audit"].passed is True
    assert stress["leakage_audit"].passed is True
    assert core["evidence_claim"].claimed == EXTERNAL
    assert core["evidence_claim"].can_support_efficacy is False

    prob = core["probability_calibration"]
    assert prob.n_studies == 6
    assert 0.85 <= prob.oe_ratio <= 1.15
    assert abs(prob.calibration_in_the_large) < 0.15
    assert 0.70 <= prob.calibration_slope <= 1.20
    assert prob.rmse < 0.02

    eff = core["effect_calibration"]
    assert eff.n_studies == 7
    assert abs(eff.citl_log_hr) < 0.10
    assert eff.within_95_ci_fraction >= 0.50

    # Including out-of-class CETP failure ACCELERATE degrades HR error and coverage.
    eff_all = stress["effect_calibration"]
    assert eff_all.n_studies == 8
    assert eff_all.hr_rmse > eff.hr_rmse
    assert eff_all.within_95_ci_fraction < eff.within_95_ci_fraction


def test_real_held_out_inflammation_time_course_runs_without_leakage():
    result = EV.run_inflammation_time_course_validation()
    assert result["leakage_audit"].passed is True
    aligned = result["aligned_benchmarks"]
    assert len(aligned) == 11
    metrics = result["time_course_calibration"]
    assert metrics.n_timepoints == 11
    assert np.isfinite(metrics.rmse)
    assert np.isfinite(metrics.calibration_in_the_large)


def test_external_validation_writer_and_cli(tmp_path, capsys):
    from ihd_solutions.cli import main

    summary = EV.write_external_validation_report(tmp_path / "ext")
    assert summary["artefacts"] == 4
    assert summary["leakage_passed"] is True
    assert summary["ctt_rung"] == EXTERNAL
    for name in (
        "tables/external_ctt_trials.csv",
        "tables/external_inflammation_timecourse.csv",
        "tables/external_validation_summary.csv",
        "external_validation_report.txt",
    ):
        assert (tmp_path / "ext" / name).is_file(), name

    assert main(["external-validate", "--output-dir", str(tmp_path / "cli_ext")]) == 0
    out = capsys.readouterr().out
    assert "EXTERNAL VALIDATION REPORT" in out
    assert "Observed / Expected" in out
