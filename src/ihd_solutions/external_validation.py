"""External validation on held-out published datasets without data leakage.

Implements TRIPOD+AI (Collins et al. 2024, BMJ 385:e078378) external validation
diagnostics for models in ``ihd_solutions``:

1. **Data-leakage guard** (``check_data_leakage`` / ``assert_no_data_leakage``):
   verifies that every held-out study identifier, trial ID, and source reference is
   disjoint from all anchors, imaging calibration points, and parameter provenance
   sources already used inside this repository.
2. **Calibration-in-the-large (CITL)** and **calibration slope** (with 95% CIs):
   - Logistic/binomial recalibration for cumulative-incidence predictions.
   - Inverse-variance weighted log-HR recalibration for trial hazard-ratio transport.
   - Weighted linear recalibration for serial inflammatory biomarker time courses.
3. **Prediction error**: RMSE, MAE, weighted RMSE/MAE, Brier score, O/E ratio,
   MAPE, and 95% confidence-interval coverage.

Nothing here re-fits model parameters on the held-out set, and no result claims
interventional efficacy.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, logit

from ihd_solutions.evidence import DEFAULT_DATA_DIR, load_anchors
from ihd_solutions.inflammation import (
    UNTREATED,
    InflammatoryIntervention,
    SeparatedCascadeParameters,
    evaluate_time_course_trajectory,
    simulate_separated_cascade,
)
from ihd_solutions.provenance import REGISTRY
from ihd_solutions.regression import NONCALCIFIED_POINTS, PAV_POINTS
from ihd_solutions.revival import CORRECTIONS
from ihd_solutions.risk import DEFAULT_RISK_PARAMETERS, RiskParameters, per_unit_relative_risk
from ihd_solutions.roadmap import load_validation_inventory
from ihd_solutions.units import Z_95, require_positive, trapz_cumulative
from ihd_solutions.validation import CONVERGENCE, EXTERNAL, EvidenceClaim

#: Numerical clamp for probabilities before logit transformation.
PROBABILITY_CLIP_EPSILON = 1e-9

#: Minimum standard deviation of logit predictions needed to estimate a slope.
MIN_LOGIT_SPREAD = 1e-6


def _normalize_token(text: object) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(text or "").strip().lower())


def _extract_identifiers(text: str) -> set[str]:
    lowered = text.lower()
    tokens: set[str] = set()
    for pattern in (
        r"nct\d{8}",
        r"10\.\d{4,9}/[-._;()/:a-z0-9]+",
        r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)",
        r"pmc\d+",
    ):
        for match in re.findall(pattern, lowered):
            cleaned = _normalize_token(match)
            if cleaned:
                tokens.add(cleaned)
    return tokens


@dataclass(frozen=True)
class LeakageAudit:
    """Result of checking held-out studies against all development sources."""

    passed: bool
    n_studies_checked: int
    n_development_tokens: int
    overlapping_studies: tuple[str, ...]
    overlap_reasons: tuple[str, ...]


def development_source_register() -> dict[str, set[str]]:
    """Collect normalized study names, IDs, DOIs, and URLs used in model development."""
    exact_names: set[str] = set()
    external_ids: set[str] = set()
    urls: set[str] = set()

    anchors = load_anchors()
    for anchor in anchors.values():
        exact_names.add(_normalize_token(anchor.anchor_id))
        if anchor.source_url:
            urls.add(anchor.source_url.strip().lower().rstrip("/"))
            external_ids |= _extract_identifiers(anchor.source_url)
        external_ids |= _extract_identifiers(anchor.notes)

    for key, record in REGISTRY.items():
        if record.supports in {"efficacy", "mechanism", "refutation", "ceiling"}:
            text = f"{record.source} {record.note}"
            external_ids |= _extract_identifiers(text)
            for trial_hint in (
                "CTT",
                "BioVAT-HF",
                "VERVE-102",
                "Heart-2",
                "REVIVED-BCIS2",
                "AATS LB8",
                "STICH",
                "ZEUS",
                "CORALreef",
                "CATO",
                "Vrtovec",
            ):
                if trial_hint.lower() in text.lower():
                    exact_names.add(_normalize_token(trial_hint))
            _ = key

    for point in PAV_POINTS:
        exact_names.add(_normalize_token(point.trial))
        exact_names.add(_normalize_token(point.trial.split("-")[0]))
    if NONCALCIFIED_POINTS:
        exact_names.add(_normalize_token("FLOWPROMOTE"))

    for correction in CORRECTIONS:
        external_ids |= _extract_identifiers(f"{correction.source} {correction.finding}")
        for hint in ("REVIVED-BCIS2", "AATS LB8", "STICH", "BioVAT-HF", "Kim"):
            if hint.lower() in f"{correction.source} {correction.finding}".lower():
                exact_names.add(_normalize_token(hint))

    inventory = load_validation_inventory()
    for row in inventory.to_dict(orient="records"):
        if "already inform" in row["overlap_with_current_model"].lower():
            exact_names.add(_normalize_token(row["dataset_id"]))
            exact_names.add(_normalize_token(row["trial_id"]))
            urls.add(row["source_url"].strip().lower().rstrip("/"))
            external_ids |= _extract_identifiers(row["source_url"])

    exact_names.discard("")
    external_ids.discard("")
    urls.discard("")
    return {"exact_names": exact_names, "external_ids": external_ids, "urls": urls}


def check_data_leakage(
    records: pd.DataFrame | list[dict[str, object]],
    *,
    study_col: str = "study_id",
    trial_id_col: str = "trial_id",
    source_col: str = "source_url",
    doi_col: str = "doi",
) -> LeakageAudit:
    """Check whether any held-out record overlaps with existing development data."""
    frame = pd.DataFrame(records) if not isinstance(records, pd.DataFrame) else records
    register = development_source_register()
    overlapping: list[str] = []
    reasons: list[str] = []

    for idx, row in enumerate(frame.to_dict(orient="records")):
        label = str(row.get(study_col) or f"row_{idx}").strip()
        hits: list[str] = []

        if row.get("used_in_model_fitting") is True or str(
            row.get("used_in_model_fitting", "")
        ).strip().lower() in {"true", "1", "yes"}:
            hits.append("flagged used_in_model_fitting=True")

        for col in (study_col, trial_id_col):
            token = _normalize_token(row.get(col, ""))
            if token and (token in register["exact_names"] or token in register["external_ids"]):
                hits.append(f"{col}={row.get(col)!r} matches development register")

        url = str(row.get(source_col) or "").strip().lower().rstrip("/")
        if url and url in register["urls"]:
            hits.append(f"{source_col} matches development URL")

        combined_meta = " ".join(
            str(row.get(col) or "") for col in (study_col, trial_id_col, source_col, doi_col)
        )
        matched_ids = _extract_identifiers(combined_meta) & register["external_ids"]
        if matched_ids:
            hits.append(f"identifier overlap {sorted(matched_ids)}")

        if hits:
            overlapping.append(label)
            reasons.append(f"{label}: {'; '.join(hits)}")

    total_tokens = (
        len(register["exact_names"]) + len(register["external_ids"]) + len(register["urls"])
    )
    return LeakageAudit(
        passed=len(overlapping) == 0,
        n_studies_checked=len(frame),
        n_development_tokens=total_tokens,
        overlapping_studies=tuple(overlapping),
        overlap_reasons=tuple(reasons),
    )


def assert_no_data_leakage(
    records: pd.DataFrame | list[dict[str, object]], **kwargs: str
) -> LeakageAudit:
    """Fail loudly if any held-out dataset overlaps with development/calibration data."""
    audit = check_data_leakage(records, **kwargs)
    if not audit.passed:
        raise ValueError("data leakage detected: " + " | ".join(audit.overlap_reasons))
    return audit


# =============================================================================
# Calibration & prediction-error metrics
# =============================================================================


@dataclass(frozen=True)
class ProbabilityCalibrationMetrics:
    """External calibration and error metrics for binary/cumulative event risks."""

    n_studies: int
    total_participants: int
    total_observed_events: float
    total_expected_events: float
    oe_ratio: float
    oe_ci_low: float
    oe_ci_high: float
    calibration_in_the_large: float
    citl_se: float
    citl_ci_low: float
    citl_ci_high: float
    calibration_slope: float | None
    slope_se: float | None
    slope_ci_low: float | None
    slope_ci_high: float | None
    mae: float
    rmse: float
    weighted_mae: float
    weighted_rmse: float
    brier_score: float


@dataclass(frozen=True)
class EffectCalibrationMetrics:
    """External calibration and error metrics for trial-level hazard ratios."""

    n_studies: int
    citl_log_hr: float
    citl_se: float
    citl_ci_low: float
    citl_ci_high: float
    observed_to_predicted_hr_ratio: float
    calibration_slope_log_hr: float | None
    slope_se: float | None
    slope_ci_low: float | None
    slope_ci_high: float | None
    log_hr_mae: float
    log_hr_rmse: float
    weighted_log_hr_rmse: float
    hr_mae: float
    hr_rmse: float
    rrr_mae_pp: float
    rrr_rmse_pp: float
    within_95_ci_fraction: float
    cochran_q: float


@dataclass(frozen=True)
class TimeCourseCalibrationMetrics:
    """External calibration and error metrics for serial biomarker trajectories."""

    n_timepoints: int
    species: str
    calibration_in_the_large: float
    citl_se: float
    citl_ci_low: float
    citl_ci_high: float
    calibration_slope: float | None
    slope_se: float | None
    slope_ci_low: float | None
    slope_ci_high: float | None
    mae: float
    rmse: float
    mape_pct: float
    max_abs_error: float
    r_squared: float
    peak_day_observed: float
    peak_day_predicted: float
    peak_day_error: float


def _fit_binomial_citl(
    events: np.ndarray, trials: np.ndarray, lp: np.ndarray
) -> tuple[float, float]:
    """Exact binomial MLE for alpha in logit(p) = alpha + lp (slope fixed at 1)."""
    alpha = 0.0
    for _ in range(50):
        p = expit(alpha + lp)
        score = float(np.sum(events - trials * p))
        info = float(np.sum(trials * p * (1.0 - p)))
        if info <= 1e-15:
            break
        step = score / info
        alpha += step
        if abs(step) < 1e-11:
            break
    p = expit(alpha + lp)
    info = float(np.sum(trials * p * (1.0 - p)))
    se = 1.0 / math.sqrt(info) if info > 1e-15 else float("nan")
    return float(alpha), float(se)


def _fit_binomial_slope(
    events: np.ndarray, trials: np.ndarray, lp: np.ndarray
) -> tuple[float | None, float | None]:
    """Exact binomial MLE for (alpha_free, beta) in logit(p) = alpha_free + beta * lp."""
    if lp.size < 2 or float(np.std(lp)) < MIN_LOGIT_SPREAD:
        return None, None
    alpha, beta = 0.0, 1.0
    for _ in range(60):
        eta = alpha + beta * lp
        p = expit(eta)
        w = trials * p * (1.0 - p)
        resid = events - trials * p
        g0 = float(np.sum(resid))
        g1 = float(np.sum(resid * lp))
        i00 = float(np.sum(w))
        i01 = float(np.sum(w * lp))
        i11 = float(np.sum(w * lp * lp))
        det = i00 * i11 - i01 * i01
        if det <= 1e-15:
            return None, None
        step_alpha = (i11 * g0 - i01 * g1) / det
        step_beta = (-i01 * g0 + i00 * g1) / det
        alpha += step_alpha
        beta += step_beta
        if abs(step_alpha) < 1e-10 and abs(step_beta) < 1e-10:
            break
    p = expit(alpha + beta * lp)
    w = trials * p * (1.0 - p)
    i00 = float(np.sum(w))
    i01 = float(np.sum(w * lp))
    i11 = float(np.sum(w * lp * lp))
    det = i00 * i11 - i01 * i01
    if det <= 1e-15:
        return None, None
    se_beta = math.sqrt(i00 / det)
    return float(beta), float(se_beta)


def evaluate_probability_calibration(
    observed_events: np.ndarray | list[float],
    sample_sizes: np.ndarray | list[float],
    predicted_probs: np.ndarray | list[float],
) -> ProbabilityCalibrationMetrics:
    """Compute CITL, calibration slope, O/E ratio, and prediction errors for event risks."""
    events = np.asarray(observed_events, dtype=float)
    trials = np.asarray(sample_sizes, dtype=float)
    preds = np.asarray(predicted_probs, dtype=float)
    if events.ndim != 1 or trials.ndim != 1 or preds.ndim != 1:
        raise ValueError("inputs must be 1D arrays")
    if not (events.size == trials.size == preds.size) or events.size == 0:
        raise ValueError("inputs must be non-empty arrays of equal length")
    if not (np.isfinite(events).all() and np.isfinite(trials).all() and np.isfinite(preds).all()):
        raise ValueError("inputs contain non-finite values")
    if np.any(trials <= 0) or np.any(events < 0) or np.any(events > trials):
        raise ValueError("require 0 <= observed_events <= sample_sizes and sample_sizes > 0")
    if np.any(preds <= 0.0) or np.any(preds >= 1.0):
        raise ValueError("predicted_probs must lie strictly in (0, 1)")

    clipped = np.clip(preds, PROBABILITY_CLIP_EPSILON, 1.0 - PROBABILITY_CLIP_EPSILON)
    lp = np.asarray(logit(clipped), dtype=float)
    obs_p = events / trials

    total_obs = float(np.sum(events))
    total_exp = float(np.sum(trials * preds))
    total_n = int(round(float(np.sum(trials))))
    oe_ratio = total_obs / total_exp if total_exp > 0 else float("nan")
    if total_obs > 0 and oe_ratio > 0:
        se_log_oe = 1.0 / math.sqrt(total_obs)
        oe_low = oe_ratio * math.exp(-Z_95 * se_log_oe)
        oe_high = oe_ratio * math.exp(Z_95 * se_log_oe)
    else:
        oe_low = float("nan")
        oe_high = float("nan")

    citl, citl_se = _fit_binomial_citl(events, trials, lp)
    citl_low = citl - Z_95 * citl_se if math.isfinite(citl_se) else float("nan")
    citl_high = citl + Z_95 * citl_se if math.isfinite(citl_se) else float("nan")

    slope, slope_se = _fit_binomial_slope(events, trials, lp)
    slope_low = slope - Z_95 * slope_se if slope is not None and slope_se is not None else None
    slope_high = slope + Z_95 * slope_se if slope is not None and slope_se is not None else None

    diff = obs_p - preds
    brier = float(
        np.sum(events * (1.0 - preds) ** 2 + (trials - events) * (preds**2)) / np.sum(trials)
    )
    return ProbabilityCalibrationMetrics(
        n_studies=int(events.size),
        total_participants=total_n,
        total_observed_events=total_obs,
        total_expected_events=total_exp,
        oe_ratio=float(oe_ratio),
        oe_ci_low=float(oe_low),
        oe_ci_high=float(oe_high),
        calibration_in_the_large=citl,
        citl_se=citl_se,
        citl_ci_low=citl_low,
        citl_ci_high=citl_high,
        calibration_slope=slope,
        slope_se=slope_se,
        slope_ci_low=slope_low,
        slope_ci_high=slope_high,
        mae=float(np.mean(np.abs(diff))),
        rmse=float(np.sqrt(np.mean(diff**2))),
        weighted_mae=float(np.sum(trials * np.abs(diff)) / np.sum(trials)),
        weighted_rmse=float(np.sqrt(np.sum(trials * (diff**2)) / np.sum(trials))),
        brier_score=brier,
    )


def _weighted_linear_regression(
    x: np.ndarray, y: np.ndarray, w: np.ndarray
) -> tuple[float | None, float | None, float | None]:
    """Weighted least squares y = a + b*x, returning (b, se_b, r_squared)."""
    if x.size < 2 or float(np.std(x)) < MIN_LOGIT_SPREAD:
        return None, None, None
    w_sum = float(np.sum(w))
    x_bar = float(np.sum(w * x) / w_sum)
    y_bar = float(np.sum(w * y) / w_sum)
    sxx = float(np.sum(w * (x - x_bar) ** 2))
    if sxx <= 1e-15:
        return None, None, None
    sxy = float(np.sum(w * (x - x_bar) * (y - y_bar)))
    slope = sxy / sxx
    intercept = y_bar - slope * x_bar
    resid = y - (intercept + slope * x)
    if x.size > 2:
        sigma2 = float(np.sum(w * resid**2) / (x.size - 2))
        se_slope = math.sqrt(max(sigma2, 0.0) / sxx)
    else:
        se_slope = None
    sst = float(np.sum(w * (y - y_bar) ** 2))
    sse = float(np.sum(w * resid**2))
    r2 = 1.0 - sse / sst if sst > 1e-15 else 1.0
    return float(slope), (float(se_slope) if se_slope is not None else None), float(r2)


def evaluate_effect_calibration(
    observed_hr: np.ndarray | list[float],
    ci_low: np.ndarray | list[float],
    ci_high: np.ndarray | list[float],
    predicted_hr: np.ndarray | list[float],
) -> EffectCalibrationMetrics:
    """Compute CITL, calibration slope, and error on trial-level hazard ratios."""
    obs = np.asarray(observed_hr, dtype=float)
    low = np.asarray(ci_low, dtype=float)
    high = np.asarray(ci_high, dtype=float)
    pred = np.asarray(predicted_hr, dtype=float)
    if not (obs.ndim == low.ndim == high.ndim == pred.ndim == 1):
        raise ValueError("inputs must be 1D arrays")
    if not (obs.size == low.size == high.size == pred.size) or obs.size == 0:
        raise ValueError("inputs must be non-empty arrays of equal length")
    if np.any(obs <= 0) or np.any(low <= 0) or np.any(high <= low) or np.any(pred <= 0):
        raise ValueError(
            "hazard ratios and CI bounds must be strictly positive with ci_high > ci_low"
        )
    if np.any((obs < low) | (obs > high)):
        raise ValueError("confidence intervals must bracket observed_hr")

    y = np.log(obs)
    x = np.log(pred)
    sigma = (np.log(high) - np.log(low)) / (2.0 * Z_95)
    w = 1.0 / (sigma**2)
    w_sum = float(np.sum(w))

    citl = float(np.sum(w * (y - x)) / w_sum)
    citl_se = 1.0 / math.sqrt(w_sum)
    citl_low = citl - Z_95 * citl_se
    citl_high = citl + Z_95 * citl_se

    slope, slope_se, _ = _weighted_linear_regression(x, y, w)
    if slope_se is not None and slope is not None:
        slope_low = slope - Z_95 * slope_se
        slope_high = slope + Z_95 * slope_se
    else:
        slope_low = None
        slope_high = None

    log_err = y - x
    hr_err = obs - pred
    rrr_obs_pp = 100.0 * (1.0 - obs)
    rrr_pred_pp = 100.0 * (1.0 - pred)
    rrr_err = rrr_obs_pp - rrr_pred_pp
    covered = (pred >= low) & (pred <= high)
    return EffectCalibrationMetrics(
        n_studies=int(obs.size),
        citl_log_hr=citl,
        citl_se=citl_se,
        citl_ci_low=citl_low,
        citl_ci_high=citl_high,
        observed_to_predicted_hr_ratio=math.exp(citl),
        calibration_slope_log_hr=slope,
        slope_se=slope_se,
        slope_ci_low=slope_low,
        slope_ci_high=slope_high,
        log_hr_mae=float(np.mean(np.abs(log_err))),
        log_hr_rmse=float(np.sqrt(np.mean(log_err**2))),
        weighted_log_hr_rmse=float(np.sqrt(np.sum(w * (log_err**2)) / w_sum)),
        hr_mae=float(np.mean(np.abs(hr_err))),
        hr_rmse=float(np.sqrt(np.mean(hr_err**2))),
        rrr_mae_pp=float(np.mean(np.abs(rrr_err))),
        rrr_rmse_pp=float(np.sqrt(np.mean(rrr_err**2))),
        within_95_ci_fraction=float(np.mean(covered)),
        cochran_q=float(np.sum(w * (log_err**2))),
    )


def evaluate_time_course_calibration(
    aligned_frame: pd.DataFrame,
    *,
    weights: np.ndarray | list[float] | None = None,
) -> TimeCourseCalibrationMetrics:
    """Compute CITL, calibration slope, and prediction error on an aligned time course."""
    for col in ("day", "species", "observed", "predicted"):
        if col not in aligned_frame.columns:
            raise ValueError(f"aligned_frame missing column {col!r}")
    if len(aligned_frame) < 2:
        raise ValueError("time-course validation requires at least 2 time points")

    days = aligned_frame["day"].to_numpy(dtype=float)
    obs = aligned_frame["observed"].to_numpy(dtype=float)
    pred = aligned_frame["predicted"].to_numpy(dtype=float)
    species = str(aligned_frame["species"].iloc[0])

    if weights is None:
        w = np.ones_like(obs, dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
        if w.shape != obs.shape or np.any(w <= 0):
            raise ValueError("weights must match observed shape and be strictly positive")

    resid = obs - pred
    w_sum = float(np.sum(w))
    citl = float(np.sum(w * resid) / w_sum)
    citl_var = float(np.sum(w * (resid - citl) ** 2) / (w_sum * max(obs.size - 1, 1)))
    citl_se = math.sqrt(max(citl_var, 0.0))
    citl_low = citl - Z_95 * citl_se
    citl_high = citl + Z_95 * citl_se

    slope, slope_se, r2 = _weighted_linear_regression(pred, obs, w)
    slope_low = slope - Z_95 * slope_se if slope is not None and slope_se is not None else None
    slope_high = slope + Z_95 * slope_se if slope is not None and slope_se is not None else None

    nonzero = np.abs(obs) > 1e-12
    mape_pct = (
        float(100.0 * np.mean(np.abs(resid[nonzero]) / np.abs(obs[nonzero])))
        if np.any(nonzero)
        else float("nan")
    )
    ss_tot = float(np.sum((obs - np.mean(obs)) ** 2))
    r2_direct = 1.0 - float(np.sum(resid**2)) / ss_tot if ss_tot > 1e-15 else (r2 or 1.0)
    peak_obs_day = float(days[int(np.argmax(obs))])
    peak_pred_day = float(days[int(np.argmax(pred))])

    return TimeCourseCalibrationMetrics(
        n_timepoints=int(obs.size),
        species=species,
        calibration_in_the_large=citl,
        citl_se=citl_se,
        citl_ci_low=citl_low,
        citl_ci_high=citl_high,
        calibration_slope=slope,
        slope_se=slope_se,
        slope_ci_low=slope_low,
        slope_ci_high=slope_high,
        mae=float(np.mean(np.abs(resid))),
        rmse=float(np.sqrt(np.mean(resid**2))),
        mape_pct=mape_pct,
        max_abs_error=float(np.max(np.abs(resid))),
        r_squared=float(r2_direct),
        peak_day_observed=peak_obs_day,
        peak_day_predicted=peak_pred_day,
        peak_day_error=abs(peak_obs_day - peak_pred_day),
    )


# =============================================================================
# Frozen CTT transport predictor (zero fitting on held-out trials)
# =============================================================================


def predict_ctt_trial_record(
    *,
    control_events: float,
    control_n: int,
    treated_events: float,
    treated_n: int,
    followup_years: float,
    ldl_reduction_mmol_l: float,
    params: RiskParameters = DEFAULT_RISK_PARAMETERS,
) -> dict[str, float]:
    """Predict treated-arm cumulative incidence and effective HR from frozen CTT parameters.

    Uses ``CTT_RR_PER_MMOL_L`` from ``provenance.REGISTRY`` and ``per_unit_relative_risk``
    from ``risk.py`` without re-fitting any constant.
    """
    require_positive("control_n", control_n)
    require_positive("treated_n", treated_n)
    require_positive("followup_years", followup_years)
    if ldl_reduction_mmol_l < 0.0:
        raise ValueError("ldl_reduction_mmol_l must be non-negative")
    if not (0.0 < control_events < control_n):
        raise ValueError("control_events must lie strictly inside (0, control_n)")
    if not (0.0 <= treated_events <= treated_n):
        raise ValueError("treated_events must lie inside [0, treated_n]")

    ctt_rr = float(REGISTRY["CTT_RR_PER_MMOL_L"].value)
    p_ctrl = float(control_events) / float(control_n)
    p_trt_obs = float(treated_events) / float(treated_n)
    h0 = -math.log1p(-p_ctrl) / float(followup_years)

    years_grid = np.linspace(
        0.0, float(followup_years), max(20, int(round(followup_years * 24)) + 1)
    )
    rr_curve = per_unit_relative_risk(ldl_reduction_mmol_l, ctt_rr, years_grid, params=params)
    cum_hazard_trt = float(trapz_cumulative(h0 * rr_curve, years_grid)[-1])
    p_trt_pred = float(-math.expm1(-cum_hazard_trt))
    hr_ramped = cum_hazard_trt / (h0 * float(followup_years))
    hr_unramped = float(ctt_rr**ldl_reduction_mmol_l)
    return {
        "observed_control_risk": p_ctrl,
        "observed_treated_risk": p_trt_obs,
        "predicted_treated_risk": p_trt_pred,
        "predicted_hr_ramped": float(hr_ramped),
        "predicted_hr_unramped": hr_unramped,
        "observed_arr": p_ctrl - p_trt_obs,
        "predicted_arr": p_ctrl - p_trt_pred,
    }


def predict_ctt_hr_only(
    *,
    followup_years: float,
    ldl_reduction_mmol_l: float,
    params: RiskParameters = DEFAULT_RISK_PARAMETERS,
) -> dict[str, float]:
    """Predict effective and steady-state CTT hazard ratio when arm event counts are absent."""
    require_positive("followup_years", followup_years)
    if ldl_reduction_mmol_l < 0.0:
        raise ValueError("ldl_reduction_mmol_l must be non-negative")
    ctt_rr = float(REGISTRY["CTT_RR_PER_MMOL_L"].value)
    years_grid = np.linspace(
        0.0, float(followup_years), max(20, int(round(followup_years * 24)) + 1)
    )
    rr_curve = per_unit_relative_risk(ldl_reduction_mmol_l, ctt_rr, years_grid, params=params)
    hr_ramped = float(trapz_cumulative(rr_curve, years_grid)[-1] / float(followup_years))
    hr_unramped = float(ctt_rr**ldl_reduction_mmol_l)
    return {
        "observed_control_risk": float("nan"),
        "observed_treated_risk": float("nan"),
        "predicted_treated_risk": float("nan"),
        "predicted_hr_ramped": hr_ramped,
        "predicted_hr_unramped": hr_unramped,
        "observed_arr": float("nan"),
        "predicted_arr": float("nan"),
    }


def validate_held_out_ctt_trials(
    trials: pd.DataFrame | list[dict[str, object]],
    *,
    params: RiskParameters = DEFAULT_RISK_PARAMETERS,
    use_ramped_hr: bool = True,
) -> dict[str, object]:
    """Run leak-checked external validation of the CTT risk transport model."""
    frame = pd.DataFrame(trials) if not isinstance(trials, pd.DataFrame) else trials.copy()
    if frame.empty:
        raise ValueError("held-out trial table is empty")
    leakage = assert_no_data_leakage(frame)

    rows = []
    for record in frame.to_dict(orient="records"):
        has_counts = all(
            pd.notna(record.get(col))
            for col in ("control_events", "control_n", "treated_events", "treated_n")
        )
        if has_counts:
            pred = predict_ctt_trial_record(
                control_events=float(record["control_events"]),
                control_n=int(record["control_n"]),
                treated_events=float(record["treated_events"]),
                treated_n=int(record["treated_n"]),
                followup_years=float(record["followup_years"]),
                ldl_reduction_mmol_l=float(record["ldl_reduction_mmol_l"]),
                params=params,
            )
            risk_error = pred["observed_treated_risk"] - pred["predicted_treated_risk"]
        else:
            pred = predict_ctt_hr_only(
                followup_years=float(record["followup_years"]),
                ldl_reduction_mmol_l=float(record["ldl_reduction_mmol_l"]),
                params=params,
            )
            risk_error = float("nan")
        hr_pred = pred["predicted_hr_ramped"] if use_ramped_hr else pred["predicted_hr_unramped"]
        rows.append(
            {
                **record,
                **pred,
                "predicted_hr": hr_pred,
                "risk_error": risk_error,
            }
        )
    evaluated = pd.DataFrame(rows)

    with_counts = evaluated.dropna(subset=["treated_events", "treated_n", "predicted_treated_risk"])
    prob_metrics: ProbabilityCalibrationMetrics | None = None
    if not with_counts.empty:
        prob_metrics = evaluate_probability_calibration(
            with_counts["treated_events"].to_numpy(dtype=float),
            with_counts["treated_n"].to_numpy(dtype=float),
            with_counts["predicted_treated_risk"].to_numpy(dtype=float),
        )

    effect_metrics: EffectCalibrationMetrics | None = None
    if {"observed_hr", "ci_low", "ci_high"} <= set(evaluated.columns):
        valid_hr = evaluated.dropna(subset=["observed_hr", "ci_low", "ci_high"])
        if not valid_hr.empty:
            effect_metrics = evaluate_effect_calibration(
                valid_hr["observed_hr"].to_numpy(dtype=float),
                valid_hr["ci_low"].to_numpy(dtype=float),
                valid_hr["ci_high"].to_numpy(dtype=float),
                valid_hr["predicted_hr"].to_numpy(dtype=float),
            )

    rung_claim = (
        EvidenceClaim("ctt_risk_transport", EXTERNAL, ("held_out_fit",))
        if leakage.passed and len(evaluated) >= 2
        else EvidenceClaim("ctt_risk_transport", CONVERGENCE, ("refinement_stable",))
    )
    return {
        "leakage_audit": leakage,
        "evaluated_trials": evaluated,
        "probability_calibration": prob_metrics,
        "effect_calibration": effect_metrics,
        "evidence_claim": rung_claim,
    }


def validate_held_out_time_course(
    observations: pd.DataFrame | list[dict[str, object]],
    intervention: InflammatoryIntervention,
    *,
    species: str = "hsCRP",
    params: SeparatedCascadeParameters = SeparatedCascadeParameters(),
    days: float | None = None,
    step_days: float = 0.25,
    start_at_equilibrium: bool = True,
    normalize_to_baseline: bool = True,
    observed_baseline: float | None = None,
    treatment_duration_days: float | None = None,
    state0: np.ndarray | None = None,
) -> dict[str, object]:
    """Validate the separated inflammatory ODE trajectory against held-out serial data."""
    frame = (
        pd.DataFrame(observations)
        if not isinstance(observations, pd.DataFrame)
        else observations.copy()
    )
    if frame.empty:
        raise ValueError("time-course observation table is empty")
    leakage = assert_no_data_leakage(frame)

    obs_days = frame["day"].to_numpy(dtype=float)
    obs_values = frame["observed_value"].to_numpy(dtype=float)
    horizon = float(max(obs_days.max(), 30.0)) if days is None else float(days)
    sim = simulate_separated_cascade(
        intervention=intervention,
        params=params,
        days=horizon,
        step_days=step_days,
        state0=state0,
        start_at_equilibrium=start_at_equilibrium,
        treatment_duration_days=treatment_duration_days,
    )
    aligned = evaluate_time_course_trajectory(
        sim,
        obs_days,
        obs_values,
        species=species,
        normalize_to_baseline=normalize_to_baseline,
        observed_baseline=observed_baseline,
    )
    weights = (
        1.0 / (frame["se"].to_numpy(dtype=float) ** 2)
        if "se" in frame.columns and frame["se"].notna().all()
        else None
    )
    metrics = evaluate_time_course_calibration(aligned, weights=weights)
    return {
        "leakage_audit": leakage,
        "simulated_trajectory": sim,
        "aligned_observations": aligned,
        "time_course_calibration": metrics,
    }


def load_held_out_trials(path: str | Path | None = None) -> pd.DataFrame:
    """Load held-out published RCT outcome data if present on disk."""
    target = Path(path) if path is not None else DEFAULT_DATA_DIR / "held_out_rct_trials.csv"
    if not target.is_file():
        raise FileNotFoundError(f"held-out RCT table not found: {target}")
    frame = pd.read_csv(target)
    required = {
        "study_id",
        "trial_id",
        "followup_years",
        "ldl_reduction_mmol_l",
        "source_url",
    }
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValueError(f"held-out RCT table missing columns: {missing}")
    return frame


def load_held_out_time_course(path: str | Path | None = None) -> pd.DataFrame:
    """Load held-out serial inflammatory biomarker data if present on disk."""
    target = (
        Path(path)
        if path is not None
        else DEFAULT_DATA_DIR / "held_out_inflammation_timecourse.csv"
    )
    if not target.is_file():
        raise FileNotFoundError(f"held-out time-course table not found: {target}")
    frame = pd.read_csv(target)
    required = {"study_id", "day", "species", "observed_value", "source_url"}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValueError(f"held-out time-course table missing columns: {missing}")
    return frame


def _arm_intervention(arm: str) -> InflammatoryIntervention:
    """Map published trial arms onto existing uncalibrated cascade target assumptions."""
    lowered = arm.lower()
    if "anakinra" in lowered or "goflikicept" in lowered:
        return InflammatoryIntervention(arm, il1_inhibition=0.70, mmp_suppression=0.25)
    if "colchicine" in lowered:
        return InflammatoryIntervention(arm, nlrp3_inhibition=0.30, mmp_suppression=0.20)
    if "atorvastatin" in lowered or "statin" in lowered:
        return InflammatoryIntervention(arm, oxldl_reduction=0.50)
    raise ValueError(f"unsupported inflammatory validation arm {arm!r}")


def _window_auc_ratio(
    sim_active: pd.DataFrame,
    sim_ctrl: pd.DataFrame,
    species: str,
    t_start: float,
    t_end: float,
) -> float:
    mask = (sim_active["day"] >= t_start - 1e-9) & (sim_active["day"] <= t_end + 1e-9)
    days = sim_active.loc[mask, "day"].to_numpy(dtype=float)
    act = sim_active.loc[mask, species].to_numpy(dtype=float)
    ctrl = sim_ctrl.loc[mask, species].to_numpy(dtype=float)
    auc_act = float(trapz_cumulative(act, days)[-1])
    auc_ctrl = float(trapz_cumulative(ctrl, days)[-1])
    return auc_act / auc_ctrl


def run_ctt_external_validation(
    path: str | Path | None = None,
    *,
    params: RiskParameters = DEFAULT_RISK_PARAMETERS,
) -> dict[str, object]:
    """Validate the CTT transport model on held-out trials (core set and stress test)."""
    frame = load_held_out_trials(path)
    core = (
        frame.loc[frame["in_core_ctt_set"].astype(bool)].copy()
        if "in_core_ctt_set" in frame.columns
        else frame.copy()
    )
    core_result = validate_held_out_ctt_trials(core, params=params)
    stress_result = validate_held_out_ctt_trials(frame, params=params)
    return {
        "core": core_result,
        "with_stress_test": stress_result,
    }


def run_inflammation_time_course_validation(
    path: str | Path | None = None,
    *,
    params: SeparatedCascadeParameters = SeparatedCascadeParameters(),
) -> dict[str, object]:
    """Evaluate the separated inflammatory ODE against held-out serial biomarker ratios."""
    frame = load_held_out_time_course(path)
    leakage = assert_no_data_leakage(frame)

    rows = []
    for record in frame.to_dict(orient="records"):
        arm = str(record["arm"])
        species = str(record["species"])
        day = float(record["day"])
        metric_type = str(record["metric_type"])
        treat_days = (
            float(record["treatment_days"]) if pd.notna(record.get("treatment_days")) else None
        )
        horizon = max(day, 35.0)
        intervention = _arm_intervention(arm)

        sim_ctrl = simulate_separated_cascade(
            UNTREATED,
            params=params,
            days=horizon,
            step_days=0.25,
            start_at_equilibrium=True,
        )
        sim_act = simulate_separated_cascade(
            intervention,
            params=params,
            days=horizon,
            step_days=0.25,
            start_at_equilibrium=True,
            treatment_duration_days=treat_days,
        )
        if metric_type.startswith("auc_"):
            parts = metric_type.split("_")
            t_start = float(parts[1])
            t_end = float(parts[3])
            pred_ratio = _window_auc_ratio(sim_act, sim_ctrl, species, t_start, t_end)
        else:
            t_grid = sim_act["day"].to_numpy(dtype=float)
            val_act = float(np.interp(day, t_grid, sim_act[species].to_numpy(dtype=float)))
            val_ctrl = float(np.interp(day, t_grid, sim_ctrl[species].to_numpy(dtype=float)))
            pred_ratio = val_act / val_ctrl
        obs_ratio = float(record["ratio_vs_control"])
        rows.append(
            {
                **record,
                "observed": obs_ratio,
                "predicted": pred_ratio,
                "residual": obs_ratio - pred_ratio,
                "abs_error": abs(obs_ratio - pred_ratio),
            }
        )
    aligned = pd.DataFrame(rows)
    metrics = evaluate_time_course_calibration(aligned)
    return {
        "leakage_audit": leakage,
        "aligned_benchmarks": aligned,
        "time_course_calibration": metrics,
    }


def external_validation_report(
    ctt_path: str | Path | None = None,
    time_course_path: str | Path | None = None,
) -> str:
    """Render a plain-text external validation summary for CLI and artifacts."""
    ctt = run_ctt_external_validation(ctt_path)
    tc = run_inflammation_time_course_validation(time_course_path)
    core = ctt["core"]
    stress = ctt["with_stress_test"]
    prob: ProbabilityCalibrationMetrics = core["probability_calibration"]
    eff: EffectCalibrationMetrics = core["effect_calibration"]
    eff_all: EffectCalibrationMetrics = stress["effect_calibration"]
    tc_m: TimeCourseCalibrationMetrics = tc["time_course_calibration"]

    lines = [
        "=" * 78,
        "EXTERNAL VALIDATION REPORT (HELD-OUT PUBLISHED TRIAL DATA)",
        "=" * 78,
        "",
        "DATA LEAKAGE GUARD",
        f"  CTT trials checked       : {core['leakage_audit'].n_studies_checked} core "
        f"({stress['leakage_audit'].n_studies_checked} with stress test); leakage_passed="
        f"{stress['leakage_audit'].passed}",
        f"  Time-course rows checked : {tc['leakage_audit'].n_studies_checked}; leakage_passed="
        f"{tc['leakage_audit'].passed}",
        f"  Evidence rung (CTT)      : {core['evidence_claim'].claimed} "
        f"(can_support_efficacy={core['evidence_claim'].can_support_efficacy})",
        "",
        "1. CTT TRANSPORT MODEL — CORE HELD-OUT RCT SET (NO RE-FITTING)",
        "-" * 78,
        f"  Probability scale ({prob.n_studies} trials with arm counts, N={prob.total_participants:,}):",
        f"    Observed / Expected    : {prob.oe_ratio:.3f} (95% CI {prob.oe_ci_low:.3f}-{prob.oe_ci_high:.3f})",
        f"    CITL (logit scale)     : {prob.calibration_in_the_large:+.3f} "
        f"(95% CI {prob.citl_ci_low:+.3f} to {prob.citl_ci_high:+.3f})",
        f"    Calibration slope      : {prob.calibration_slope:.3f} "
        f"(95% CI {prob.slope_ci_low:.3f} to {prob.slope_ci_high:.3f})",
        f"    RMSE / MAE / Brier     : {prob.rmse:.4f} / {prob.mae:.4f} / {prob.brier_score:.4f}",
        "",
        f"  Hazard-ratio scale ({eff.n_studies} core trials):",
        f"    CITL (log-HR)          : {eff.citl_log_hr:+.3f} "
        f"(95% CI {eff.citl_ci_low:+.3f} to {eff.citl_ci_high:+.3f})",
        f"    Calibration slope      : {eff.calibration_slope_log_hr:.3f} "
        f"(95% CI {eff.slope_ci_low:.3f} to {eff.slope_ci_high:.3f})"
        if eff.calibration_slope_log_hr is not None and eff.slope_ci_low is not None
        else f"    Calibration slope      : {eff.calibration_slope_log_hr}",
        f"    HR RMSE / MAE          : {eff.hr_rmse:.4f} / {eff.hr_mae:.4f}",
        f"    95% CI coverage        : {eff.within_95_ci_fraction:.1%}",
        "",
        f"  Out-of-class stress test (+ACCELERATE evacetrapib, {eff_all.n_studies} trials):",
        f"    CITL (log-HR)          : {eff_all.citl_log_hr:+.3f}; HR RMSE={eff_all.hr_rmse:.4f}; "
        f"95% CI coverage={eff_all.within_95_ci_fraction:.1%}",
        "",
        "2. SEPARATED INFLAMMATORY ODE — SERIAL BIOMARKER TIME-COURSE BENCHMARKS",
        "-" * 78,
        f"  Benchmarks evaluated     : {tc_m.n_timepoints} treatment/control ratios (unfitted rates)",
        f"  CITL (ratio scale)       : {tc_m.calibration_in_the_large:+.3f} "
        f"(95% CI {tc_m.citl_ci_low:+.3f} to {tc_m.citl_ci_high:+.3f})",
        f"  Calibration slope        : {tc_m.calibration_slope:.3f}"
        if tc_m.calibration_slope is not None
        else "  Calibration slope        : n/a",
        f"  RMSE / MAE / MAPE        : {tc_m.rmse:.4f} / {tc_m.mae:.4f} / {tc_m.mape_pct:.1f}%",
        "",
        "  NOTE: Day-30 post-anakinra rebound (MRC-ILA-HEART ratio 1.58 vs control) is NOT",
        "  reproduced by a monotone linear cascade without an IL-1 receptor-antagonist",
        "  compensatory feedback loop, and is retained honestly in the error metrics.",
        "",
    ]
    return "\n".join(lines)


def write_external_validation_report(
    output_dir: str | Path = "results/external_validation",
    ctt_path: str | Path | None = None,
    time_course_path: str | Path | None = None,
) -> dict[str, object]:
    """Write external validation tables and report to ``output_dir``."""
    root = Path(output_dir)
    tables = root / "tables"
    tables.mkdir(parents=True, exist_ok=True)

    ctt = run_ctt_external_validation(ctt_path)
    tc = run_inflammation_time_course_validation(time_course_path)
    core = ctt["core"]
    stress = ctt["with_stress_test"]

    stress["evaluated_trials"].to_csv(tables / "external_ctt_trials.csv", index=False)
    tc["aligned_benchmarks"].to_csv(tables / "external_inflammation_timecourse.csv", index=False)

    summary_rows = [
        {
            "benchmark": "ctt_core_probability",
            "n": core["probability_calibration"].n_studies,
            "citl": core["probability_calibration"].calibration_in_the_large,
            "slope": core["probability_calibration"].calibration_slope,
            "rmse": core["probability_calibration"].rmse,
            "mae": core["probability_calibration"].mae,
            "oe_ratio": core["probability_calibration"].oe_ratio,
        },
        {
            "benchmark": "ctt_core_hr",
            "n": core["effect_calibration"].n_studies,
            "citl": core["effect_calibration"].citl_log_hr,
            "slope": core["effect_calibration"].calibration_slope_log_hr,
            "rmse": core["effect_calibration"].hr_rmse,
            "mae": core["effect_calibration"].hr_mae,
            "oe_ratio": core["effect_calibration"].observed_to_predicted_hr_ratio,
        },
        {
            "benchmark": "ctt_with_accelerate_stress",
            "n": stress["effect_calibration"].n_studies,
            "citl": stress["effect_calibration"].citl_log_hr,
            "slope": stress["effect_calibration"].calibration_slope_log_hr,
            "rmse": stress["effect_calibration"].hr_rmse,
            "mae": stress["effect_calibration"].hr_mae,
            "oe_ratio": stress["effect_calibration"].observed_to_predicted_hr_ratio,
        },
        {
            "benchmark": "inflammation_time_course_ratio",
            "n": tc["time_course_calibration"].n_timepoints,
            "citl": tc["time_course_calibration"].calibration_in_the_large,
            "slope": tc["time_course_calibration"].calibration_slope,
            "rmse": tc["time_course_calibration"].rmse,
            "mae": tc["time_course_calibration"].mae,
            "oe_ratio": float("nan"),
        },
    ]
    pd.DataFrame(summary_rows).to_csv(tables / "external_validation_summary.csv", index=False)
    report_text = external_validation_report(ctt_path, time_course_path)
    (root / "external_validation_report.txt").write_text(report_text, encoding="utf-8")

    return {
        "artefacts": 4,
        "output_dir": str(root),
        "leakage_passed": bool(stress["leakage_audit"].passed and tc["leakage_audit"].passed),
        "ctt_rung": core["evidence_claim"].claimed,
        "core_trials": core["effect_calibration"].n_studies,
        "core_hr_rmse": core["effect_calibration"].hr_rmse,
        "core_prob_citl": core["probability_calibration"].calibration_in_the_large,
        "core_prob_slope": core["probability_calibration"].calibration_slope,
        "time_course_benchmarks": tc["time_course_calibration"].n_timepoints,
        "time_course_rmse": tc["time_course_calibration"].rmse,
    }
