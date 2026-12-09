"""Inflammatory cascade scenarios (biomarkers only - never an event model)."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
import pandas as pd

from ihd_solutions.catalog import Therapy
from ihd_solutions.units import check_all_finite, require_fraction, require_positive

STATE_NAMES = ("oxLDL", "NLRP3", "IL1B", "IL6", "hsCRP", "MMP")
SEPARATED_STATE_NAMES = ("oxLDL", "NFkB", "NLRP3", "IL1B", "IL6", "hsCRP", "MMP")


@dataclass(frozen=True)
class InflammationParameters:
    """Dimensionless cascade rates; illustrative, not fitted pharmacology."""

    oxldl_influx: float = 1.0
    oxldl_clearance: float = 0.5
    nlrp3_activation: float = 0.8
    nlrp3_decay: float = 0.6
    il1_production: float = 0.7
    il1_decay: float = 0.5
    il6_production: float = 0.6
    il6_decay: float = 0.5
    crp_production: float = 0.9
    crp_decay: float = 0.4
    mmp_production: float = 0.5
    mmp_decay: float = 0.3

    def __post_init__(self) -> None:
        for name in self.__dataclass_fields__:
            require_positive(name, getattr(self, name))


@dataclass(frozen=True)
class InflammatoryIntervention:
    """Target-specific inhibition fractions in [0, 1)."""

    therapy_id: str = "untreated"
    nlrp3_inhibition: float = 0.0
    il1_inhibition: float = 0.0
    il6_inhibition: float = 0.0
    oxldl_reduction: float = 0.0
    mmp_suppression: float = 0.0
    nfkb_inhibition: float = 0.0

    def __post_init__(self) -> None:
        for name in (
            "nlrp3_inhibition",
            "il1_inhibition",
            "il6_inhibition",
            "oxldl_reduction",
            "mmp_suppression",
            "nfkb_inhibition",
        ):
            require_fraction(name, getattr(self, name))


UNTREATED = InflammatoryIntervention()

#: Explicit mechanistic mapping. Methotrexate deliberately engages nothing,
#: reproducing its role as the CIRT negative control.
_TARGET_MAP: dict[str, dict[str, float]] = {
    "colchicine": {"nlrp3_inhibition": 0.30, "mmp_suppression": 0.20},
    "il1_axis": {"il1_inhibition": 0.70, "mmp_suppression": 0.25},
    "il6_axis": {"il6_inhibition": 0.80},
    "nlrp3": {"nlrp3_inhibition": 0.60, "mmp_suppression": 0.25},
    "mtx": {},
}


def intervention_for(therapy: Therapy) -> InflammatoryIntervention:
    """Map a catalogue therapy onto cascade targets using its mechanism group."""
    kwargs = dict(_TARGET_MAP.get(therapy.exclusive_group, {}))
    if therapy.ldl_pct > 0:
        kwargs["oxldl_reduction"] = therapy.ldl_pct
    return InflammatoryIntervention(therapy_id=therapy.therapy_id, **kwargs)


def initial_state() -> np.ndarray:
    return np.array([1.0, 0.20, 0.15, 0.10, 2.0, 1.0], dtype=float)


def _derivatives(
    state: np.ndarray,
    params: InflammationParameters,
    intervention: InflammatoryIntervention,
) -> np.ndarray:
    oxldl, nlrp3, il1, il6, crp, mmp = state
    influx = params.oxldl_influx * (1.0 - intervention.oxldl_reduction)
    d_oxldl = influx - params.oxldl_clearance * oxldl
    d_nlrp3 = (
        params.nlrp3_activation * oxldl * (1.0 - intervention.nlrp3_inhibition)
        - params.nlrp3_decay * nlrp3
    )
    d_il1 = (
        params.il1_production * nlrp3 * (1.0 - intervention.il1_inhibition) - params.il1_decay * il1
    )
    d_il6 = (
        params.il6_production * il1 * (1.0 - intervention.il6_inhibition) - params.il6_decay * il6
    )
    d_crp = params.crp_production * il6 - params.crp_decay * crp
    d_mmp = (
        params.mmp_production * (il1 + oxldl) * (1.0 - intervention.mmp_suppression)
        - params.mmp_decay * mmp
    )
    return np.array([d_oxldl, d_nlrp3, d_il1, d_il6, d_crp, d_mmp], dtype=float)


def simulate_inflammation(
    intervention: InflammatoryIntervention = UNTREATED,
    params: InflammationParameters = InflammationParameters(),
    days: float = 180.0,
    step_days: float = 0.25,
    state0: np.ndarray | None = None,
) -> pd.DataFrame:
    """Integrate the cascade with simultaneous RK4 steps and strict finite checks."""
    days = require_positive("days", days)
    step_days = require_positive("step_days", step_days)
    if step_days > days:
        raise ValueError("step_days must not exceed the simulated horizon")
    n_steps = max(1, int(round(days / step_days)))
    state = np.array(initial_state() if state0 is None else state0, dtype=float)
    if state.shape != (len(STATE_NAMES),):
        raise ValueError(f"state0 must have shape ({len(STATE_NAMES)},)")
    check_all_finite("state0", state)
    if np.any(state < 0):
        raise ValueError("state0 must be non-negative")
    history = np.empty((n_steps + 1, len(STATE_NAMES)), dtype=float)
    history[0] = state
    h = days / n_steps
    for index in range(n_steps):
        with np.errstate(over="ignore", invalid="ignore"):
            k1 = _derivatives(state, params, intervention)
            k2 = _derivatives(state + 0.5 * h * k1, params, intervention)
            k3 = _derivatives(state + 0.5 * h * k2, params, intervention)
            k4 = _derivatives(state + h * k3, params, intervention)
            candidate = state + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if not np.isfinite(candidate).all():
            raise ValueError(f"non-finite cascade state at step {index}")
        state = np.maximum(candidate, 0.0)
        history[index + 1] = state
    frame = pd.DataFrame(history, columns=STATE_NAMES)
    frame.insert(0, "day", np.linspace(0.0, days, n_steps + 1))
    frame.insert(0, "therapy_id", intervention.therapy_id)
    return frame


def steady_state(
    params: InflammationParameters = InflammationParameters(),
    intervention: InflammatoryIntervention = UNTREATED,
) -> np.ndarray:
    """Analytic equilibrium used to verify the integrator."""
    oxldl = params.oxldl_influx * (1.0 - intervention.oxldl_reduction) / params.oxldl_clearance
    nlrp3 = (
        params.nlrp3_activation * oxldl * (1.0 - intervention.nlrp3_inhibition) / params.nlrp3_decay
    )
    il1 = params.il1_production * nlrp3 * (1.0 - intervention.il1_inhibition) / params.il1_decay
    il6 = params.il6_production * il1 * (1.0 - intervention.il6_inhibition) / params.il6_decay
    crp = params.crp_production * il6 / params.crp_decay
    mmp = (
        params.mmp_production
        * (il1 + oxldl)
        * (1.0 - intervention.mmp_suppression)
        / params.mmp_decay
    )
    return np.array([oxldl, nlrp3, il1, il6, crp, mmp], dtype=float)


def with_parameters(**changes: float) -> InflammationParameters:
    return replace(InflammationParameters(), **changes)


# =============================================================================
# Structurally separated NF-kB vs oxLDL inflammatory cascade + time-course API
# =============================================================================


@dataclass(frozen=True)
class SeparatedCascadeParameters:
    """Rates for the 7-state cascade where oxLDL and NF-kB enter distinct ODE terms.

    Unlike the legacy 14-rate chain (where ``oxldl_factor`` only multiplied
    ``k_nfkb_act``), here ``oxLDL`` is a dynamic compartment with its own clearance
    rate and feeds NF-kB-independent priming/endothelial terms in ``NLRP3``,
    ``IL6``, and ``MMP``. Consequently, ``oxldl_reduction`` and ``nfkb_inhibition``
    have distinct steady states, transfer functions, and transient trajectories.
    """

    oxldl_influx: float = 0.12
    oxldl_clearance: float = 0.06
    nfkb_activation: float = 0.8
    nfkb_decay: float = 0.6
    nlrp3_nfkb_drive: float = 0.65
    nlrp3_oxldl_priming: float = 0.15
    nlrp3_decay: float = 0.6
    il1_production: float = 0.7
    il1_decay: float = 0.5
    il6_production: float = 0.55
    il6_oxldl_endothelial: float = 0.12
    il6_decay: float = 0.45
    crp_production: float = 0.9
    crp_decay: float = 0.4
    mmp_production: float = 0.5
    mmp_decay: float = 0.3

    def __post_init__(self) -> None:
        for name in self.__dataclass_fields__:
            require_positive(name, getattr(self, name))


def separated_initial_state(
    params: SeparatedCascadeParameters = SeparatedCascadeParameters(),
    *,
    at_equilibrium: bool = False,
) -> np.ndarray:
    """Default initial state, or the untreated analytic equilibrium for treatment runs."""
    if at_equilibrium:
        return separated_steady_state(params, UNTREATED)
    return np.array([1.0, 0.25, 0.20, 0.15, 0.10, 2.0, 1.0], dtype=float)


def _separated_derivatives(
    state: np.ndarray,
    params: SeparatedCascadeParameters,
    intervention: InflammatoryIntervention,
) -> np.ndarray:
    oxldl, nfkb, nlrp3, il1, il6, crp, mmp = state
    influx = params.oxldl_influx * (1.0 - intervention.oxldl_reduction)
    d_oxldl = influx - params.oxldl_clearance * oxldl
    d_nfkb = (
        params.nfkb_activation * oxldl * (1.0 - intervention.nfkb_inhibition)
        - params.nfkb_decay * nfkb
    )
    d_nlrp3 = (params.nlrp3_nfkb_drive * nfkb + params.nlrp3_oxldl_priming * oxldl) * (
        1.0 - intervention.nlrp3_inhibition
    ) - params.nlrp3_decay * nlrp3
    d_il1 = (
        params.il1_production * nlrp3 * (1.0 - intervention.il1_inhibition) - params.il1_decay * il1
    )
    d_il6 = (params.il6_production * il1 + params.il6_oxldl_endothelial * oxldl) * (
        1.0 - intervention.il6_inhibition
    ) - params.il6_decay * il6
    d_crp = params.crp_production * il6 - params.crp_decay * crp
    d_mmp = (
        params.mmp_production * (il1 + oxldl) * (1.0 - intervention.mmp_suppression)
        - params.mmp_decay * mmp
    )
    return np.array([d_oxldl, d_nfkb, d_nlrp3, d_il1, d_il6, d_crp, d_mmp], dtype=float)


def separated_steady_state(
    params: SeparatedCascadeParameters = SeparatedCascadeParameters(),
    intervention: InflammatoryIntervention = UNTREATED,
) -> np.ndarray:
    """Closed-form analytic equilibrium for the 7-state separated cascade."""
    oxldl = params.oxldl_influx * (1.0 - intervention.oxldl_reduction) / params.oxldl_clearance
    nfkb = params.nfkb_activation * oxldl * (1.0 - intervention.nfkb_inhibition) / params.nfkb_decay
    nlrp3 = (
        (params.nlrp3_nfkb_drive * nfkb + params.nlrp3_oxldl_priming * oxldl)
        * (1.0 - intervention.nlrp3_inhibition)
        / params.nlrp3_decay
    )
    il1 = params.il1_production * nlrp3 * (1.0 - intervention.il1_inhibition) / params.il1_decay
    il6 = (
        (params.il6_production * il1 + params.il6_oxldl_endothelial * oxldl)
        * (1.0 - intervention.il6_inhibition)
        / params.il6_decay
    )
    crp = params.crp_production * il6 / params.crp_decay
    mmp = (
        params.mmp_production
        * (il1 + oxldl)
        * (1.0 - intervention.mmp_suppression)
        / params.mmp_decay
    )
    return np.array([oxldl, nfkb, nlrp3, il1, il6, crp, mmp], dtype=float)


def simulate_separated_cascade(
    intervention: InflammatoryIntervention = UNTREATED,
    params: SeparatedCascadeParameters = SeparatedCascadeParameters(),
    days: float = 180.0,
    step_days: float = 0.25,
    state0: np.ndarray | None = None,
    *,
    start_at_equilibrium: bool = False,
    treatment_duration_days: float | None = None,
) -> pd.DataFrame:
    """Integrate the 7-state separated cascade with simultaneous RK4 steps.

    When ``treatment_duration_days`` is provided, the intervention is active for
    ``t < treatment_duration_days`` and reverts to ``UNTREATED`` thereafter,
    allowing post-cessation rebound (e.g. 14-day anakinra) to be tested.
    """
    days = require_positive("days", days)
    step_days = require_positive("step_days", step_days)
    if step_days > days:
        raise ValueError("step_days must not exceed the simulated horizon")
    if treatment_duration_days is not None:
        require_positive("treatment_duration_days", treatment_duration_days)
    n_steps = max(1, int(round(days / step_days)))
    default_state = separated_initial_state(params, at_equilibrium=start_at_equilibrium)
    state = np.array(default_state if state0 is None else state0, dtype=float)
    if state.shape != (len(SEPARATED_STATE_NAMES),):
        raise ValueError(f"state0 must have shape ({len(SEPARATED_STATE_NAMES)},)")
    check_all_finite("state0", state)
    if np.any(state < 0):
        raise ValueError("state0 must be non-negative")
    history = np.empty((n_steps + 1, len(SEPARATED_STATE_NAMES)), dtype=float)
    history[0] = state
    h = days / n_steps
    for index in range(n_steps):
        current_day = index * h
        active = (
            intervention
            if treatment_duration_days is None or current_day < treatment_duration_days
            else UNTREATED
        )
        with np.errstate(over="ignore", invalid="ignore"):
            k1 = _separated_derivatives(state, params, active)
            k2 = _separated_derivatives(state + 0.5 * h * k1, params, active)
            k3 = _separated_derivatives(state + 0.5 * h * k2, params, active)
            k4 = _separated_derivatives(state + h * k3, params, active)
            candidate = state + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if not np.isfinite(candidate).all():
            raise ValueError(f"non-finite cascade state at step {index}")
        state = np.maximum(candidate, 0.0)
        history[index + 1] = state
    frame = pd.DataFrame(history, columns=SEPARATED_STATE_NAMES)
    frame.insert(0, "day", np.linspace(0.0, days, n_steps + 1))
    frame.insert(0, "therapy_id", intervention.therapy_id)
    return frame


def verify_ldl_nfkb_separation(
    step: float = 0.5,
    params: SeparatedCascadeParameters = SeparatedCascadeParameters(),
    days: float = 180.0,
    step_days: float = 0.25,
    probe_days: tuple[float, ...] = (1.0, 3.0, 7.0, 14.0, 28.0, 60.0, 180.0),
) -> dict[str, object]:
    """Prove that LDL lowering and NF-kB inhibition are structurally distinguishable.

    Checks both direct trajectory separation across all 7 species (including
    downstream ``hsCRP`` and ``MMP`` alone) and Jacobian column independence over
    serial time points so steady-state matching cannot collapse the two axes.
    """
    require_fraction("step", step)
    if step <= 0.0:
        raise ValueError("step must be strictly inside (0, 1)")
    ldl_arm = simulate_separated_cascade(
        InflammatoryIntervention("ldl_lowering", oxldl_reduction=step),
        params=params,
        days=days,
        step_days=step_days,
        start_at_equilibrium=True,
    )
    nfkb_arm = simulate_separated_cascade(
        InflammatoryIntervention("nfkb_inhibition", nfkb_inhibition=step),
        params=params,
        days=days,
        step_days=step_days,
        start_at_equilibrium=True,
    )
    species_max_diff = {
        name: float(np.abs(ldl_arm[name].to_numpy() - nfkb_arm[name].to_numpy()).max())
        for name in SEPARATED_STATE_NAMES
    }
    max_all = max(species_max_diff.values())

    # Finite-difference time-course sensitivity vectors for hsCRP across probe_days
    # around a nominal interior point (oxldl_reduction=0.25, nfkb_inhibition=0.25).
    eps = 1e-4
    probe = np.asarray(probe_days, dtype=float)
    base_int = InflammatoryIntervention("base", oxldl_reduction=0.25, nfkb_inhibition=0.25)
    ldl_p = InflammatoryIntervention("ldl_p", oxldl_reduction=0.25 + eps, nfkb_inhibition=0.25)
    nfkb_p = InflammatoryIntervention("nfkb_p", oxldl_reduction=0.25, nfkb_inhibition=0.25 + eps)

    sim_base = simulate_separated_cascade(
        base_int, params=params, days=days, step_days=step_days, start_at_equilibrium=True
    )
    sim_ldl = simulate_separated_cascade(
        ldl_p, params=params, days=days, step_days=step_days, start_at_equilibrium=True
    )
    sim_nfkb = simulate_separated_cascade(
        nfkb_p, params=params, days=days, step_days=step_days, start_at_equilibrium=True
    )

    t_grid = sim_base["day"].to_numpy()
    crp_base = np.interp(probe, t_grid, sim_base["hsCRP"].to_numpy())
    s_ldl = (np.interp(probe, t_grid, sim_ldl["hsCRP"].to_numpy()) - crp_base) / eps
    s_nfkb = (np.interp(probe, t_grid, sim_nfkb["hsCRP"].to_numpy()) - crp_base) / eps

    # Cosine similarity and correlation of the two time-course sensitivity profiles.
    norm_prod = float(np.linalg.norm(s_ldl) * np.linalg.norm(s_nfkb))
    cosine_sim = float(np.dot(s_ldl, s_nfkb) / norm_prod) if norm_prod > 0 else 1.0
    corr_matrix = np.corrcoef(s_ldl, s_nfkb)
    time_course_corr = float(corr_matrix[0, 1]) if np.isfinite(corr_matrix[0, 1]) else 1.0

    # Also check multi-species sensitivity vector correlation (hsCRP + oxLDL + MMP).
    vec_ldl = np.concatenate(
        [
            (
                np.interp(probe, t_grid, sim_ldl[s].to_numpy())
                - np.interp(probe, t_grid, sim_base[s].to_numpy())
            )
            / eps
            for s in ("hsCRP", "oxLDL", "MMP")
        ]
    )
    vec_nfkb = np.concatenate(
        [
            (
                np.interp(probe, t_grid, sim_nfkb[s].to_numpy())
                - np.interp(probe, t_grid, sim_base[s].to_numpy())
            )
            / eps
            for s in ("hsCRP", "oxLDL", "MMP")
        ]
    )
    multi_corr = float(np.corrcoef(vec_ldl, vec_nfkb)[0, 1])

    # Dose-matched check: match steady-state hsCRP of nfkb_inhibition=step using
    # oxldl_reduction, then verify the transient hsCRP(t) and MMP(t) still separate.
    crp_idx = SEPARATED_STATE_NAMES.index("hsCRP")
    mmp_idx = SEPARATED_STATE_NAMES.index("MMP")
    ss_untreated = separated_steady_state(params, UNTREATED)
    ss_nfkb = separated_steady_state(params, InflammatoryIntervention("nfkb", nfkb_inhibition=step))
    matched_oxldl_red = float(1.0 - ss_nfkb[crp_idx] / ss_untreated[crp_idx])
    ldl_matched_arm = simulate_separated_cascade(
        InflammatoryIntervention("ldl_matched", oxldl_reduction=matched_oxldl_red),
        params=params,
        days=days,
        step_days=step_days,
        start_at_equilibrium=True,
    )
    matched_hscrp_diff = float(
        np.abs(ldl_matched_arm["hsCRP"].to_numpy() - nfkb_arm["hsCRP"].to_numpy()).max()
    )
    ss_ldl_matched = separated_steady_state(
        params, InflammatoryIntervention("ldl_matched", oxldl_reduction=matched_oxldl_red)
    )
    matched_mmp_ss_diff = float(abs(ss_ldl_matched[mmp_idx] - ss_nfkb[mmp_idx]))

    distinguishable = (
        max_all > 1e-3
        and species_max_diff["hsCRP"] > 1e-4
        and abs(time_course_corr) < 0.95
        and abs(multi_corr) < 0.95
        and matched_hscrp_diff > 1e-3
    )
    return {
        "status": ("STRUCTURALLY_DISTINGUISHABLE" if distinguishable else "NOT_DISTINGUISHABLE"),
        "distinguishable": bool(distinguishable),
        "identical_to_machine_precision": bool(max_all < 1e-12),
        "max_absolute_difference_over_all_species": max_all,
        "species_max_difference": species_max_diff,
        "hscrp_terminal_diff": float(abs(ldl_arm["hsCRP"].iloc[-1] - nfkb_arm["hsCRP"].iloc[-1])),
        "hscrp_time_course_sensitivity_corr": time_course_corr,
        "hscrp_time_course_cosine_similarity": cosine_sim,
        "multispecies_sensitivity_corr": multi_corr,
        "matched_oxldl_reduction": matched_oxldl_red,
        "matched_hscrp_transient_max_diff": matched_hscrp_diff,
        "matched_mmp_steady_state_diff": matched_mmp_ss_diff,
    }


def evaluate_time_course_trajectory(
    simulated: pd.DataFrame,
    observed_days: np.ndarray | list[float],
    observed_values: np.ndarray | list[float],
    *,
    species: str = "hsCRP",
    normalize_to_baseline: bool = True,
    observed_baseline: float | None = None,
) -> pd.DataFrame:
    """Align a simulated inflammatory ODE trajectory to serial human time-course data.

    When ``normalize_to_baseline`` is True, the ODE species is expressed as its
    fractional change relative to day 0 scaled by ``observed_baseline`` (defaulting
    to ``observed_values[0]``), so dimensionless cascade rates can be tested cleanly
    against published serial hs-CRP or IL-6 curves in clinical units (mg/L or pg/mL).
    """
    if species not in simulated.columns:
        raise ValueError(f"species {species!r} not present in simulated trajectory")
    obs_t = np.asarray(observed_days, dtype=float)
    obs_y = np.asarray(observed_values, dtype=float)
    if obs_t.ndim != 1 or obs_y.ndim != 1 or obs_t.size != obs_y.size or obs_t.size < 2:
        raise ValueError("observed_days and observed_values must be 1D arrays of equal length >= 2")
    if not (np.isfinite(obs_t).all() and np.isfinite(obs_y).all()):
        raise ValueError("observed time course contains non-finite values")
    if np.any(np.diff(obs_t) < 0):
        raise ValueError("observed_days must be non-decreasing")

    sim_t = simulated["day"].to_numpy(dtype=float)
    sim_y = simulated[species].to_numpy(dtype=float)
    if obs_t.min() < sim_t.min() - 1e-9 or obs_t.max() > sim_t.max() + 1e-9:
        raise ValueError(
            f"observed days [{obs_t.min()}, {obs_t.max()}] fall outside simulated range "
            f"[{sim_t.min()}, {sim_t.max()}]"
        )
    interp = np.interp(obs_t, sim_t, sim_y)
    if normalize_to_baseline:
        sim_base = float(sim_y[0])
        if sim_base <= 0.0:
            raise ValueError("simulated baseline must be positive for normalisation")
        scale = float(obs_y[0]) if observed_baseline is None else float(observed_baseline)
        require_positive("observed_baseline", scale)
        predicted = scale * (interp / sim_base)
    else:
        predicted = interp
    return pd.DataFrame(
        {
            "day": obs_t,
            "species": species,
            "observed": obs_y,
            "predicted": predicted,
            "residual": obs_y - predicted,
            "abs_error": np.abs(obs_y - predicted),
        }
    )
