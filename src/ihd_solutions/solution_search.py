"""Exhaustive search for a cure: every admissible regimen, population and criterion.

The rest of this repository asks whether a *particular* construct works. This module
asks the complementary question: **across everything the evidence ledger contains, is
there any regimen that satisfies the five cure criteria?** It enumerates the regimen
space, scores each regimen against all five criteria in every population and credit
mode, and then proves an upper bound.

The answer is no, and the bound is structural rather than a failed search:

* plaque-burden reversal is capped at ``0.60`` by the best imaging evidence, below the
  ``0.80`` bar, for every agent in the catalogue;
* myocardial restoration is capped at ``0.50`` by the best human graft result, also
  below ``0.80``, for every agent;
* any regimen with more than one component has never been trialled as a combination,
  so ``randomised_proof`` is zero by the same rule used in :mod:`ihd_solutions.composite`;
* a single agent can carry proof, but then it cannot carry durable driver control,
  restoration or a passing burden score.

Therefore at most **two** criteria can be met: durable driver control plus risk
normalisation. Nothing in this module is a treatment recommendation, and a
counterfactual uplift is never evidence. The point of the study is to state exactly
how far the evidence is from a cure, and which three missing items would close it.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from ihd_solutions.catalog import Regimen, Therapy, load_catalog, validate_combination
from ihd_solutions.cure import (
    _PROOF_SCORES,
    BURDEN_REVERSAL_EVIDENCE,
    CRITERION_THRESHOLD,
    MYOCARDIAL_RESTORATION_EVIDENCE,
    _durable_driver_score,
)
from ihd_solutions.evidence import CreditMode, TrialAnchor, load_anchors
from ihd_solutions.population import Population, load_populations
from ihd_solutions.portfolio import EnumerationSpec, enumerate_regimens
from ihd_solutions.risk import simulate_events
from ihd_solutions.units import require_fraction, require_positive, time_grid

DISCLAIMER = (
    "SOLUTION-SEARCH SCENARIO - every regimen is scored in the repository's "
    "evidence-graded event model. No regimen here is clinically validated, no "
    "combination has been trialled, and no result is a treatment recommendation. "
    "The search establishes an upper bound from the encoded evidence; it does not "
    "establish that a cure is impossible."
)

TAG = "exhaustive_solution_search_scenario_not_evidence"

#: Low-risk reference used by the repository's risk-normalisation criterion.
REFERENCE_RISK = 0.0198

#: Editing classes that supply durable driver control (matching composite.score_criteria).
DURABLE_GROUPS = frozenset({"pcsk9_gene", "angptl3_gene"})

CRITERIA: tuple[str, ...] = (
    "durable_driver_control",
    "burden_reversal",
    "myocardial_restoration",
    "risk_normalisation",
    "randomised_proof",
)

#: The five criteria can only be met if every one of them is >= this bar.
THRESHOLD = CRITERION_THRESHOLD

#: Populations that are not clinical IHD cohorts and must not be counted in a cure
#: search. ``lifetime_exposure`` is a Mendelian-randomisation scenario whose baseline
#: sits exactly at the low-risk reference (making risk normalisation undefined), and
#: ``non_ischemic_cardiomyopathy`` is a diagnostic control, not an IHD population.
DEFAULT_POPULATION_EXCLUSIONS: tuple[str, ...] = (
    "lifetime_exposure",
    "non_ischemic_cardiomyopathy",
)

#: Linear-in-score reading of the only human remuscularisation anchor. The score is
#: ordinal evidence grading, not a physical dose-response curve; this conversion is
#: labelled as such wherever it is reported.
RESTORATION_ANCHOR_SCORE = 0.5
RESTORATION_ANCHOR_LVEF_POINTS = 3.9


def _score_from_effect(value: float) -> float:
    require_fraction("score", value, allow_one=True)
    return float(value)


@dataclass(frozen=True)
class RegimenScore:
    """One regimen scored against the five cure criteria in one population/mode."""

    population_id: str
    mode: str
    regimen: str
    therapy_ids: tuple[str, ...]
    n_components: int
    baseline_risk: float
    treated_risk: float
    rrr: float
    scores: dict[str, float]
    proof_reason: str

    def __post_init__(self) -> None:
        if set(self.scores) != set(CRITERIA):
            raise ValueError(f"scores must cover {sorted(CRITERIA)}")
        for value in self.scores.values():
            _score_from_effect(value)
        if self.n_components < 1:
            raise ValueError("a scored regimen needs at least one component")
        if not 0.0 <= self.baseline_risk <= 1.0 or not 0.0 <= self.treated_risk <= 1.0:
            raise ValueError("risks must be fractions")

    @property
    def criteria_met(self) -> int:
        return int(sum(value >= THRESHOLD for value in self.scores.values()))

    @property
    def satisfied(self) -> tuple[str, ...]:
        return tuple(name for name in CRITERIA if self.scores[name] >= THRESHOLD)

    @property
    def blocking(self) -> tuple[str, ...]:
        return tuple(name for name in CRITERIA if self.scores[name] < THRESHOLD)

    @property
    def is_cure(self) -> bool:
        return self.criteria_met == len(CRITERIA)

    def to_row(self) -> dict[str, object]:
        return {
            "population_id": self.population_id,
            "mode": self.mode,
            "regimen": self.regimen,
            "therapy_ids": ";".join(self.therapy_ids),
            "n_components": self.n_components,
            "baseline_risk_pct": 100.0 * self.baseline_risk,
            "treated_risk_pct": 100.0 * self.treated_risk,
            "rrr_pct": 100.0 * self.rrr,
            **{name: self.scores[name] for name in CRITERIA},
            "criteria_met": self.criteria_met,
            "satisfied": ";".join(self.satisfied) or "none",
            "blocking": ";".join(self.blocking),
            "is_cure": self.is_cure,
            "proof_reason": self.proof_reason,
            "status": TAG,
        }


def build_regimen_space(
    catalog: dict[str, Therapy],
    max_optional: int = 2,
) -> tuple[Regimen, ...]:
    """Standard-care backbone plus up to ``max_optional`` add-ons, plus monotherapies.

    Regenerative therapies are included: excluding them, as the event-only pipeline
    does, would make the myocardial-restoration criterion unreachable by construction.
    Monotherapies are added so that the randomised-proof criterion can be scored at
    all; inside a combination that proof is zero by rule.
    """
    if max_optional < 0:
        raise ValueError("max_optional must be non-negative")
    spec = EnumerationSpec(max_optional=max_optional, exclude_classes=())
    regimens = list(enumerate_regimens(catalog, spec))
    seen = {regimen.therapy_ids for regimen in regimens}
    for therapy_id in sorted(catalog):
        regimen = validate_combination(catalog, (therapy_id,))
        if regimen.therapy_ids not in seen:
            regimens.append(regimen)
            seen.add(regimen.therapy_ids)
    return tuple(regimens)


def _proof_score(
    regimen: Regimen,
    catalog: dict[str, Therapy],
    rrr: float,
) -> tuple[float, str]:
    """Proof credit: zero for an untrialled combination, tier-based for one agent."""
    if len(regimen) > 1:
        return 0.0, "no trial of this combination; component evidence does not transfer"
    therapy = catalog[regimen.therapy_ids[0]]
    score = float(_PROOF_SCORES[therapy.evidence_tier])
    if score >= 1.0 and rrr <= 0.02:
        return 0.5, (
            f"tier {therapy.evidence_tier.value} but the trial shows no benefit "
            "(neutral or negative)"
        )
    return score, f"tier {therapy.evidence_tier.value}"


def _risk_score(treated: float, baseline: float, reference_risk: float) -> float:
    """Fraction of the excess risk removed, matching composite.score_criteria."""
    gap = baseline - reference_risk
    if gap <= 0.0:
        return 0.0
    return float(np.clip(1.0 - (treated - reference_risk) / gap, 0.0, 1.0))


def score_regimen(
    regimen: Regimen,
    catalog: dict[str, Therapy],
    anchors: dict[str, TrialAnchor],
    population: Population,
    days: np.ndarray,
    mode: CreditMode = CreditMode.STRICT,
    reference_risk: float = REFERENCE_RISK,
) -> RegimenScore:
    """Score one regimen against all five criteria in one population and credit mode."""
    simulation = simulate_events(regimen, catalog, population, anchors, days, mode=mode)
    baseline = float(simulation.baseline_risk)
    treated = float(simulation.event_risk)
    rrr = 0.0 if baseline <= 0.0 else max(0.0, (baseline - treated) / baseline)

    driver = (
        1.0
        if any(
            catalog[therapy_id].exclusive_group in DURABLE_GROUPS
            for therapy_id in regimen.therapy_ids
        )
        else max(
            _durable_driver_score(catalog[therapy_id])[0] for therapy_id in regimen.therapy_ids
        )
    )
    burden = max(
        (
            BURDEN_REVERSAL_EVIDENCE.get(therapy_id, (0.0, ""))[0]
            for therapy_id in regimen.therapy_ids
        ),
        default=0.0,
    )
    restoration = max(
        (
            MYOCARDIAL_RESTORATION_EVIDENCE.get(therapy_id, (0.0, ""))[0]
            for therapy_id in regimen.therapy_ids
        ),
        default=0.0,
    )
    proof, proof_reason = _proof_score(regimen, catalog, rrr)

    scores = {
        "durable_driver_control": float(driver),
        "burden_reversal": float(burden),
        "myocardial_restoration": float(restoration),
        "risk_normalisation": _risk_score(treated, baseline, reference_risk),
        "randomised_proof": float(proof),
    }
    return RegimenScore(
        population_id=population.population_id,
        mode=mode.value,
        regimen=regimen.label,
        therapy_ids=regimen.therapy_ids,
        n_components=len(regimen),
        baseline_risk=baseline,
        treated_risk=treated,
        rrr=rrr,
        scores=scores,
        proof_reason=proof_reason,
    )


def search(
    population_ids: tuple[str, ...] | None = None,
    modes: tuple[CreditMode, ...] = (
        CreditMode.STRICT,
        CreditMode.SURROGATE,
        CreditMode.EXPLORATORY,
    ),
    max_optional: int = 2,
    horizon_years: float = 5.0,
    step_days: float = 30.0,
    max_components: int | None = None,
    catalog: dict[str, Therapy] | None = None,
    anchors: dict[str, TrialAnchor] | None = None,
    populations: dict[str, Population] | None = None,
) -> pd.DataFrame:
    """Score every regimen in every population and credit mode.

    ``max_components`` filters the *scored* space after enumeration, which makes the
    search auditable for a fixed polypharmacy budget without changing the available
    add-ons.
    """
    require_positive("horizon_years", horizon_years)
    require_positive("step_days", step_days)
    catalog = load_catalog() if catalog is None else catalog
    anchors = load_anchors() if anchors is None else anchors
    populations = load_populations() if populations is None else populations
    if population_ids is None:
        ids = tuple(sorted(set(populations) - set(DEFAULT_POPULATION_EXCLUSIONS)))
    else:
        ids = tuple(population_ids)
    unknown = sorted(set(ids) - set(populations))
    if unknown:
        raise ValueError(f"unknown populations: {unknown}")
    if not modes:
        raise ValueError("at least one credit mode is required")

    regimens = build_regimen_space(catalog, max_optional)
    if max_components is not None:
        regimens = tuple(regimen for regimen in regimens if len(regimen) <= max_components)
    days = time_grid(horizon_years, step_days)
    rows: list[dict[str, object]] = []
    for population_id in ids:
        population = populations[population_id]
        for regimen in regimens:
            for mode in modes:
                rows.append(
                    score_regimen(regimen, catalog, anchors, population, days, mode=mode).to_row()
                )
    return pd.DataFrame(rows)


def summary_table(frame: pd.DataFrame) -> pd.DataFrame:
    """One row per credit mode: how far the whole search gets."""
    if frame.empty:
        raise ValueError("empty search frame")
    rows = []
    for mode, group in frame.groupby("mode", sort=True):
        maxima = group["criteria_met"].max()
        at_max = group.loc[group["criteria_met"] == maxima]
        rows.append(
            {
                "mode": mode,
                "regimens": int(group["regimen"].nunique()),
                "populations": int(group["population_id"].nunique()),
                "scores_evaluated": int(len(group)),
                "max_criteria_met": int(maxima),
                "regimens_at_max": int(len(at_max)),
                "populations_at_max": int(at_max["population_id"].nunique()),
                "cures": int(group["is_cure"].sum()),
                "max_burden_reversal": float(group["burden_reversal"].max()),
                "max_myocardial_restoration": float(group["myocardial_restoration"].max()),
                "max_risk_normalisation": float(group["risk_normalisation"].max()),
                "max_randomised_proof": float(group["randomised_proof"].max()),
                "status": TAG,
            }
        )
    return pd.DataFrame(rows)


def population_best(frame: pd.DataFrame) -> pd.DataFrame:
    """The best regimen in each population and mode, by criteria then risk then size."""
    if frame.empty:
        raise ValueError("empty search frame")
    ordered = frame.sort_values(
        ["population_id", "mode", "criteria_met", "risk_normalisation", "n_components", "regimen"],
        ascending=[True, True, False, False, True, True],
        kind="stable",
    )
    best = ordered.groupby(["population_id", "mode"], as_index=False).first()
    return best[
        [
            "population_id",
            "mode",
            "regimen",
            "n_components",
            "criteria_met",
            "satisfied",
            "blocking",
            "baseline_risk_pct",
            "treated_risk_pct",
            "rrr_pct",
            "durable_driver_control",
            "burden_reversal",
            "myocardial_restoration",
            "risk_normalisation",
            "randomised_proof",
            "is_cure",
            "status",
        ]
    ].reset_index(drop=True)


def criteria_profiles(frame: pd.DataFrame) -> pd.DataFrame:
    """The distinct satisfied-criteria profiles the search actually produced."""
    grouped = (
        frame.groupby(["mode", "satisfied"], as_index=False)
        .agg(
            scores=("regimen", "size"),
            populations=("population_id", "nunique"),
            max_criteria=("criteria_met", "max"),
            example_regimen=("regimen", "first"),
        )
        .sort_values(["mode", "max_criteria", "scores"], ascending=[True, False, False])
    )
    grouped["status"] = TAG
    return grouped.reset_index(drop=True)


def criterion_cooccurrence(frame: pd.DataFrame) -> pd.DataFrame:
    """Can two criteria ever be met together? Counts across every scored regimen.

    A zero is the structural finding: it means no regimen in the search space, in any
    population or credit mode, satisfies both. The diagonal records single-criterion
    support and is not a co-occurrence.
    """
    if frame.empty:
        raise ValueError("empty search frame")
    met = {name: frame[name] >= THRESHOLD for name in CRITERIA}
    ever = {name: bool(met[name].any()) for name in CRITERIA}
    rows = []
    for left in CRITERIA:
        for right in CRITERIA:
            count = int((met[left] & met[right]).sum())
            both_attainable = ever[left] and ever[right]
            rows.append(
                {
                    "criterion_a": left,
                    "criterion_b": right,
                    "a_ever_satisfied": ever[left],
                    "b_ever_satisfied": ever[right],
                    "scores_satisfying_both": count,
                    "co_occurrent": count > 0 if left != right else None,
                    "incompatible": (both_attainable and count == 0) if left != right else None,
                    "status": TAG,
                }
            )
    return pd.DataFrame(rows)


def distance_to_cure(frame: pd.DataFrame) -> pd.DataFrame:
    """Per mode, the best score per criterion and the shortfall to the 0.80 bar."""
    if frame.empty:
        raise ValueError("empty search frame")
    rows = []
    for mode, group in frame.groupby("mode", sort=True):
        for name in CRITERIA:
            best = float(group[name].max())
            shortfall = max(0.0, THRESHOLD - best)
            rows.append(
                {
                    "mode": mode,
                    "criterion": name,
                    "best_score_in_search": best,
                    "required": THRESHOLD,
                    "shortfall": shortfall,
                    "attainable_in_this_evidence_space": best >= THRESHOLD,
                    "required_over_best": (THRESHOLD / best) if best > 0 else np.nan,
                    "status": TAG,
                }
            )
    return pd.DataFrame(rows)


def uplift_counterfactual(best: pd.DataFrame) -> pd.DataFrame:
    """What would one missing item buy? Counterfactual, never evidence.

    For each population's best regimen, raise one criterion to the bar and recount.
    The all-three column is the smallest set that reaches five criteria from a
    durable-plus-risk regimen; no single uplift ever does.
    """
    if best.empty:
        raise ValueError("empty best-regimen frame")
    rows = []
    for row in best.to_dict(orient="records"):
        base = int(row["criteria_met"])
        scores = {name: float(row[name]) for name in CRITERIA}
        grants = {
            "burden_reversal": max(scores["burden_reversal"], THRESHOLD),
            "myocardial_restoration": max(scores["myocardial_restoration"], THRESHOLD),
            "randomised_proof": max(scores["randomised_proof"], 1.0),
        }
        one = {
            name: base + int(value >= THRESHOLD and scores[name] < THRESHOLD)
            for name, value in grants.items()
        }
        all_three = base + sum(
            int(value >= THRESHOLD and scores[name] < THRESHOLD) for name, value in grants.items()
        )
        rows.append(
            {
                "population_id": row["population_id"],
                "mode": row["mode"],
                "regimen": row["regimen"],
                "criteria_met_now": base,
                "criteria_if_burden_fixed": one["burden_reversal"],
                "criteria_if_restoration_fixed": one["myocardial_restoration"],
                "criteria_if_proof_granted": one["randomised_proof"],
                "criteria_if_all_three": all_three,
                "gain_from_burden": one["burden_reversal"] - base,
                "gain_from_restoration": one["myocardial_restoration"] - base,
                "gain_from_proof": one["randomised_proof"] - base,
                "gain_from_all_three": all_three - base,
                "status": TAG,
            }
        )
    return pd.DataFrame(rows)


def restoration_lvef_equivalent(score: float = THRESHOLD) -> dict[str, float]:
    """Linear-in-score LVEF equivalent of a target restoration score.

    The conversion uses the single human anchor (score 0.50 at +3.9 LVEF points) and
    is *not* a prediction: the criterion is an ordinal evidence grade, not a
    dose-response curve. It is reported only to size the remaining gap.
    """
    require_fraction("score", score, allow_one=True)
    per_point = RESTORATION_ANCHOR_LVEF_POINTS / RESTORATION_ANCHOR_SCORE
    return {
        "target_score": float(score),
        "anchor_score": RESTORATION_ANCHOR_SCORE,
        "anchor_lvef_points": RESTORATION_ANCHOR_LVEF_POINTS,
        "implied_lvef_points": float(score) * per_point,
        "additional_lvef_points": float(score) * per_point - RESTORATION_ANCHOR_LVEF_POINTS,
        "multiple_of_anchor": float(score) / RESTORATION_ANCHOR_SCORE,
    }


def solution_report(
    frame: pd.DataFrame,
    summary: pd.DataFrame,
    best: pd.DataFrame,
    cooccurrence: pd.DataFrame,
    distance: pd.DataFrame,
    uplift: pd.DataFrame,
) -> str:
    """Plain-text report stating the verdict, the bound and the distance to a cure."""
    max_met = int(summary["max_criteria_met"].max())
    cures = int(summary["cures"].sum())
    strict = summary.loc[summary["mode"] == CreditMode.STRICT.value]
    strict_max = int(strict["max_criteria_met"].max()) if not strict.empty else 0
    never_satisfied = [
        name
        for name in CRITERIA
        if not bool(
            cooccurrence.loc[cooccurrence["criterion_a"] == name, "a_ever_satisfied"].iloc[0]
        )
    ]
    incompatible = cooccurrence.loc[
        cooccurrence["incompatible"].fillna(False)
        & (cooccurrence["criterion_a"] < cooccurrence["criterion_b"])
    ]
    lvef = restoration_lvef_equivalent()

    lines = [
        "EXHAUSTIVE SOLUTION SEARCH - every regimen, every population, every criterion",
        "=" * 78,
        "",
        DISCLAIMER,
        "",
        f"Search size: {int(summary['scores_evaluated'].sum()):,} regimen-population-mode scores "
        f"({int(summary['regimens'].max()):,} regimens x "
        f"{int(summary['populations'].max())} clinical IHD populations x {len(summary)} credit modes).",
        "Non-cohort rows are excluded by default: lifetime_exposure (a genetic scenario whose",
        "baseline equals the risk reference) and non_ischemic_cardiomyopathy (a diagnostic control).",
        "",
        "VERDICT",
        "-------",
        f"Maximum criteria met anywhere in the search: {max_met} of 5.",
        f"Maximum in strict credit: {strict_max} of 5.",
        f"Cures (all five criteria): {cures}.",
        "",
        "Why the bound holds (independent of the search):",
        "  1. Plaque-burden reversal is capped at 0.60 by the best imaging evidence "
        "(FLOWPROMOTE); no agent reaches the 0.80 bar.",
        "  2. Myocardial restoration is capped at 0.50 by the best human graft result "
        "(BioVAT-HF); no agent reaches 0.80.",
        "  3. Any multi-component regimen is an untrialled combination, so randomised "
        "proof is zero by rule. A single agent can carry proof, but then cannot carry "
        "durable driver control, restoration or a passing burden score.",
        "  => at most two criteria (durable driver control + risk normalisation) can "
        "co-occur, which is what the exhaustive count finds.",
        "",
        "Criteria never satisfied anywhere in the search:",
    ]
    if never_satisfied:
        for name in never_satisfied:
            lines.append(f"  - {name}")
    else:  # pragma: no cover - would mean the bound changed
        lines.append("  (none; the evidence space has changed and this report must be re-read)")
    lines.append("")
    lines.append("Pairs that are individually attainable but never satisfied together:")
    if incompatible.empty:  # pragma: no cover - would mean the bound changed
        lines.append("  (none; the evidence space has changed and this report must be re-read)")
    else:
        for row in incompatible.to_dict(orient="records"):
            lines.append(
                f"  - {row['criterion_a']} + {row['criterion_b']} "
                f"({int(row['scores_satisfying_both'])} scores)"
            )
    lines += [
        "",
        "DISTANCE TO THE BAR (best score anywhere / required)",
        "----------------------------------------------------",
    ]
    for row in distance.groupby("criterion", sort=False).first().reset_index().to_dict("records"):
        state = "met" if row["attainable_in_this_evidence_space"] else "NOT met"
        lines.append(
            f"  {row['criterion']:26s} {row['best_score_in_search']:.3f} / "
            f"{row['required']:.2f}  shortfall {row['shortfall']:.3f}  ({state})"
        )
    lines += [
        "",
        "COUNTERFACTUAL: WHAT ONE MISSING ITEM WOULD BUY (never evidence)",
        "---------------------------------------------------------------",
    ]
    for mode, group in uplift.groupby("mode", sort=True):
        lines.append(
            f"  {mode:12s} mean gain: burden +{group['gain_from_burden'].mean():.2f}, "
            f"restoration +{group['gain_from_restoration'].mean():.2f}, "
            f"proof +{group['gain_from_proof'].mean():.2f}, "
            f"all three +{group['gain_from_all_three'].mean():.2f}; "
            f"populations reaching 5/5 from all three: "
            f"{int((group['criteria_if_all_three'] >= 5).sum())}/{len(group)}"
        )
    lines += [
        "",
        "  Read the strict row with its budget in mind: these regimens add at most two",
        "  agents to standard care, which is why nominal strict risk normalisation stays",
        "  below the bar. A larger stack can raise strict risk (the composite reaches",
        "  0.819 nominally) but cannot move burden reversal or restoration, whose ceilings",
        "  are properties of the evidence, not of the number of drugs.",
        "",
    ]
    lines += [
        "",
        "WHAT A CURE SPECIFICATION WOULD REQUIRE",
        "---------------------------------------",
        "  A regimen that keeps durable driver control (one-time PCSK9/ANGPTL3 editing),",
        "  plus an agent whose plaque-regression evidence scores >= 0.80 (best now 0.60),",
        "  plus a graft whose remuscularisation evidence scores >= 0.80 (best now 0.50),",
        "  plus a positive randomised hard-outcome trial of that exact regimen.",
        "",
        f"  Linear-in-score LVEF reading of the restoration bar: {lvef['implied_lvef_points']:.2f} "
        f"points, i.e. +{lvef['additional_lvef_points']:.2f} points over the "
        f"+{lvef['anchor_lvef_points']:.1f} observed ({lvef['multiple_of_anchor']:.2f}x). "
        "This is an evidence-grade scaling, not a dose-response prediction.",
        "",
        "CLOSEST IMPLEMENTABLE PACKAGES",
        "------------------------------",
    ]
    for mode, group in best.groupby("mode", sort=True):
        row = group.sort_values(
            ["criteria_met", "risk_normalisation"], ascending=[False, False]
        ).iloc[0]
        lines.append(
            f"  {mode:12s} {row['regimen']}  "
            f"[{row['criteria_met']}/5; risk {100.0 * row['risk_normalisation']:.1f}% of excess removed]"
        )
    lines += [
        "",
        "VERDICT: no regimen in this evidence space is a cure. The search can prove the",
        "upper bound, but it cannot supply the missing plaque-regression effect, the missing",
        "remuscularisation effect, or the missing randomised trial. Those are experiments,",
        "not computations.",
        "",
    ]
    return "\n".join(lines)


def run_solution_study(
    output_dir: str | Path,
    population_ids: tuple[str, ...] | None = None,
    modes: tuple[CreditMode, ...] = (
        CreditMode.STRICT,
        CreditMode.SURROGATE,
        CreditMode.EXPLORATORY,
    ),
    max_optional: int = 2,
    horizon_years: float = 5.0,
    step_days: float = 30.0,
    max_components: int | None = None,
    include_full_scores: bool = False,
) -> dict[str, object]:
    """Run the search, write the artefacts and return the headline summary."""
    output = Path(output_dir)
    tables = output / "tables"
    reports = output / "reports"
    tables.mkdir(parents=True, exist_ok=True)
    reports.mkdir(parents=True, exist_ok=True)
    (output / "DISCLAIMER.txt").write_text(DISCLAIMER + "\n", encoding="utf-8")

    frame = search(
        population_ids=population_ids,
        modes=modes,
        max_optional=max_optional,
        horizon_years=horizon_years,
        step_days=step_days,
        max_components=max_components,
    )
    summary = summary_table(frame)
    best = population_best(frame)
    profiles = criteria_profiles(frame)
    cooccurrence = criterion_cooccurrence(frame)
    distance = distance_to_cure(frame)
    uplift = uplift_counterfactual(best)

    artefacts: list[str] = []
    for name, table in (
        ("search_summary.csv", summary),
        ("population_best.csv", best),
        ("criteria_profiles.csv", profiles),
        ("criterion_cooccurrence.csv", cooccurrence),
        ("distance_to_cure.csv", distance),
        ("uplift_counterfactual.csv", uplift),
    ):
        table.to_csv(tables / name, index=False)
        artefacts.append(str(tables / name))
    if include_full_scores:
        frame.to_csv(tables / "regimen_scores.csv", index=False)
        artefacts.append(str(tables / "regimen_scores.csv"))

    report = solution_report(frame, summary, best, cooccurrence, distance, uplift)
    report_path = reports / "solution_report.txt"
    report_path.write_text(report + "\n", encoding="utf-8")
    artefacts.append(str(report_path))

    lvef = restoration_lvef_equivalent()
    never_satisfied = [
        name
        for name in CRITERIA
        if not bool(
            cooccurrence.loc[cooccurrence["criterion_a"] == name, "a_ever_satisfied"].iloc[0]
        )
    ]
    payload = {
        "disclaimer": DISCLAIMER,
        "status": TAG,
        "config": {
            "populations": sorted(frame["population_id"].unique().tolist()),
            "modes": sorted(frame["mode"].unique().tolist()),
            "max_optional": max_optional,
            "max_components": max_components,
            "horizon_years": horizon_years,
            "step_days": step_days,
            "reference_risk": REFERENCE_RISK,
            "threshold": THRESHOLD,
        },
        "search": {
            "regimens": int(frame["regimen"].nunique()),
            "scores_evaluated": int(len(frame)),
            "max_criteria_met": int(summary["max_criteria_met"].max()),
            "max_criteria_met_strict": int(
                summary.loc[summary["mode"] == "strict", "max_criteria_met"].max()
            ),
            "cures": int(frame["is_cure"].sum()),
            "never_satisfied": never_satisfied,
            "incompatible_pairs": [
                [row["criterion_a"], row["criterion_b"]]
                for row in cooccurrence.loc[
                    cooccurrence["incompatible"].fillna(False)
                    & (cooccurrence["criterion_a"] < cooccurrence["criterion_b"])
                ].to_dict(orient="records")
            ],
        },
        "distance": {
            row["criterion"]: {
                "best": float(row["best_score_in_search"]),
                "required": float(row["required"]),
                "attainable": bool(row["attainable_in_this_evidence_space"]),
            }
            for row in distance.groupby("criterion", sort=False)
            .first()
            .reset_index()
            .to_dict(orient="records")
        },
        "restoration_lvef_equivalent": lvef,
        "outputs": artefacts,
    }
    summary_path = reports / "solution_summary.json"
    summary_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    artefacts.append(str(summary_path))

    return {
        "disclaimer": DISCLAIMER,
        "output_dir": str(output),
        "outputs": len(artefacts),
        "regimens": int(frame["regimen"].nunique()),
        "scores_evaluated": int(len(frame)),
        "max_criteria_met": int(summary["max_criteria_met"].max()),
        "cures": int(frame["is_cure"].sum()),
        "report": report,
    }
