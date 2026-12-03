# Exhaustive solution search: is there *any* cure in the evidence space?

**Short answer: no. The search finds a maximum of 2 of 5 criteria, 0 cures, and a
structural reason that no larger stack can do better.** This document reports the
search, the bound, and the exact distance between the best available package and a
cure. Nothing here is a treatment recommendation.

```bash
python run_solutions.py solve          # -> results/solution_search/ (8 artefacts)
python run_solutions.py solve --full-scores   # adds the complete 51,357-row table
```

---

## The question this answers

The rest of the repository asks whether a *particular* construct works: REVERT-1,
ATLAS-1 to ATLAS-5F, the best-of-breed composite, the revived graft. Those are
designs. This study asks the complementary question:

> Across **everything in the evidence ledger** — every admissible regimen, every
> clinical population, every credit mode — does any combination satisfy all five
> cure criteria?

The answer does not depend on which construct is fashionable. It is a property of
the evidence.

## What was searched

| item | count |
|---|---|
| Regimens | **1,007** (standard care + up to 2 add-ons, plus every monotherapy) |
| Clinical IHD populations | **17** (19 registered, minus 2 non-cohort rows) |
| Credit modes | **3** (strict, surrogate, exploratory) |
| Regimen–population–mode scores | **51,357** |

The two excluded populations are not clinical cohorts: `lifetime_exposure` is a
Mendelian-randomisation scenario whose baseline equals the low-risk reference (so
risk normalisation is undefined), and `non_ischemic_cardiomyopathy` is a diagnostic
control. They remain available through `--populations` and are deliberately not
counted in a cure search.

Regenerative therapies are **included**. The event-only pipeline excludes them; doing
so here would make the myocardial-restoration criterion unreachable by construction.
Each therapy also appears as a monotherapy so the randomised-proof criterion can be
scored at all.

## Scoring rules (unchanged from the rest of the repository)

| criterion | source | combination rule |
|---|---|---|
| `durable_driver_control` | one-time PCSK9/ANGPTL3 editing | maximum over components |
| `burden_reversal` | imaging anchors (ASTEROID, GLAGOV, FLOWPROMOTE) | maximum |
| `myocardial_restoration` | human graft data (BioVAT-HF, RiHEART, ...) | maximum |
| `risk_normalisation` | simulated 5-year cumulative incidence, excess-risk removed | simulated per regimen |
| `randomised_proof` | evidence tier | **0 for any combination**; tier score for one agent |

A criterion counts as met at **≥ 0.80**. Criteria are never summed: two half-effective
regeneration procedures do not make one restored heart. An untrialled combination
never inherits its components' proof.

## Result

| mode | maximum criteria met | populations at that maximum | cures |
|---|---|---|---|
| strict | **1 / 5** | 17 / 17 | 0 |
| surrogate | **2 / 5** | 1 / 17 | 0 |
| exploratory | **2 / 5** | 15 / 17 | 0 |

### Why no larger stack can do better

This is the load-bearing argument, and it is independent of the enumeration:

1. **Plaque-burden reversal is capped at 0.60.** The best imaging evidence
   (FLOWPROMOTE, ezetimibe + rosuvastatin: non-calcified volume −28.2%, calcified
   volume unchanged) is scored 0.60. No agent in the catalogue reaches 0.80, and
   adding agents cannot raise a maximum-combined score.
2. **Myocardial restoration is capped at 0.50.** The best human result
   (BioVAT-HF: +3.9 LVEF points in 16 patients, uncontrolled) is scored 0.50. No
   agent reaches 0.80.
3. **Randomised proof is zero for every combination** by the repository's own rule.
   A single agent can carry proof (statin, PCSK9 antibody, ...), but a single agent
   cannot supply durable driver control, restoration, or a passing burden score.

The search confirms the consequence: two criteria are **never satisfied anywhere**
(`burden_reversal`, `myocardial_restoration`), and — among the criteria that *are*
individually attainable — randomised proof is **never satisfied together with**
durable driver control or risk normalisation.

| pair | scores satisfying both |
|---|---|
| durable driver control + risk normalisation | thousands |
| durable driver control + randomised proof | **0** |
| risk normalisation + randomised proof | **0** |
| burden reversal + anything | **0** (burden never passes) |
| myocardial restoration + anything | **0** (restoration never passes) |

This is the structural reason a cure is not hiding in the catalogue. The agents that
are **proven** are not the agents that are **durable** or **restorative**, and the
agents that are durable or restorative have never been tested on hard outcomes.

## Distance to the bar

| criterion | best score anywhere | required | shortfall |
|---|---|---|---|
| durable driver control | 1.000 | 0.80 | 0.00 |
| burden reversal | **0.600** | 0.80 | **0.20** |
| myocardial restoration | **0.500** | 0.80 | **0.30** |
| risk normalisation | 1.000 (exploratory); 0.740 strict at this budget | 0.80 | 0.00–0.06 |
| randomised proof | 1.000 (monotherapy only) | 0.80 | 0.00, but never with the two above |

Reading the restoration gap on the model's own linear-in-score scale: the 0.80 bar
implies **+6.24 LVEF points**, i.e. **+2.34 points (1.60×)** over the +3.9 observed in
BioVAT-HF. That conversion is an evidence-grade scaling, not a dose-response
prediction. The plaque shortfall is a score shortfall, not a physical percentage.

## What one missing item would buy — counterfactual, never evidence

For each population's best regimen, raise one criterion to the bar and recount:

| mode | burden fixed | restoration fixed | proof granted | all three |
|---|---|---|---|---|
| strict | +1 | +1 | +0.94 | +2.94; **0/17 reach 5/5** |
| surrogate | +1 | +1 | +1 | +3.00; **1/17 reach 5/5** |
| exploratory | +1 | +1 | +1 | +3.00; **15/17 reach 5/5** |

No single item closes the gap. Even granting all three, the strict row misses five
because at the two-add-on budget nominal strict risk normalisation is below the bar;
a larger stack can raise strict risk (the composite reaches 0.819 nominally) but
cannot move burden or restoration. Those ceilings are properties of the evidence, not
the number of drugs.

**A cure specification would therefore require all four of:**

1. durable driver control (already demonstrated in principle by one-time editing);
2. a plaque-regression effect scored ≥ 0.80 (best now 0.60);
3. a remuscularisation effect scored ≥ 0.80 (best now 0.50);
4. a positive randomised hard-outcome trial of **that exact regimen**.

Items 2–4 are experiments and evidence, not computations. The search can tell you
what to measure; it cannot measure it.

## Closest implementable packages

| mode | regimen | criteria | excess risk removed |
|---|---|---|---|
| strict | aspirin + BP intensification + CTX310 ANGPTL3 editing + high-intensity statin | 1/5 | 66.1% |
| surrogate | aspirin + retatrutide + high-intensity statin + VERVE-102 PCSK9 base editing | 2/5 | 85.5% |
| exploratory | aspirin + canakinumab (TET2-guided) + CTX310 + high-intensity statin | 2/5 | 100% |

These are **scenarios on top of standard care**, not recommendations. The exploratory
row is the most permissive credit mode and is shown to make the ceiling visible.

## Honest limits

- The five scores are **ordinal evidence grades**, not physiological quantities.
  The 0.80 bar is the repository's definition of "criterion met", chosen before this
  search and unchanged by it.
- Credit modes are not interchangeable. Only strict uses randomised hard-outcome
  evidence in a matching or explicitly transportable population; surrogate and
  exploratory are scenario analyses.
- This module reports **point estimates**. Trial-uncertainty propagation belongs to
  `audit-evidence`, whose strict-mode finding is that the nominal risk-normalisation
  pass is not robust (probability of target ≈ 0). Read the 2/5 nominal maximum as an
  upper bound that uncertainty can only lower.
- The two-add-on budget is a scenario choice. `--max-optional 3` or `--max-optional 4`
  enlarges the space; it cannot change the caps, but it does raise strict risk
  normalisation and is the right sensitivity check before quoting a package.
- No external validation data were used. None of this is a patient-level prediction,
  a trial result, or a treatment recommendation.

## Verdict

**No solution exists in the current evidence space.** The exhaustive search confirms
what the audits and the ATLAS programme each found from a different direction: the
missing pieces are a larger plaque-regression effect, a larger remuscularisation
effect, and randomised proof of the exact combination. Those cannot be simulated into
existence — only measured.
