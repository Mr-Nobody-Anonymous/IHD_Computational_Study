# Evidence audit notes: trial anchor verification and independent held-out datasets

Prepared by `evidence-auditor` for `model-builder` and `coordinator` (repo commit `2c41a83`, PR #5).
All values below are extracted from published peer-reviewed primary sources and checked against `src/ihd_solutions/provenance.py`, `data/solutions/trial_anchors.csv`, and `results/endgame/endgame_report_evidence_review_queue.csv`.

---

## 1. Audit of existing trial anchors (`trial_anchors.csv` and `endgame_report_evidence_review_queue.csv`)

Several entries in `data/solutions/trial_anchors.csv` and `results/endgame/endgame_report_evidence_review_queue.csv` contain citation mismatches, placeholder intervals, or minor follow-up/CI discrepancies relative to their primary journal publications:

| `anchor_id` | Issue found in repo files | Verified primary publication values |
|---|---|---|
| `COLCOT` | `source_url` points to `pubmed.ncbi.nlm.nih.gov/31733080/` (an unrelated Kaposi sarcoma study) | Tardif et al., *N Engl J Med* 2019;381(26):2497-2505. **PMID: `31733140`**, **DOI: `10.1056/NEJMoa1912388`**. N=`4,745` (`2,366` colchicine vs `2,379` placebo); median follow-up `22.6` months (`1.88` yr); primary MACE HR `0.77` (95% CI `0.61-0.96`, p=`0.02`). |
| `FOURIER` | `ci_low=0.78, ci_high=0.93` (matches ODYSSEY OUTCOMES rather than FOURIER) | Sabatine et al., *N Engl J Med* 2017. **PMID: `28304224`**. N=`27,564`; median follow-up `2.2` yr (`26` mo); primary MACE **HR `0.85` (95% CI `0.79-0.92`)**; LDL-C reduced by `56 mg/dL` (`1.45 mmol/L`, from `92` to `30 mg/dL`). |
| `IMPROVE-IT` | `ci_low=0.897, ci_high=0.978` | Cannon et al., *N Engl J Med* 2015. **PMID: `26039521`**. N=`18,144`; median follow-up `6.0` yr; primary MACE HR `0.936` (published abstract 95% CI `0.89-0.99`); time-weighted LDL-C difference `15.8 mg/dL` (`0.41 mmol/L`: `53.7` vs `69.5 mg/dL`). |
| `ZEUS` | `followup_years=3.0` and StockTitan press-release URL | Primary NEJM report (Nov 7, 2026): **PMID: `43001751`**, **DOI: `10.1056/NEJMoa2612126`**. N=`6,385` randomized (`6,376` evaluated); **median follow-up `33` months (`2.75` yr)**; 3-pt MACE HR `0.99` (95% CI `0.88-1.11`, p=`0.84`); hs-CRP `-64%`, free IL-6 `-76%`. |
| `LPA-HORIZON` | Encoded as placeholder `1.0, 1.0, 1.0` ("unpublished as of 2026-11-06"); `source_url` points to commentary `PMID: 42880684` | Primary NEJM report (Nov 2026): **PMID: `43001734`**, **DOI: `10.1056/NEJMoa2610159`**. N=`8,350` randomized (`8,322` primary efficacy); median follow-up `4.7` yr; 4-pt MACE `511/4,157` (`12.3%`) vs `503/4,165` (`12.1%`), **HR `1.02` (95% CI `0.90-1.15`, p=`0.76`)**. |
| `CLEAR-SYNERGY` | `source_url` points to ACC news page | Jolly et al., *N Engl J Med* 2025 (Epub Nov 17, 2024). **PMID: `39555823`**, **DOI: `10.1056/NEJMoa2405922`**. N=`7,062` (`322/3,528` [9.1%] vs `327/3,534` [9.3%]); median follow-up `3.0` yr; HR `0.99` (95% CI `0.85-1.16`, p=`0.93`). |
| `CANTOS-150` | `source_url` points to ACC summary page | Ridker et al., *N Engl J Med* 2017. **Primary PMID: `28845751`**, **DOI: `10.1056/NEJMoa1707914`** (note: `PMID: 28854377` is the lung cancer companion paper). N=`10,061` total; 150 mg vs placebo HR `0.85` (95% CI `0.74-0.98`, p=`0.021`); median `3.7` yr. |

Verified without material discrepancy (peer-reviewed primary IDs confirmed):
- `LODOCO2`: Nidorf et al., *N Engl J Med* 2020; **PMID: `33147835`**, **DOI: `10.1056/NEJMoa2021372`**, N=`5,522` (`2,762` vs `2,760`), median `28.6` mo (`2.38` yr), HR `0.69` (95% CI `0.57-0.83`).
- `CLEAR-OUTCOMES`: Nissen et al., *N Engl J Med* 2023; **PMID: `36876160`**, N=`13,970`, median `3.4` yr (`40.6` mo), HR `0.87` (95% CI `0.79-0.96`), placebo-corrected LDL-C `-29.2 mg/dL` (`0.76 mmol/L`) from baseline `139.0 mg/dL`.
- `ODYSSEY-OUTCOMES`: Schwartz et al., *N Engl J Med* 2018; **PMID: `30354953`**, N=`18,924`, median `2.8` yr, HR `0.85` (95% CI `0.78-0.93`).
- `BIOVAT-HF`: *N Engl J Med* 2026; **PMID: `42202318`**, **DOI: `10.1056/NEJMoa2513525`**, N=`20` enrolled (`16` at max 20-EHM dose, `12` at 3-month interim).
- `BROADWAY`: *N Engl J Med* 2025; **PMID: `40337982`**, **DOI: `10.1056/NEJMoa2415820`**, N=`2,530` (`1,686` obicetrapib vs `844` placebo), 1-year follow-up.

---

## 2. Independent held-out LDL-lowering RCT outcome tables (for `external_validation.py`)

None of the trials below appear in `src/ihd_solutions/provenance.py`, `data/solutions/trial_anchors.csv`, `src/ihd_solutions/regression.py`, or the CTT 2010 statin meta-analysis (`PMC2988224`, trials through 2009). They span PCSK9 mAbs, statin+ezetimibe in CKD, ezetimibe monotherapy in elderly primary prevention, and CETP inhibitors, providing an out-of-sample test of the CTT per-mmol/L transport model (`CTT_RR_PER_MMOL_L = 0.78`, `year1_benefit_fraction = 0.5`).

| Trial | Drug / comparator | N (active / ctrl) | Follow-up (yr) | Baseline LDL-C | Absolute LDL-C diff | Events (active / ctrl) | Observed HR/RR (95% CI) | Citation |
|---|---|---|---|---|---|---|---|---|
| **VESALIUS-CV** | Evolocumab vs placebo (high-risk, no prior MI/stroke) | 12,257 (6,129 / 6,128) | 4.6 (median) | 122 mg/dL overall; 115 mg/dL lipid substudy (2.98 mmol/L) | ~63-64 mg/dL (~1.63-1.66 mmol/L; achieved 45 vs 109 mg/dL at wk 48, -55%) | 3-pt MACE: 336 / 443 (5-yr KM 6.2% vs 8.0%); 4-pt MACE: 747 / 907 (13.4% vs 16.2%) | 3-pt MACE: **0.75 (0.65-0.86)**; 4-pt MACE: **0.81 (0.73-0.89)** | Bohula et al., *N Engl J Med* 2026;394:117-127; **PMID: `41211925`**, **DOI: `10.1056/NEJMoa2514428`** |
| **SHARP** | Simvastatin 20 mg + ezetimibe 10 mg vs placebo (CKD) | 9,270 (4,650 / 4,620) | 4.9 (median) | CKD cohort (published 2011, post-CTT 2010) | **0.85 mmol/L** (32.9 mg/dL) average | Major atherosclerotic events: 526 (11.3%) / 619 (13.4%) | RR **0.83 (0.74-0.94)**, p=0.0021 | Baigent et al., *Lancet* 2011;377:2181-2192; **PMID: `21663949`**, **DOI: `10.1016/S0140-6736(11)60739-3`** |
| **REVEAL** | Anacetrapib 100 mg vs placebo (ASCVD on atorvastatin) | 30,449 (15,225 / 15,224) | 4.1 (median) | 61 mg/dL (1.58 mmol/L) | **0.28 mmol/L** (11 mg/dL, -17%) by beta-quantification; 0.67 mmol/L (26 mg/dL, -41%) direct; non-HDL-C 0.44 mmol/L (17 mg/dL) | Major coronary events: 1,640 (10.8%) / 1,803 (11.8%) | RR **0.91 (0.85-0.97)**, p=0.004 | Bowman et al., *N Engl J Med* 2017; **PMID: `28847206`**, **DOI: `10.1056/NEJMoa1706444`** |
| **EWTOPIA 75** | Ezetimibe 10 mg + diet vs diet alone (age >=75, primary prev) | 3,796 rand; 3,411 analyzed (1,716 / 1,695) | 4.1 (median) | ~162 mg/dL (4.19 mmol/L) | ~11-12 mg/dL overall (~0.30 mmol/L; achieved ~120.5 vs ~132 mg/dL; 18 mg/dL [0.47 mmol/L] at 1 yr) | Primary composite: 89 (5.2%) / 133 (7.8%) | HR **0.66 (0.50-0.86)**, p=0.002 | Ouchi et al., *Circulation* 2019; **PMID: `31434502`**, **DOI: `10.1161/CIRCULATIONAHA.118.039415`** |
| **SPIRE-1** | Bococizumab 150 mg q2w vs placebo (baseline LDL-C >=70 mg/dL) | 16,817 (8,408 / 8,409) | 0.583 (7 mo median, stopped early) | 94 mg/dL (2.43 mmol/L) | Wk 14 between-arm -59.0% (~55.5 mg/dL / 1.43 mmol/L peak before ADA attenuation) | Primary MACE: 173 / 173 | HR **0.99 (0.80-1.22)**, p=0.94 | Ridker et al., *N Engl J Med* 2017;376:1527-1539; **PMID: `28353383`**, **DOI: `10.1056/NEJMoa1701488`** |
| **SPIRE-2** | Bococizumab 150 mg q2w vs placebo (baseline LDL-C >=100 mg/dL) | 10,621 (5,312 / 5,309) | 1.0 (12 mo median, stopped early) | 133.5 mg/dL (3.45 mmol/L) | -54.6% at wk 14 (~73 mg/dL / 1.89 mmol/L), attenuating to -40.6% at wk 52 (~54 mg/dL / 1.40 mmol/L) | Primary MACE: 179 / 224 | HR **0.79 (0.65-0.97)**, p=0.02 | Ridker et al., *N Engl J Med* 2017;376:1527-1539; **PMID: `28353383`**, **DOI: `10.1056/NEJMoa1701488`** |
| **HIJ-PROPER** | Pitavastatin + ezetimibe vs pitavastatin monotherapy (ACS) | 1,734 | 3.86 (median) | ~135 mg/dL (3.49 mmol/L) | **0.50 mmol/L** (19.5 mg/dL: achieved 65.1 vs 84.6 mg/dL) | N/A in summary (HR reported) | HR **0.89 (0.76-1.04)**, p=0.152 | Hagiwara et al., *Eur Heart J* 2017; **PMID: `28430910`**, **DOI: `10.1093/eurheartj/ehx162`** |
| **ACCELERATE** *(negative control / class stress test)* | Evacetrapib 130 mg vs placebo | 12,092 (6,038 / 6,054) | 2.17 (26 mo median) | 81.1 mg/dL (2.10 mmol/L) | ~25-30 mg/dL (~0.65-0.78 mmol/L; -31.1% vs +6.0% at 3 mo) | Primary MACE: 779 (12.9%) / 775 (12.8%) | HR **1.01 (0.91-1.11)**, p=0.91 | Lincoff et al., *N Engl J Med* 2017; **PMID: `28514624`**, **DOI: `10.1056/NEJMoa1609581`** |

Notes for external validation design:
- Core CTT-transport validation set (consistent lipid-lowering mechanisms): `VESALIUS-CV`, `SHARP`, `REVEAL` (using beta-quantification `0.28 mmol/L`), `EWTOPIA 75`, `HIJ-PROPER`, `SPIRE-1`, `SPIRE-2`.
- `SPIRE-1` (`7 mo`, HR `0.99`) and `SPIRE-2` (`12 mo`, HR `0.79`) specifically test the `year1_benefit_fraction = 0.5` ramp and short-duration exposure handling.
- `ACCELERATE` is a known CETP mechanism failure (despite LDL-C drop, no MACE reduction) and should be kept as a flagged stress-test / out-of-class failure check rather than pooled without comment.

---

## 3. Published serial hs-CRP and IL-6 time-course data (day 1-30 mechanism separation)

These published interventional time-course datasets are independent of `provenance.py` and directly test the inflammatory ODE cascade around days 14-28 and mechanism separation between LDL-lowering, IL-1 blockade, IL-6 receptor blockade, and colchicine:

1. **MRC-ILA Heart Study** (Morton et al., *Eur Heart J* 2015;36(6):377-384; **PMID: `25079365`**, **DOI: `10.1093/eurheartj/ehu272`**, N=`182` NSTE-ACS, 14-day subcutaneous anakinra [IL-1ra] 100 mg/day vs placebo):
   - **Days 1-7 hs-CRP AUC** (geometric mean, 95% CI): `21.98` (16.31-29.64) mg*day/L anakinra vs `43.50` (31.15-60.75) mg*day/L placebo (geometric mean ratio `0.51`, p=`0.0028`).
   - **Day 14 (end of 14-day treatment) hs-CRP**: `1.74` (1.28-2.39) mg/L anakinra vs `4.60` (3.21-6.59) mg/L placebo (p=`0.0001`).
   - **Day 14 IL-6**: `2.51` (2.04-3.08) pg/mL anakinra vs `3.82` (2.82-5.16) pg/mL placebo (p=`0.022`).
   - **Day 30 (16 days after stopping therapy, rebound signal) hs-CRP**: `3.50` (2.65-4.62) mg/L anakinra vs `2.21` (1.67-2.92) mg/L placebo (p=`0.022`). Day 30 IL-6 converged with no significant difference between arms.
   - *Model implication*: Directly tests reversible IL-1 blockade at day 14 and post-cessation rebound by day 30.

2. **Goflikicept (RPH-104) Phase 2a STEMI Trial** (Abbate et al., *Circulation* 2024 **PMID: `39133774`**, **DOI: `10.1161/CIRCULATIONAHA.124.069396`**; *J Cardiovasc Pharmacol* 2024 **PMID: `39642282`**, **PMCID: `PMC11617079`**, **DOI: `10.1097/FJC.0000000000001635`**; N=`102`, `34` per arm: placebo vs 80 mg vs 160 mg single SC dose):
   - **Days 1-28 hs-CRP AUC** (LS mean, 95% CI): `277.13` (202.68-378.94) mg*day/L placebo vs `130.07` (95.41-177.31) mg*day/L (80 mg) vs `131.27` (95.95-179.60) mg*day/L (160 mg). (Multiple-imputation sensitivity: `285.78`, `148.58`, `136.84` mg*day/L).
   - **Day 28 model-adjusted hs-CRP**: `2.57 mg/L` placebo vs `1.04 mg/L` goflikicept 160 mg (demonstrating sustained suppression through day 28 without the day-30 rebound of short-acting anakinra).

3. **VCU-ART3** (Abbate et al., *J Am Heart Assoc* 2020;9(5):e014941; **PMID: `32122223`**, **PMCID: `PMC7070183`**, **DOI: `10.1161/JAHA.119.014941`**, N=`99` STEMI, anakinra QD/BID vs placebo for 14 days):
   - Admission median CRP: `4.8 mg/L` (IQR 2.3-8.9).
   - Pooled VCU-ART 14-day hs-CRP AUC: `75.48` (IQR 41.7-147.47) mg*day/L anakinra vs `222.82` (IQR 117.22-399.28) mg*day/L placebo (p<0.001).

4. **COLCHICINE-PCI** (Shah et al., *Circ Cardiovasc Interv* 2020; **PMID: `32295435`**, N=`280` biomarker substudy, acute pre-PCI colchicine vs placebo):
   - **24h post-PCI median percent change**:
     - IL-6: `+76%` (IQR -6% to 898%) colchicine vs `+338%` (IQR 27% to 1264%) placebo (p=`0.02`).
     - hs-CRP: `+11%` (IQR -14% to 80%) colchicine vs `+66%` (IQR 1% to 172%) placebo (p=`0.001`).

5. **MIRACL Statin Inflammatory Substudy** (Kinlay et al., *Circulation* 2003;108(13):1560-1566; N=`2,402` ACS, atorvastatin 80 mg/day vs placebo over 16 weeks):
   - High-dose atorvastatin lowered **CRP by 34%** relative to placebo (p<0.001), whereas **plasma IL-6 showed no statistically significant difference** between atorvastatin 80 mg and placebo.
   - *Structural mechanism-separation implication*: In the current ODE (`inflammation.py`), LDL-lowering (`oxldl_reduction`) acts upstream of NF-kB/NLRP3/IL-1/IL-6, which forces LDL-lowering to suppress IL-6 and NF-kB identically. Empirical human data from MIRACL (plus RESCUE **PMID: `34015342`** / Kleveland et al. *Eur Heart J* 2016 N=`117`, where tocilizumab cut hospitalized hs-CRP AUC from `4.2` to `2.0 mg/L*h`, p<0.001, while transiently raising circulating IL-6 via receptor blockade) show that statin/LDL-lowering acts primarily via hepatic/non-IL-6 CRP attenuation or distinct lipid-inflammatory coupling rather than reducing circulating IL-6 identically to NF-kB/IL-1 blockade.

---

## 4. Primary segment-level myocardial viability recovery counts by LGE transmurality band

### Root cause of the `0.44 -> 0.43` defect in `revival.TRANSMURALITY_RECOVERY`
`src/ihd_solutions/revival.py` currently defines:
```python
TRANSMURALITY_RECOVERY = {
    "no_lge": 0.91,
    "lge_1_50": 0.44,
    "lge_51_75": 0.43,
    "lge_over_75": 0.08,
}
```
and cites `"Kim et al., Circulation 2000; AJR 2005 segmental recovery tables"`. Both citations are inaccurate, and the `0.43` entry is mapped to the wrong transmurality range:
- **Van Hoe & Vanderheyden (*AJR Am J Roentgenol* 2004;182(1):95-102; PMID: `14684520`; DOI: `10.2214/ajr.182.1.1820095`)** reported recovery rates of **`91%` for no delayed hyperenhancement**, **`43%` for delayed hyperenhancement with transmural extent `<= 75%` (i.e., 1-75% combined)**, and **`8%` for `> 75%`**. Putting `0.43` onto `lge_51_75` mis-assigned a `1-75%` pooled number to the `51-75%` band.
- Meanwhile, Kim et al. was published in *N Engl J Med* 2000 (not *Circulation* 2000).

### Verified primary segment-level counts (`recovered / total`)

1. **Kim et al., *N Engl J Med* 2000;343(20):1445-1453** (**PMID: `11078769`**, **DOI: `10.1056/NEJM200011163432003`**; N=`804` dysfunctional segments, `425` recovered):
   - `0%` (no LGE): **`256 / 329`** (`0.7781`, reported `78%`)
   - `1-25%`: **`109 / 183`** (`0.5956`, reported `60%`)
   - `26-50%`: **`46 / 110`** (`0.4182`, reported `42%`)
   - **Pooled `1-50%`**: **`155 / 293`** (`0.5290`)
   - **`51-75%`**: **`13 / 124`** (`0.1048`, reported `10%`)
   - **`>75%`**: **`1 / 58`** (`0.0172`, reported `2%`)

2. **Choi / Rim et al., *J Am Soc Echocardiogr* 2006;19(10):1211-1219** (**PMID: `17000359`**, **DOI: `10.1016/j.echo.2006.04.027`**; N=`150` dysfunctional infarct-related segments, `40` recovered):
   - `0%` (no LGE): **`15 / 15`** (`1.0000`)
   - `1-25%`: **`16 / 20`** (`0.8000`)
   - `26-50%`: **`3 / 39`** (`0.0769`)
   - **Pooled `1-50%`**: **`19 / 59`** (`0.3220`)
   - **`51-75%`**: **`2 / 26`** (`0.0769`)
   - **`>75%`**: **`4 / 50`** (`0.0800`)

3. **Exact combined segment-level counts across both studies (N=`954` dysfunctional segments, `465` recovered)**:
   - `no_lge` (`0%`): **`271 / 344`** = **`0.7878`** (`78.8%`)
   - `lge_1_25` (`1-25%`): **`125 / 203`** = **`0.6158`** (`61.6%`)
   - `lge_26_50` (`26-50%`): **`49 / 149`** = **`0.3289`** (`32.9%`)
   - **`lge_1_50` (`1-50%` pooled)**: **`174 / 352`** = **`0.4943`** (`49.4%`)
   - **`lge_51_75` (`51-75%`)**: **`15 / 150`** = **`0.1000`** (`10.0%`)
   - **`lge_over_75` (`>75%`)**: **`5 / 108`** = **`0.0463`** (`4.6%`)

Supporting meta-analytic context: **Romero et al., *JACC Cardiovasc Imaging* 2012;5(5):494-508** (**PMID: `22595157`**, **DOI: `10.1016/j.jcmg.2012.02.009`**) established the `50%` transmurality threshold across prospective cohorts (LGE-CMR pooled sensitivity ~`95%`, specificity ~`51%`, NPV ~`90%`).

Whether `@model-builder` uses Kim et al. (2000) directly (`256/329=0.778`, `155/293=0.529`, `13/124=0.105`, `1/58=0.017`) or the two-study exact pooled counts (`271/344=0.788`, `174/352=0.494`, `15/150=0.100`, `5/108=0.046`), the step across the `50%` mid-wall boundary is `0.394` to `0.424` (compared to the defective `0.01`), cleanly resolving `gaps.transmurality_reviewer_check()` with traceable `n_recovered / n_total` provenance.
