# Input sources (US, payer perspective; base case 50-year-old non-Hispanic White men)

The `status` column in each table means:

- **SOURCED**: taken from, or derived arithmetically from, the source cited.
- **ASSUMPTION**: no direct source. The value and the reasoning are given so a
  reviewer can challenge it.
- **DUMMY**: placeholder with no source. None are left. The workup branch
  probabilities now come from the literature (below) until local counts
  are entered in `inputs/counts.csv`, which then overrides them.

`baseline_risks.csv` and `cohort.csv` are built from the raw tables in `data-raw/raw/` by
`data-raw/make_us_inputs.R`. Edit the script, not the CSVs.

## Galleri test performance (`parameters.csv`)

| Parameter | Value | Derivation |
|---|---|---|
Since November 2026 the model uses the **marketed (PMA) Galleri test** as reported to the FDA (GRAIL executive summary, Molecular and Clinical Genetics Panel, 23 September 2026 [62]): the stored PATHFINDER 2 and NHS-Galleri samples rerun with the final classifier. Raw counts with table and figure numbers: `data-raw/raw/galleri_es_accuracy.csv`; every value below is derived by `Rscript data-raw/galleri_es_accuracy.R`.

| Parameter | Value | Derivation |
|---|---|---|
| `sens_ep_eso` | 0.642 (0.453-0.796) | 12-month episode sensitivity for esophageal cancer, random-effects pooled PATHFINDER 2 (1/2) and NHS-Galleri round 1 (17/26) [62, Table 33] |
| `sens_ep_stom` | 0.466 (0.200-0.753) | Same for stomach: PATHFINDER 2 1/4, NHS-Galleri 4/7 [62, Table 33] |
| `screen_early_share` | 0.182 (4/22; 0.07-0.39) | Galleri-detected esophageal (18: stage I 0, II 2, III 10, IV 5, NA 1) and stomach (5: II 2, III 2, IV 1) cancers at stage I-II [62, Figure 12]. Earlier test version, PATHFINDER 2: 0 of 3 staged |
| `cso_acc` | 0.926 (338/365) | CSO prediction correct among true positives: PATHFINDER 2 100/106, NHS-Galleri 238/259 [62, Tables 19, 31]. Only an esophagus/stomach CSO sends a person to EGD |
| **Stage-specific sensitivity (derived)** | stage I-II 7.3%, stage III-IV 43.4% (esophagus); 6.8%, 40.5% (stomach) | `galleri_stage_sens()`: episode sensitivity counts cancers diagnosed within 12 months of a negative test as misses, so it is not the chance of detecting a preclinical cancer. With each cancer type as a two-stage preclinical process (sojourn, SEER late share), the late-stage sensitivity of esophagus and stomach and one early/late ratio are solved so that the model reproduces `sens_ep_eso` × `cso_acc`, `sens_ep_stom` × `cso_acc` and `screen_early_share` exactly (US, all races, ages 50-79). Re-solved in every PSA draw |
| `sens_g_other` | 0.0054 (0.0021-0.0137) | PATHFINDER 2: 4 of 431 cancers outside the esophagus/stomach were given a stomach/esophagus CSO (Extended Data Fig. 4) [1], scaled by the PMA test's lower CSO error ((1 − 0.926) / (1 − 0.873)) |
| `sens_g_rep_ratio` | 0.775 (0.67-0.90) | Multiplier on Galleri sensitivity (upper GI and other cancers) in every round after the first. NHS-Galleri episode sensitivity for the 12 prespecified cancers was 63.4% in round 1 and 47.6% / 50.7% in rounds 2-3 (Neal 2026, doi:10.1038/s41591-026-04652-8): 49.2 / 63.4 = 0.775. The model already depletes the prevalent pool; this captures lower detectability of newly arisen cancers. Stage of MCED-detected cancers did not improve in repeat rounds (stage I-II 39.6%, 40.2%, 37.0%), so `p_late_screen` is the same in every round. |
| `p_fn_persist` | 0 (scenario 1) | **ASSUMPTION**. Share of cancers missed by Galleri that stay undetectable by Galleri at later rounds (non-shedding tumours). They move to a `pre_m` state that progresses like any undiagnosed cancer but cannot test +ve. Base case 0 = each round independent; the scenario "Missed cancers stay missed" sets 1. |
| `fpr_g_es` | 0.0000810 (0.0000316-0.000200) | PMA false-positive rate, all CSOs, PATHFINDER 2 + NHS-Galleri: 164 / 71,034 = 0.231% [62, Tables 13, 25] × share of false positives with a stomach/esophagus CSO, 4/114 (PATHFINDER 2, MCED-V2, Suppl. Table S7 [1]; not reported for the PMA test). Scenario: earlier test version 0.0127% (4/31,567) |
| `fp_kappa` | 3.16 | Person-level persistence of false positives. Real-world retests after a positive test and a negative workup: 32 of 132 people without cancer tested positive again (Westgate et al., cited in [62]), so P(+ again | + once, no cancer) = 0.242 = (mκ + 1)/(κ + 1). All CSOs; retest within 6 months; short follow-up. Scenario: independent tests (κ = 10^6) |
| Workup yield | from your counts | Galleri accuracy sets how many people test +ve and how many of them have cancer. Your workup counts set the procedures per person worked up and the share of those cancers the workup finds: found ÷ (found + missed despite workup). |
| `p_late_screen` | 0.47 | Other-site cancers found by the upper GI workup only. Upper GI cancers keep the stage they are found in (natural history). |

## Galleri +ve workup (literature values until local counts are added)

Searched in PubMed and Consensus in November 2026. No study reports a
step-by-step workup for an esophagus/stomach cancer signal, so each branch
is derived from the closest published anchor. Your `counts.csv` replaces
all of these.

| Parameter | Value | Derivation |
|---|---|---|
| `p_egd_pos` | 0.50 | **Validation target only since Nov 2026** (the model's EGD +ve share now follows from Galleri sensitivity, prevalence and EGD sensitivity; base case 45.6%). PPV of the stomach/esophagus signal 64.6% (NHS-Galleri, 3 rounds) × first signal-origin prediction correct 87% (real-world, 111,080 tests) × EGD sensitivity 88.7%. Cross-check: the model's own Galleri accuracy inputs give a PPV of 67.6% among E/S positives, close to the 64.6% observed. |
| `p_ent_route` | 0.30 | **ASSUMPTION**: a local pathway choice, so there are no published data. |
| `p_ent_pos` | 0.10 | **ASSUMPTION**: only case series exist (3 early oropharyngeal cancers found after a Galleri head and neck signal). |
| `p_pet_pb`, `p_pet_incid` | 0.087, 0.159 | **ASSUMPTION**, anchored on PATHFINDER 2: PET/CT after a negative targeted workup found cancer in 7/63 (11.1%). Half of that yield is assumed to come from pancreatobiliary findings (70% malignant × EUS sensitivity 91%) and half from incidental findings (one-third malignant). |
| `p_pb_malig`, `eus_tissue_sens` | 0.50, 0.91 | Replace `p_eus_pos`, `p_eus_neg` (Nov 2026). **ASSUMPTION** (user decision, 1 Dec 2026): 50% of PET pancreatobiliary findings malignant; EUS-guided tissue acquisition sensitivity 91%. |
| `p_miss` | 0.034 | PATHFINDER 2: 4 of about 117 positives with no cancer at diagnostic resolution had cancer diagnosed within 12 months. This matches the study's ratio of cancers found to missed among positives (173 vs 4). Scenario: 17.8% of NHS-Galleri round-1 false positives had cancer diagnosed over the next 2 rounds (includes new cancers). |
| `p_incid_cancer` | 0.33 | Incidental FDG PET/CT findings are malignant about one-third of the time (thyroid 30.8%, meta-analysis of 5,151 nodules; breast 33.5%; prostate 21.3%). Scenario: 19.4% (nationwide Dutch thyroid cohort). |

## Natural history

| Parameter | Value | Derivation |
|---|---|---|
| `sojourn_years` | 2.37 (SE 0.27) | Mean sojourn time of gastric cancer, 2.37 years (95% CI 1.92-2.96). The same value is used for esophageal cancer (**ASSUMPTION**). |
| Stage at symptomatic diagnosis (`late_eso`, `late_stom`, `or_late_clin`) | calibrated by site, race, sex and age | SEER 2010-2016 stage distribution (CSR Tables 8.8, 24.8): share regional or distant among staged cases, esophagus and stomach separately, by sex for all races, White (used for NHW) and Black (used for NHB); other groups use all races. At each age the model's late-stage share is the site-weighted mix for that subgroup (Kunzmann groups shift it toward esophagus), so symptomatic diagnoses reproduce SEER stage exactly (checked in tests). `or_late_clin` (odds ratio, 1 in the base case) carries uncertainty in PSA. **ASSUMPTION**: no within-group variation of stage by age. |
| `m_early` | 0.079 | SEER 5-year relative survival for localized disease (esophagus 48.6%, stomach 78.1%; weighted 66.1%), converted to a constant annual risk: 1 − S^(1/5). |
| `m_late` | 0.286 | The same conversion for regional and distant disease (esophagus 29.1% / 5.3%, stomach 39.0% / 8.1%; stage-weighted 18.6%). A constant annual risk understates deaths in the first years. |
| `sens_egd` | 0.887 | 11.3% of upper GI cancers were missed at an EGD within the previous 3 years. |
| Calibration targets `inc_eso`, `inc_stom` | by race/ethnicity, sex and single year of age | SEER 21 age-specific incidence 2013-2017 (CSR Tables 8.7, 24.7) for all races, White and Black, interpolated log-linearly from 5-year bands to single years (85+ held flat). Non-Hispanic White = White × NHW/White age-adjusted ratio; non-Hispanic Black = Black (all ethnicities, proxy); Asian/Pacific Islander, American Indian/Alaska Native and Hispanic = all races × the group's age-adjusted ratio (CSR Tables 8.15, 24.15). **ASSUMPTION**: the age pattern is proportional across these groups. |
| Onset of preclinical cancer | calibrated | Solved year by year so that symptomatic presentation without screening equals the SEER target at every age (exact fit; checked in tests). Preclinical prevalence at the start age follows from the first year's target. Re-solved in every PSA draw. |
| `inc_other` | by race/ethnicity, sex, age | All-site incidence (Table 2.7, race ratios Table 2.15) minus esophagus and stomach. Cancers elsewhere available to the Galleri workup: incidence × sojourn time at the first screen, incidence × interval at later screens. **ASSUMPTION**. |
| `mort_other` | qx by single year, race/ethnicity and sex | NCHS United States Life Tables, 2024 (NVSR 75-5), Tables 2-3, 5-6, 8-9, 11-12, 14-15, 17-18. Extracted values reproduce the published life expectancy at 50 exactly. **Cause-deleted**: esophageal and stomach cancer deaths are removed, q_other = 1 - (1 - qx) / (1 - q_ugi), with q_ugi from SEER U.S. death rates 2013-2017 by age, sex and race (CSR Tables 8.7, 24.7; race-scaled with Tables 8.15, 24.15 like incidence). Upper GI cancer is about 2% of deaths at 50-65 and under 1% after 85. |
| `eac_share` | by race/ethnicity | Adenocarcinoma share of esophageal cancer, SEER 2013-2017 (CSR Table 8.22): all 64.3%, White 71.4% (used for NHW), Black 20.4%, API 26.3%, AI/AN 57.4%, Hispanic 56.7%. |
| Kunzmann groups (settings) | 35.66% flagged, capture 77.5% (both sexes); RR 2.17 / 0.35 | GRADE evidence profile supplied 26 Nov 2026 ("Should upper endoscopy be used to screen for HGD/EAC in a targeted population with increased risk for EAC?"): Kunzmann score ≥ 8, one study (n = 95,200), sensitivity 77.5% (95% CI 76-79%), specificity 64.4% (63-65%), prevalence 0.132% over 10 years; per 10,000 tested 10 TP, 3 FN, 6,431 TN, 3,556 FP: about 3 missed cases of advanced neoplasia (HGD/EAC) per 10,000 over 10 years for referring about 36% to endoscopy. Flagged share = (10 + 3,556) / 10,000 = 0.0132% x 77.5% + 99.868% x 35.6%. Certainty very low (case-control design; indirectness). **ASSUMPTION**: pooled values applied to both sexes, although sex is one of the score's items (men are flagged more often); RRs act on the EAC share of esophageal cancer only. The previous sex-specific split (59.7% / 3.5%) is retired. |
| `cohort.csv` | base case | 50-year-old non-Hispanic White men, split 35.66% / 64.34% by Kunzmann score (linked to settings). |
| Screening schedule | settings | Annual Galleri from the start age to 85. Kunzmann: one-time score and one-time EGD for a score ≥ 8 at the start age (`kunz_egd_rounds` = 1). Galleri sensitivity is lower after the first round (`sens_g_rep_ratio`); screen-detected stage mix is the same in every round (NHS-Galleri). |

## Harms

| Parameter | Value | Derivation |
|---|---|---|
| `p_perf_egd` | 0.0002 (0.00009-0.0004) | EGD perforation 1/2,500-1/11,000 diagnostic EGDs (ASGE 2012); 0.03% for EGD alone (Bhatia 2008, doi:10.1002/jhm.289). Applies to every EGD in both screening arms. |
| `p_death_perf` | 0.0975 (0.059-0.136) | Pooled mortality of non-surgical iatrogenic esophageal perforation, 25 studies, 596 patients (Papaconstantinou 2026, doi:10.1007/s00464-026-12834-1); 13.2% for iatrogenic perforation in an earlier meta-analysis (Biancari 2013, doi:10.1007/s00268-013-1951-7). A fatal perforation ends the workup. |
| `sae_eus` | 0.0004 | EUS perforation 0.02-0.06%. |
| `sae_eus_samp` | 0.0062 | EUS-FNA bleeding (≈0.18%) + pancreatitis (0.44%). |
| `p_death_sae` | 0.1 | **ASSUMPTION**. Case fatality of the other serious adverse events (ENT, EUS, EUS sampling). A scenario sets `p_death_perf` to 0.5, which reproduces ASGE's quoted EGD mortality of about 1/10,000. |
| `sae_ent` | 0.0001 | **ASSUMPTION** |
| `msv_pet` | 14.0 (SE 1.3) | PET-CT with low-dose CT. A scenario uses 24.4 mSv (with diagnostic CT). |
| `risk_per_sv` | 0.041 | ICRP 103 nominal risk coefficient for adults. |

## Costs (2025 USD, Medicare rates as the payer proxy)

Every cost is stored with its published price and price year (`price_value`,
`price_year` in `parameters.csv`) and inflated to `cost_year` (settings,
2025) with the CPI-U medical care index (BLS CUUS0000SAM annual averages,
`data-raw/raw/cpi_medical_care.csv`) by `data-raw/inflate_costs.R`; SE and
ranges scale with the value. Factors to 2025: 2019 ×1.165, 2023 ×1.057,
2024 ×1.030. Prices dated 2026 (ENT) are used as 2025 (no index yet).
Values below are as published.

| Parameter | Value | Derivation |
|---|---|---|
| `c_galleri` | 949 | List price (not covered by Medicare). |
| `c_egd` | 1,001 | CPT 43239, 2024: OPPS $864.59 + physician $136.48. |
| `c_eus` | 2,134 | CPT 43237, Medicare 2026: hospital outpatient APC 5302 $1,960.47 + physician (facility) $173.79 [66]. |
| `c_eus_samp` | 257 | Sampling increment, Medicare 2025: CPT 43238 vs 43237 physician fee +$35.58 (same hospital APC) + cytopathology of the aspirate CPT 88173 $166.26 + on-site adequacy CPT 88172 $54.67 [66, 67]. Applied only when a malignant lesion is sampled. |
| `c_pet` | 1,459 | CPT 78815, OPPS, July 2025 (facility component only). |
| `c_ent` | 127 | CPT 31575, non-facility, 2026 (excludes the office visit). |
| `c_tx_first_early` | 45,063 | Initial-phase cost of cancer care (USD 2023). |
| `c_fu_early` | 7,141 | Continuing-phase cost. |
| `c_eol` | 121,746 | Last-year-of-life cost. |
| `c_tx_first_late` | 156,982 | First-year cost of stage IV stomach cancer. |
| `c_fu_late` | 21,423 | 3 × the continuing-phase cost. **ASSUMPTION** |
| `c_perf` | 33,313 (28,539-72,721) | National Inpatient Sample 2016-2022, esophageal perforation admissions (2,045 weighted): mean hospital cost endoscopic $32,612, surgical $62,437, conservative $24,503; weighted mean $28,602 (2019 price year assumed; inflated to 2025 with CPI-U medical care) [63]. Range: conservative to surgical. NIS 2000-2017: median stay 6 days, 15 days with a procedure (Bui 2023 [64]). |
| `c_incid_fu` | 1,200 (500-3,000) | **ASSUMPTION**. Follow-up of an incidental (non-GI, non-pancreatobiliary) PET finding, benign or malignant: targeted imaging and/or biopsy (e.g. thyroid ultrasound + FNA, colonoscopy). Also counts as one diagnostic procedure (QALY loss `d_proc`). Benign ones are part of the false-positive burden. |
| `galleri_cost_share` | 1 (scenario 0.077) | **ASSUMPTION**. Share of the Galleri price charged to upper GI screening. Base case: full price. Scenario: upper GI share of MCED-detected cancers, esophagus 42/937 = 4.5% in NHS-Galleri (Neal 2026) × 1.7 for stomach (assumed stomach:esophagus ratio 0.7). |
| `c_tx_first_late` price year | 2019 | Reddy 2022 used SEER-Medicare 2012-2016 and does not state the price year in the abstract; 2019 is assumed. |
| `c_kunz`, `c_tb`, `c_symp_dx`, `c_sae` | | **ASSUMPTION** (2025 USD) |

Symptomatic diagnosis includes an EGD, so every symptomatic diagnosis (all
arms) carries the EGD perforation risk (`p_perf_egd`): cost `c_perf` and
QALY/DALY loss `d_sae` for non-fatal perforations. Fatal perforations in the
symptomatic workup are not modelled (about 0.1 per 100,000 people).

## Utilities and DALYs

| Parameter | Value | Derivation |
|---|---|---|
| `utility_well` | 0.816 / 0.815 / 0.824 / 0.811 | US EQ-5D-5L norms for ages 45-54 / 55-64 / 65-74 / 75+. |
| `u_mult_early` | 0.91 | Esophageal cancer EQ-5D: stage I 0.66, II/III 0.84, averaged, ÷ the US norm of about 0.82. |
| `u_mult_late` | 0.82 | Stage IV 0.67 ÷ 0.82. |
| `dw_early` | 0.049 | GBD 2019 controlled phase. The diagnosis and primary therapy weight, 0.288, is the upper bound. |
| `dw_late` | 0.451 | GBD 2019 metastatic phase. |
| `daly_ref_le` | 38.10 … 7.05 | WHO GHE 2019 standard years of life lost per death by 5-year age group. The 85+ value is used for all ages 85-100. |
| `d_proc`, `d_sae`, `loss_rad_ca` | | **ASSUMPTION** |

## References

- Neal RD, et al. Performance of a multi-cancer early detection test in the randomized controlled NHS-Galleri trial. *Nat Med* 2026;32:3770-80. doi:10.1038/s41591-026-04652-8
- Nabavizadeh N, et al. Performance and safety of a multi-cancer early detection test: the PATHFINDER 2 study. *Nat Med* 2026;32:3760-9. doi:10.1038/s41591-026-04618-w
- Matrana M, et al. Real-world data and clinical experience from over 100,000 multi-cancer early detection tests. *Nat Commun* 2025;16:9625. doi:10.1038/s41467-025-64094-7
- Talwar A, et al. The role of multicancer early detection tests in head and neck squamous cell carcinoma: a case series. *Head Neck* 2026;48:E126-31. doi:10.1002/hed.70337
- Endoscopic ultrasound-guided Franseen fine-needle biopsy for solid pancreatic lesions: systematic review and meta-analysis. *Dig Dis Sci* 2026. doi:10.1007/s10620-026-09970-y
- de Leijer JF, et al. Focal thyroid incidentalomas on 18F-FDG PET/CT: systematic review and meta-analysis. *Front Endocrinol* 2021.
- Coerts HI, et al. Malignancy risk of thyroid incidentalomas detected by [18F]FDG PET/CT: nationwide study in the Netherlands. *Eur J Nucl Med Mol Imaging* 2026.
- Iacovitti CM, et al. Breast incidental uptake on PET/CT: updated systematic review and meta-analysis. *Pharmaceuticals* 2025.
- Martinello C, et al. Prostatic incidental uptake on PET/CT: updated systematic review and meta-analysis. *Front Oncol* 2026.

- GRAIL. PATHFINDER 2 results fact sheet (2026). Galleri performance in 35,878 adults aged 50+.
- Schrag D, et al. Blood-based tests for multicancer early detection (PATHFINDER). *Lancet* 2023;402:1251-60.
- Klein EA, et al. Clinical validation of a targeted methylation-based multi-cancer early detection test (CCGA3). *Ann Oncol* 2021;32:1167-77.
- Menon S, Trudgill N. How commonly is upper gastrointestinal cancer missed at endoscopy? A meta-analysis. *Endosc Int Open* 2014;2:E46-50.
- Bae JM, et al. Sojourn time of gastric cancer. 2014.
- SEER Cancer Statistics Review 1975-2017: Tables 2.7, 8.7, 24.7 (age-specific incidence by race and sex), 2.15, 8.15, 24.15 (age-adjusted incidence by race/ethnicity), 8.22 (histology by race), and SEER stage distribution and 5-year relative survival (seer.cancer.gov).
- Arias E, Xu JQ, Tejada-Vera B. United States Life Tables, 2024. National Vital Statistics Reports vol 75 no 5. 2026.
- Then EO, et al. Esophageal cancer: an updated SEER database analysis. *World J Oncol* 2020;11:55-64.
- Kunzmann AT, et al. Model for identifying individuals at risk for esophageal adenocarcinoma. *Clin Gastroenterol Hepatol* 2018.
- ASGE Standards of Practice Committee. Adverse events of upper GI endoscopy. *Gastrointest Endosc* 2012;76:707-18.
- Forbes N, et al. Adverse events associated with EUS and EUS-guided procedures (ASGE). *Gastrointest Endosc* 2022;95:16-26.
- Quinn B, et al. Radiation dosimetry of 18F-FDG PET/CT. *J Nucl Med Technol* 2016.
- ICRP Publication 103 (2007).
- Mariotto AB, et al. Medical care costs associated with cancer in the US. *JNCI* 2026.
- Reddy SR, et al. Cost of stomach cancer care in the US. 2022.
- Petric et al. Health-related quality of life in esophageal cancer. *Ann Esophagus* 2025.
- Jiang R, et al. United States EQ-5D-5L population norms. *Qual Life Res* 2021.
- GBD 2019 Disability Weights (IHME).
- WHO. Methods and data sources for global burden of disease estimates 2000-2019 (WHO/DDI/DNA/GHE/2020.3), Table 2.1.
- Medicare physician fee schedule and OPPS rates as compiled in the Cook Medical 2024 reimbursement guide (CPT 43237-43239), CMS OPPS Addendum B July 2025 (78815), and CMS PFS 2026 (31575).

## False-positive burden (cancer-free people worked up after a Galleri positive)

| Parameter | Value | Source |
|---|---|---|
| `dfp_endo` | 0.079 QALY (0.064-0.094) | Whole-pathway loss when the workup ends after EGD + ENT. Matza 2024 time trade-off (UK general population, n = 203, 1-year horizon), false positive for colorectal cancer cleared by colonoscopy, 14 days of uncertainty (doi:10.1007/s41669-023-00443-w). |
| `dfp_pet` | 0.088 QALY (0.073-0.104) | Workup ends with a negative PET CT. Matza 2024, false positive for pancreatic cancer cleared by CT + PET-CT, 23 days. |
| `dfp_ext` | 0.111 QALY (0.091-0.130) | Workup goes on to EUS (± sampling) or follow-up of an incidental PET finding. Matza 2024, longest pathway (lung, 6-month follow-up scan). |
| `fp_tto` | 1 (scenario 0) | 1: the pathway values replace the per-procedure `d_proc` for cancer-free people worked up after a Galleri positive (people with cancer keep `d_proc`). 0: per-procedure loss only; EQ-5D studies found short-term anxiety but no utility decrement after false-positive mammograms (Tosteson 2014) or lung screens (Gareen 2014). Matza values are preference-based vignettes from a GRAIL-funded study; measured-instrument values are near zero. Both are run. |
| `dw_anx` | 0.030 (0.018-0.046); scenario 0.133 | GBD 2019 disability weight, anxiety disorders, mild (moderate 0.133). DALYs: weight × days of uncertainty (mean 38 days, from the workup path times). |
| `p_worry` | 0.17 (0.10-0.25) | 17% with high cancer worry 6 months after a false-positive FIT and negative colonoscopy (Vermeer 2020). A systematic review found distress after positive screens mostly short-lived (Kim 2022, doi:10.1186/s12885-022-09261-5). |
| `dur_worry` | 0.5 years (0.25-1) | **ASSUMPTION**. Persisting worry is weighted by `dw_anx` in both QALYs and DALYs. |

Components reported per 100,000 (Galleri arm): negative EGDs, ENT exams, PET CTs,
EUS and samplings, benign incidental follow-ups, EGD perforations and other serious
complications, deaths from complications, radiation-induced cancers, days of
uncertainty, people with persisting worry; QALYs lost (pathway, worry,
complications, deaths, radiation) and DALYs (anxiety YLD, worry YLD,
complication YLD, YLL, radiation). DALYs for cancer-free people now use the
anxiety weight instead of `d_proc`, so total DALY harms fall while QALY harms rise.

## Accuracy by age, sex and race (`outputs/<analysis>/accuracy_by_group.csv`)

Galleri sensitivity (63.7% round 1, × 0.775 later) and false-positive rate are test
properties applied to everyone. The SEER-calibrated preclinical upper GI cancer
pool, other-cancer incidence and life table of each sex × race/ethnicity group set
how many true and false positives occur, so PPV, NPV and the number of cancer-free
people worked up per cancer found vary by attained age, sex and race.


## Revised tree (November 2026)

The revised decision tree is in the engine. Each undiagnosed person in the Galleri arm carries a history: earlier esophagus/stomach false positives (0, 1, 2+), rounds left in the EGD hold, and pancreatobiliary history (none, negative EUS, negative laparoscopy). A negative EGD can hide a visible lesion that was missed (returns to the visible preclinical state) or a cancer not yet visible (a separate state that becomes visible at rate 1/`t_visible`). Galleri detects both at the same sensitivity. The history only changes how a positive is worked up; calibration to SEER is unchanged.

| Parameter | Value | Basis |
|---|---|---|
| `fp_kappa` | 1,000,000 (independent tests) | Person-level false-positive propensity, beta(m·κ, (1−m)·κ). Scenarios 3,400 (7 all-site Galleri retests [52, 53]) and 2,900 (mammography 1.96× [51]). No esophagus/stomach data. **ASSUMPTION** |
| `hr_ca_after_fp` | 1 | Scenario 2, from mammography [54]. **ASSUMPTION** |
| `egd_hold_years` | 2 | Shorter of gastric (2.37 y [7]) and esophageal adenocarcinoma (4.9 y [43]) sojourn times |
| `f_invisible` | 0.26 (0.09–0.83) | Share of EGD misses (1 − `sens_egd`) not yet visible: root-cause categories A + C [48]; upper bound 5 of 6 [50] |
| `t_visible` | 1 y (0.5–2) | Time for a hidden cancer to become visible; 17-month mean interval [47], ~1-year Galleri window [46]. **ASSUMPTION** |
| `p_pet_ugi` | 0.5 | **DUMMY** placeholder: PET CT sensitivity for upper GI cancer when the EGD is skipped |
| `p_eus_samp`, `eus_tissue_sens`, `p_pb_malig` | 0.5 (beta(2, 2)), 0.91, 0.50 (0.3-0.7) | User decisions (1 Dec 2026): half of pancreatobiliary PET findings are malignant; FNA/FNB is taken only from a malignant lesion, a coin toss (benign findings are not sampled and go to tumor board); a sampled malignant lesion is positive with probability 0.91 [24]. **ASSUMPTION** |
| `p_tb_lap`, `r_lap_after_eus`, `r_lap_after_lap` | 0.10, 0.5, 0.1 | Tumor board → laparoscopy, falling after each negative result. **ASSUMPTION** |
| `p_reeus_after_eus`, `p_reeus_after_lap` | 0.15, 0.06 | Repeat EUS shares. **ASSUMPTION** |
| `sojourn_eac`, `site_sojourn` | 4.9 (4.9–7.1), 0 | CISNET esophageal adenocarcinoma sojourn, men [43]. `site_sojourn` = 1 (scenario) sets each subgroup's sojourn to its SEER mix of esophageal adenocarcinoma and other upper GI cancer |
| `kunz_sexspec` | 0 | Scenario switch: 1 = Kunzmann 2018 sex-specific split (59.7% / 3.5% flagged) instead of the pooled evidence profile [8] |
| `p_egd_pos` | 0.50 | Validation target only |
| `p_lap_cx`, `t_lap`, `c_surv` | 0.02, 21 d, $600 | **DUMMY** placeholders, to source |
| `c_lap` | 6,492 (3,347-9,738) | CPT 49320 diagnostic laparoscopy, Medicare 2026: hospital outpatient APC 5361 $6,176 + physician $316.31 [65]. Range: ASC rate to 1.5x. |

## MISCAN-ESO natural history for esophageal adenocarcinoma (base case since late November 2026)

Switch `miscan_eac` = 1 (base case; 0 = scenario "Original natural history"). Calibration and validation script: `Rscript tools/calibrate_miscan_eac.R` → `outputs/miscan_eac/` (`targets.csv`, `rates.csv`, `by_age.csv`, `miscan_eac_calibration.png`).

Esophageal adenocarcinoma (EAC = SEER esophageal incidence × adenocarcinoma share × Kunzmann relative risk) is split from the rest of upper GI cancer (gastric and non-adenocarcinoma esophageal cancer), which keeps `sojourn_years` and its own SEER stage mix. EAC follows the structure of CISNET MISCAN-ESO (Erasmus/UW) [55]: preclinical cancer moves through stages before symptoms with exponential durations. Here the stages are collapsed to SEER summary stage: preclinical early (PE, localized) → symptoms early (rate hE) or → preclinical late (PL, rate λ); PL → symptoms late (rate hL). A screen-detected EAC is early if found in PE and late if found in PL, so its stage comes from the natural history instead of `p_late_screen`. Lead time after screen detection is exponential with the mean remaining sojourn (S from PE, 1/hL from PL). Diagnosed EAC has esophagus-specific survival.

| Target / parameter | Value | Basis | Fit |
|---|---|---|---|
| `sojourn_eac_male`, `sojourn_eac_female` | 4.9, 4.5 y (range 4.0–5.0) | UW-MISCAN-Esophagus mean preclinical sojourn, all men / women [43]; MISCAN-ESO profile calibration target 4–5 y (model 5.0) [55] | exact (closed form) |
| EAC late share at symptomatic diagnosis | SEER esophagus, regional + distant among staged, by race and sex, EAC-incidence-weighted over ages (NH White men 80.4%, women 74.7%) | [26] | exact: the death-free share is solved by root finding so that the calibrated usual-care cohort, with other-cause death, reproduces SEER |
| EAC incidence by age | SEER 21 2013–2017 esophagus × adenocarcinoma share | [26] | exact at every age (onset solved year by year) |
| `eac_dwell_ratio` | 1 (0.5–2) | Mean time in PE / in PL. MISCAN-ESO does not publish the split of the sojourn by stage. **ASSUMPTION** | — |
| `m_early_eac`, `m_late_eac` | 0.134, 0.308 per year | SEER 5-y relative survival, esophagus: localized 48.6%; regional 29.1% and distant 5.3%, weighted by SEER stage for White men (33% / 41%) = 15.9%; 1 − S^(1/5) [29, 26] | — |

Rates for non-Hispanic White men: hE 0.067, λ 0.304, hL 0.371 per year (mean 2.7 y in each of PE and PL); women: 0.091, 0.301, 0.393.

**External validation** (not used in calibration), lifetime per 100,000 with no screening, CISNET three-model average for White people born 1950, followed from age 40 [56]: men 654 EAC cases and 536 EAC deaths; model (non-Hispanic White men from 50, SEER 2013–2017 rates) 667 and 546 (+2.0%, +1.8%). Women: CISNET 125 and 103; model 182 and 146 (+46%, +42%). The excess in women comes from the adenocarcinoma share, which SEER Table 8.22 gives by race only (White 71.4%), so it is applied to both sexes although women have relatively more squamous cell carcinoma. Base case (men) is unaffected.

**Out of scope:** MISCAN-ESO's Barrett's esophagus layer (BE prevalence 1.4% at 60–64, progression 0.18%/y, dwell 6.7 / 1.0 / 1.1 y, regression) [55]. The model screens for cancer; Barrett's surveillance and ablation are not modelled. The microsimulation runs it too (continuous-time two-stage states).

References: [55] CISNET MISCAN-ESO model profile (Erasmus/UW), 2018. [56] Rubenstein JH, et al. Gastroenterology 2022;163:163-73.

## Harmonized model (November 2026)

One natural history and one test model now drive both analyses: the **net burden model** (undiscounted, natural units, patient time and endoscopy capacity; `tools/run_harmonized.R`) and the **comparative model** against usual care ("do nothing"; discounted 3%; headline from the 1,000,000-person microsimulation, PSA, VOI and subgroups from the cohort model).

| Change | Basis |
|---|---|
| **MISCAN-ESO is the base case** (`miscan_eac` = 1) | Esophageal adenocarcinoma: sex-specific sojourn, preclinical early → late, CISNET-validated. Scenario "Original natural history" restores one sojourn for all upper GI cancer |
| **Two-stage preclinical squamous esophageal and gastric cancer** (`pre`, `pre_ol`) | The same structure as EAC with `sojourn_years` (2.37 y [7]; squamous cell **ASSUMPTION**) and the SEER late share of this pool. The death-free late shares of both processes are solved together (fixed-point iteration) so that usual care reproduces SEER incidence by age and the lifetime late share at symptomatic diagnosis exactly. A screen-found cancer keeps the stage it was found in (stage I-II from the early phase, III-IV from the late phase), so the stage shift comes from the natural history |
| **Stage I-II diagnoses = primary endpoint** | Stage I-II (SEER localized as the proxy; endoscopically resectable or stage II) vs III-IV, lifetime, by type (adenocarcinoma, squamous, gastric). Galleri vs usual care: extra stage I-II diagnoses, stage III-IV averted, cost per extra stage I-II diagnosis. Check against NHS-Galleri upper GI (3 rounds, all diagnoses): stage I-II 36 vs 22, stage IV 32 vs 54 (Sasieni 2026, Table S6 [61]) |
| `within_year_onset` = 1 | Cancers start at a uniform time in the year; those that would present before the next yearly test never meet one (`pre_f`, `pre_fe`, `pre_fl`). Matches the continuous-time microsimulation |
| `egd_rule` = 1, `egd_threshold` = −1 (model-derived), `egd_memory_years` = 6 | After a negative EGD a new positive gets an EGD when P(upper GI cancer | history) ≥ L/(L + G) (QALYs: G gained by finding the cancer now, L lost by an EGD in a person without cancer). Posterior from usual-care prevalence, regrowth after the EGD, stage-specific sensitivity and the person's false-positive history. Scenarios: fixed 2-year hold, thresholds 0.3 and 0.5 |
| Sex-specific EAC share (`data-raw/raw/eac_sex_incidence_ratios.csv`) | SEER race shares split by sex with male:female incidence ratios EAC 8 (6-10), squamous 2.5 (2-3) (Mathieu 2014), constrained to SEER M/F esophageal rates. Fixes the excess in women in the CISNET validation |
| Patient time `pt_*` (hours) | Galleri draw 1.5, EGD 8, EUS 8, PET CT 4, ENT 2.5, laparoscopy 24, other contact 3: Jonas 2008 colonoscopy time diary (travel 1.1 h, 2.8 h at the centre, 0.8 h recovery) [57]; **ASSUMPTION** beyond that |
| Capacity: `us_pop_50plus`, `us_upper_endo`, `us_eus` | 123.3 million aged 50+ (Census Vintage 2024) [60]; 7,459,419 upper endoscopies and 290,655 upper EUS in the US, 2019 (Peery 2022) [58]; 23.5 million GI endoscopies in 2022 (Peery 2025) [59]. National annual figures assume a stationary 50+ population screened since 50: US 50+ × lifetime events per life-year |

References: [57] Jonas DE, et al. Med Decis Making 2008;28:56-65, doi:10.1177/0272989X07309643. [58] Peery AF, et al. Gastroenterology 2022;162:621-44, doi:10.1053/j.gastro.2021.10.017. [59] Peery AF, et al. Gastroenterology 2025;168:1000-24, doi:10.1053/j.gastro.2024.12.029. [60] US Census Bureau, Vintage 2024. [61] Sasieni P, et al. N Engl J Med 2026;395:1374-86, doi:10.1056/NEJMoa2505723. [62] GRAIL, FDA MCGP executive summary, 23 Sept 2026.

References added 1 Dec 2026: [63] Clin Endosc 2025, NIS 2016-2022 esophageal perforation, doi:10.5946/ce.2025.411. [64] Bui J, et al. J Thorac Dis 2023;15:6579-88, doi:10.21037/jtd-23-1004. [65] CMS CY2026 OPPS (APC 5361) and MPFS, CPT 49320. [66] CMS CY2026 OPPS (APC 5302) and MPFS, CPT 43237/43238. [67] CAP Medicare fee schedule impact tables, 2025 (CPT 88172, 88173).
