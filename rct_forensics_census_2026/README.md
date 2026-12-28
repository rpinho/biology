# 2022-2026 Open-Access Biomedical RCT Statistical Forensics Census (`N = 4,612`)

![2022-2026 Open-Access Biomedical RCT Statistical Forensics Census Summary](figures/rct_forensics_census_summary_v1.png)

> **Status:** Cross-lab blind-refereed (`2/2` unanimous Blue/Red Adversarial Court: `Claude Opus 5.6` + `Codex GPT-6.3 Astra`, `92.78%` exact agreement, `Cohen's kappa = 0.8280`).
> **Zenodo DOI:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25703687.svg)](https://doi.org/10.5281/zenodo.25703687) (`10.5281/zenodo.25703687`; concept DOI `10.5281/zenodo.25703686`)
> **Scope & Framing:** This study reports strictly objective, deterministic mathematical and registry-vs-publication discrepancies identified from official primary-source APIs (Europe PMC / NCBI PMC JATS XML and ClinicalTrials.gov v2). It makes no allegation of fraud, fabrication, or misconduct against any author, journal, sponsor, or institution.

## Headline Finding

From the complete **2022-2026 Europe PMC population of 23,105 open-access, ClinicalTrials.gov-linked randomized controlled trials (RCTs)** (`20,998` eligible after excluding protocols, reviews, secondary/post-hoc analyses, non-English articles, and all `293` trials previously audited in `trial_outcome_drift_2026`), we drew a fixed-seed (`20261228`) simple random sample of `5,200` articles, yielding **`N = 4,612` strictly new, verified 1-to-1 ClinicalTrials.gov-linked full-text JATS XML RCTs** spanning Phase 1-4 and non-drug (`NA`: surgical, behavioral, device, rehabilitation) trials across 12 clinical specialties and 4 journal tiers.

Deterministic, XML-tag-safe mathematical and registry forensics flagged **266 unique candidate trials (`277` trial-check pairs)**. Independent, blind cross-lab Blue/Red Adversarial Court adjudication (`Claude Opus 5.6` + `Codex GPT-6.3 Astra`) eliminated **66.4% (`184/277`)** of automated flags as benign rounding, denominator conventions, adjusted statistical models, or clinical synonyms, and excluded **20 (`7.2%`)** `1/2` split cases, leaving **70 unique trials (`1.52%`, 10,000-resample bootstrap 95% CI `1.17%-1.89%`)** with **73 unanimous (`2/2`) primary-source-verified discrepancies** (3 trials had unanimous findings in two distinct checks):

- **Check 1 (Point Estimate Outside Reported 95% CI / Inverted 95% CI): `17 / 4,612` (`0.37%`, 95% CI `0.20%-0.54%`)** unanimous confirmed (`18/22 = 81.8%` exact agreement, `kappa = 0.2281` under 86% base-rate skew).
- **Check 2 (Fraction-Percentage & Table-Sum Impossibilities): `42 / 4,612` (`0.91%`, 95% CI `0.65%-1.19%`)** unanimous confirmed (`126/135 = 93.3%` exact agreement, `kappa = 0.8525`).
- **Check 3 (Recalculated Two-Sample `p`-Value Significance Flips): `3 / 4,612` (`0.07%`, 95% CI `0.00%-0.15%`)** unanimous confirmed (`18/20 = 90.0%` exact agreement, `kappa = 0.6923`). Includes an RCT reporting identical event counts in both arms (`3/35 [8.6%]` vs `3/35 [8.6%]`) with printed `p = 0.046` and `p = 0.022` (exact Fisher/chi-square `p = 1.000`).
- **Check 4 (ClinicalTrials.gov v2 Pre-Registered vs. Published Primary-Outcome Switching): `11 / 1,603` evaluable (`0.69%`, 95% CI `0.31%-1.12%`; `0.24%` of 4,612 overall)** unanimous confirmed (`95/100 = 95.0%` exact agreement, `kappa = 0.7863`).
- **Uniform Persistence Across Journal Tiers & Years:** Discrepancy prevalence did **not** differ significantly across journal tiers (`Tier 1 Top General Medical 3.03% [2/66]`, `Tier 2 High-Impact Specialty 1.39% [8/574]`, `Tier 3 Peer-Reviewed Specialty 1.58% [42/2,661]`, `Tier 4 Broad/Mega-OA 1.37% [18/1,311]`; chi-square `p = 0.725`) or across publication years `2022-2026` (`0.92%-1.99%`; chi-square `p = 0.384`). Automated pre-publication deterministic verification is warranted across all publishing tiers.

## Cohort Funnel

| Stage | Count | Share |
|---|---:|---:|
| Complete 2022-2026 Europe PMC OA PMC NCT-linked RCT population | 23,105 | 100.0% |
| Eligible pool (excluding protocols, reviews, secondary/post-hoc analyses, errata, non-English, and `trial_outcome_drift_2026` overlap) | 20,998 | 90.9% |
| Pre-specified fixed-seed (`20261228`) simple random sample | 5,200 | 24.8% of eligible |
| Full-text JATS XML downloaded via NCBI E-utilities (`efetch`) | 5,198 | 99.96% of sample |
| 1-to-1 unique ClinicalTrials.gov `NCT` link (multi-trial & duplicate-NCT articles excluded) | 4,742 | 91.2% of sample |
| **Verified Interventional Randomized Trials on ClinicalTrials.gov v2 (Final Cohort)** | **4,612** | **88.7% of sample** |
| Trials with explicit primary-outcome statements in PMC full text (Check 4 denominator) | 1,603 | 34.8% of cohort |
| Deterministic automated flags sent to Cross-Lab Blue/Red Court | 266 trials (277 pairs) | 5.77% of cohort |
| **Unanimous `2/2` cross-lab bulletproof verified trials** | **70 trials (73 findings)** | **1.52% of cohort** |

## Cross-Lab Blue/Red Court Inter-Rater Reliability

Both independent referees (`Claude Opus 5.6` and `Codex GPT-6.3 Astra` at `model_reasoning_effort="high"`) received the exact same blind brief (`referee/COURT_BRIEF.md`), chunked JSON dossiers (`data/court_dossier_check_*.json`), and read-only access to the full raw PMC JATS XML and ClinicalTrials.gov v2 JSON files (`0` missing adjudications out of `277` pairs):

| Forensic Check | Candidates | Both Confirm (`2/2`) | Both Reject (`0/2`) | Split (`1/2`, Excluded) | Exact Agreement | Cohen's Kappa | Prevalence (95% Bootstrap CI) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Check 1: Estimate Outside 95% CI / Inverted CI | 22 | 17 | 1 | 4 (2 Opus, 2 GPT) | 81.82% | 0.2281 | 0.37% (0.20%-0.54%) |
| Check 2: Fraction / % & Table-Sum Impossibility | 135 | 42 | 84 | 9 (3 Opus, 6 GPT) | 93.33% | 0.8525 | 0.91% (0.65%-1.19%) |
| Check 3: Recalculated 2-Sample `p`-Value Flip | 20 | 3 | 15 | 2 (2 Opus, 0 GPT) | 90.00% | 0.6923 | 0.07% (0.00%-0.15%) |
| Check 4: Primary-Outcome Switch (`n=1,603` eval.) | 100 | 11 | 84 | 5 (1 Opus, 4 GPT) | 95.00% | 0.7863 | 0.69% (0.31%-1.12%) |
| **Overall (All 4 Checks)** | **277** | **73** (`70` unique trials) | **184** | **20** | **92.78%** | **0.8280** | **1.52% (1.17%-1.89%)** |

## Stratified Prevalence Breakdown (10,000-Resample Bootstrap 95% CIs)

### By Journal Tier (Chi-Square `p = 0.725`)

| Journal Tier | Verified / Total | Prevalence | Bootstrap 95% CI | Check 1 | Check 2 | Check 3 | Check 4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Tier 1: Top General Medical | 2 / 66 | 3.03% | 0.00%-7.58% | 0 | 2 | 0 | 0 |
| Tier 2: High-Impact Specialty | 8 / 574 | 1.39% | 0.52%-2.44% | 3 | 5 | 0 | 0 |
| Tier 3: Peer-Reviewed Specialty | 42 / 2,661 | 1.58% | 1.13%-2.07% | 10 | 20 | 3 | 10 |
| Tier 4: Broad / Mega-OA | 18 / 1,311 | 1.37% | 0.76%-2.06% | 4 | 15 | 0 | 1 |

### By Publication Year (Chi-Square `p = 0.384`)

| Year | Verified / Total | Prevalence | Bootstrap 95% CI | Check 1 | Check 2 | Check 3 | Check 4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2022 | 10 / 731 | 1.37% | 0.55%-2.33% | 3 | 6 | 0 | 1 |
| 2023 | 7 / 764 | 0.92% | 0.26%-1.57% | 0 | 6 | 0 | 1 |
| 2024 | 16 / 803 | 1.99% | 1.12%-2.99% | 4 | 8 | 1 | 4 |
| 2025 | 22 / 1,202 | 1.83% | 1.08%-2.66% | 7 | 13 | 1 | 2 |
| 2026 | 15 / 1,112 | 1.35% | 0.72%-2.07% | 3 | 9 | 1 | 3 |

### By Clinical Specialty

| Clinical Specialty | Verified / Total | Prevalence | Bootstrap 95% CI | Check 1 | Check 2 | Check 3 | Check 4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Surgery & Anesthesiology | 10 / 346 | 2.89% | 1.16%-4.91% | 3 | 3 | 1 | 4 |
| Public Health & Behavioral | 4 / 174 | 2.30% | 0.57%-4.60% | 1 | 3 | 0 | 0 |
| Pediatrics & OB-GYN | 6 / 275 | 2.18% | 0.73%-4.00% | 1 | 5 | 0 | 0 |
| Respiratory & Critical Care | 2 / 127 | 1.57% | 0.00%-3.94% | 1 | 1 | 0 | 0 |
| Cardiology & Vascular | 10 / 657 | 1.52% | 0.61%-2.59% | 3 | 6 | 0 | 1 |
| Neurology & Psychiatry | 9 / 600 | 1.50% | 0.67%-2.50% | 0 | 7 | 1 | 2 |
| Other Clinical | 9 / 618 | 1.46% | 0.65%-2.43% | 2 | 6 | 0 | 2 |
| Oncology | 9 / 660 | 1.36% | 0.61%-2.27% | 2 | 6 | 1 | 0 |
| Infectious Disease | 6 / 533 | 1.13% | 0.38%-2.06% | 2 | 3 | 0 | 1 |
| Gastroenterology & Hepatology | 1 / 95 | 1.05% | 0.00%-3.16% | 0 | 1 | 0 | 0 |
| Endocrinology & Metabolic | 3 / 370 | 0.81% | 0.00%-1.89% | 1 | 1 | 0 | 1 |
| Musculoskeletal & Rehab | 1 / 157 | 0.64% | 0.00%-1.91% | 1 | 0 | 0 | 0 |

## Representative Unanimous Verified Discrepancies

The complete table of all **73 unanimous (`2/2`) findings across 70 unique trials** is archived in [data/verified_discrepancies_table.csv](data/verified_discrepancies_table.csv), and all 70 primary-source PMC JATS XMLs and ClinicalTrials.gov v2 JSONs are archived in `raw_sources/verified_pmc_xml/` and `raw_sources/verified_ctgov_json/`. Representative examples from each check:

| Check | PMCID / NCT ID | Year & Journal | Verbatim Primary-Source Discrepancy |
|---|---|---|---|
| Check 1 | `PMC11031685` / `NCT04191837` | 2024, *JAMA Network Open* | Table 2 Week 12 between-group difference: `0.03 (0.003 to 0.01)` (point estimate `0.03` strictly exceeds upper CI bound `0.01`). |
| Check 1 | `PMC11251468` / `NCT03740971` | 2024, *Ann Clin Transl Neurol* | `OR 1.48 [95% CI 0.12-0.66], p = 0.005` (point estimate strictly outside CI; CI bounds printed on log-odds scale while point estimate is OR). |
| Check 1 | `PMC11582663` / `NCT04482543` | 2024, *Scientific Reports* | `mean difference: -0.56, 95% CI: 1.00 to -0.11, P = 0.014` (inverted CI bounds `1.00 > -0.11` and point estimate outside). |
| Check 1 | `PMC11664355` / `NCT02786030` | 2024, *BMJ Global Health* | `OR 1.71, 95% CI 11.08 to 2.70` (inverted CI `11.08 > 2.70` and point estimate outside interval). |
| Check 1 | `PMC11781092` / `NCT01813435` | 2025, *Open Heart* | Table 3 `HR (95% CI)`: `3.38 (2.27 to 2.27)` (degenerate zero-width CI excluding point estimate `3.38`). |
| Check 2 | `PMC10460314` / `NCT01406067` | 2023, *Eur Child Adolesc Psychiatry* | Table 2 (`THAV n=42`, `PLAY n=34`): `F91.3` reports `25 (76.2%)` and `32 (73.5%)`, whereas `25/42 = 59.5%` and `32/34 = 94.1%` (swapped arm counts). |
| Check 2 | `PMC10598089` / `NCT02455843` | 2023, *European Radiology* | Table 2 validation set (`n=36`): `Male 23 (64%)` and `Female 15 (36%)` sum to `38 > 36` (`15/36 = 41.7%`). |
| Check 2 | `PMC10775990` / `NCT03215173` | 2024, *PLOS ONE* | Inline prose: `34/63 (64%)` (`34/63 = 54.0%`; arm sample size is `n=53`, where `34/53 = 64.2%`). |
| Check 2 | `PMC11013109` / `NCT05140070` | 2024, *Nutrients* | Table 3 Control (`N=42`): `Slowed 25 (59.5%)`, `Unchanged or gained 17 (30.5%)` (`17/42 = 40.5%`; exhaustive categories sum to `90.0%`). |
| Check 3 | `PMC11700878` / `NCT04601350` | 2024, *Clin Interv Aging* | Table 4 (`N=35` vs `N=35`): identical counts `3 (8.6%)` vs `3 (8.6%)` for both Ephedrine (`p = 0.046`) and Phenylephrine (`p = 0.022`); exact Fisher/chi-square `p = 1.000`. |
| Check 3 | `PMC12120049` / `NCT05131490` | 2025, *Psycho-Oncology* | Table 1 (footnote: Fisher's exact test): Targeted therapy `4/32 (12.5%)` vs `3/32 (9.4%)`, reported `p = 0.000` (exact Fisher `p = 1.000`). |
| Check 3 | `PMC13282607` / `NCT02903680` | 2026, *Headache* | Appendix 1 (footnote: Fisher's exact test): Motion sickness `13/29 (44%)` vs `10/87 (11%)`, reported `p = 0.585` (exact Fisher `p = 0.0003`). |
| Check 4 | `PMC10751848` / `NCT05125159` | 2023, *Europace* | CT.gov primary outcome (total transseptal puncture time) demoted to secondary; one-time puncture success rate declared primary. |
| Check 4 | `PMC10890109` / `NCT04687462` | 2024, *Medicina* | Registered primary outcome (`WOMAC`) demoted to secondary; registered secondary outcome (`Knee Society Score`) elevated to primary. |
| Check 4 | `PMC11017946` / `NCT05107375` | 2024, *Hum Vaccin Immunother* | Registered primary (`SARS-CoV-2` neutralizing antibody seroconversion) replaced by registered secondary (`QIIV` influenza immunogenicity). |
| Check 4 | `PMC11443831` / `NCT01719640` | 2024, *Stem Cell Res Ther* | Registered primaries (8-year macrovascular/microvascular complications) demoted to secondary; registered secondary (1-year C-peptide AUC) elevated to primary. |

## Reproducibility

```bash
python3 scripts/01_crawl_cohort.py         # Fetch 23,105 EPMC population, sample 5,200 (seed=20261228), download JATS XML & CT.gov v2 -> N=4,612
python3 scripts/02_run_forensics.py        # Run XML-tag-safe 4-check deterministic forensics scan across all 4,612 RCTs
python3 scripts/03_build_court_dossiers.py # Build blind Blue/Red Court dossiers (277 pairs) & COURT_BRIEF.md
python3 scripts/04_run_blue_red_court.py   # Run independent Claude Opus 5.6 + Codex GPT-6.3 Astra adjudications
python3 scripts/05_intersect_and_stats.py  # Intersect verdicts, compute Cohen's kappa & bootstrap 95% CIs, archive primary sources
python3 scripts/06_render_figure.py        # Render warm-white Nature-style lossless pal256 summary figure
```

## Limitations & AI Disclosure

1. **Conservative lower bound:** Because deterministic screening enforced strict tolerances (e.g., excluding missing-data upward percentage shifts, adjusted-model tables, and any Check 4 candidate with lexical overlap) and our Blue/Red Court required unanimous `2/2` cross-lab consensus, the `1.52%` headline prevalence is a conservative lower bound on total reporting discrepancies in open-access RCTs.
2. **ClinicalTrials.gov live protocol:** Public v2 REST endpoints return the current protocol record rather than historical amendment diffs; retrospective registry updates made to match published manuscripts are not captured by Check 4.
3. **Open-access scope:** Only open-access PMC JATS XML articles linked 1-to-1 to ClinicalTrials.gov were audited; subscription-only trials were outside scope.
4. **AI assistance disclosure:** Pipeline engineering, statistical figure rendering, and independent cross-lab Blue/Red Court adjudications were executed using AI agents (`Gemini`, `Claude Opus 5.6`, and `Codex GPT-6.3 Astra`) strictly bounded to deterministic primary-source API outputs and verified verbatim XML/JSON quotes.
