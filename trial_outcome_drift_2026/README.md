# ClinicalTrials.gov v2 vs. PubMed Central Phase 3 RCT Forensics (2024-2026)

![2024-2026 Phase 3 Clinical Trial Forensics Summary](figures/trial_outcome_drift_summary_v2.png)

> **Status:** Cross-lab blind-refereed (`2/2` unanimous Blue/Red Court: `Claude Opus 5.6` + `Codex GPT-6.3 Astra`).
> **Zenodo DOI:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25702912.svg)](https://doi.org/10.5281/zenodo.25702912) (`10.5281/zenodo.25702912`)
> **Scope & Framing:** This study reports strictly objective, reproducible mathematical and registry-vs-publication discrepancies using official primary-source APIs. It makes no allegation of fraud, fabrication, or misconduct against any author, sponsor, or institution.

## Headline Finding

Across the complete **2024-2026 ClinicalTrials.gov v2 census of 2,138 completed Phase 3 randomized interventional trials**, **293 trials** linked 1-to-1 to open-access PubMed Central (PMC) primary-results JATS XML articles. Deterministic screening flagged **74 candidate trials** (7 arithmetic/CI candidates and 67 primary-outcome drift candidates). Strict independent cross-lab adversarial Blue/Red adjudication (`Claude Opus 5.6` + `Codex GPT-6.3 Astra`) eliminated **89.2% (66/74)** of automated flags as benign synonyms, multi-regional endpoints, or denominator conventions, leaving **8 unique trials (2.73% of 293)** with unanimous, primary-source-verified discrepancies:

- **Check A (Arithmetic & Statistical Impossibilities): `6 / 293` (2.05%)** unanimous confirmed (`7/7 = 100.0%` cross-lab agreement, Cohen's kappa = `1.0000`). Four trials contain reported hazard/risk ratios strictly outside their own 95% confidence intervals (or inverted 95% CIs); two trials contain explicit `k/N (pct%)` fraction-percentage impossibilities.
- **Check B (Registry-vs-Published Primary-Outcome Switching): `2 / 234` evaluable (0.85%; `2 / 293 = 0.68%` overall)** unanimous confirmed (`66/67 = 98.5%` cross-lab agreement, Cohen's kappa = `0.7926`). Both are clear primary-outcome substitutions where the ClinicalTrials.gov v2 registered primary outcome was replaced in the published article (and in one case a registered secondary outcome was upgraded to primary). One additional borderline 1/2-split case (`NCT06276569` / `PMC12980234`) is documented separately and excluded from the unanimous count.

## Cohort Funnel

| Stage | Count | Share of Census |
|---|---:|---:|
| Completed Phase 3 Randomized Interventional Trials on ClinicalTrials.gov v2 (`PrimaryCompletionDate` 2024-01-01 to 2026-12-31) | 2,138 | 100.0% |
| Trials with linked `RESULT` or `DERIVED` PMID | 829 | 38.8% |
| 1-to-1 Open-Access PMC primary-results articles (2024-2026, protocols/reviews/sub-analyses excluded) | 294 | 13.8% |
| Full-text JATS XML downloaded and audited (Check A denominator) | 293 | 13.7% |
| Trials with explicit primary-outcome statements in PMC full text (Check B denominator) | 234 | 10.9% |
| Deterministic automated flags sent to Blue/Red Court | 74 | 3.5% |
| **Unanimous 2/2 cross-lab bulletproof verified trials** | **8** | **0.37% (2.73% of OA)** |

## Unanimous Verified Findings

### Check A: Mathematical & Statistical Impossibilities (`6 / 293`)

Every case below was verified verbatim in the raw PMC JATS XML (`raw_sources/verified_pmc_xml/`) and unanimously confirmed (`2/2`) by both `Claude Opus 5.6` and `Codex GPT-6.3 Astra`:

| NCT ID | PMCID | Category | Verbatim Published Text / Cell | Exact Mathematical Proof |
|---|---|---|---|---|
| `NCT03055377` | `PMC11914066` | `EST_OUTSIDE_CI` | `RR = 0.81 95% CI: 0.86, 0.91` (`p = 0.002`) | Point estimate `0.81` lies strictly below the lower bound `0.86` of its own 95% CI `[0.86, 0.91]`. |
| `NCT03485417` | `PMC13506957` | `FRACTION_PCT_IMPOSSIBLE` | Table 3 Responder rate: `15/24 (71.43%)` | `15 / 24 = 62.50%`, an 8.93 percentage-point discrepancy (`71.43%` equals `15 / 21`, not `15 / 24`). |
| `NCT04336189` | `PMC12445490` | `INVERTED_CI` | `RR 2.35 [95% CI 1.34-0.10], p = 0.0026` | Upper bound `0.10` is less than lower bound `1.34` (inverted interval), and point estimate `2.35` lies outside `[0.10, 1.34]`. |
| `NCT04966702` | `PMC11948683` | `FRACTION_PCT_IMPOSSIBLE` | Table 1 Rank 3: `78/307 (50.6%)` | `78 / 307 = 25.41%`, a 25.19 percentage-point discrepancy; the arm's 5 wealth-rank percentages sum to >125%. |
| `NCT06242132` | `PMC12089640` | `EST_OUTSIDE_CI` | Table 4: `0.69 (0.72-1.24)`; `0.22 (0.31-0.78)` | Multiple reported hazard ratios lie strictly below the lower bounds of their own 95% CIs (`0.69 < 0.72`; `0.22 < 0.31`). |
| `NCT06242145` | `PMC12267345` | `EST_OUTSIDE_CI` | Tables 2-3: `0.41 (0.43-1.1)`; `0.21 (0.51-1.09)`; `0.27 (0.31-0.84)`; `0.22 (0.34-0.71)`; `0.33 (0.54-1.07)`; `0.31 (0.38-0.83)` | Six reported hazard ratios across Tables 2 and 3 lie strictly below the lower bounds of their own 95% CIs. |

*Rejected Check A candidate (unanimous `2/2` rejection):* `NCT03635788` (`PMC12919640`, Table 1 `186/405 (41%)`) was rejected because the reported percentages (`41%`, `49%`, `46%`, `48%`) match division by the total arm sample sizes (`186/453 = 41.1%`, `75/152 = 49.3%`, `71/154 = 46.1%`, `146/306 = 47.7%`), representing a denominator convention rather than an arithmetic impossibility.

### Check B: Registry-vs-Published Primary-Outcome Substitutions (`2 / 234` evaluable)

| NCT ID | PMCID | ClinicalTrials.gov v2 Registered Primary Outcome | Published PMC Primary Outcome (Verbatim) | Adjudication Summary |
|---|---|---|---|---|
| `NCT05988528` | `PMC12226995` | `The primary endpoint is the improvement in health-related quality of life` (IBDQ) | `The primary endpoint of the study was the change in the partial Mayo score (PMS) index, which assessed remission and clinical response in mild to moderate patients with UC.` | Unanimous `2/2` `SUBSTITUTION_OR_UPGRADE`. The published article elevates partial Mayo score to primary and lists IBDQ-32 under Secondary Outcomes. |
| `NCT06140108` | `PMC12628823` | `Irregular menstruations assessment` | `The primary endpoint was the change from baseline in weight and lipid profile at week 24.` | Unanimous `2/2` `SUBSTITUTION_OR_UPGRADE`. Registered primary outcome (irregular menstruation) was replaced by metabolic parameters (weight and lipid profile), which were registered as secondary outcomes on ClinicalTrials.gov. |

*Excluded borderline `1/2`-split case:* `NCT06276569` (`PMC12980234`) was confirmed by `Codex GPT-6.3 Astra` (structured `primaryOutcomes` on ClinicalTrials.gov lists oxygenation index and duration of mechanical ventilation, whereas the paper reports ARDS incidence as primary) and rejected as nuance by `Claude Opus 5.6` (because the live ClinicalTrials.gov free-text `detailedDescription` mentions ARDS incidence as primary). Under our strict unanimous-consensus rule, this case is excluded from the headline count of 2.

## Cross-Lab Blue/Red Court Inter-Rater Reliability

Both independent referees received the exact same blind brief (`referee/COURT_BRIEF.md`), primary dossiers (`data/check_a_full_context.json`, `data/court_dossier_check_b.json`), and full raw PMC JATS XML access:

- **Check A (`N = 7` candidates):** Exact agreement `7/7 (100.0%)`, Cohen's kappa = `1.0000`.
- **Check B (`N = 67` candidates):** Exact agreement `66/67 (98.5%)`, Cohen's kappa = `0.7926`.
- Full JSON adjudication logs: [referee_opus56_adjudication.json](referee/referee_opus56_adjudication.json) and [referee_gpt63astra_adjudication.json](referee/referee_gpt63astra_adjudication.json).

## Reproducibility

```bash
python3 scripts/01_fetch_cohort.py                # Query CT.gov v2 census (2,138) + Europe PMC/NCBI OA JATS XML (293)
python3 scripts/02_run_forensics.py               # Run XML-tag-safe Check A & Check B deterministic scan
python3 scripts/02b_deep_check_a_and_b_dossier.py # Build Check A & Check B dossiers for Blue/Red Court
python3 scripts/03_intersect_verdicts.py          # Intersect Opus 5.6 + GPT-6.3 Astra adjudications & archive CT.gov JSONs
python3 scripts/04_render_figure.py               # Render warm-white Nature-style pal256 summary figure
```

Primary-source ClinicalTrials.gov v2 JSON records (`raw_sources/ctgov_studies/`) and PMC JATS XML files (`raw_sources/verified_pmc_xml/`) for all verified, rejected, and borderline cases are archived directly in this folder.

## Limitations & AI Disclosure

1. **Registry version history:** ClinicalTrials.gov public v2 REST endpoints serve the current protocol record; historical amendment timestamps are not exposed via `/api/v2/studies/{nct}/history` (HTTP 404/403). Consequently, Check B detects live discrepancies between the structured ClinicalTrials.gov v2 protocol and the published PMC article, which is a conservative lower bound on total pre-registration-to-publication switching (retrospective registry updates made to match a published paper are not captured).
2. **Open-access subset:** Only the 293 trials with 1-to-1 open-access PMC full-text JATS XML (2024-2026) were audited; paywalled Phase 3 publications were outside scope.
3. **AI assistance:** Pipeline code, figure rendering, and independent cross-lab Blue/Red Court adjudications were executed using AI agents (`Gemini`, `Claude Opus 5.6`, and `Codex GPT-6.3 Astra`) strictly bounded to deterministic primary-source API outputs and verified verbatim XML quotes.
