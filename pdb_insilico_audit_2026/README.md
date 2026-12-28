# Global wwPDB Validation Metrics of In-Silico-Seeded vs. Experimental-Template-Seeded Structures: A 2022-2026 Audit of 43,501 Released RCSB PDB Depositions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25702404.svg)](https://doi.org/10.5281/zenodo.25702404)

**Zenodo DOI:** [10.5281/zenodo.25702404](https://doi.org/10.5281/zenodo.25702404) (concept DOI: [10.5281/zenodo.25702403](https://doi.org/10.5281/zenodo.25702403))  
**Referee Status:** 3/3 unanimous cross-lab `VERDICT: ACCEPT` ([Claude Opus 5.6](referee/VERDICT_claude_opus56_r3.md), [GPT-6.3 Astra](referee/VERDICT_codex_astra_r5.md), [Claude Fable 5.2](referee/VERDICT_claude_fable52_r6.md))  
**Data Source:** Live Worldwide Protein Data Bank (RCSB PDB Search v2 + Data GraphQL API), snapshot of all released 2022-2026 depositions declaring `pdbx_initial_refinement_model` (retrieved `2026-12-28T00:53:55Z` UTC; latest entry release date `2026-12-23`)  
**Archived Data:** `data/rcsb_census_2022_2026.jsonl` (`43,501` unique PDB IDs; SHA256 `fa05738536b6a0821269a6701c1fd879cbcf05385e460c95ab654809a9d446b9`), `data/rcsb_cluster_meta.jsonl`, `data/tag_coverage.json`, `data/final_refereed_results.json`  
**Scripts:** `scripts/01_fetch_rcsb_census.py`, `scripts/01b_fetch_cluster_metadata.py`, `scripts/01c_fetch_tag_coverage.py`, `scripts/06_final_refereed_analysis.py`, `scripts/07_render_report.py`, `scripts/05_make_figures.py`; Round 1 zero-shared-code check `referee/codex_independent_verify.py` (covers raw JSONL SHA256, census counts, and unclustered HC1 OLS point estimates; no lab-clustered inference, matching, or TOST)

---

## Executive Summary

We audited **43,501** released 2022-2026 RCSB PDB depositions declaring an initial refinement model (`36,905` X-ray crystallography, `6,545` cryo-EM, `51` multi-method excluded from primary models) to compare **average global wwPDB validation metrics** between pure in-silico-seeded protein structures (`84.6%` sole-source AlphaFold) and experimental-template-seeded structures. OLS models use lab-clustered CR1 standard errors; 1:1 matched estimates and TOST equivalence tests use **two-way lab-clustered (Cameron-Gelbach-Miller)** standard errors accounting for shared labs in both treated and control arms.

**Scoped headline finding (two primary global endpoints; does *not* test local model bias):**

1. **Primary Endpoint 1 (X-ray `DCC_Rfree`, post-hoc equivalence margin `+/-0.005`):**
   - Naive unadjusted difference is `+0.00861`, attenuated by **77.1%** in full lab-clustered OLS (`+0.00197`, 95% CI `[+0.00043, +0.00351]`, `p = 0.012`, `n = 31,783`). Adding crystal solvent content reduces the OLS estimate to `+0.00094` (`p = 0.184`, `n = 31,268`), although working-set `DCC_R` remains `+0.00190` (`p = 0.005`) and `DCC_gap` is `-0.00090` (`p = 0.004`).
   - Across `4,434` 1:1 caliper-matched pairs (median of 5 random seeds, seed `202`; exact deposit year and refinement software, `|dRes| <= 0.05 A`, `|dLog10(MW)| <= 0.15`), the two-way lab-clustered difference is **`+0.00162`** (95% CI `[-0.00029, +0.00353]`, `p = 0.096`), meeting TOST equivalence within `+/-0.005` (**`p = 2.61e-04`**, minimum passing margin `+/-0.00322`).
   - Restricting to **sole-source AlphaFold** (`n = 3,848` pairs) yields **`+0.00075`** (95% CI `[-0.00119, +0.00270]`, `p = 0.448`, TOST **`p = 9.90e-06`**, minimum passing margin `+/-0.00239`).
   - **Secondary X-ray caveat:** Working-set `DCC_R` is modestly higher in matched pure in-silico entries (`+0.00266`, `p = 0.005`, `p_holm = 0.048`). On `3,980` common complete pairs, `d(DCC_Rfree) = +0.00184` minus `d(DCC_R) = +0.00266` equals `d(DCC_gap) = -0.00082` (`p_holm = 0.426`). Because `DCC_R` worsens more than `DCC_Rfree`, the narrower gap is *not* evidence of superior refinement.
2. **Primary Endpoint 2 (Cryo-EM `Q_score`, 2023-2026, post-hoc equivalence margin `+/-0.010`): tentative equivalence only:**
   - Naive unadjusted difference (`-0.01635`) attenuates by **82.9%** in full lab-clustered OLS including `em_software` (`-0.00279`, 95% CI `[-0.01069, +0.00511]`, `p = 0.489`).
   - Across `1,179` 1:1 matched pairs (median seed `404`; exact year, `|dRes| <= 0.10 A`, `|dLog10(MW)| <= 0.20`, *not* matched on EM software), the two-way lab-clustered difference is **`-0.00205`** (95% CI `[-0.01089, +0.00678]`, `p = 0.648`, TOST `p = 0.039`, minimum passing margin `+/-0.00946`).
   - **Why cryo-EM equivalence is tentative:** (a) the AlphaFold-only matched subset (`n = 943` pairs) fails TOST at `+/-0.010` (`-0.00364`, TOST `p = 0.099`, min margin `+/-0.01178`); (b) seed `303` fails TOST at `0.05` (`p = 0.054`), and `0` of 5 seeds pass a Bonferroni threshold of `0.025` for two primary endpoints (whereas X-ray passes easily across all 5 seeds); (c) the 2024 yearly OLS estimate (`-0.01195`, `p = 0.122`) lies outside `+/-0.010`; (d) `5` of `7` secondary cryo-EM metrics do not pass equivalence, and cryo-EM upper-tail geometry P90 point estimates are 17-18% higher (`bonds_RMSZ` `+0.083`, 95% CI `[-0.070, +0.210]`; `angles_RMSZ` `+0.120`, 95% CI `[-0.100, +0.354]`), though wide bootstrap intervals cross zero so a worse upper tail is neither established nor excluded (for balance, the only cryo-EM tail CI excluding zero is favorable `atom_incl_bb` P10 `+0.0460`, CI `[+0.0213, +0.0682]`); and (e) tagged cryo-EM entries cover only `23.8%` of released cryo-EM depositions.
3. **Key exploratory subgroup associations:**
   - **Cryo-EM hybrid (`in silico + experimental`) entries (`n = 270` vs `2646`):** `-0.02458` lower adjusted `Q_score` (95% CI `[-0.03801, -0.01114]`, `p = 3.50e-04`). Pooling pure in-silico and hybrid cryo-EM entries gives `-0.00665` (`p = 0.084`).
   - **Non-AlphaFold `"Other"` in-silico X-ray entries (`n = 357` vs `3979` sole-source AlphaFold):** `+0.00731` higher adjusted `DCC_Rfree` (95% CI `[+0.00196, +0.01267]`, `p = 0.007`).

![Adoption and Covariate Attenuation](figures/fig1_adoption_and_confounding_v4.png)

---

## 1. Sampling Frame, Tag Coverage & Data Hygiene

This study analyzes a snapshot of **released** RCSB PDB entries deposited `2022-01-01` to `2026-12-31` carrying `pdbx_initial_refinement_model.type` equal to `"in silico model"` or `"experimental model"` (retrieved `2026-12-28T00:53:55Z` UTC; latest release `2026-12-23`). Deposition counts for `2025` and especially `2026` are right-censored by PDB hold periods.

### Table 1A. Tag Coverage vs. All Released RCSB PDB Entries (2022-2026)

| Deposit Year | X-Ray Tagged / All Released (% Coverage) | X-Ray In-Silico + Hybrid Share (of Tagged) | Cryo-EM Tagged / All Released (% Coverage) | Cryo-EM In-Silico + Hybrid Share (of Tagged) |
|---|---:|---:|---:|---:|
| 2022 | 8,287 / 9,872 (83.9%) | 5.0% (415 / 8,287) | 1,010 / 4,869 (20.7%) | 0.3% (3 / 1,010)* |
| 2023 | 7,841 / 9,453 (82.9%) | 11.2% (877 / 7,841) | 1,290 / 5,826 (22.1%) | 29.8% (385 / 1,290) |
| 2024 | 8,782 / 10,130 (86.7%) | 15.8% (1,385 / 8,782) | 1,725 / 7,069 (24.4%) | 35.0% (604 / 1,725) |
| 2025 | 9,051 / 9,720 (93.1%) | 17.9% (1,618 / 9,051) | 1,982 / 7,552 (26.2%) | 39.7% (787 / 1,982) |
| 2026 (lagged) | 2,944 / 3,053 (96.4%) | 21.5% (633 / 2,944) | 538 / 2,232 (24.1%) | 37.9% (204 / 538) |
| **Total** | **36,905 / 42,228 (87.4%)** | **13.4% (4,928 / 36,905)** | **6,545 / 27,548 (23.8%)** | **30.3% (1,983 / 6,545)** |

*Note: Cryo-EM 2022 recorded only `n = 3` in-silico tags (`0.3%`) and is excluded from primary cryo-EM models; a 2023-2026 X-ray sensitivity is reported in Section 4.*

### Cohort Bookkeeping, Exclusions & Misclassification Audit

- **Arm definitions:** Arms are defined by declared `pdbx_initial_refinement_model.type` (`pure_in_silico`: `"in silico model"` without `"experimental model"`, `n = 6,329`; `pure_experimental`: `"experimental model"` without `"in silico model"`, `n = 36,590`; `hybrid`: both types, `n = 582`). Across the 43,501 snapshot entries, `24` records also carry an additional `"other"` or `"integrative model"` type (`1` in `pure_in_silico`).
- **Source composition:** Among `6,329` `pure_in_silico` entries, sole-source `AlphaFold` accounts for `5,355` (`84.6%`), `Other` `560` (`8.8%`), `SwissModel` `180`, `RoseTTAFold` `65`, and `unknown` `47`. Among primary controls, `25,422/27,222` (`93.4%`) X-ray (`25,417` listing `PDB` on every model row plus `5` with an additional unnamed model row) and `2,486/2,662` (`93.4%`) cryo-EM controls list `PDB` as sole non-missing source (the remainder list `Other`, `unknown`, or mixed experimental sources).
- **Misclassification audit:** Only `13` of `36,590` (`0.036%`) `pure_experimental` entries carry an AlphaFold-family `source_name`, and `0` list AlphaFold/ColabFold/RoseTTAFold in `software.name`.
- **Primary cohort filters:** Single-method, non-group (`pdbx_deposit_group` absent; excludes `2,828` X-ray experimental controls and `0` in-silico), `protein_entities >= 1` and `na_entities == 0`, capped at `<= 6.0 A` (X-ray; excludes `7` entries `> 6.0 A` and `12` zero-protein entries) and `<= 8.0 A` (cryo-EM 2023-2026):
  - **Primary X-ray:** `n = 31,838` (`4,616` in-silico, `27,222` experimental); resolution median `2.07 A` vs `1.96 A` (mean `2.161 A` vs `2.036 A`).
  - **Primary Cryo-EM (2023-2026):** `n = 3,974` (`1,312` in-silico, `2,662` experimental); resolution median `3.19 A` vs `3.10 A` (mean `3.283 A` vs `3.182 A`).
- **Data-handling conventions:** Lab clusters (`lab_cluster`) hash the lowercased final `audit_author.name` (falling back to entry-unique IDs when missing; surname collisions across institutions can inflate SEs, whereas labs split across different senior-author names or spellings can understate SEs). X-ray multi-package refinement strings assign `PHENIX > REFMAC > BUSTER > OTHER_SW` precedence. `DCC_R` is absent in ~6% of wwPDB validation summaries when DCC reports only `DCC_Rfree` or fails recalculation of working R.

---

## 2. Order-Robust (Shapley) Covariate Attenuation

Because refinement software may act partly as a mediator rather than a pure confounder, Table 2 reports estimates both without and with software alongside exact 2-block Shapley shares between Block A (`resolution + res^2 + res^3 + log10(MW) + deposit year`) and Block B (`refinement software`).

| Metric (Primary Cohort) | Naive Diff | Block A Only (Res, MW, Year) | Block B Only (Software) | Full (A + B) | Shapley A (%) | Shapley B (%) | Total Atten. (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| X-ray `DCC_Rfree` | `+0.00861` | `+0.00153` | `+0.00866` | **`+0.00197`** | **80.0%** | **-2.8%** | **77.1%** |
| X-ray `bonds_RMSZ` | `-0.06828` | `-0.04278` | `-0.02786` | **`-0.00500`** | **35.4%** | **57.3%** | **92.7%** |
| X-ray `angles_RMSZ` | `-0.06152` | `-0.04859` | `-0.01036` | **`-0.00040`** | **18.6%** | **80.7%** | **99.3%** |
| Cryo-EM `Q_score` | `-0.01635` | `-0.00250` | `-0.01763` | **`-0.00279`** | **87.7%** | **-4.8%** | **82.9%** |

*Software distributions:* X-ray in-silico (`n = 4,616`): `PHENIX` `3,483` (`75.5%`), `REFMAC` `1,045` (`22.6%`), `BUSTER` `81` (`1.8%`); X-ray experimental (`n = 27,222`): `PHENIX` `18,088` (`66.4%`), `REFMAC` `7,777` (`28.6%`), `BUSTER` `1,205` (`4.4%`). Cryo-EM `em_software` is balanced (`PHENIX` `1,178/1,312` [`89.8%`] vs `2,377/2,662` [`89.3%`]). Paper-clustered OLS gives `DCC_Rfree = +0.00197` (`p = 0.003`) and `Q_score = -0.00279` (`p = 0.459`).

---

## 3. Primary Results: Two-Way Lab-Clustered 1:1 Matched Equivalence & Tail Audit

We performed 1:1 nearest-neighbor caliper matching without replacement across 5 random seeds (`42, 101, 202, 303, 404`) and report the **median seed** for each primary endpoint:
- **X-ray (median seed `202`, `4,454` pairs, `96.5%` match rate):** Exact deposit year + exact refinement software + `|dRes| <= 0.05 A` (mean `|dRes| = 0.0061 A`, signed `+0.00015 A`, `SMD = 0.0003`) + `|dLog10(MW)| <= 0.15` (signed `+0.00061`, `SMD = 0.0018`). Unmatched `162` entries are lower resolution (median `2.9 A` vs `2.05 A`). Five-seed `DCC_Rfree`: seed 42: `+0.00159` (TOST `p=1.72e-04`), seed 101: `+0.00166` (TOST `p=2.20e-04`), seed 202: `+0.00162` (TOST `p=2.61e-04`), seed 303: `+0.00157` (TOST `p=2.81e-04`), seed 404: `+0.00168` (TOST `p=2.50e-04`).
- **Cryo-EM (median seed `404`, `1,194` pairs, `91.0%` match rate):** Exact deposit year + `|dRes| <= 0.10 A` (mean `|dRes| = 0.0212 A`, signed `+0.00022 A`, `SMD = 0.0003`) + `|dLog10(MW)| <= 0.20` (signed `-0.00236`, `SMD = -0.0064`); *not* matched on EM software (controlled in OLS). Unmatched `118` entries are lower resolution (median `4.0 A` vs `3.13 A`). Five-seed `Q_score`: seed 42: `-0.00165` (TOST `p=0.036`), seed 101: `-0.00209` (TOST `p=0.043`), seed 202: `-0.00170` (TOST `p=0.034`), seed 303: `-0.00271` (TOST `p=0.054`), seed 404: `-0.00205` (TOST `p=0.039`).

**Post-hoc margins & multiplicity:** Primary margins (`+/-0.005` `DCC_Rfree`, `+/-0.010` `Q_score`) are ~2.1-2.2% of baseline means (post-hoc audit thresholds; minimum passing margins at alpha=0.05 are reported in every row). Secondary geometry margins are uniform across methods. Holm-Bonferroni correction applies to secondary difference tests only; secondary TOSTs are uncorrected and exploratory. Tail CIs use 1,000 treated-lab cluster bootstrap resamples (500 resamples for AlphaFold-only sensitivity rows).

### Table 3A. X-Ray 1:1 Matched Pairs (Two-Way Lab-Clustered Inference)

| Endpoint (Role) | Pairs (`G_t`/`G_c`) | Mean Diff | 2-Way 95% CI | `p_2way` | `p_holm` | Tail Quantile (95% Boot CI) | Margin | TOST `p` | Min Margin |
|---|---:|---:|---|---:|---:|---|---:|---:|---:|
| **`DCC_Rfree` (Primary)** | 4,434 (1,573/2,123) | `+0.00162` | `[-0.00029, +0.00353]` | `0.096` | `Primary` | P90 `+0.0010` (`0.2867` vs `0.2857`; CI `[-0.0020, +0.0039]`) | `0.005` | `2.61e-04` | `0.00322` |
| `DCC_Rfree` (AF-only sens.) | 3,848 (1,425/1,918) | `+0.00075` | `[-0.00119, +0.00270]` | `0.448` | `Sens.` | P90 `+0.0003` (`0.2853` vs `0.2850`; CI `[-0.0035, +0.0032]`) | `0.005` | `9.90e-06` | `0.00239` |
| `DCC_R` (Secondary) | 3,980 (1,470/1,965) | `+0.00266` | `[+0.00081, +0.00450]` | `0.005` | `0.048` | P90 `+0.0042` (`0.2456` vs `0.2414`; CI `[-0.0005, +0.0078]`) | `0.005` | `0.006` | `0.00420` |
| `DCC_gap` (Secondary) | 3,980 (1,470/1,965) | `-0.00082` | `[-0.00163, -0.00001]` | `0.047` | `0.426` | P90 `-0.0013` (`0.0545` vs `0.0558`; CI `[-0.0025, +0.0000]`) | `0.002` | `0.002` | `0.00150` |
| `Fo_Fc_corr` (Secondary) | 4,429 (1,572/2,121) | `-0.00091` | `[-0.00228, +0.00046]` | `0.194` | `1.000` | P10 `+0.0000` (`0.9160` vs `0.9160`; CI `[-0.0040, +0.0040]`) | `0.005` | `2.87e-09` | `0.00206` |
| `RSRZ_outliers` (Sec., pp) | 4,429 (1,572/2,121) | `-0.199` | `[-0.486, +0.088]` | `0.175` | `1.000` | P90 `-0.55` (`10.34` vs `10.89`; CI `[-1.26, +0.08]`) | `1.0` | `2.50e-08` | `0.439` |
| `rfree_discrepancy` (Sec.) | 4,428 (1,570/2,120) | `-0.00024` | `[-0.00059, +0.00012]` | `0.193` | `1.000` | P90 `+0.0003` (`0.0070` vs `0.0067`; CI `[-0.0006, +0.0011]`) | `0.002` | `6.05e-22` | `0.00054` |
| `clashscore` (Secondary) | 4,431 (1,574/2,120) | `-0.009` | `[-0.304, +0.287]` | `0.954` | `1.000` | P90 `-0.03` (`10.31` vs `10.34`; CI `[-0.77, +0.54]`) | `0.5` | `5.59e-04` | `0.256` |
| `rama_outliers` (Sec., %) | 4,413 (1,570/2,116) | `-0.0125` | `[-0.0364, +0.0113]` | `0.303` | `1.000` | P90 `-0.03` (`0.47` vs `0.50`; CI `[-0.08, +0.01]`) | `0.05` | `0.001` | `0.0326` |
| `rotamer_outliers` (Sec., %) | 4,413 (1,573/2,117) | `-0.018` | `[-0.141, +0.106]` | `0.779` | `1.000` | P90 `+0.09` (`4.05` vs `3.96`; CI `[-0.25, +0.45]`) | `0.25` | `1.18e-04` | `0.121` |
| `bonds_RMSZ` (Secondary) | 4,431 (1,574/2,120) | `-0.0063` | `[-0.0198, +0.0072]` | `0.362` | `1.000` | P90 `-0.020` (`0.810` vs `0.830`; CI `[-0.084, +0.042]`) | `0.02` | `0.023` | `0.0176` |
| `angles_RMSZ` (Secondary) | 4,431 (1,574/2,120) | `-0.0022` | `[-0.0167, +0.0123]` | `0.767` | `1.000` | P90 `+0.010` (`1.170` vs `1.160`; CI `[-0.030, +0.058]`) | `0.02` | `0.008` | `0.0144` |

*Common-pair check (`n = 3,980`):* `d(DCC_Rfree) = +0.00184` (`p = 0.069`), `d(DCC_R) = +0.00266` (`p = 0.005`), `d(DCC_gap) = -0.00082` (`p = 0.047`), satisfying the exact identity. Lab-clustered OLS estimates for author-reported `pdb_rfree` (`+0.00216`, `p = 0.006`), `rfree_discrepancy` (`-0.00019`, `p = 0.217`), and `b_iso_mean` (`+0.255 A^2`, `p = 0.648`, `n = 23,888`) are reported for completeness (no matched pairs were computed for `pdb_rfree` or `b_iso_mean`).

### Table 3B. Cryo-EM 1:1 Matched Pairs (2023-2026, Two-Way Lab-Clustered Inference)

| Endpoint (Role) | Pairs (`G_t`/`G_c`) | Mean Diff | 2-Way 95% CI | `p_2way` | `p_holm` | Tail Quantile (95% Boot CI) | Margin | TOST `p` | Min Margin |
|---|---:|---:|---|---:|---:|---|---:|---:|---:|
| **`Q_score` (Primary)** | 1,179 (509/499) | `-0.00205` | `[-0.01089, +0.00678]` | `0.648` | `Primary` | P10 `-0.0132` (`0.3028` vs `0.3160`; CI `[-0.0280, +0.0084]`) | `0.01` | `0.039` | `0.00946` |
| `Q_score` (AF-only sens.) | 943 (433/442) | `-0.00364` | `[-0.01335, +0.00606]` | `0.461` | `Sens.` | P10 `-0.0122` (`0.2942` vs `0.3064`; CI `[-0.0351, +0.0065]`) | `0.01` | `0.099` | `0.01178` |
| `atom_incl_all` (Secondary) | 1,175 (508/499) | `+0.00798` | `[-0.00850, +0.02445]` | `0.342` | `1.000` | P10 `+0.0228` (`0.6300` vs `0.6072`; CI `[-0.0070, +0.0450]`) | `0.02` | `0.076` | `0.02179` |
| `atom_incl_bb` (Secondary) | 1,175 (508/499) | `+0.01625` | `[+0.00039, +0.03211]` | `0.045` | `0.313` | P10 `+0.0460` (`0.7160` vs `0.6700`; CI `[+0.0213, +0.0682]`) | `0.02` | `0.321` | `0.02955` |
| `clashscore` (Secondary) | 1,185 (511/500) | `-0.532` | `[-1.124, +0.061]` | `0.078` | `0.471` | P90 `-0.41` (`12.26` vs `12.67`; CI `[-1.79, +0.90]`) | `0.5` | `0.542` | `1.029` |
| `rama_outliers` (Sec., %) | 1,166 (505/493) | `+0.0070` | `[-0.0123, +0.0264]` | `0.476` | `1.000` | P90 `+0.02` (`0.21` vs `0.19`; CI `[-0.03, +0.11]`) | `0.05` | `7.99e-06` | `0.0233` |
| `rotamer_outliers` (Sec., %) | 1,152 (503/490) | `+0.056` | `[-0.108, +0.220]` | `0.501` | `1.000` | P90 `+0.15` (`2.81` vs `2.66`; CI `[-0.37, +0.60]`) | `0.25` | `0.010` | `0.193` |
| `bonds_RMSZ` (Secondary) | 1,184 (510/500) | `+0.0014` | `[-0.0219, +0.0248]` | `0.903` | `1.000` | P90 `+0.083` (`0.550` vs `0.467`; CI `[-0.070, +0.210]`) | `0.02` | `0.059` | `0.0210` |
| `angles_RMSZ` (Secondary) | 1,184 (510/500) | `+0.0062` | `[-0.0259, +0.0383]` | `0.704` | `1.000` | P90 `+0.120` (`0.827` vs `0.707`; CI `[-0.100, +0.354]`) | `0.02` | `0.199` | `0.0331` |

*Cryo-EM upper-tail geometry note:* Although mean `bonds_RMSZ` (`+0.0014`) and `angles_RMSZ` (`+0.0062`) are near zero, the 90th-percentile point estimates are ~17-18% higher in in-silico-seeded cryo-EM models (`bonds_RMSZ` `0.550` vs `0.467`, diff `+0.083`, 95% CI `[-0.070, +0.210]`; `angles_RMSZ` `0.827` vs `0.707`, diff `+0.120`, 95% CI `[-0.100, +0.354]`). Because the bootstrap intervals cross zero (and resample treated labs only, so true two-way tail CIs may be even wider), a worse geometry upper tail is neither established nor excluded. For balance, the only cryo-EM tail CI excluding zero is favorable `atom_incl_bb` P10 (`+0.0460`, 95% CI `[+0.0213, +0.0682]`). Meanwhile, primary-cohort OLS `atom_incl_bb` is non-significant (`+0.01060`, `p = 0.137`), and `atom_incl_bb` depends on author-chosen contour levels; we do not claim cryo-EM map-fit superiority.

![Lab-Clustered Matched Equivalence and Subgroups](figures/fig2_matched_equivalence_v4.png)

---

## 4. Sensitivity Analyses & Subgroup Heterogeneity (All Lab-Clustered CR1)

1. **Source heterogeneity (`"Other"` vs `AlphaFold`):** In X-ray, sole-source `"Other"` (`n = 357`) vs sole-source `AlphaFold` (`n = 3979`) gives **`+0.00731`** on `DCC_Rfree` (95% CI `[+0.00196, +0.01267]`, `p = 0.007`, total `n = 4,336`). In cryo-EM, `"Other"` vs `AlphaFold` on `Q_score` is null (`+0.00060`, `p = 0.950`, `n = 1,189`).
2. **Hybrid (`in silico + experimental`) sensitivities:**
   - Cryo-EM hybrid (`n = 270` vs `2646`): `Q_score` **`-0.02458`** (95% CI `[-0.03801, -0.01114]`, `p = 3.50e-04`). Pooled (pure in-silico + hybrid, `n = 4,223`): `Q_score` `-0.00665` (`p = 0.084`).
   - X-ray hybrid (`n = 149` vs `27,184`): `DCC_Rfree` `-0.00160` (95% CI `[-0.00638, +0.00317]`, `p = 0.510`).
3. **Expanded cohorts (including group depositions and nucleic acids; endpoint-specific `n`):**
   - X-ray: `DCC_Rfree` `+0.00169` (`p = 0.069`, `n = 36,598`), `DCC_R` `+0.00205` (`p = 0.020`, `n = 34,180`), `DCC_gap` `-0.00027` (`p = 0.516`, `n = 34,164`).
   - Cryo-EM: `Q_score` `+0.00283` (`p = 0.536`, `n = 5,018`), `atom_incl_all` `-0.00970` (`p = 0.217`, `n = 5,007`), `atom_incl_bb` `+0.00280` (`p = 0.689`, `n = 5,007`).
4. **Cryo-EM resolution strata (lab-clustered OLS with `em_software`):**
   - High (`<3.0 A`): `Q_score` `-0.00205` (`p = 0.735`, `n = 1,596`), `atom_incl_bb` `+0.00868` (`p = 0.311`, `n = 1,592`).
   - Medium (`3.0-3.5 A`): `Q_score` `+0.00196` (`p = 0.724`, `n = 1,258`), `atom_incl_bb` `+0.02288` (`p = 0.025`, `n = 1,253`).
   - Low (`>=3.5 A`): `Q_score` `-0.00866` (95% CI `[-0.02149, +0.00417]`, `p = 0.185`, `n = 1,099`), `atom_incl_bb` `-0.00423` (`p = 0.737`, `n = 1,098`), `clashscore` `-1.358` (`p = 0.051`, `n = 1,093`). None of the three resolution strata independently meets `+/-0.010` `Q_score` equivalence, and backbone inclusion is null at `>=3.5 A`.
5. **X-ray software strata (separate slopes) & joint lab-clustered interaction:**
   - `PHENIX`: `DCC_Rfree` `+0.00273` (`p = 0.003`, `n = 21,542`), `DCC_R` **`+0.00356`** (95% CI `[+0.00181, +0.00532]`, `p = 6.88e-05`, `n = 20,371`; does not meet `+/-0.005` equivalence), `bonds_RMSZ` `-0.0013` (`p = 0.833`, `n = 21,516`).
   - `REFMAC`: `DCC_Rfree` `-0.00090` (`p = 0.507`, `n = 8,807`), `bonds_RMSZ` `-0.0246` (`p = 0.100`, `n = 8,807`).
   - `BUSTER` (`81` in-silico): `DCC_Rfree` `+0.00632` (`p = 0.333`, `n = 1,281`), `clashscore` `+0.54` (`p = 0.124`, `n = 1,280`), `rotamer_outliers` `+0.74%` (`p = 0.101`, `n = 1,277`).
   - Joint fully-interacted lab-clustered `PHENIX - REFMAC` contrast (`n = 30,349`, `G = 5,681` labs, accounting for shared labs): **`+0.00364`** (95% CI `[+0.00042, +0.00685]`, `p = 0.026`).
6. **X-ray 2023-2026 sensitivity & yearly trend:** Restricting X-ray to `2023-2026` (`n = 24,201`) gives `DCC_Rfree` `+0.00173` (`p = 0.031`). Formal linear year trend (`is_in_silico x year`, full 2022-2026 X-ray `n = 31,783`) is null (`-0.00033/yr`, `p = 0.606`). Yearly cryo-EM `Q_score` estimates: 2023 `+0.00183` (`p = 0.815`, `n = 959`), 2024 `-0.01195` (`p = 0.122`, `n = 1,273`), 2025 `+0.00297` (`p = 0.645`, `n = 1,333`), 2026 `-0.00471` (`p = 0.626`, `n = 388`).

---

## 5. Limitations

1. **Global metrics cannot rule out local model bias:** wwPDB entry-level validation metrics are global or residue-aggregate summaries. X-ray `Fo_Fc_corr` and `RSRZ` depend on model-derived phases; cryo-EM `Q_score` and `atom_inclusion` depend on map sharpening and author-chosen contour levels. Testing local bias requires omit maps or residue-level density support comparisons.
2. **Observational design, survivorship, and unmeasured confounders:** Deposited structures pass author refinement and peer-review filters. We did not adjust for sequence identity to the closest prior PDB structure, modelled-residue completeness, space group, twinning, free-set inheritance across isomorphous series, or protein-target clustering (beyond lab/paper clustering).
3. **Comparator is experimental-model-seeded, not de novo:** Controls declare `pdbx_initial_refinement_model.type == "experimental model"` (`93.4%` sole-source PDB in X-ray, `93.4%` in cryo-EM). This study compares in-silico starting models against experimental starting models, not against experimental phasing (SAD/MAD) or de novo tracing.
4. **Release lag, cryo-EM tag coverage, and cross-arm lab overlap:** Only `23.8%` of released cryo-EM entries carry `pdbx_initial_refinement_model`, and `2025-2026` deposition counts are right-censored by release lag. Two-way CGM clustering on matched pairs accounts for within-arm lab clustering in both arms, but does not model cross-arm covariance when the same lab appears as treated in one pair and control in another.
5. **Archived snapshot reproducibility:** Bit-for-bit reproduction uses the archived JSONL snapshots (`data/rcsb_census_2022_2026.jsonl` and `data/rcsb_cluster_meta.jsonl`).
