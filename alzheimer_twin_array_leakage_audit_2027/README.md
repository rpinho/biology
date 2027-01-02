# Alzheimer's Twin-Array Validation Leakage Audit (GSE33000 vs GSE44770)

**Independent, zero-shared-code replication, exhaustive 47-paper literature audit, and external generalization benchmark of [Biomedical Bets V.54](https://bets.evodesign.org/bets/alzheimer-twin-arrays/).**

![Alzheimer's twin-array leakage summary](figures/alzheimer_twin_leakage_v54_v1.png)

## Credit and What This Study Adds

The duplicate-array overlap between NCBI GEO accessions `GSE33000` (Narayanan et al., 2014) and `GSE44770` (Zhang et al., 2013) was first flagged for community auditing by **Brian Hie's Biomedical Bets V.54** ([bets.evodesign.org/bets/alzheimer-twin-arrays](https://bets.evodesign.org/bets/alzheimer-twin-arrays/)) and documented in a profile-identity check by Wu et al. (2026, [PMC13902399](https://pmc.ncbi.nlm.nih.gov/articles/PMC13902399/)).

This independent open-science study adds four reproducible deliverables with zero shared code:

1. **Zero-shared-code array-by-array duplication proof (`GSE33000` vs `GSE44770`):** Independent matrix parsing proves `227 / 230` (98.7%) of `GSE44770` arrays are bit-for-bit identical (`max_abs_diff = 0.0`, `Pearson r = 1.000000`) to unique arrays in `GSE33000` across all `38,734` complete probes, with `227 / 227` concordance on disease status, age, and sex (`min` nearest non-twin `max_abs_diff = 0.717831`). Every Alzheimer's disease array in `GSE44770` (`129 / 129`, 100.0%) already exists in `GSE33000`; `GSE44770` contains **zero independent Alzheimer's cases** not already present in `GSE33000` (the only 3 unique arrays are non-demented controls: `GSM1090712`, `GSM1090713`, `GSM1090725`).
2. **Exhaustive 47-paper Europe PMC / NCBI PMC literature audit:** Deduplicated by DOI/PMCID across all `44` full-text XMLs and `3` abstract-only records citing both accessions (all 47 canonical/Crossref links HTTP-200 verified). Out of `39` empirical AD studies using both cohorts, **`37 / 39` (94.9%)** exhibit un-deduplicated twin-array reuse and only **`2 / 39` (5.1%)** properly excluded `GSE44770` (`PMC13585864`, `PMC13902399`, both published in 2026). We document **`15` direct external validation leakage papers** (`14` full-text XML + `1` abstract), of which **`11` meet the strictest conservative forward-direction AD-biomarker full-text criteria** (`11 > 10`, strictly confirming Biomedical Bets V.54's literal threshold).
3. **Quantitative leakage-inflation benchmark on truly independent cohort `GSE122063`:** Comparing L2-regularized logistic regression trained on `GSE33000` (within-sample rank-normalized across `14,893` common genes) evaluated on leaked `GSE44770` twins vs deduplicated training (removing the 227 twins from `GSE33000`, `N = 240`) vs Michigan Brain Bank frontal cortex `GSE122063` (`23` unique donors: `12` AD, `11` control after collapsing technical/dye replicates).
4. **Independent cross-lab adversarial referee verification:** Audited by `gpt-6.3-astra` (high reasoning effort) against raw code, JSON, and XML excerpts; every numerical result reproduced identically under `python3 -O` (`ast.Assert == 0`), and all referee literature refinements (including reclassifying `PMC13790001` to direct external leakage and verifying training-only probe filtering sensitivity) are incorporated here.

## Headline Results

### 1. Quantitative Leakage-Inflation Benchmark (ROC AUC)

| Panel / Setting | Leaked `GSE44770` (227/230 twins) | Size-Matched Leaked (`N=240`) | Dedup Train -> `GSE44770` (0 twins) | External `GSE122063` (23 donors) | Drop (Leaked -> External) |
|---|---:|---:|---:|---:|---:|
| Published 4-gene surrogate (`PMC10548137`) | **0.9330** [0.897, 0.965] | - | 0.9236 [0.883, 0.959] | 0.8636 [0.682, 0.983] | -0.0694 |
| Top `K=10` Welch genes (`lam=0.1`) | **0.9563** [0.927, 0.978] | 0.9488 (sd 0.007) | 0.9301 [0.895, 0.961] | 0.8939 [0.725, 1.000] | -0.0624 |
| Top `K=50` Welch genes (`lam=0.1`) | **0.9837** [0.967, 0.997] | 0.9535 (sd 0.014) | 0.9135 [0.873, 0.951] | 0.8258 [0.625, 0.969] | **-0.1579** |
| Top `K=200` Welch genes (`lam=0.1`) | **1.0000** [1.000, 1.000] | 0.9801 (sd 0.006) | 0.9545 [0.927, 0.978] | 0.8030 [0.588, 0.969] | **-0.1970** |
| **Permuted Random Labels (`K=50`, 100 perms)** | **0.8036** (sd 0.039) | - | **0.4963** (sd 0.037) | **0.4938** (sd 0.167) | **-0.3098** |
| **Permuted Random Labels (`K=200`, 100 perms)** | **0.9740** (sd 0.024) | - | **0.4932** (sd 0.042) | **0.5055** (sd 0.185) | **-0.4685** |

*Note: Removing twins from `GSE44770` itself leaves 0 AD cases and 3 controls, so the deduplicated test removes the 227 twins from `GSE33000` training (`N=240` non-twins). Independent training-only probe filtering sensitivity check (`gpt-6.3-astra`) yielded `0.9303`, `0.9137`, and `0.9521` for `K=10, 50, 200` (`<= 0.0024` difference).*

### 2. Literature Audit Breakdown (All 47 Unique Papers)

| Category | Total | Full-Text XML | Abstract / Provisional | Interpretation |
|---|---:|---:|---:|---|
| **A. Direct external validation leakage** | **15** | 14 | 1 | Trained/discovered on one cohort, claimed "independent validation" on twin (`11` strict forward-AD full-text) |
| **B. Un-deduplicated pooling (`N=696-697`)** | **10** | 9 | 1 | Concatenated `GSE33000 + GSE44770` without removing 227 twins before CV / random splits |
| **C. Double-counted cohort / meta-analysis** | **12** | 11 | 1 | Treated both accessions as two separate external validation or meta-analysis cohorts |
| **D. Properly excluded `GSE44770`** | **2** | 2 | 0 | Explicitly excluded `GSE44770` as duplicate (`PMC13585864`, `PMC13902399`, both 2026) |
| **E. Review / catalog / separate disease** | **8** | 7 (+1 web) | 0 | Reviews, data descriptors, or separate non-overlapping analyses |
| **Total unique papers** | **47** | **43 (+1 web)** | **3** | **37 / 39 (94.9%)** of empirical AD studies exhibit un-deduplicated twin reuse |

## Repository Structure and Reproduction

- `scripts/audit_v54.py`: Zero-shared-code NumPy/stdlib script (`python3 -O`, `ast.Assert == 0`) reproducing the SHA-256 checks, 227/230 exact twin proof, size-matched & external `GSE122063` benchmarks, 4-gene `PMC10548137` surrogate, and 100-permutation null control.
- `data/v54_audit_results.json`: Complete single-source-of-truth results JSON (computational audit + all 47 classified papers).
- `data/literature_audit_47.json`: Standalone 47-paper verified literature table loaded automatically by `audit_v54.py`.
- `REPORT.md`: Full technical report with methodology, sensitivity checks, sample-count anomaly disclosures, referee verdict, and complete 47-paper catalog with DOIs and HTTP-200 verified links.
- `figures/alzheimer_twin_leakage_v54_v1.png`: 2x Retina (`2400x1800`, pal256 indexed PNG) warm-editorial summary figure.

```bash
python3 -O scripts/audit_v54.py
```
