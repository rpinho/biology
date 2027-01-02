# Technical Audit Report: Independent Replication and External Validation of Biomedical Bets V.86 (GSE198520)

**Date:** 2027-01-01  
**Target Study:** Wang J, Conlon D, Rivellese F, Nerviani A, Lewis MJ, Housley W, Levesque MC, Cao X, Cuff C, Long A, Pitzalis C, Ruzek MC. *Synovial Inflammatory Pathways Characterize Anti-TNF-Responsive Rheumatoid Arthritis Patients*, *Arthritis & Rheumatology* 2022; 74(12):1916-1927 (DOI: `10.1002/art.42295`; PMID: `35854416`; GEO: `GSE198520`; BioProject: `PRJNA815686`).  
**Original Discovery Credit:** Brian Hie, Biomedical Bets V.86 ([https://bets.evodesign.org/bets/synovium-visit-swap/](https://bets.evodesign.org/bets/synovium-visit-swap/)).  
**Independent External Validation Cohort:** `GSE97165` (19 paired RA synovial biopsies before and 6 months after triple DMARD therapy; absent from Biomedical Bets V.86).  
**ERROR Taxonomy Classification:** **Major** (public repository SRA/NCBI/GEO2R visit-label inversion; COPE action: GEO/SRA metadata correction and downstream reanalysis corrigenda where GEO2R was used).

---

## 1. Executive Summary

Biomedical Bets V.86 reported that every sample profile in NCBI's GRCh38.p13 RNA-seq recount of `GSE198520` (derived from `PRJNA815686` raw reads and used directly by GEO2R) matches the same patient's opposite visit in the submitters' deposited count matrix, and that external evidence favors the deposited matrix.

We performed a complete zero-shared-code reproduction and external validation using fresh downloads from NCBI GEO, NCBI Gene, and ENA. Our audit independently confirms all **91/91** opposite-visit matches with zero ties and mathematically verified global 1-to-1 optimality, quantifies a **100.0% sign reversal** (`428/428` genes at `p < 0.05` and `|log2FC| >= 0.5`; `15/15` canonical RA synovial inflammatory markers) in Good Responders (`n = 19`), and validates the submitted count matrix as the favored chronological orientation on a strictly blind external synovial cohort (`GSE97165`, Monte Carlo sign-flip `p = 0.0028` submitted vs `p = 0.0014` inverted in NCBI), per-visit biopsy histology (`p = 0.0028`), and clinical DAS28 (`p = 0.0003`). Synthetic injection-recovery across 600 Monte Carlo trials confirms `100%` sensitivity and `0%` false-positive rate for the cross-table detector under calibrated additive log2-CPM noise.

---

## 2. Literature and Erratum Verification

We checked primary bibliographic APIs on 2027-01-01:

- **Crossref (`api.crossref.org/works/10.1002/art.42295`):** `update-to: None`, `updated-by: None`, `relation: {}`.
- **PubMed (`PMID 35854416`):** `pubtype: ['Journal Article', "Research Support, Non-U.S. Gov't"]` (no erratum or retraction notice).
- **EuropePMC (`DOI:10.1002/art.42295`):** `commentCorrectionList: None`.
- **PubPeer:** Direct API requests returned a Cloudflare challenge page; web search for `10.1002/art.42295` and `35854416` returned no active PubPeer threads.
- **GEO `GSE198520`:** Submitted March 12, 2022; last sample update June 14, 2022 (series record unchanged since July 2022).

---

## 3. Input Provenance (SHA-256)

All inputs were downloaded anonymously from public NCBI GEO, NCBI Gene, and ENA endpoints and verified by SHA-256:

| Input File | Bytes | SHA-256 (first 16 hex) |
|---|---:|---|
| `GSE198520_series_matrix.txt.gz` | 9,562 | `93413a2dcbb8db3f` |
| `GSE198520_Raw_gene_count_matrix.txt.gz` | 1,860,056 | `745fbae6a92b4dcb` |
| `GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz` | 3,449,700 | `959fe0d8bdead537` |
| `Homo_sapiens.gene_info.gz` | 5,186,751 | `4fed5c933b1b80eb` |
| `GSE97165_series_matrix.txt.gz` | 3,492 | `0e3415c660d06983` |
| `GSE97165_GEO_count_matrix.txt.gz` | 1,632,704 | `34551ba3a2a157ac` |
| `PRJNA815686_ena.tsv` | 21,223 | `3daef9782de79071` |

`GSE198520` contains 92 synovial biopsy samples from 46 RA patients (19 Good Responders, 13 Moderate Responders, 14 Non-Responders; 27 Certolizumab, 19 Etanercept). ENA `PRJNA815686` contains all 92 runs (read counts `16.2M` to `81.2M`, median `31.8M`). NCBI's GRCh38.p13 recount contains 91 columns; the sole omitted sample is **`GSM5949984`** (`mr_013_pre`, `Mod-Responder`, ENA run `SRR18313358`, `34,743,314` reads), leaving **45 complete patient pairs** plus 1 singleton (`mr_013_post`) in the recount.

---

## 4. Analysis 1: Universal 91/91 Opposite-Visit Verification

Using strict 1-to-1 human gene symbols from `Homo_sapiens.gene_info.gz` (`18,061` shared symbols; `13,268` expressed genes with mean raw count `>= 10` in both tables), counts were normalized to `log2(CPM + 1)` and gene-centered within each table.

| Matching Protocol | Opposite-Visit Best | Same-Title Best | Global 1-to-1 Optimal | Median `r_opp` (min, max) | Median `r_same` | Min Margin |
|---|---:|---:|:---:|---|---:|---:|
| Primary: Centered `log2(CPM+1)` Pearson (`13,268` expr. genes) | **91 / 91** | 0 / 91 | **Yes** | `0.8947` (`0.8155`, `0.9679`) | `0.2963` | `+0.0796` |
| Spearman rank correlation (`13,268` expr. genes) | **91 / 91** | 0 / 91 | **Yes** | `0.8940` (`0.8165`, `0.9645`) | `0.3202` | `+0.0536` |
| Split-half even genes (`6,634` genes) | **91 / 91** | 0 / 91 | **Yes** | `0.8915` (`0.8118`, `0.9671`) | `0.3002` | `+0.0791` |
| Split-half odd genes (`6,634` genes) | **91 / 91** | 0 / 91 | **Yes** | `0.8978` (`0.8034`, `0.9687`) | `0.2982` | `+0.0800` |
| Uncentered Pearson (all `18,061` shared incl. low/zero) | **89 / 91** | 0 / 91 | No | `0.8036` (`0.7057`, `0.9131`) | `0.7308` | `+0.0028` |

Within either table alone, a biopsy's nearest neighbor is the same patient's other visit in only `10/92` (submitted, median NN `r = 0.6421`) and `12/91` (NCBI, median NN `r = 0.6678`) samples. Cross-table correlations near `r = 0.90` therefore strongly indicate that the two tables quantify the same underlying libraries under opposite visit labels rather than reflecting generic donor similarity. Across all `45/45` complete pairs, the patient-level Post-minus-Pre change vectors between NCBI recount and submitted matrix are strongly anti-correlated (median `r = -0.8783`, range `-0.9494` to `-0.7586`).

---

## 5. Analysis 2: Pharmacodynamic Direction Reversal

We computed paired Post-minus-Pre differential expression (`log2(CPM + 1)`, paired t-test, Benjamini-Hochberg FDR) in Good Responders (`n = 19` complete pairs) and across all `45` complete pairs:

- **Good Responders (`n = 19`):** Gene-wise `log2FC` correlation between submitted and NCBI/GEO2R is **`r = -0.9274`** across `13,268` expressed genes.
  - Nominally significant genes (`p < 0.05` in submitted, `n = 1,068`): **`1,058 / 1,068` (`99.06%`) flip sign**.
  - Nominally significant with `|log2FC| >= 0.5` (`n = 428`): **`428 / 428` (`100.0%`) flip sign**.
  - *(Note: unmoderated paired t-tests across 13,268 genes at `n = 19` yield `0` genes at BH `FDR < 0.05` in both tables due to high inter-patient synovial heterogeneity; Wang et al. used empirical-Bayes / pathway-level testing.)*
- **All 45 complete pairs:** Gene-wise `log2FC` correlation is **`r = -0.9187`**.

### Canonical RA Synovial Inflammatory Markers in Good Responders (`n = 19`)

| Gene | Submitted `log2FC` (Post - Pre) | Submitted `p` | NCBI/GEO2R `log2FC` (Post - Pre) | NCBI/GEO2R `p` | Sign Flipped |
|---|---:|---:|---:|---:|:---:|
| `MMP3` | **-2.0482** | 0.0321 | **+1.9927** | 0.0381 | Yes |
| `S100A8` | **-1.9084** | 0.0005 | **+1.9870** | 0.0005 | Yes |
| `S100A9` | **-1.9004** | 0.0002 | **+1.7554** | 0.0005 | Yes |
| `CD79A` | **-1.2876** | 0.0373 | **+1.3121** | 0.0398 | Yes |
| `CXCL9` | **-1.2902** | 0.0163 | **+1.2371** | 0.0198 | Yes |
| `MMP1` | **-1.2355** | 0.0312 | **+1.1636** | 0.0403 | Yes |
| `PTPRC` | **-1.0949** | 0.0017 | **+0.7774** | 0.0017 | Yes |
| `CXCL13` | **-1.0735** | 0.0036 | **+1.0026** | 0.0071 | Yes |
| `CD3D` | **-0.7989** | 0.0385 | **+0.8001** | 0.0284 | Yes |
| `ISG15` | **-0.7637** | 0.1581 | **+0.6963** | 0.1820 | Yes |
| `SLAMF7` | **-0.6585** | 0.0506 | **+0.7142** | 0.0439 | Yes |
| `STAT1` | **-0.6108** | 0.0299 | **+0.5712** | 0.0421 | Yes |
| `CXCL10` | **-0.5487** | 0.1179 | **+0.5793** | 0.0973 | Yes |
| `MZB1` | **-0.5476** | 0.2498 | **+0.4610** | 0.3599 | Yes |
| `MS4A1` | **-0.5043** | 0.1139 | **+0.4857** | 0.1714 | Yes |

All **15/15** canonical inflammatory markers flip from anti-TNF suppression (matching Wang et al. 2022) to apparent drug-induced activation in NCBI/GEO2R.

---

## 6. Analysis 3: Strictly Blind Independent External Validation on `GSE97165`

To determine which visit labeling reflects true biological chronology without reusing any cohort from Biomedical Bets V.86, we used `GSE97165` (`19` paired RA synovial biopsies before and 6 months after triple DMARD therapy).

1. **Strictly leakage-free universe:** We removed 25 immediate-early / biopsy-stress genes (`FOS`, `JUN`, `EGR1-3`, `ATF3`, `DUSP1`, `NR4A1-3`, `HSPA1A/B`, `HSPB1`, `ZFP36`, `NFKBIA`, etc.), intersected 1-to-1 gene symbols across tables, and filtered gene expression **strictly inside `GSE97165`** (mean count `>= 10` in `GSE97165` only; zero peeking at `GSE198520` counts), yielding `13,384` eligible genes.
2. **Internal LOPO CV on `GSE97165` (with refitted-within-permutation Monte Carlo inference across 1,000 full LOPO refits):**
   - `K = 50`: `14/19` positive, mean `+0.7701`, 95% CI `[+0.3869, +1.1626]`, refit MC `p = 0.0030`.
   - `K = 100` (primary): **`15/19` (`79.0%`) positive**, mean `+0.8451`, 95% CI `[+0.4475, +1.2556]`, refit MC **`p = 0.0010`**.
   - `K = 200`: `15/19` positive, mean `+0.8806`, 95% CI `[+0.4704, +1.3063]`, refit MC `p = 0.0020`.
3. **Blind orientation of `GSE198520` (`45` complete pairs, 10,000-draw Monte Carlo sign-flip permutation `p` and 10,000-resample patient bootstrap 95% CI):**

| Stratum / Setting | `n` | Submitted Positive | Submitted Mean (95% CI) | Sub MC `p` | NCBI Positive | NCBI Mean (95% CI) | NCBI MC `p` |
|---|---:|---:|---|---:|---:|---|---:|
| **All Complete Pairs (`K = 100`)** | **45** | **30 / 45 (66.7%)** | **+0.2317** `[+0.0973, +0.3733]` | **0.0028** | **15 / 45 (33.3%)** | **-0.2666** `[-0.4204, -0.1154]` | **0.0014** |
| Sensitivity `K = 50` | 45 | 29 / 45 (64.4%) | +0.2281 `[+0.0905, +0.3640]` | 0.0025 | 14 / 45 (31.1%) | -0.2652 `[-0.4124, -0.1174]` | 0.0011 |
| Sensitivity `K = 200` | 45 | 31 / 45 (68.9%) | +0.2629 `[+0.1130, +0.4193]` | 0.0015 | 15 / 45 (33.3%) | -0.3039 `[-0.4834, -0.1316]` | 0.0017 |
| Good Responders | 19 | 13 / 19 (68.4%) | +0.3253 `[+0.0893, +0.5586]` | 0.0185 | 6 / 19 (31.6%) | -0.3848 `[-0.6347, -0.1342]` | 0.0110 |
| Non-Responders | 14 | 10 / 14 (71.4%) | +0.2452 `[+0.0953, +0.3921]` | 0.0131 | 4 / 14 (28.6%) | -0.2669 `[-0.4384, -0.0915]` | 0.0179 |
| Mod-Responders | 12 | 7 / 12 (58.3%) | +0.0677 `[-0.2103, +0.3751]` | 0.6880 | 5 / 12 (41.7%) | -0.0790 `[-0.4188, +0.2218]` | 0.6813 |
| Certolizumab | 27 | 22 / 27 (81.5%) | +0.3073 `[+0.1234, +0.4814]` | 0.0026 | 5 / 27 (18.5%) | -0.3448 `[-0.5346, -0.1454]` | 0.0025 |
| Etanercept | 18 | 8 / 18 (44.4%) | +0.1182 `[-0.0847, +0.3416]` | 0.3157 | 10 / 18 (55.6%) | -0.1492 `[-0.3939, +0.0708]` | 0.2321 |
| Lymphoid pathotype | 16 | 12 / 16 (75.0%) | +0.3514 `[+0.0881, +0.6101]` | 0.0207 | 4 / 16 (25.0%) | -0.3960 `[-0.6826, -0.1151]` | 0.0194 |
| Myeloid pathotype | 21 | 13 / 21 (61.9%) | +0.0995 `[-0.0729, +0.2751]` | 0.2724 | 8 / 21 (38.1%) | -0.1420 `[-0.3313, +0.0495]` | 0.1751 |
| Fibroid pathotype | 8 | 5 / 8 (62.5%) | +0.3392 `[+0.0558, +0.6464]` | 0.0915 | 3 / 8 (37.5%) | -0.3347 `[-0.6754, -0.0093]` | 0.1023 |

Every clinical status, biologic, and pathotype stratum points positively for the submitted matrix and negatively for the NCBI/GEO2R recount.

---

## 7. Analysis 4: Histology, Clinical DAS28, and RNA Quality Sensitivity

We tested per-visit biopsy histology (`inflammatory score`), clinical `DAS28`, `SJC28`, and `CRP` against both the canonical 15-gene synovial immune score and the `GSE97165`-locked falling-gene inflammation score using 10,000-draw Monte Carlo per-patient visit-swap permutations:

| Clinical / Histologic Covariate | `n` | Score | Submitted `rho` | All-Swapped `rho` | `Delta rho` | MC Perm `p` (1-sided) |
|---|---:|---|---:|---:|---:|---:|
| Biopsy `inflammatory score` | 84 | Canonical 15-gene immune | **+0.5864** | +0.3346 | +0.2518 | **0.0028** |
| Clinical `DAS28` | 92 | Canonical 15-gene immune | **+0.2193** | **-0.2933** | +0.5126 | **0.0003** |
| Clinical `SJC28` | 91 | Canonical 15-gene immune | **+0.1175** | **-0.2779** | +0.3954 | **0.0036** |
| Clinical `CRP` | 83 | Canonical 15-gene immune | +0.0769 | -0.0708 | +0.1477 | 0.0590 |
| Clinical `DAS28` | 92 | `GSE97165`-locked falling | **+0.3109** | +0.1386 | +0.1723 | 0.0760 |
| Biopsy `inflammatory score` | 84 | `GSE97165`-locked falling | +0.1111 | +0.0217 | +0.0893 | 0.1764 |

RNA quality covariates showed no statistically significant Pre-vs-Post shift (`RIN`: `n = 32` complete pairs, mean Post - Pre `+0.3219`, paired `t = 0.8002`, `p = 0.4297`; `bx rna yield`: `n = 45` pairs, mean `+0.6222 ng`, paired `t = 0.1486`, `p = 0.8826`). Modest negative point correlations between `Delta RIN` (`r = -0.2359`) or `Delta yield` (`r = -0.2105`) and orientation score were observed; while paired tests provide no evidence of systematic visit-level RNA-quality bias, subtle residual technical confounding cannot be ruled out from these tests alone.

---

## 8. Analysis 5: Synthetic Injection-Recovery Calibration

To evaluate detector behavior under a controlled additive-noise model, we measured empirical cross-table residual noise (`SD = 0.7004` log2 CPM across matched opposite-visit libraries) and simulated 100 Monte Carlo trials at each injected swap fraction (`0%`, `10%`, `25%`, `50%`, `75%`, `100%`) across the 45 complete pairs (90 profiles per trial), adding independent Gaussian `N(0, SD^2)` noise to both swap detection and external orientation scoring:

| Injected Swap Fraction | Swapped Pairs | Exact Recovery Trials | Mean Sensitivity | Mean FPR | Noisy External `GSE97165` Mean (SD) |
|---:|---:|---:|---:|---:|---:|
| 0% | 0 | **100 / 100** | N/A | `0.0000` | `+0.2312` (`0.0200`) |
| 10% | 4 | **100 / 100** | `1.0000` | `0.0000` | `+0.1919` (`0.0470`) |
| 25% | 11 | **100 / 100** | `1.0000` | `0.0000` | `+0.1166` (`0.0643`) |
| 50% | 22 | **100 / 100** | `1.0000` | `0.0000` | `-0.0003` (`0.0708`) |
| 75% | 34 | **100 / 100** | `1.0000` | `0.0000` | `-0.1161` (`0.0656`) |
| 100% | 45 | **100 / 100** | `1.0000` | N/A | `-0.2323` (`0.0202`) |

---

## 9. Limitations

1. **Statistical vs. physical proof:** Expression-based orientation on `GSE97165`, histology, and clinical DAS28 all strongly favor the submitted count matrix over the NCBI/GEO2R recount. However, statistical alignment alone cannot physically prove where in the submission or recount pipeline the labels were inverted; definitive resolution requires checking the submitters' original FASTQ/sample manifest or re-sequencing archived RNA.
2. **Regimen difference in external cohort:** `GSE97165` used 6-month triple DMARD therapy in early RA rather than 12-week anti-TNF therapy in biologic-eligible RA. That a cross-regimen synovial treatment signature still separates Submitted (`+0.2317`, `p = 0.0028`) from NCBI (`-0.2666`, `p = 0.0014`) makes the external validation conservative rather than circular.
3. **Simulation model scope:** The synthetic injection-recovery experiment models cross-table discrepancy as i.i.d. additive Gaussian noise on `log2(CPM + 1)` matched to the empirical residual SD; real alignment/quantification differences can have gene-specific structure.
4. **Missing 92nd sample:** `GSM5949984` (`mr_013_pre`) is absent from NCBI's GRCh38.p13 recount, so cross-table matching covers 91/92 samples and paired analyses cover 45/46 patients.
