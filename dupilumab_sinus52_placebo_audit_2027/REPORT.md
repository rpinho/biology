# SINUS-52 placebo reference in Table E4

**Computational verification and external comparison | 1 January 2027**

**Major discrepancy in the molecular comparison.** Every published numeric placebo change and every corresponding drug-minus-placebo difference agrees to two decimals with a model using one early-termination (ET) array as the placebo reference. None agrees with ordinary within-person change. Replacing that reference reduces the number of qualifying Table E4 probes from 140 to 23. The data establish a mismatch with the stated comparison. They cannot distinguish a software default, an explicit contrast, a reporting error or an undocumented choice.

This study independently replicates [Brian Hie's Biomedical Bets V.65](https://bets.evodesign.org/bets/sinus52-placebo-reference/). Hie first reported that using one early-termination sample as the reference reproduces 187/187 placebo estimates. Pairing each person with their own baseline shrinks 177/187 contrasts, lowers the median absolute contrast from 2.53 to 0.635 log₂ units and reduces qualifying probes from 140 to 23. Hie also identified 49 placebo values outside the range of individual paired changes and a sex-marker mismatch between the extra sample and the two regular visits. He proposed that alphabetical sorting made “Early Termination” the default reference. The arithmetic alone cannot confirm how the reference was chosen.

**What this study adds**

* Independent Python and R/limma reproductions with no shared code.
* Genome-wide Benjamini-Hochberg (BH) correction of moderated tests and a sensitivity analysis adjusting for scan day.
* An external test of whether the nasal signature transfers to the GSE130588 skin trial.
* A synthetic injection-recovery test that recovered 20/20 injected effects.

The primary analyst knew Hie's proposed formula and counts. A blinded computational AI referee received the primary identifiers and an open question about the estimates, with no candidate formula, flagged samples, prior results or analysis code. The [locked review](referee/referee.md) used a separate checkout and independent downloads. Cross-lab review, human peer review and author verification remain pending.

![Published and paired drug-minus-placebo contrasts for 187 Table E4 probes](figures/dupilumab_sinus52_v65_v2.png)

## Article and public notices

Gayvert et al. [Nasal brushing molecular endotyping distinguishes patients with chronic rhinosinusitis with nasal polyps with better response to dupilumab](https://doi.org/10.1016/j.jaci.2024.05.030). *Journal of Allergy and Clinical Immunology* **154**(3), 619-630, September 2024. Online 14 June 2024. DOI 10.1016/j.jaci.2024.05.030. [PMID 38880251](https://pubmed.ncbi.nlm.nih.gov/38880251/). [SINUS-52, NCT02898454](https://clinicaltrials.gov/study/NCT02898454). PII S0091-6749(24)00606-7. The GEO record links the same PMID and PII. [Table E4](https://ars.els-cdn.com/content/image/1-s2.0-S0091674924006067-mmc5.xlsx) is the worksheet titled “E4. Dupi-associated signatures”.

| Check on 1 January 2027 | Finding |
|---|---|
| [Crossref work](https://api.crossref.org/works/10.1016/j.jaci.2024.05.030) and [reverse updates](https://api.crossref.org/works?filter=updates:10.1016/j.jaci.2024.05.030) | Empty relation map and zero updating records. [Crossmark](https://crossmark.crossref.org/dialog/?doi=10.1016/j.jaci.2024.05.030&domain=www.sciencedirect.com) marked the document current. |
| [PubMed XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=38880251&retmode=xml) | No CommentsCorrections linkage or notice publication type. |
| [Journal article on ScienceDirect](https://www.sciencedirect.com/science/article/pii/S0091674924006067) | No erratum, corrigendum, retraction or expression of concern visible on the indexed full text or found by title/DOI search. Direct HTTP to [JACI](https://www.jacionline.org/article/S0091-6749(24)00606-7/fulltext) and ScienceDirect returned 403. Methods were also checked in a [full-text copy](https://www.sioechcf.it/wp-content/uploads/2025/05/Nasal-brushing-molecular-endotyping.pdf). |
| [PubPeer](https://pubpeer.com/search?q=10.1016%2Fj.jaci.2024.05.030) | **Unresolved.** Public search and legacy API returned HTTP 403. POST to /v3/publications with DOI and PMID returned 422 requiring a developer key. No indexed discussion surfaced in site search. Absence of comments cannot be established. |

No formal correction was located. Indexing can lag. V.65 is prior public work, and this report makes no claim of priority.

## Inputs and population

The [analysis plan](PROTOCOL.md) fixed the comparison before computing skin outcomes. [SHA-256 values and URLs](data/v65_audit_results.json) cover both GEO matrices, the full nasal CEL archive, GPL570 annotation and the workbook. [GSE267331](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267331) supplies the original deposited GCRMA log2 expression values. The analysis uses those values to reproduce E4 and reads the 172 raw CEL headers for batch proxies. It does not rerun background correction from intensities. No GSE19182 data enter this question.

| Nasal samples | Drug | Placebo |
|---|---:|---:|
| Baseline | 58 | 31 |
| Standard post-treatment | 57 | 24 |
| Early termination | 1 | 1 |
| Both standard visits | 47 | 19 |
| Baseline without standard post | 11 | 12 |
| Standard post without baseline | 10 | 5 |

The 172 arrays represent 104 deposited subject labels. GEO identifies post-treatment without an exact study day. Assigning it to week 24 reproduces Table I's 66 complete pairs. Pairing uses exact subject and arm, with no duplicated subject-visit keys. The two drug schedules share the first 24 weeks. Only one placebo participant has all three samples. The drug ET has baseline only alongside it. Missingness is greater on placebo. The complete-pair estimates describe observed pairs, with uncertain generalization to every randomized patient.

## Arithmetic and alternative explanations

Let D and P be the means of within-patient week 24 minus baseline changes in drug and placebo. Let B, W and E be the three placebo measurements for the only complete triplet. In a model with a separate intercept for each patient and categorical visit effects by arm, the unique ET coefficient fits E exactly. The fitted standard visits for that patient have midpoint (B + W)/2 and difference P. The fitted week 24 value minus ET therefore equals

    T = (B + W + P)/2 - E
    Reconstructed dFC = D - T
    Paired dFC = D - P

A direct least-squares fit over all 54,675 probes agreed with T within 1.87 × 10⁻¹⁴. Merely including an extra visit does not force a mistake. Taking the difference between the fitted post and baseline coefficients recovers P with either reference level.

| Printed column | Candidate | Matched at absolute error < 0.005 | Maximum error |
|---|---|---:|---:|
| logFC.dupi | D | 197/197 | 0.004984477 |
| logFC.pbo | T | 187/187 | 0.004975609 |
| logFC.pbo | P | 0/187 | 7.298877404 |
| dFC | D minus T | 187/187 | 0.004933273 |
| dFC | D minus P | 0/187 | 7.301887087 |

The primary comparison uses printed dFC. In 47 rows it differs by 0.01 from subtracting the two rounded arms. Both approaches give the same median absolute printed contrast and shrinkage count. The ten rows with missing placebo, dFC and p entries have recoverable paired measurements. None reaches the size threshold. Their omission is unexplained. The [row table](data/probes.tsv) retains all 197 rows, with NA for unavailable comparisons.

**Adversarial checks.** The workbook and article describe a longitudinal comparison. The triplet already has a standard post sample. Last observation carried forward for a missing endpoint would not assign the extra visit weight minus one across the entire group. Substituting ET for baseline or follow-up, setting change to zero for the triplet or for missing follow-ups, dropping the triplet, using the median and using unpaired visit means each matched zero entries. Assigning the same ET array to each other complete placebo pair matched at most 5/187. The blind review found 49 placebo entries outside the range of all individual paired changes, ruling out even a convex reweighting of those changes. A deliberately different ET comparison remains possible, but would require a different description and a rationale for the asymmetric arms. Exact design matrices, visit dates, exclusions, permutation code and sample tracking would resolve the remaining questions.

## Magnitudes and uncertainty

All 187 comparable probes represent 102 gene labels. The selected set enriches large published effects. A probe represents a measured sequence and several probes can describe one gene. Values below are log2 units. Shift means paired minus printed within each row.

| Quantity | Q1 | Median | Q3 |
|---|---:|---:|---:|
| Printed signed dFC | -3.215000 | -0.570000 | 2.090000 |
| Paired signed dFC | -0.838030 | -0.041389 | 0.548489 |
| Signed shift | -1.472272 | 0.245217 | 2.231249 |
| Printed absolute dFC | 1.475000 | 2.530000 | 3.875000 |
| Paired absolute dFC | 0.277286 | 0.634745 | 1.157793 |
| Change in absolute dFC | -3.072232 | -1.765255 | -1.067514 |

**177/187** shrink and 26 change sign. The median magnitude falls 74.91%. A paired two-sided Wilcoxon signed-rank comparison of absolute values gives W = 114, asymptotic p = 1.2061 × 10⁻³¹. Selection and correlated probes invalidate an independent-probe population interpretation. This is a descriptive comparison. Resampling whole patients 2,000 times within arm gives percentile 95% intervals of [0.451566, 1.018624] for the paired median magnitude and [-2.009019, -1.491891] for median change in magnitude with the printed vector fixed. These conditional intervals exclude selection and uncertainty over the one ET measurement.

| Probe | Label | Printed | Paired | 95% paired bootstrap interval | Genome moderated q |
|---|---|---:|---:|---:|---:|
| 206224_at | CST1 | -11.63 | -5.617 | [-7.746, -3.565] | 0.02264 |
| 206994_at | CST4 | -12.92 | -5.618 | [-7.872, -3.385] | 0.03387 |
| 1555778_a_at | POSTN | -10.11 | -3.500 | [-5.031, -2.000] | 0.11363 |
| 205624_at | CPA3 | -3.44 | -0.515 | [-1.682, 0.620] | 0.85392 |
| 210084_x_at | TPSAB1 | -5.22 | -0.972 | [-2.535, 0.484] | 0.71513 |
| 207134_x_at | TPSB2 | -4.39 | -0.814 | [-2.269, 0.580] | 0.76183 |

## Which signals survive?

The [article's Methods](https://www.sciencedirect.com/science/article/pii/S0091674924006067) use absolute dFC at least 1.5 and nominal permutation p below 0.05. The dFC column is already on the log2 scale. The separately printed q.dupi tests change within drug. Applying it to the between-arm difference would answer a different question.

| Test over comparable E4 rows | As printed | Paired | Originally positive and still positive |
|---|---:|---:|---:|
| Article size and nominal p rule | 140/187 | 23/187 | 23/140 (16.43%) |
| Distinct labels meeting that rule | 77/102 | 18/102 | 18/77 |
| Named labels meeting that rule | 27/28 | 14/28 | 14/27 |
| BH on 187 dFC p values, q < 0.05 | 174/187 (93.05%) | 49/187 (26.20%) | 48/174 (27.59%) |

The last line compares displayed dFC.p with fresh two-sided label permutations. All 153 displayed zeros are limited-precision values. Moving every printed p by ±0.0005 within [0,1] still yields 174. Panel BH is descriptive because E4 is selected. Unreported p values preclude computing the paper's original genome-wide BH count. The published and reconstructed p values must be kept distinct. The referee found that testing the ET estimates against a directional paired null nearly reproduces the printed p values. Such a null ignores the extra reference's variability and cannot validate the ET comparison.

**Matched inference under both references.** Holding design and variance estimation fixed, the ET and paired moderated models respectively give 50 and 49 panel BH hits, with 29 in common. Applying genome-wide BH gives 9 and 10 hits within the panel, with only 3 shared. Accounting for ET uncertainty changes the apparent starting count dramatically. These are sensitivity calculations on reconstructed estimates. The ET model depends on a single unreplicated observation whose residual variance must be borrowed from other visits.

For permutation p values we shuffled patient labels of intact changes 10,000 times, retaining 47 and 19 subjects, counting absolute statistics at least as large as observed and adding one to numerator and denominator. Complete-case selection and unavailable randomization strata limit exchangeability. Of all 54,675 probes, 28 satisfy the nominal size and p rule, including one AFFX control. None pass permutation BH across the array (minimum q = 0.121488). The minimum possible p is 1/10,001, too coarse for isolated discoveries. This null result cannot exclude a sparse signature.

The second analysis uses two-sided moderated t tests. The patient model has 64 residual degrees of freedom. Variance multipliers are 1.568869 for drug minus ET-referenced placebo and 0.147816 for drug minus paired placebo. A scaled inverse chi-squared prior estimated by log moments adds 0.529268 degrees of freedom. Residual variances below 0.00001 times the median were floored (3,056 probes). Eight ET discoveries use that floor. The same method is refit for each sensitivity analysis. [All probe estimates](data/genome.tsv.gz) include standard errors, adjusted tests and the paired permutation results.

| Moderated model | Pairs, drug/placebo | Median absolute E4 | E4 BH within 187 | E4 hits after array BH | All array BH | E4 size + nominal t |
|---|---:|---:|---:|---:|---:|---:|
| ET reference | 47/19 plus ET | 2.5342 | 50 | 9 | 490 | 85 |
| Paired | 47/19 | 0.6347 | 49 | 10 | 16 | 23 |
| Baseline covariate | 47/19 | 0.5860 | 47 | 10 | 35 | 11 |
| Scan day | 47/19 | 0.5358 | 23 | 0 | 0 | 18 |
| Baseline and scan day | 47/19 | 0.4580 | 29 | 5 | 14 | 8 |
| Exclude marker-discordant subjects | 46/18 | 0.6612 | 48 | 10 | 22 | 27 |
| Keep own baseline in top half by similarity | 40/19 | 0.6557 | 49 | 7 | 10 | 20 |

All BH columns use q < 0.05. Nine of the 16 paired genome discoveries also meet the size cutoff. The 490 ET model hits are a diagnostic of an unstable reference. There is no evidence that the authors published this count. Scan effects use differences of indicators for 13 days derived from the first ISO timestamp in each raw CEL header. This proxy consumes 12 degrees of freedom and may absorb visit or treatment signal. It is an incomplete measure of laboratory batch. Baseline adjustment adds a probe-specific common slope to the change model. When residual baseline variation was negligible (3,109 probes, 3,225 with scan adjustment), the slope was omitted with the conservative one-degree penalty retained. Individual nasal age, recorded sex, ancestry, site and processing covariates were unavailable in the matrix. No ancestry was inferred.

**Named set.** Count a label if any matching E4 probe passes. All 28 labels occur in the 187 rows. AKR1B10 already falls below the printed size rule. The paired nominal rule retains CDH26, CST1, CST2, CST4, DPYSL3, FETUB, ITLN1, NTRK2, POSTN, PTHLH, SEC14L3, SERPINB10, TFF3 and TNC. After genome-wide moderated BH, **CDH26, CST1, CST2, CST4, FETUB and SERPINB10** qualify. CPA3, TPSAB1 and TPSB2 do not. These are probe-level tests summarized by label. The paper's exact probe aggregation, subtype intersections and enrichment pipeline cannot be reconstructed from these columns alone.

## Specimen and missingness checks

Across arrays, standardize each marker probe and take median scores for XIST and for RPS4Y1, DDX3Y, KDM5D, EIF1AY and UTY. Require opposite signs, leaving three ambiguous arrays. In baseline, post, ET order the triplet has XIST scores -0.700, -0.701, +1.311 and Y scores +0.550, +0.456, -1.179. The two regular visits agree and ET differs. One separate drug pair has opposite calls. Exclusion above removes both subjects without reassigning anyone.

An arm-independent similarity screen standardized 30,105 autosomal probes with SD above 0.15 and removed five leading expression components. Among 66 candidate paired baselines, the triplet's post sample ranked its labeled baseline sixth (cosine 0.181), ET ranked it 55th (-0.108). The median post rank was 5, with just 15/66 nearest matches. This weak identification performance, tissue composition and possible technical variation preclude declaring a donor swap. CEL scan order also cannot establish collection order. Across the two matrices, all 380 full array vectors were distinct.

The independent review's leave-one-pair-out analysis found 19 to 34 E4 probes meeting the paired size rule alone, with 14 always qualifying. Assuming zero change for every baseline without standard follow-up left 12. Neither assumption establishes the unobserved outcomes.

## External comparison in skin

[GSE130588](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130588) is a separate [atopic dermatitis trial](https://pubmed.ncbi.nlm.nih.gov/30194992/) ([NCT01979016](https://clinicaltrials.gov/study/NCT01979016)), with 200 mg weekly, lesional skin, week 16 and the same GPL570 platform. The studies share some investigators and industry affiliations. Different trials and array profiles support separate cohorts, although donor overlap cannot be excluded from public identifiers. Of 208 arrays we used 17 drug and 11 placebo complete lesional pairs. All 187 probe IDs matched directly. No skin-based filter, sign reversal or retraining was applied.

| Nasal predictor | Spearman rho (95% CI) | Rank permutation p | Pearson r | Same sign | Mean absolute error |
|---|---:|---:|---:|---:|---:|
| Printed dFC | 0.14510 [-0.04139, 0.22497] | 0.1934 | 0.09225 | 109/187 | 2.90528 |
| Paired dFC | 0.11728 [-0.08136, 0.22683] | 0.3460 | 0.04160 | 107/187 | 0.89460 |

**Primary external result.** Paired minus printed rho = -0.02783, 95% interval [-0.08691, 0.04024]. The point estimate is slightly worse. There is no clear evidence of a change in rank agreement. Holding both nasal vectors fixed, we resampled entire skin patients within arm 2,000 times. The two-sided p for the difference under 10,000 shuffled skin arm assignments was 0.6792. This tests a no-treatment randomization null, distinct from a general equality-of-correlations test. Absolute error falls, but a zero vector has error 0.37081. Smaller magnitudes alone can improve this comparison. Skin cannot verify nasal endotypes or clinical benefit.

**Positive stress test.** Each of ten placebo week 4 samples in turn served as the sole artificial extra reference. The median absolute skin contrast across 187 probes rose from 0.24484 to between 0.30602 and 0.46863 in all ten runs. With the reference patient held in placebo and the remaining labels shuffled 10,000 times per candidate, the pooled median of these medians rose from 0.18194 to 0.35183. This demonstrates vulnerability to the extra reference in another dataset. It implies no error by the skin investigators.

## Reliability and classification

A deterministic synthetic experiment with 16 and 12 pairs recovered all 20 engineered two-unit effects and called zero of 220 centered null probes. Adding three units to ET alone reduced the fitted placebo effect by three and left the paired signal intact to 8.9 × 10⁻¹⁵. This checks algebra and software, without estimating a false-positive rate. Python ran with optimization and zero AST Assert nodes.

The [referee manifest](referee/locked.sha256) was verified before inclusion. Both independent implementations agree on 197 drug entries, 187 placebo and dFC matches, all 23 paired qualifying rows and the genome-wide moderated counts. All E4 moderated q classifications agree. Maximum q difference is below 0.00016. Separate permutation seeds produced 66 versus 67 nominal paired hits among 187, with identical size-qualified results. Three probes crossed 0.05 in opposite directions across runs (206207_at, 214981_at and 216244_at). All three had absolute dFC below 1.5. The referee also reproduced all drug-only q values within 0.00000005. The primary analyst did not inspect the referee code before completing the main calculations. Only the nasal comparison received this second review.

We assess the molecular discrepancy as **major**, consistent with a major correction under the [ERROR framework](https://error.reviews/faq_general/). The magnitude, selected gene set and interpretation of a reported molecular comparison change materially, exceeding a minor presentation issue. The arithmetic leaves the separate clinical endpoints and original randomized efficacy evidence untouched. A fatal judgment on the whole paper is unwarranted. Clinical outcomes, baseline clusters and response-by-endotype interactions were not re-estimated. Author review should prioritize the placebo coefficient, the null used for dFC.p, ET provenance and any downstream use of the named signature.
