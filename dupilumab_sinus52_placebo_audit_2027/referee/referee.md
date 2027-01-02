# Independent computational review of Table E4

## Verdict

The stated contrast is the dupilumab mean paired week 24 change minus the placebo mean paired week 24 change, on the log2 expression scale. The published dupilumab estimates agree. Every available placebo estimate instead agrees with a fitted post-treatment minus early-termination coefficient. With only one early-termination observation in the paired placebo subset, that coefficient depends heavily on a single array. This mismatch substantially inflates the apparent breadth of the comparison. Several strong between-arm signals remain.

This is an independent computation by a second AI agent on the same public data. It provides no independent cohort or human review. I used a fresh main checkout at 975762301d8efe9fd151545365f205bd9e7d12bc, examined no earlier analysis, and wrote the scripts here from scratch. The sources were [the paper](https://doi.org/10.1016/j.jaci.2024.05.030), especially the differential fold change methods and Table I, [the full text](https://www.sioechcf.it/wp-content/uploads/2025/05/Nasal-brushing-molecular-endotyping.pdf), [GEO GSE267331](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267331) and [Table E4](https://ars.els-cdn.com/content/image/1-s2.0-S0091674924006067-mmc5.xlsx).

## Design and reconstruction

The processed matrix contains 54,675 probe sets and 172 arrays. There are 58 dupilumab and 31 placebo baselines, 57 and 24 post-treatment arrays, and one early termination per arm. Matching both standard visits by subject yields 47 and 19 pairs, exactly the 66 in the paper. There are 11 and 12 baseline records without a standard follow-up, plus 10 and 5 post-treatment records without a baseline. Only the placebo early termination is from a participant with both standard visits. I treat GEO post-treatment as week 24 per the study design. The public data do not resolve visit timing more precisely.

For each probe let D and P be the arm-specific means of within-person changes. Among the 19 placebo pairs let B, A and E denote baseline, standard post and early termination for the participant with three samples. The published placebo column agrees with

    T = (B + A + P)/2 - E.

In an additive subject fixed-effect model with a categorical visit, the early-termination observation is fitted exactly because it is the sole observation at that level. The fitted standard visits for that subject have midpoint (B + A)/2 and difference P. Thus the fitted post minus early termination coefficient equals T. Subtracting the fitted pre minus early termination coefficient recovers P. The script verifies both equalities across all probes by limma. This is consistent with extracting a coefficient relative to a different reference level. The original code and cause are unknown.

Using absolute error below 0.005 at two printed decimals, D matches 197/197 and T matches 187/187. D minus T matches all 187 reported dFC values. The respective maximum errors are 0.0049845, 0.0049757 and 0.0049333 or less. Limma on the 47 changes, with empirical Bayes moderation and Benjamini-Hochberg (BH) across all probes, reproduces all 197 q.dupi entries within 0.00000005. Neither P nor D minus P matches any available entry in its corresponding column. Reversing P, using all available post and baseline samples, or using mean post alone also yields zero placebo matches. Raw A minus E matches one row, B minus E three, and the midpoint minus E two. Forty-nine reported placebo changes are outside the range of individual standard placebo changes even allowing rounding.

Ten rows have NA for all three placebo-related fields. All have complete underlying paired expression, q.dupi below .05, absolute D below 1 and absolute D minus P at most 1.080. All their gene labels occur on other rows. Missing and shown rows overlap in ranks of placebo coefficient significance, magnitude and mean expression. The reason for the omissions remains unresolved. No missing row meets the stated magnitude cutoff. I did not count NA as zero.

## Consequences

I used the literal absolute dFC threshold of 1.5 and nominal P below .05. I permuted labels of 66 intact pairs 10,000 times at fixed group sizes with seed 20270101. This uses the exact paired contrast per shuffle via matrix multiplication. I used two-sided absolute tails, included ties and added one to numerator and denominator. The resulting reference test assumes exchangeability among observed pairs. Randomization strata and differential follow-up can limit that interpretation.

| Statistic | E4 as displayed | Paired reanalysis within E4 |
| --- | ---: | ---: |
| Available rows | 187 | 197 |
| Nominal P below .05 | 174 | 70 (67 of the original 187) |
| Both criteria | 140 | 23 |
| Negative / positive qualifying rows | 74 / 66 | 20 / 3 |
| Distinct qualifying gene labels | 77 | 18 |
| Paper's 28 labels with a qualifying probe | 27 | 14 |

All 23 are among the original 140. Magnitude alone gives the same 140 and 23. All 23 also meet absolute D at least 1 and q.dupi below .05, compared with 63 of the 140. Across the 187 comparable rows, 177 decrease in absolute magnitude, the median drops from 2.53 to 0.635, and 26 change sign. CST1 illustrates the difference. D is -4.389, P is +1.228 and T is +7.238, giving -5.617 in place of -11.63.

The 14 remaining labels from the paper's list are CDH26, CST1, CST2, CST4, DPYSL3, FETUB, ITLN1, NTRK2, POSTN, PTHLH, SEC14L3, SERPINB10, TFF3 and TNC. AKR1B10 already falls short in the displayed table at 1.05. These are any-probe intersections. The published procedure for combining multiple probes or deriving the overlap cannot be inferred solely from E4.

As a diagnostic, comparing D minus T to a directional tail of the ordinary shuffled paired contrasts agrees on the .05 classification of all 187, with mean absolute P difference .00123 and maximum .0287. This mismatched reference distribution is unsuitable for inference on T. It suggests a possible explanation for the 153 printed zeros, but does not identify the original permutation code, precision, tail or seed. The 23 retained probes do not hinge on this diagnostic.

## Multiplicity and robustness

* Across all probes, 28 pass both nominal criteria, including one AFFX control. Five are outside E4. The largest permutation P among the 28 is .0135. No probe passes genome-wide BH using these discrete permutation P values. The minimum q is .105 and the P floor is 1/10001. Greater permutation depth could change this.
* A separate moderated limma comparison of paired changes with BH over 54,675 probes gives 16 q below .05, 10 within E4. Nine probes also meet the magnitude cutoff, all in E4, representing CDH26, CST1, CST2, CST4, FETUB, PXDN and SERPINB10. Removing 62 AFFX probes from the adjustment family retains nine. BH restricted to E4 on permutation P yields 22 large hits and is descriptive given selection.
* Welch tests at nominal .05 plus the magnitude rule give the same 23 E4 hits. Regressing post on arm and baseline expression using a common slope per probe yields 11 E4 hits with the same nominal and magnitude thresholds. This adjusts for baseline with a different estimand. Applying log2(1.5) as an alternative cutoff yields 67 corrected E4 hits versus 174 displayed.
* Omitting the participant with the extra placebo visit leaves all 23 over the magnitude threshold and adds four E4 probes. Leaving each pair out in turn gives 19 to 34 above threshold, with 14 always above. Assuming zero change for every baseline lacking a standard post gives 12 above threshold. This last scenario is only a stress test. It cannot resolve informative missingness.

The scope is the molecular comparison among observed pairs. A full clinical efficacy analysis, original endotyping pipeline, pathway analyses, prediction analyses and adjudication of technical or biological causes are outside this reconstruction.

## Reproduction

Run `sh run.sh` in this directory with Python 3, R, curl and shasum. Set INPUT to choose a cache directory. The script retrieves and verifies the two primary numerical inputs and installs limma locally if needed. The run used R 4.6.2, limma 3.66.0 and statmod 1.5.3. Limma offsets zero variances for some array probes. Session details and warnings appear in results.txt. The file comparison.tsv contains rowwise results, diagnostics.tsv contains sensitivity results, and all_large.tsv includes every probe at or above the corrected magnitude threshold. Use `shasum -a 256 -c locked.sha256` to check the saved files before rerunning. Hardware and software changes can affect the regenerated log and numerical precision.
