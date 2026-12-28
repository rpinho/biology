# Round 3 Referee Report

**Scope.** I had no tools, so I ran nothing; figures marked † are my hand calculations from rounded JSON values. `scripts/06_final_refereed_analysis.py` is listed in your message but **was not in the text I received**. I therefore judged the clustering, bootstrap and interaction code by its outputs. I also did not see the figures, raw data or `codex_independent_verify.py`.

**Summary.** The substantive Round 2 problems are resolved. The table values are rendered from the JSON, and the unfavourable results are disclosed. The X-ray result survives stricter inference, and the cryo-EM claim is downgraded. One factual error and some wording remain, but none requires new analysis.

## 1. Status of the six conditions

| # | Condition | Status | Basis |
|---|---|---|---|
| 1 | JSON-to-report rendering and checks | **Resolved for tables; checks are thin** | Table 2, 3A and 3B values come from the JSON, and Table 1A from the JSON plus `tag_coverage.json`. See 2.1 and 2.3 for the prose. |
| 2 | Cryo-EM RMSZ tails | **Resolved; wording needs correction** | P90 differences are +0.083 (CI [-0.070, +0.210]) for bonds and +0.120 (CI [-0.100, +0.354]) for angles. See 2.2. |
| 3 | Missing unfavourable results | **Resolved** | The >=3.5 A stratum, PHENIX `DCC_R`, solvent-adjusted `DCC_R` and gap, full OLS `DCC_Rfree`, and primary OLS `atom_incl_bb` all appear and match the JSON. |
| 4 | Two-way clustering and joint interaction | **Resolved on outputs; code not seen** | For cryo-EM seed 42, the difference is still -0.00165, but TOST p rose from 0.0187 to 0.036. That implies about 1.3 times† the variance, as expected from adding control-lab clustering. The interaction (+0.00364, p = 0.026) agrees with the separate slopes. |
| 5 | Median seed and tentative framing | **Resolved** | Seeds 202 and 404 are the true medians, and all five TOSTs are shown. |
| 6 | Section 3 wording and documentation | **Resolved** | Margins, calipers, software matching, lab identifiers, package precedence, `DCC_R` missingness, the 29% share and the UTC time are all addressed. |

I also reproduced† the primary TOST p-values, minimum margins, Holm adjustments, Shapley shares, cohort totals and common-pair identity.

## 2. Corrections required before release

1. **Wrong count in the Executive Summary.** It says "four secondary cryo-EM metrics do not pass equivalence". The JSON and Table 3B show **five of seven**: `atom_incl_all` (p = 0.076), `atom_incl_bb`, `clashscore`, `bonds_RMSZ` and `angles_RMSZ`. The word "four" is hard-coded in `07_render_report.py`.

2. **The tail finding is now overstated.** "Diverges sharply" and "substantially worse" do not fit intervals that cross zero.
   - Suggested wording: "P90 point estimates are 17-18% higher, but the intervals include zero, so a worse upper tail is neither established nor excluded."
   - Give the CIs in the Executive Summary as well.
   - The only tail CI that clearly excludes zero is the favourable `atom_incl_bb` P10 (+0.046, CI [+0.021, +0.068]). Say so for balance.

3. **The script's checks are narrower than its success message.** It asserts only the common-pair identity and the absence of em dashes, yet prints "ALL ASSERTIONS PASSED".
   - Several numbers and all pass/fail wording are still typed by hand.
   - Derive the equivalence count from `tost_equiv_05`, and assert the other hard-coded claims.
   - Run the checks before writing `REPORT.md`, so a failed run cannot leave a bad file.

4. **State how fragile the cryo-EM result is.** Add to the "tentative" list that seed 303 fails TOST (p = 0.054), and that **no seed passes a Bonferroni threshold of 0.025** for two primary endpoints. The X-ray result passes easily.

## 3. Minor points

- **PHENIX `DCC_R`:** say explicitly that it does not meet +/-0.005 equivalence (TOST p ≈ 0.053†).
- **Resolution strata:** the text implies that only the low stratum lacks `Q_score` equivalence. None of the three passes alone (p ≈ 0.095, 0.074 and 0.42†).
- **Lab identifiers:** surname collisions are not reliably "conservative". One lab split across different final authors or spellings would make SEs too small. State both risks.
- **Two-way clustering:** it does not cover a lab that is treated in one pair and a control in another. At least 735† labs contribute to both arms of the X-ray cohort. Positive lab effects would probably make the current SEs conservative, so a limitation sentence is enough.
- **Tail bootstrap:** it resamples treated labs only, so its CIs may be too narrow. This is disclosed, but add the consequence.
- **"Align with matched estimates":** the JSON has no matched estimates for `pdb_rfree` or `b_iso_mean`. Remove or reword.
- **JSON field:** `n_is = 1068` in `xray_dcc_rfree_year_trend` is the sum of the centred interaction column†, not an entry count. The report does not use it, but relabel it.

## 4. Assessment

- **X-ray:** the `DCC_Rfree` conclusion is well supported within its stated scope. The matched difference is +0.00162, with a minimum passing margin of 0.00322. The small `DCC_R` penalty is properly disclosed.
- **Cryo-EM:** the evidence supports only nominal, tentative equivalence in mean `Q_score`, as the report now says.
- **Local model bias:** this remains untested, and the report says so clearly.

Acceptance is for the analysis and its scoped conclusions. The four corrections in Section 2 should be made before release, but they are text and script edits that do not need another review round. Because I did not receive `06_final_refereed_analysis.py`, this report should not be cited as a code review of it.

VERDICT: ACCEPT