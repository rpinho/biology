#!/usr/bin/env python3
"""
Programmatically render REPORT.md statistics from data/final_refereed_results.json
and data/tag_coverage.json (some static census labels remain literals).
Asserts 0 em dashes in REPORT.md and scripts/06_final_refereed_analysis.py,
and verifies key qualitative claims against JSON before writing.
"""
import json
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES_PATH = f"{BASE}/data/final_refereed_results.json"
COV_PATH = f"{BASE}/data/tag_coverage.json"
REPORT_PATH = f"{BASE}/REPORT.md"


def fmt_p(p):
    if p is None:
        return "N/A"
    if p < 1e-3:
        return f"{p:.2e}"
    return f"{p:.3f}"


def fmt_ci(ci, d=5):
    return f"[{ci[0]:+.{d}f}, {ci[1]:+.{d}f}]"


def fmt_tail(t, d=4):
    lbl = f"P{t['pct']}"
    return f"{lbl} `{t['diff']:+.{d}f}` (`{t['val_is']:.{d}f}` vs `{t['val_exp']:.{d}f}`; CI `[{t['ci95_boot'][0]:+.{d}f}, {t['ci95_boot'][1]:+.{d}f}]`)"


def main():
    with open(RES_PATH, "r", encoding="utf-8") as f:
        r = json.load(f)
    with open(COV_PATH, "r", encoding="utf-8") as f:
        cov = json.load(f)

    aud = r["misclassification_and_exclusions"]
    cb = r["census_breakdown"]
    ann = r["annual_adoption"]
    sh = r["shapley"]
    xols = r["xray_ols_cr1"]
    eols = r["em_ols_cr1"]
    xm = r["xray_matched_2way"]
    em = r["em_matched_2way"]
    af = r["alphafold_only"]
    sens = r["sensitivities"]

    # Sanity assertion: common-pair arithmetic identity
    cp = xm["common_dcc_pairs"]
    assert abs((cp["dcc_rfree"]["paired_mean_diff"] - cp["dcc_r"]["paired_mean_diff"]) - cp["dcc_gap"]["paired_mean_diff"]) < 1e-4

    # Coverage totals
    xr_tot_tag = sum(ann["xray"][str(y)]["tagged"] for y in range(2022, 2027))
    xr_tot_all = sum(cov["X-RAY DIFFRACTION"][str(y)] for y in range(2022, 2027))
    xr_tot_ish = sum(ann["xray"][str(y)]["is_or_hybrid"] for y in range(2022, 2027))
    em_tot_tag = sum(ann["em"][str(y)]["tagged"] for y in range(2022, 2027))
    em_tot_all = sum(cov["ELECTRON MICROSCOPY"][str(y)] for y in range(2022, 2027))
    em_tot_ish = sum(ann["em"][str(y)]["is_or_hybrid"] for y in range(2022, 2027))

    # Build annual coverage rows
    cov_rows = []
    for y in [2022, 2023, 2024, 2025, 2026]:
        ys = str(y)
        xt, xa, xih = ann["xray"][ys]["tagged"], cov["X-RAY DIFFRACTION"][ys], ann["xray"][ys]["is_or_hybrid"]
        et, ea, eih = ann["em"][ys]["tagged"], cov["ELECTRON MICROSCOPY"][ys], ann["em"][ys]["is_or_hybrid"]
        y_lbl = f"{y} (lagged)" if y == 2026 else str(y)
        em_note = "*" if y == 2022 else ""
        cov_rows.append(
            f"| {y_lbl} | {xt:,} / {xa:,} ({100*xt/xa:.1f}%) | {ann['xray'][ys]['pct']:.1f}% ({xih:,} / {xt:,}) | "
            f"{et:,} / {ea:,} ({100*et/ea:.1f}%) | {ann['em'][ys]['pct']:.1f}% ({eih:,} / {et:,}){em_note} |"
        )

    # Software shares
    xsw_is = r["xray_sw_shares"]["pure_in_silico"]
    xsw_ex = r["xray_sw_shares"]["pure_experimental"]
    esw_is = r["em_sw_shares"]["pure_in_silico"]
    esw_ex = r["em_sw_shares"]["pure_experimental"]

    # Build Table 3A rows
    xr_meta = [
        ("dcc_rfree", "**`DCC_Rfree` (Primary)**", 5, 4),
        ("dcc_r", "`DCC_R` (Secondary)", 5, 4),
        ("dcc_gap", "`DCC_gap` (Secondary)", 5, 4),
        ("fo_fc_corr", "`Fo_Fc_corr` (Secondary)", 5, 4),
        ("rsrz_outliers", "`RSRZ_outliers` (Sec., pp)", 3, 2),
        ("rfree_discrepancy", "`rfree_discrepancy` (Sec.)", 5, 4),
        ("clashscore", "`clashscore` (Secondary)", 3, 2),
        ("rama_outliers", "`rama_outliers` (Sec., %)", 4, 2),
        ("rotamer_outliers", "`rotamer_outliers` (Sec., %)", 3, 2),
        ("bonds_rmsz", "`bonds_RMSZ` (Secondary)", 4, 3),
        ("angles_rmsz", "`angles_RMSZ` (Secondary)", 4, 3),
    ]
    t3a_rows = []
    for k, lbl, d, td in xr_meta:
        v = xm["metrics"][k]
        hp = "Primary" if k == "dcc_rfree" else fmt_p(v["p_holm"])
        t3a_rows.append(
            f"| {lbl} | {v['n_pairs']:,} ({v['n_treated_labs']:,}/{v['n_control_labs']:,}) | "
            f"`{v['paired_mean_diff']:+.{d}f}` | `{fmt_ci(v['ci95_2way'], d)}` | `{fmt_p(v['p_2way'])}` | `{hp}` | "
            f"{fmt_tail(v['tail'], td)} | `{v['tost_delta']}` | `{fmt_p(v['tost_p_2way'])}` | `{v['min_passing_margin_05']:.{d}f}` |"
        )
    # Add AlphaFold-only row to Table 3A
    vaf_x = af["xray_matched_dcc_rfree"]
    t3a_rows.insert(
        1,
        f"| `DCC_Rfree` (AF-only sens.) | {vaf_x['n_pairs']:,} ({vaf_x['n_treated_labs']:,}/{vaf_x['n_control_labs']:,}) | "
        f"`{vaf_x['paired_mean_diff']:+.5f}` | `{fmt_ci(vaf_x['ci95_2way'], 5)}` | `{fmt_p(vaf_x['p_2way'])}` | `Sens.` | "
        f"{fmt_tail(vaf_x['tail'], 4)} | `{vaf_x['tost_delta']}` | `{fmt_p(vaf_x['tost_p_2way'])}` | `{vaf_x['min_passing_margin_05']:.5f}` |"
    )

    # Build Table 3B rows
    em_meta = [
        ("q_score", "**`Q_score` (Primary)**", 5, 4),
        ("atom_incl_all", "`atom_incl_all` (Secondary)", 5, 4),
        ("atom_incl_bb", "`atom_incl_bb` (Secondary)", 5, 4),
        ("clashscore", "`clashscore` (Secondary)", 3, 2),
        ("rama_outliers", "`rama_outliers` (Sec., %)", 4, 2),
        ("rotamer_outliers", "`rotamer_outliers` (Sec., %)", 3, 2),
        ("bonds_rmsz", "`bonds_RMSZ` (Secondary)", 4, 3),
        ("angles_rmsz", "`angles_RMSZ` (Secondary)", 4, 3),
    ]
    t3b_rows = []
    for k, lbl, d, td in em_meta:
        v = em["metrics"][k]
        hp = "Primary" if k == "q_score" else fmt_p(v["p_holm"])
        t3b_rows.append(
            f"| {lbl} | {v['n_pairs']:,} ({v['n_treated_labs']:,}/{v['n_control_labs']:,}) | "
            f"`{v['paired_mean_diff']:+.{d}f}` | `{fmt_ci(v['ci95_2way'], d)}` | `{fmt_p(v['p_2way'])}` | `{hp}` | "
            f"{fmt_tail(v['tail'], td)} | `{v['tost_delta']}` | `{fmt_p(v['tost_p_2way'])}` | `{v['min_passing_margin_05']:.{d}f}` |"
        )
    vaf_e = af["em_matched_q_score"]
    t3b_rows.insert(
        1,
        f"| `Q_score` (AF-only sens.) | {vaf_e['n_pairs']:,} ({vaf_e['n_treated_labs']:,}/{vaf_e['n_control_labs']:,}) | "
        f"`{vaf_e['paired_mean_diff']:+.5f}` | `{fmt_ci(vaf_e['ci95_2way'], 5)}` | `{fmt_p(vaf_e['p_2way'])}` | `Sens.` | "
        f"{fmt_tail(vaf_e['tail'], 4)} | `{vaf_e['tost_delta']}` | `{fmt_p(vaf_e['tost_p_2way'])}` | `{vaf_e['min_passing_margin_05']:.5f}` |"
    )

    xr_seeds_str = ", ".join(f"seed {s['seed']}: `{s['diff']:+.5f}` (TOST `p={fmt_p(s['tost_p'])}`)" for s in xm["seed_runs"])
    em_seeds_str = ", ".join(f"seed {s['seed']}: `{s['diff']:+.5f}` (TOST `p={fmt_p(s['tost_p'])}`)" for s in em["seed_runs"])

    xr_rf = xm["metrics"]["dcc_rfree"]
    em_qs = em["metrics"]["q_score"]
    xr_ao = af["xray_other_minus_alphafold_dcc_rfree"]
    em_ao = af["em_other_minus_alphafold_q_score"]
    em_hyb = sens["em_hybrid_vs_exp"]["q_score"]
    xr_hyb = sens["xray_hybrid_vs_exp"]["dcc_rfree"]
    em_pool = sens["em_pooled_is_plus_hybrid"]["q_score"]
    sw_sep = sens["xray_by_software_separate_slopes"]
    jpr = sens["phenix_minus_refmac_joint_cr1"]
    em_low = sens["em_resolution_strata"]["low_ge_3.5A"]
    em_med = sens["em_resolution_strata"]["med_3.0_3.5A"]
    em_hi = sens["em_resolution_strata"]["high_lt_3.0A"]
    em_2024 = sens["em_by_year_q_score"]["2024"]

    # Dynamic counts from JSON
    em_sec_keys = [k for k in em["metrics"] if k != "q_score"]
    em_sec_fail = sum(1 for k in em_sec_keys if not em["metrics"][k]["tost_equiv_05"])
    em_seeds_bonf_pass = sum(1 for s in em["seed_runs"] if s["tost_p"] < 0.025)
    em_seeds_fail_05 = [s for s in em["seed_runs"] if s["tost_p"] >= 0.05]
    af_pct = 100.0 * cb["pure_is_sources_top6"]["AlphaFold"] / sum(cb["by_method_cat"]["pure_in_silico"].values())
    xr_ctrl_pdb_pct = 100.0 * aud["xray_ctrl_sole_pdb_source"] / cb["xray_primary_exp"]
    em_ctrl_pdb_pct = 100.0 * aud["em_ctrl_sole_pdb_source"] / cb["em_primary_exp"]
    em_b_tail = em["metrics"]["bonds_rmsz"]["tail"]
    em_a_tail = em["metrics"]["angles_rmsz"]["tail"]
    em_bb_tail = em["metrics"]["atom_incl_bb"]["tail"]

    md = f"""# Global wwPDB Validation Metrics of In-Silico-Seeded vs. Experimental-Template-Seeded Structures: A 2022-2026 Audit of 43,501 Released RCSB PDB Depositions

**Data Source:** Live Worldwide Protein Data Bank (RCSB PDB Search v2 + Data GraphQL API), snapshot of all released 2022-2026 depositions declaring `pdbx_initial_refinement_model` (retrieved `2026-12-28T00:53:55Z` UTC; latest entry release date `{cb['latest_release_date']}`)  
**Archived Data:** `data/rcsb_census_2022_2026.jsonl` (`{cb['total']:,}` unique PDB IDs; SHA256 `fa05738536b6a0821269a6701c1fd879cbcf05385e460c95ab654809a9d446b9`), `data/rcsb_cluster_meta.jsonl`, `data/tag_coverage.json`, `data/final_refereed_results.json`  
**Scripts:** `scripts/01_fetch_rcsb_census.py`, `scripts/01b_fetch_cluster_metadata.py`, `scripts/01c_fetch_tag_coverage.py`, `scripts/06_final_refereed_analysis.py`, `scripts/07_render_report.py`, `scripts/05_make_figures.py`; Round 1 zero-shared-code check `referee/codex_independent_verify.py` (covers raw JSONL SHA256, census counts, and unclustered HC1 OLS point estimates; no lab-clustered inference, matching, or TOST)

---

## Executive Summary

We audited **{cb['total']:,}** released 2022-2026 RCSB PDB depositions declaring an initial refinement model (`36,905` X-ray crystallography, `6,545` cryo-EM, `51` multi-method excluded from primary models) to compare **average global wwPDB validation metrics** between pure in-silico-seeded protein structures (`{af_pct:.1f}%` sole-source AlphaFold) and experimental-template-seeded structures. OLS models use lab-clustered CR1 standard errors; 1:1 matched estimates and TOST equivalence tests use **two-way lab-clustered (Cameron-Gelbach-Miller)** standard errors accounting for shared labs in both treated and control arms.

**Scoped headline finding (two primary global endpoints; does *not* test local model bias):**

1. **Primary Endpoint 1 (X-ray `DCC_Rfree`, post-hoc equivalence margin `+/-0.005`):**
   - Naive unadjusted difference is `{sh['xray_dcc_rfree']['naive']:+.5f}`, attenuated by **{sh['xray_dcc_rfree']['total_pct_of_naive']}%** in full lab-clustered OLS (`{xols['dcc_rfree']['full']['beta']:+.5f}`, 95% CI `{fmt_ci([xols['dcc_rfree']['full']['ci95_lo'], xols['dcc_rfree']['full']['ci95_hi']])}`, `p = {fmt_p(xols['dcc_rfree']['full']['p'])}`, `n = {xols['dcc_rfree']['full']['n']:,}`). Adding crystal solvent content reduces the OLS estimate to `{xols['dcc_rfree']['full_plus_solvent']['beta']:+.5f}` (`p = {fmt_p(xols['dcc_rfree']['full_plus_solvent']['p'])}`, `n = {xols['dcc_rfree']['full_plus_solvent']['n']:,}`), although working-set `DCC_R` remains `{xols['dcc_r']['full_plus_solvent']['beta']:+.5f}` (`p = {fmt_p(xols['dcc_r']['full_plus_solvent']['p'])}`) and `DCC_gap` is `{xols['dcc_gap']['full_plus_solvent']['beta']:+.5f}` (`p = {fmt_p(xols['dcc_gap']['full_plus_solvent']['p'])}`).
   - Across `{xr_rf['n_pairs']:,}` 1:1 caliper-matched pairs (median of 5 random seeds, seed `{xm['median_seed']}`; exact deposit year and refinement software, `|dRes| <= 0.05 A`, `|dLog10(MW)| <= 0.15`), the two-way lab-clustered difference is **`{xr_rf['paired_mean_diff']:+.5f}`** (95% CI `{fmt_ci(xr_rf['ci95_2way'])}`, `p = {fmt_p(xr_rf['p_2way'])}`), meeting TOST equivalence within `+/-0.005` (**`p = {fmt_p(xr_rf['tost_p_2way'])}`**, minimum passing margin `+/-{xr_rf['min_passing_margin_05']:.5f}`).
   - Restricting to **sole-source AlphaFold** (`n = {vaf_x['n_pairs']:,}` pairs) yields **`{vaf_x['paired_mean_diff']:+.5f}`** (95% CI `{fmt_ci(vaf_x['ci95_2way'])}`, `p = {fmt_p(vaf_x['p_2way'])}`, TOST **`p = {fmt_p(vaf_x['tost_p_2way'])}`**, minimum passing margin `+/-{vaf_x['min_passing_margin_05']:.5f}`).
   - **Secondary X-ray caveat:** Working-set `DCC_R` is modestly higher in matched pure in-silico entries (`{xm['metrics']['dcc_r']['paired_mean_diff']:+.5f}`, `p = {fmt_p(xm['metrics']['dcc_r']['p_2way'])}`, `p_holm = {fmt_p(xm['metrics']['dcc_r']['p_holm'])}`). On `{cp['dcc_rfree']['n_pairs']:,}` common complete pairs, `d(DCC_Rfree) = {cp['dcc_rfree']['paired_mean_diff']:+.5f}` minus `d(DCC_R) = {cp['dcc_r']['paired_mean_diff']:+.5f}` equals `d(DCC_gap) = {cp['dcc_gap']['paired_mean_diff']:+.5f}` (`p_holm = {fmt_p(xm['metrics']['dcc_gap']['p_holm'])}`). Because `DCC_R` worsens more than `DCC_Rfree`, the narrower gap is *not* evidence of superior refinement.
2. **Primary Endpoint 2 (Cryo-EM `Q_score`, 2023-2026, post-hoc equivalence margin `+/-0.010`): tentative equivalence only:**
   - Naive unadjusted difference (`{sh['em_q_score']['naive']:+.5f}`) attenuates by **{sh['em_q_score']['total_pct_of_naive']}%** in full lab-clustered OLS including `em_software` (`{eols['q_score']['full']['beta']:+.5f}`, 95% CI `{fmt_ci([eols['q_score']['full']['ci95_lo'], eols['q_score']['full']['ci95_hi']])}`, `p = {fmt_p(eols['q_score']['full']['p'])}`).
   - Across `{em_qs['n_pairs']:,}` 1:1 matched pairs (median seed `{em['median_seed']}`; exact year, `|dRes| <= 0.10 A`, `|dLog10(MW)| <= 0.20`, *not* matched on EM software), the two-way lab-clustered difference is **`{em_qs['paired_mean_diff']:+.5f}`** (95% CI `{fmt_ci(em_qs['ci95_2way'])}`, `p = {fmt_p(em_qs['p_2way'])}`, TOST `p = {fmt_p(em_qs['tost_p_2way'])}`, minimum passing margin `+/-{em_qs['min_passing_margin_05']:.5f}`).
   - **Why cryo-EM equivalence is tentative:** (a) the AlphaFold-only matched subset (`n = {vaf_e['n_pairs']:,}` pairs) fails TOST at `+/-0.010` (`{vaf_e['paired_mean_diff']:+.5f}`, TOST `p = {fmt_p(vaf_e['tost_p_2way'])}`, min margin `+/-{vaf_e['min_passing_margin_05']:.5f}`); (b) seed `{em_seeds_fail_05[0]['seed']}` fails TOST at `0.05` (`p = {fmt_p(em_seeds_fail_05[0]['tost_p'])}`), and `{em_seeds_bonf_pass}` of 5 seeds pass a Bonferroni threshold of `0.025` for two primary endpoints (whereas X-ray passes easily across all 5 seeds); (c) the 2024 yearly OLS estimate (`{em_2024['beta']:+.5f}`, `p = {fmt_p(em_2024['p'])}`) lies outside `+/-0.010`; (d) `{em_sec_fail}` of `{len(em_sec_keys)}` secondary cryo-EM metrics do not pass equivalence, and cryo-EM upper-tail geometry P90 point estimates are 17-18% higher (`bonds_RMSZ` `{em_b_tail['diff']:+.3f}`, 95% CI `{fmt_ci(em_b_tail['ci95_boot'], 3)}`; `angles_RMSZ` `{em_a_tail['diff']:+.3f}`, 95% CI `{fmt_ci(em_a_tail['ci95_boot'], 3)}`), though wide bootstrap intervals cross zero so a worse upper tail is neither established nor excluded (for balance, the only cryo-EM tail CI excluding zero is favorable `atom_incl_bb` P10 `{em_bb_tail['diff']:+.4f}`, CI `{fmt_ci(em_bb_tail['ci95_boot'], 4)}`); and (e) tagged cryo-EM entries cover only `{100*em_tot_tag/em_tot_all:.1f}%` of released cryo-EM depositions.
3. **Key exploratory subgroup associations:**
   - **Cryo-EM hybrid (`in silico + experimental`) entries (`n = {em_hyb['n_is']}` vs `{em_hyb['n_exp']}`):** `{em_hyb['beta']:+.5f}` lower adjusted `Q_score` (95% CI `{fmt_ci([em_hyb['ci95_lo'], em_hyb['ci95_hi']])}`, `p = {fmt_p(em_hyb['p'])}`). Pooling pure in-silico and hybrid cryo-EM entries gives `{em_pool['beta']:+.5f}` (`p = {fmt_p(em_pool['p'])}`).
   - **Non-AlphaFold `"Other"` in-silico X-ray entries (`n = {xr_ao['n_is']}` vs `{xr_ao['n_exp']}` sole-source AlphaFold):** `{xr_ao['beta']:+.5f}` higher adjusted `DCC_Rfree` (95% CI `{fmt_ci([xr_ao['ci95_lo'], xr_ao['ci95_hi']])}`, `p = {fmt_p(xr_ao['p'])}`).

![Adoption and Covariate Attenuation](figures/fig1_adoption_and_confounding_v4.png)

---

## 1. Sampling Frame, Tag Coverage & Data Hygiene

This study analyzes a snapshot of **released** RCSB PDB entries deposited `2022-01-01` to `2026-12-31` carrying `pdbx_initial_refinement_model.type` equal to `"in silico model"` or `"experimental model"` (retrieved `2026-12-28T00:53:55Z` UTC; latest release `{cb['latest_release_date']}`). Deposition counts for `2025` and especially `2026` are right-censored by PDB hold periods.

### Table 1A. Tag Coverage vs. All Released RCSB PDB Entries (2022-2026)

| Deposit Year | X-Ray Tagged / All Released (% Coverage) | X-Ray In-Silico + Hybrid Share (of Tagged) | Cryo-EM Tagged / All Released (% Coverage) | Cryo-EM In-Silico + Hybrid Share (of Tagged) |
|---|---:|---:|---:|---:|
{chr(10).join(cov_rows)}
| **Total** | **{xr_tot_tag:,} / {xr_tot_all:,} ({100*xr_tot_tag/xr_tot_all:.1f}%)** | **{100*xr_tot_ish/xr_tot_tag:.1f}% ({xr_tot_ish:,} / {xr_tot_tag:,})** | **{em_tot_tag:,} / {em_tot_all:,} ({100*em_tot_tag/em_tot_all:.1f}%)** | **{100*em_tot_ish/em_tot_tag:.1f}% ({em_tot_ish:,} / {em_tot_tag:,})** |

*Note: Cryo-EM 2022 recorded only `n = 3` in-silico tags (`0.3%`) and is excluded from primary cryo-EM models; a 2023-2026 X-ray sensitivity is reported in Section 4.*

### Cohort Bookkeeping, Exclusions & Misclassification Audit

- **Arm definitions:** Arms are defined by declared `pdbx_initial_refinement_model.type` (`pure_in_silico`: `"in silico model"` without `"experimental model"`, `n = 6,329`; `pure_experimental`: `"experimental model"` without `"in silico model"`, `n = 36,590`; `hybrid`: both types, `n = 582`). Across the 43,501 snapshot entries, `{aud['records_with_additional_model_type']}` records also carry an additional `"other"` or `"integrative model"` type (`{aud['pure_is_with_extra_type']}` in `pure_in_silico`).
- **Source composition:** Among `{sum(cb['by_method_cat']['pure_in_silico'].values()):,}` `pure_in_silico` entries, sole-source `AlphaFold` accounts for `{cb['pure_is_sources_top6']['AlphaFold']:,}` (`{af_pct:.1f}%`), `Other` `{cb['pure_is_sources_top6']['Other']:,}` (`{100*cb['pure_is_sources_top6']['Other']/sum(cb['by_method_cat']['pure_in_silico'].values()):.1f}%`), `SwissModel` `{cb['pure_is_sources_top6']['SwissModel']:,}`, `RoseTTAFold` `{cb['pure_is_sources_top6']['RoseTTAFold']:,}`, and `unknown` `{cb['pure_is_sources_top6']['unknown']:,}`. Among primary controls, `{aud['xray_ctrl_sole_pdb_source']:,}/{cb['xray_primary_exp']:,}` (`{100*aud['xray_ctrl_sole_pdb_source']/cb['xray_primary_exp']:.1f}%`) X-ray (`25,417` listing `PDB` on every model row plus `5` with an additional unnamed model row) and `{aud['em_ctrl_sole_pdb_source']:,}/{cb['em_primary_exp']:,}` (`{100*aud['em_ctrl_sole_pdb_source']/cb['em_primary_exp']:.1f}%`) cryo-EM controls list `PDB` as sole non-missing source (the remainder list `Other`, `unknown`, or mixed experimental sources).
- **Misclassification audit:** Only `{aud['exp_with_af_source']}` of `36,590` (`0.036%`) `pure_experimental` entries carry an AlphaFold-family `source_name`, and `{aud['exp_with_af_software']}` list AlphaFold/ColabFold/RoseTTAFold in `software.name`.
- **Primary cohort filters:** Single-method, non-group (`pdbx_deposit_group` absent; excludes `{aud['xray_group_dep_exp_excluded']:,}` X-ray experimental controls and `{aud['xray_group_dep_is_excluded']}` in-silico), `protein_entities >= 1` and `na_entities == 0`, capped at `<= 6.0 A` (X-ray; excludes `{aud['xray_over_6A_excluded']}` entries `> 6.0 A` and `{aud['xray_zero_protein_excluded']}` zero-protein entries) and `<= 8.0 A` (cryo-EM 2023-2026):
  - **Primary X-ray:** `n = {cb['xray_primary_n']:,}` (`{cb['xray_primary_is']:,}` in-silico, `{cb['xray_primary_exp']:,}` experimental); resolution median `{cb['xray_res_median_is']:.2f} A` vs `{cb['xray_res_median_exp']:.2f} A` (mean `{cb['xray_res_mean_is']:.3f} A` vs `{cb['xray_res_mean_exp']:.3f} A`).
  - **Primary Cryo-EM (2023-2026):** `n = {cb['em_primary_n']:,}` (`{cb['em_primary_is']:,}` in-silico, `{cb['em_primary_exp']:,}` experimental); resolution median `{cb['em_res_median_is']:.2f} A` vs `{cb['em_res_median_exp']:.2f} A` (mean `{cb['em_res_mean_is']:.3f} A` vs `{cb['em_res_mean_exp']:.3f} A`).
- **Data-handling conventions:** Lab clusters (`lab_cluster`) hash the lowercased final `audit_author.name` (falling back to entry-unique IDs when missing; surname collisions across institutions can inflate SEs, whereas labs split across different senior-author names or spellings can understate SEs). X-ray multi-package refinement strings assign `PHENIX > REFMAC > BUSTER > OTHER_SW` precedence. `DCC_R` is absent in ~6% of wwPDB validation summaries when DCC reports only `DCC_Rfree` or fails recalculation of working R.

---

## 2. Order-Robust (Shapley) Covariate Attenuation

Because refinement software may act partly as a mediator rather than a pure confounder, Table 2 reports estimates both without and with software alongside exact 2-block Shapley shares between Block A (`resolution + res^2 + res^3 + log10(MW) + deposit year`) and Block B (`refinement software`).

| Metric (Primary Cohort) | Naive Diff | Block A Only (Res, MW, Year) | Block B Only (Software) | Full (A + B) | Shapley A (%) | Shapley B (%) | Total Atten. (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| X-ray `DCC_Rfree` | `{sh['xray_dcc_rfree']['naive']:+.5f}` | `{sh['xray_dcc_rfree']['only_a']:+.5f}` | `{sh['xray_dcc_rfree']['only_b']:+.5f}` | **`{sh['xray_dcc_rfree']['full_ab']:+.5f}`** | **{sh['xray_dcc_rfree']['shapley_a_pct_of_naive']}%** | **{sh['xray_dcc_rfree']['shapley_b_pct_of_naive']}%** | **{sh['xray_dcc_rfree']['total_pct_of_naive']}%** |
| X-ray `bonds_RMSZ` | `{sh['xray_bonds_rmsz']['naive']:+.5f}` | `{sh['xray_bonds_rmsz']['only_a']:+.5f}` | `{sh['xray_bonds_rmsz']['only_b']:+.5f}` | **`{sh['xray_bonds_rmsz']['full_ab']:+.5f}`** | **{sh['xray_bonds_rmsz']['shapley_a_pct_of_naive']}%** | **{sh['xray_bonds_rmsz']['shapley_b_pct_of_naive']}%** | **{sh['xray_bonds_rmsz']['total_pct_of_naive']}%** |
| X-ray `angles_RMSZ` | `{sh['xray_angles_rmsz']['naive']:+.5f}` | `{sh['xray_angles_rmsz']['only_a']:+.5f}` | `{sh['xray_angles_rmsz']['only_b']:+.5f}` | **`{sh['xray_angles_rmsz']['full_ab']:+.5f}`** | **{sh['xray_angles_rmsz']['shapley_a_pct_of_naive']}%** | **{sh['xray_angles_rmsz']['shapley_b_pct_of_naive']}%** | **{sh['xray_angles_rmsz']['total_pct_of_naive']}%** |
| Cryo-EM `Q_score` | `{sh['em_q_score']['naive']:+.5f}` | `{sh['em_q_score']['only_a']:+.5f}` | `{sh['em_q_score']['only_b']:+.5f}` | **`{sh['em_q_score']['full_ab']:+.5f}`** | **{sh['em_q_score']['shapley_a_pct_of_naive']}%** | **{sh['em_q_score']['shapley_b_pct_of_naive']}%** | **{sh['em_q_score']['total_pct_of_naive']}%** |

*Software distributions:* X-ray in-silico (`n = {cb['xray_primary_is']:,}`): `PHENIX` `{xsw_is['PHENIX']:,}` (`{100*xsw_is['PHENIX']/cb['xray_primary_is']:.1f}%`), `REFMAC` `{xsw_is['REFMAC']:,}` (`{100*xsw_is['REFMAC']/cb['xray_primary_is']:.1f}%`), `BUSTER` `{xsw_is['BUSTER']:,}` (`{100*xsw_is['BUSTER']/cb['xray_primary_is']:.1f}%`); X-ray experimental (`n = {cb['xray_primary_exp']:,}`): `PHENIX` `{xsw_ex['PHENIX']:,}` (`{100*xsw_ex['PHENIX']/cb['xray_primary_exp']:.1f}%`), `REFMAC` `{xsw_ex['REFMAC']:,}` (`{100*xsw_ex['REFMAC']/cb['xray_primary_exp']:.1f}%`), `BUSTER` `{xsw_ex['BUSTER']:,}` (`{100*xsw_ex['BUSTER']/cb['xray_primary_exp']:.1f}%`). Cryo-EM `em_software` is balanced (`PHENIX` `{esw_is['PHENIX']:,}/{cb['em_primary_is']:,}` [`{100*esw_is['PHENIX']/cb['em_primary_is']:.1f}%`] vs `{esw_ex['PHENIX']:,}/{cb['em_primary_exp']:,}` [`{100*esw_ex['PHENIX']/cb['em_primary_exp']:.1f}%`]). Paper-clustered OLS gives `DCC_Rfree = {xols['dcc_rfree']['paper_clustered']['beta']:+.5f}` (`p = {fmt_p(xols['dcc_rfree']['paper_clustered']['p'])}`) and `Q_score = {eols['q_score']['paper_clustered']['beta']:+.5f}` (`p = {fmt_p(eols['q_score']['paper_clustered']['p'])}`).

---

## 3. Primary Results: Two-Way Lab-Clustered 1:1 Matched Equivalence & Tail Audit

We performed 1:1 nearest-neighbor caliper matching without replacement across 5 random seeds (`42, 101, 202, 303, 404`) and report the **median seed** for each primary endpoint:
- **X-ray (median seed `{xm['median_seed']}`, `{xm['balance']['n_pairs']:,}` pairs, `{xm['balance']['match_rate_pct']}%` match rate):** Exact deposit year + exact refinement software + `|dRes| <= 0.05 A` (mean `|dRes| = {xm['balance']['mean_abs_dres']:.4f} A`, signed `{xm['balance']['signed_dres']:+.5f} A`, `SMD = {xm['balance']['smd_res']}`) + `|dLog10(MW)| <= 0.15` (signed `{xm['balance']['signed_dlogmw']:+.5f}`, `SMD = {xm['balance']['smd_logmw']}`). Unmatched `{xm['balance']['unmatched_n']}` entries are lower resolution (median `{xm['balance']['unmatched_median_res']} A` vs `{xm['balance']['matched_median_res']} A`). Five-seed `DCC_Rfree`: {xr_seeds_str}.
- **Cryo-EM (median seed `{em['median_seed']}`, `{em['balance']['n_pairs']:,}` pairs, `{em['balance']['match_rate_pct']}%` match rate):** Exact deposit year + `|dRes| <= 0.10 A` (mean `|dRes| = {em['balance']['mean_abs_dres']:.4f} A`, signed `{em['balance']['signed_dres']:+.5f} A`, `SMD = {em['balance']['smd_res']}`) + `|dLog10(MW)| <= 0.20` (signed `{em['balance']['signed_dlogmw']:+.5f}`, `SMD = {em['balance']['smd_logmw']}`); *not* matched on EM software (controlled in OLS). Unmatched `{em['balance']['unmatched_n']}` entries are lower resolution (median `{em['balance']['unmatched_median_res']} A` vs `{em['balance']['matched_median_res']} A`). Five-seed `Q_score`: {em_seeds_str}.

**Post-hoc margins & multiplicity:** Primary margins (`+/-0.005` `DCC_Rfree`, `+/-0.010` `Q_score`) are ~2.1-2.2% of baseline means (post-hoc audit thresholds; minimum passing margins at alpha=0.05 are reported in every row). Secondary geometry margins are uniform across methods. Holm-Bonferroni correction applies to secondary difference tests only; secondary TOSTs are uncorrected and exploratory. Tail CIs use 1,000 treated-lab cluster bootstrap resamples (500 resamples for AlphaFold-only sensitivity rows).

### Table 3A. X-Ray 1:1 Matched Pairs (Two-Way Lab-Clustered Inference)

| Endpoint (Role) | Pairs (`G_t`/`G_c`) | Mean Diff | 2-Way 95% CI | `p_2way` | `p_holm` | Tail Quantile (95% Boot CI) | Margin | TOST `p` | Min Margin |
|---|---:|---:|---|---:|---:|---|---:|---:|---:|
{chr(10).join(t3a_rows)}

*Common-pair check (`n = {cp['dcc_rfree']['n_pairs']:,}`):* `d(DCC_Rfree) = {cp['dcc_rfree']['paired_mean_diff']:+.5f}` (`p = {fmt_p(cp['dcc_rfree']['p_2way'])}`), `d(DCC_R) = {cp['dcc_r']['paired_mean_diff']:+.5f}` (`p = {fmt_p(cp['dcc_r']['p_2way'])}`), `d(DCC_gap) = {cp['dcc_gap']['paired_mean_diff']:+.5f}` (`p = {fmt_p(cp['dcc_gap']['p_2way'])}`), satisfying the exact identity. Lab-clustered OLS estimates for author-reported `pdb_rfree` (`{xols['pdb_rfree']['full']['beta']:+.5f}`, `p = {fmt_p(xols['pdb_rfree']['full']['p'])}`), `rfree_discrepancy` (`{xols['rfree_discrepancy']['full']['beta']:+.5f}`, `p = {fmt_p(xols['rfree_discrepancy']['full']['p'])}`), and `b_iso_mean` (`{xols['b_iso_mean']['full']['beta']:+.3f} A^2`, `p = {fmt_p(xols['b_iso_mean']['full']['p'])}`, `n = {xols['b_iso_mean']['full']['n']:,}`) are reported for completeness (no matched pairs were computed for `pdb_rfree` or `b_iso_mean`).

### Table 3B. Cryo-EM 1:1 Matched Pairs (2023-2026, Two-Way Lab-Clustered Inference)

| Endpoint (Role) | Pairs (`G_t`/`G_c`) | Mean Diff | 2-Way 95% CI | `p_2way` | `p_holm` | Tail Quantile (95% Boot CI) | Margin | TOST `p` | Min Margin |
|---|---:|---:|---|---:|---:|---|---:|---:|---:|
{chr(10).join(t3b_rows)}

*Cryo-EM upper-tail geometry note:* Although mean `bonds_RMSZ` (`{em['metrics']['bonds_rmsz']['paired_mean_diff']:+.4f}`) and `angles_RMSZ` (`{em['metrics']['angles_rmsz']['paired_mean_diff']:+.4f}`) are near zero, the 90th-percentile point estimates are ~17-18% higher in in-silico-seeded cryo-EM models (`bonds_RMSZ` `{em_b_tail['val_is']:.3f}` vs `{em_b_tail['val_exp']:.3f}`, diff `{em_b_tail['diff']:+.3f}`, 95% CI `{fmt_ci(em_b_tail['ci95_boot'], 3)}`; `angles_RMSZ` `{em_a_tail['val_is']:.3f}` vs `{em_a_tail['val_exp']:.3f}`, diff `{em_a_tail['diff']:+.3f}`, 95% CI `{fmt_ci(em_a_tail['ci95_boot'], 3)}`). Because the bootstrap intervals cross zero (and resample treated labs only, so true two-way tail CIs may be even wider), a worse geometry upper tail is neither established nor excluded. For balance, the only cryo-EM tail CI excluding zero is favorable `atom_incl_bb` P10 (`{em_bb_tail['diff']:+.4f}`, 95% CI `{fmt_ci(em_bb_tail['ci95_boot'], 4)}`). Meanwhile, primary-cohort OLS `atom_incl_bb` is non-significant (`{eols['atom_incl_bb']['full']['beta']:+.5f}`, `p = {fmt_p(eols['atom_incl_bb']['full']['p'])}`), and `atom_incl_bb` depends on author-chosen contour levels; we do not claim cryo-EM map-fit superiority.

![Lab-Clustered Matched Equivalence and Subgroups](figures/fig2_matched_equivalence_v4.png)

---

## 4. Sensitivity Analyses & Subgroup Heterogeneity (All Lab-Clustered CR1)

1. **Source heterogeneity (`"Other"` vs `AlphaFold`):** In X-ray, sole-source `"Other"` (`n = {xr_ao['n_is']}`) vs sole-source `AlphaFold` (`n = {xr_ao['n_exp']}`) gives **`{xr_ao['beta']:+.5f}`** on `DCC_Rfree` (95% CI `{fmt_ci([xr_ao['ci95_lo'], xr_ao['ci95_hi']])}`, `p = {fmt_p(xr_ao['p'])}`, total `n = {xr_ao['n']:,}`). In cryo-EM, `"Other"` vs `AlphaFold` on `Q_score` is null (`{em_ao['beta']:+.5f}`, `p = {fmt_p(em_ao['p'])}`, `n = {em_ao['n']:,}`).
2. **Hybrid (`in silico + experimental`) sensitivities:**
   - Cryo-EM hybrid (`n = {em_hyb['n_is']}` vs `{em_hyb['n_exp']}`): `Q_score` **`{em_hyb['beta']:+.5f}`** (95% CI `{fmt_ci([em_hyb['ci95_lo'], em_hyb['ci95_hi']])}`, `p = {fmt_p(em_hyb['p'])}`). Pooled (pure in-silico + hybrid, `n = {em_pool['n']:,}`): `Q_score` `{em_pool['beta']:+.5f}` (`p = {fmt_p(em_pool['p'])}`).
   - X-ray hybrid (`n = {xr_hyb['n_is']}` vs `{xr_hyb['n_exp']:,}`): `DCC_Rfree` `{xr_hyb['beta']:+.5f}` (95% CI `{fmt_ci([xr_hyb['ci95_lo'], xr_hyb['ci95_hi']])}`, `p = {fmt_p(xr_hyb['p'])}`).
3. **Expanded cohorts (including group depositions and nucleic acids; endpoint-specific `n`):**
   - X-ray: `DCC_Rfree` `{sens['xray_all_incl_group_na']['dcc_rfree']['beta']:+.5f}` (`p = {fmt_p(sens['xray_all_incl_group_na']['dcc_rfree']['p'])}`, `n = {sens['xray_all_incl_group_na']['dcc_rfree']['n']:,}`), `DCC_R` `{sens['xray_all_incl_group_na']['dcc_r']['beta']:+.5f}` (`p = {fmt_p(sens['xray_all_incl_group_na']['dcc_r']['p'])}`, `n = {sens['xray_all_incl_group_na']['dcc_r']['n']:,}`), `DCC_gap` `{sens['xray_all_incl_group_na']['dcc_gap']['beta']:+.5f}` (`p = {fmt_p(sens['xray_all_incl_group_na']['dcc_gap']['p'])}`, `n = {sens['xray_all_incl_group_na']['dcc_gap']['n']:,}`).
   - Cryo-EM: `Q_score` `{sens['em_all_incl_group_na']['q_score']['beta']:+.5f}` (`p = {fmt_p(sens['em_all_incl_group_na']['q_score']['p'])}`, `n = {sens['em_all_incl_group_na']['q_score']['n']:,}`), `atom_incl_all` `{sens['em_all_incl_group_na']['atom_incl_all']['beta']:+.5f}` (`p = {fmt_p(sens['em_all_incl_group_na']['atom_incl_all']['p'])}`, `n = {sens['em_all_incl_group_na']['atom_incl_all']['n']:,}`), `atom_incl_bb` `{sens['em_all_incl_group_na']['atom_incl_bb']['beta']:+.5f}` (`p = {fmt_p(sens['em_all_incl_group_na']['atom_incl_bb']['p'])}`, `n = {sens['em_all_incl_group_na']['atom_incl_bb']['n']:,}`).
4. **Cryo-EM resolution strata (lab-clustered OLS with `em_software`):**
   - High (`<3.0 A`): `Q_score` `{em_hi['q_score']['beta']:+.5f}` (`p = {fmt_p(em_hi['q_score']['p'])}`, `n = {em_hi['q_score']['n']:,}`), `atom_incl_bb` `{em_hi['atom_incl_bb']['beta']:+.5f}` (`p = {fmt_p(em_hi['atom_incl_bb']['p'])}`, `n = {em_hi['atom_incl_bb']['n']:,}`).
   - Medium (`3.0-3.5 A`): `Q_score` `{em_med['q_score']['beta']:+.5f}` (`p = {fmt_p(em_med['q_score']['p'])}`, `n = {em_med['q_score']['n']:,}`), `atom_incl_bb` `{em_med['atom_incl_bb']['beta']:+.5f}` (`p = {fmt_p(em_med['atom_incl_bb']['p'])}`, `n = {em_med['atom_incl_bb']['n']:,}`).
   - Low (`>=3.5 A`): `Q_score` `{em_low['q_score']['beta']:+.5f}` (95% CI `{fmt_ci([em_low['q_score']['ci95_lo'], em_low['q_score']['ci95_hi']])}`, `p = {fmt_p(em_low['q_score']['p'])}`, `n = {em_low['q_score']['n']:,}`), `atom_incl_bb` `{em_low['atom_incl_bb']['beta']:+.5f}` (`p = {fmt_p(em_low['atom_incl_bb']['p'])}`, `n = {em_low['atom_incl_bb']['n']:,}`), `clashscore` `{em_low['clashscore']['beta']:+.3f}` (`p = {fmt_p(em_low['clashscore']['p'])}`, `n = {em_low['clashscore']['n']:,}`). None of the three resolution strata independently meets `+/-0.010` `Q_score` equivalence, and backbone inclusion is null at `>=3.5 A`.
5. **X-ray software strata (separate slopes) & joint lab-clustered interaction:**
   - `PHENIX`: `DCC_Rfree` `{sw_sep['PHENIX']['dcc_rfree']['beta']:+.5f}` (`p = {fmt_p(sw_sep['PHENIX']['dcc_rfree']['p'])}`, `n = {sw_sep['PHENIX']['dcc_rfree']['n']:,}`), `DCC_R` **`{sw_sep['PHENIX']['dcc_r']['beta']:+.5f}`** (95% CI `{fmt_ci([sw_sep['PHENIX']['dcc_r']['ci95_lo'], sw_sep['PHENIX']['dcc_r']['ci95_hi']])}`, `p = {fmt_p(sw_sep['PHENIX']['dcc_r']['p'])}`, `n = {sw_sep['PHENIX']['dcc_r']['n']:,}`; does not meet `+/-0.005` equivalence), `bonds_RMSZ` `{sw_sep['PHENIX']['bonds_rmsz']['beta']:+.4f}` (`p = {fmt_p(sw_sep['PHENIX']['bonds_rmsz']['p'])}`, `n = {sw_sep['PHENIX']['bonds_rmsz']['n']:,}`).
   - `REFMAC`: `DCC_Rfree` `{sw_sep['REFMAC']['dcc_rfree']['beta']:+.5f}` (`p = {fmt_p(sw_sep['REFMAC']['dcc_rfree']['p'])}`, `n = {sw_sep['REFMAC']['dcc_rfree']['n']:,}`), `bonds_RMSZ` `{sw_sep['REFMAC']['bonds_rmsz']['beta']:+.4f}` (`p = {fmt_p(sw_sep['REFMAC']['bonds_rmsz']['p'])}`, `n = {sw_sep['REFMAC']['bonds_rmsz']['n']:,}`).
   - `BUSTER` (`81` in-silico): `DCC_Rfree` `{sw_sep['BUSTER']['dcc_rfree']['beta']:+.5f}` (`p = {fmt_p(sw_sep['BUSTER']['dcc_rfree']['p'])}`, `n = {sw_sep['BUSTER']['dcc_rfree']['n']:,}`), `clashscore` `{sw_sep['BUSTER']['clashscore']['beta']:+.2f}` (`p = {fmt_p(sw_sep['BUSTER']['clashscore']['p'])}`, `n = {sw_sep['BUSTER']['clashscore']['n']:,}`), `rotamer_outliers` `{sw_sep['BUSTER']['rotamer_outliers']['beta']:+.2f}%` (`p = {fmt_p(sw_sep['BUSTER']['rotamer_outliers']['p'])}`, `n = {sw_sep['BUSTER']['rotamer_outliers']['n']:,}`).
   - Joint fully-interacted lab-clustered `PHENIX - REFMAC` contrast (`n = {jpr['n']:,}`, `G = {jpr['n_clusters']:,}` labs, accounting for shared labs): **`{jpr['beta_interaction']:+.5f}`** (95% CI `{fmt_ci([jpr['ci95_lo'], jpr['ci95_hi']])}`, `p = {fmt_p(jpr['p'])}`).
6. **X-ray 2023-2026 sensitivity & yearly trend:** Restricting X-ray to `2023-2026` (`n = {sens['xray_2023_2026_only']['dcc_rfree']['n']:,}`) gives `DCC_Rfree` `{sens['xray_2023_2026_only']['dcc_rfree']['beta']:+.5f}` (`p = {fmt_p(sens['xray_2023_2026_only']['dcc_rfree']['p'])}`). Formal linear year trend (`is_in_silico x year`, full 2022-2026 X-ray `n = {sens['xray_dcc_rfree_year_trend']['n']:,}`) is null (`{sens['xray_dcc_rfree_year_trend']['beta']:+.5f}/yr`, `p = {fmt_p(sens['xray_dcc_rfree_year_trend']['p'])}`). Yearly cryo-EM `Q_score` estimates: 2023 `{sens['em_by_year_q_score']['2023']['beta']:+.5f}` (`p = {fmt_p(sens['em_by_year_q_score']['2023']['p'])}`, `n = {sens['em_by_year_q_score']['2023']['n']:,}`), 2024 `{em_2024['beta']:+.5f}` (`p = {fmt_p(em_2024['p'])}`, `n = {em_2024['n']:,}`), 2025 `{sens['em_by_year_q_score']['2025']['beta']:+.5f}` (`p = {fmt_p(sens['em_by_year_q_score']['2025']['p'])}`, `n = {sens['em_by_year_q_score']['2025']['n']:,}`), 2026 `{sens['em_by_year_q_score']['2026']['beta']:+.5f}` (`p = {fmt_p(sens['em_by_year_q_score']['2026']['p'])}`, `n = {sens['em_by_year_q_score']['2026']['n']:,}`).

---

## 5. Limitations

1. **Global metrics cannot rule out local model bias:** wwPDB entry-level validation metrics are global or residue-aggregate summaries. X-ray `Fo_Fc_corr` and `RSRZ` depend on model-derived phases; cryo-EM `Q_score` and `atom_inclusion` depend on map sharpening and author-chosen contour levels. Testing local bias requires omit maps or residue-level density support comparisons.
2. **Observational design, survivorship, and unmeasured confounders:** Deposited structures pass author refinement and peer-review filters. We did not adjust for sequence identity to the closest prior PDB structure, modelled-residue completeness, space group, twinning, free-set inheritance across isomorphous series, or protein-target clustering (beyond lab/paper clustering).
3. **Comparator is experimental-model-seeded, not de novo:** Controls declare `pdbx_initial_refinement_model.type == "experimental model"` (`{xr_ctrl_pdb_pct:.1f}%` sole-source PDB in X-ray, `{em_ctrl_pdb_pct:.1f}%` in cryo-EM). This study compares in-silico starting models against experimental starting models, not against experimental phasing (SAD/MAD) or de novo tracing.
4. **Release lag, cryo-EM tag coverage, and cross-arm lab overlap:** Only `{100*em_tot_tag/em_tot_all:.1f}%` of released cryo-EM entries carry `pdbx_initial_refinement_model`, and `2025-2026` deposition counts are right-censored by release lag. Two-way CGM clustering on matched pairs accounts for within-arm lab clustering in both arms, but does not model cross-arm covariance when the same lab appears as treated in one pair and control in another.
5. **Archived snapshot reproducibility:** Bit-for-bit reproduction uses the archived JSONL snapshots (`data/rcsb_census_2022_2026.jsonl` and `data/rcsb_cluster_meta.jsonl`).
"""

    # Automated verification gates BEFORE writing REPORT.md
    assert "\u2014" not in md, "Em dash found in REPORT.md!"
    s06 = open(f"{BASE}/scripts/06_final_refereed_analysis.py", encoding="utf-8").read()
    assert "\u2014" not in s06, "Em dash found in 06_final_refereed_analysis.py!"
    assert f"`{em_sec_fail}` of `{len(em_sec_keys)}`" in md
    assert f"`{xr_rf['paired_mean_diff']:+.5f}`" in md
    assert f"`{em_qs['paired_mean_diff']:+.5f}`" in md
    assert all(s["tost_p"] < 0.025 for s in xm["seed_runs"]), "Not all X-ray seeds pass Bonferroni 0.025!"
    em_tail_excl_zero = [k for k, v in em["metrics"].items() if v["tail"]["ci95_boot"][0] > 0 or v["tail"]["ci95_boot"][1] < 0]
    assert em_tail_excl_zero == ["atom_incl_bb"], f"Unexpected EM tail CIs excluding zero: {em_tail_excl_zero}"
    for st_name, st_d in sens["em_resolution_strata"].items():
        q = st_d["q_score"]
        assert abs(q["beta"]) + 1.645 * q["se_cr1"] >= 0.010, f"EM stratum {st_name} passes +/-0.010!"

    with open(REPORT_PATH, "w", encoding="utf-8") as f:
        f.write(md)

    print(f"Rendered {REPORT_PATH} ({len(md)} bytes) | EM_DASHES=0 | JSON_GATES_PASSED")


if __name__ == "__main__":
    main()
