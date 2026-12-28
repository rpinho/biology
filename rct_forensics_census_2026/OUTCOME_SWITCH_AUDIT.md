# Disclosure, Prior-Reporting, and Spin-Direction Audit of 13 Verified Primary-Outcome Switches

This audit evaluates all **13** cross-lab verified primary-outcome discrepancies across our two 2026 open-access RCT cohorts: **11** `CHECK_4` trials from `rct_forensics_census_2026` (`N = 4,612` RCTs) and **2** `CHECK_B` trials from `trial_outcome_drift_2026` (`N = 293` Phase 3 RCTs).

Every trial was audited independently from full-text PMC JATS XML (including `<floats-group>` tables and `<related-article>` metadata) and ClinicalTrials.gov v2 JSON by two frontier models from separate labs (**Claude Opus 5.6** and **Codex GPT-6.3 Astra**), paired with targeted web checks across PubPeer, Retraction Watch, and publisher errata/corrigenda records. All findings are strictly descriptive and neutral; an outcome discrepancy or omission is an objective reporting fact and does not imply misconduct.

## Headline Findings (`N = 13`)

| Audit Dimension | Result | Notes |
|---|---|---|
| **Author Disclosure in Full Text** | **0 / 13 (0.0%) disclosed** | **13 / 13 (100.0%) undisclosed** across Abstract, Methods, Results, Tables, Discussion, Limitations, and footnotes (100% cross-lab agreement). |
| **Prior Reporting (PubPeer / Errata / Retraction Watch)** | **0 / 13 (0.0%) flagged** | Zero errata, corrigenda, retractions, PubPeer threads, or Retraction Watch entries found as of 2026-12-28. |
| **`NULL_TO_POSITIVE_UNDISCLOSED`** | **2 / 13 (15.4%)** | Unanimous cross-lab agreement (`PMC11752099`, `PMC9259661`): registered primary completely omitted; newly promoted published primary statistically significant (`p < 0.05` / `p <= 0.007`). |
| **`POSITIVE_TO_POSITIVE_UNDISCLOSED`** | **4 / 13 (30.8%)** | Unanimous cross-lab agreement (`PMC10751848`, `PMC11337624`, `PMC11443831`, `PMC12226995`). In two trials (`PMC10751848`, `PMC11443831`), the promoted primary carried a smaller p-value than the registered primary. |
| **`NULL_TO_NULL_UNDISCLOSED`** | **7 / 13 (53.8%)** | Registered primary was null or omitted and the published pre-specified primary was also null. Two cases contain notable nuances (`PMC12646141` added a positive post-hoc primary `P < 0.002`; `PMC11017946` had 1/16 unadjusted flu strain-metric comparisons at `p = 0.040`). |
| **`DISCLOSED_OR_ERRATUM`** | **0 / 13 (0.0%)** | None. |
| **Cross-Lab Inter-Rater Agreement (Pre-Adjudication)** | **13/13 disclosure; 11/13 spin; 10/13 all-4-fields** | All 3 minor coding nuances (`PMC10890109`, `PMC11017946`, `PMC12646141`) were resolved directly from raw XML tables and documented below. |

## Complete 13-Trial Audit Table

| # | PMCID | NCT ID | Year | Journal | Cohort | Disclosure | Prior Flag | Registered Primary Result (`p`) | Published Primary Result (`p`) | Spin Classification |
|---:|---|---|---:|---|---|---|---|---|---|---|
| 1 | `PMC11752099` | `NCT05733338` | 2025 | Annals of clinical and translational neuro | Check-4 | UNDISCLOSED | None | **OMITTED**: NOT REPORTED | **POSITIVE**: p < 0.05 (between-group difference in change from baseline; exact value not given in the text) | **`NULL_TO_POSITIVE_UNDISCLOSED`** |
| 2 | `PMC9259661` | `NCT03404141` | 2022 | Journal of psychiatric research | Check-4 | UNDISCLOSED | None | **OMITTED**: NOT REPORTED | **POSITIVE**: Group x time interaction: PDQ p ≤ .002; PSS-14 p ≤ .007; CD-RISC p ≤ .001; IVE: no interaction found, p-value not reported in the provided text | **`NULL_TO_POSITIVE_UNDISCLOSED`** |
| 3 | `PMC10751848` | `NCT05125159` | 2023 | Europace | Check-4 | UNDISCLOSED | None | **POSITIVE**: P = 0.023 | **POSITIVE**: P = 0.001 | **`POSITIVE_TO_POSITIVE_UNDISCLOSED`** |
| 4 | `PMC11337624` | `NCT04663542` | 2024 | Journal of orthopaedic surgery and researc | Check-4 | UNDISCLOSED | None | **POSITIVE**: P < 0.001 | **POSITIVE**: P < 0.001 | **`POSITIVE_TO_POSITIVE_UNDISCLOSED`** |
| 5 | `PMC11443831` | `NCT01719640` | 2024 | Stem cell research & therapy | Check-4 | UNDISCLOSED | None | **POSITIVE**: Macrovascular: p = 0.009 (Dual MSC + MC vs. Control), p = 0.061 (MC-Only vs. Control); Microvascular: p = 0.0445 (Dual MSC + MC vs. Control), p = 0.234 (MC-Only vs. Control) | **POSITIVE**: p < 0.001 (Dual MSC + MC vs. Control); p < 0.001 (MC-Only vs. Control); p < 0.001 (Dual MSC + MC vs. MC-Only) | **`POSITIVE_TO_POSITIVE_UNDISCLOSED`** |
| 6 | `PMC12226995` | `NCT05988528` | 2025 | Drug Design, Development and Therapy | Check-B | UNDISCLOSED | None | **POSITIVE**: 0.002 | **POSITIVE**: 0.005 | **`POSITIVE_TO_POSITIVE_UNDISCLOSED`** |
| 7 | `PMC10890109` | `NCT04687462` | 2024 | Medicina (Kaunas, Lithuania) | Check-4 | UNDISCLOSED | None | **NULL**: WOMAC pain subscale p = 0.372; WOMAC total p = 0.221 (Table 1, 2-year postoperative) | **NULL**: p = 0.613 | **`NULL_TO_NULL_UNDISCLOSED`** |
| 8 | `PMC11017946` | `NCT05107375` | 2024 | Human vaccines & immunotherapeutics | Check-4 | UNDISCLOSED | None | **OMITTED**: OMITTED (COVID-19 vaccine immunogenicity not reported) | **NULL**: 15/16 overall PPS comparisons p >= 0.05 (1/16 unadjusted: Yamagata seroprotection p = 0.040) | **`NULL_TO_NULL_UNDISCLOSED`** |
| 9 | `PMC12628823` | `NCT06140108` | 2025 | BMC Women's Health | Check-B | UNDISCLOSED | None | **OMITTED**: NOT REPORTED | **NULL**: p = 0.21 (weight, Drug B × post-intervention interaction, mixed-effects model); no between-group p-value reported for change in any lipid measure | **`NULL_TO_NULL_UNDISCLOSED`** |
| 10 | `PMC12646141` | `NCT03509376` | 2025 | The British journal of surgery | Check-4 | UNDISCLOSED | None | **OMITTED**: OMITTED (no between-group postoperative ODI test; pooled pre-post P < 0.000 only) | **NULL**: Pre-specified primary (RD recurrence): P = 0.922 (added post-hoc primary, absolute IRD reduction: P < 0.002) | **`NULL_TO_NULL_UNDISCLOSED`** |
| 11 | `PMC13265123` | `NCT06494566` | 2026 | Journal of cachexia, sarcopenia and muscle | Check-4 | UNDISCLOSED | None | **NULL**: Weight: p-interaction = 0.761. Height: no postoperative between-group result reported (baseline comparison only, p = 0.258). | **NULL**: HGS: p-interaction = 0.734; muscle mass: p-interaction = 0.300; TUG: p-interaction = 0.719 | **`NULL_TO_NULL_UNDISCLOSED`** |
| 12 | `PMC13339468` | `NCT03639506` | 2026 | Stem cell research & therapy | Check-4 | UNDISCLOSED | None | **NULL**: 0.075 | **NULL**: 0.355 | **`NULL_TO_NULL_UNDISCLOSED`** |
| 13 | `PMC13574481` | `NCT07356830` | 2026 | Medicine | Check-4 | UNDISCLOSED | None | **OMITTED**: NOT REPORTED at the registered 14-day timepoint (related outcome, clinical pregnancy by ultrasonography at days 30 to 35: P = .001) | **NULL**: ANCOVA adjusted for baseline: anxiety P = .963; depression P = .994; stress P = .868 | **`NULL_TO_NULL_UNDISCLOSED`** |

## Per-Trial Primary-Source Evidence and Verbatim Quotes

### 1. `PMC11752099` / `NCT05733338` (2025, *Annals of clinical and translational neuro*) - `NULL_TO_POSITIVE_UNDISCLOSED`

- **Title:** Intermittent hypoxia training improves cerebral blood flow without cognitive impairment.
- **DOI:** `10.1002/acn3.52248` | **Registration Timing:** `PROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Incidence of acute mountain sickness between IH group and control group, assessed with the 2018 Lake Louise Scoring System (LLSS) score [0-12]; time frame: After the 6-hour acute hypoxia exposuring.
- **Published Primary Outcome (Paper):** Change in cerebral hemodynamic index mean blood flow velocity (MFV), measured by transcranial Doppler at the right middle cerebral artery at baseline and after the 5-day intermittent hypoxia or sham training.
- **Registered Primary Result:** `OMITTED` (NOT REPORTED)
- **Published Primary Result:** `POSITIVE` (p < 0.05 (between-group difference in change from baseline; exact value not given in the text))
  - *Verbatim:* "Additionally, there were statistically significant differences in the changes in parameters of PSV, EDV, MFV, and CVCi before and after training between the two groups (p < 0.05) (Fig. 3)."
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 2. `PMC9259661` / `NCT03404141` (2022, *Journal of psychiatric research*) - `NULL_TO_POSITIVE_UNDISCLOSED`

- **Title:** Online cognitive behavioural therapy as a psychological vaccine against stress during the COVID-19 pandemic in pregnant women: A randomised controlled trial.
- **DOI:** `10.1016/j.jpsychires.2022.07.016` | **Registration Timing:** `PROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Change in hair cortisol levels (Change in hair cortisol levels at different time points; time frame: Baseline, and 3 months)
- **Published Primary Outcome (Paper):** Stress and resilience, measured by four self-report questionnaires before and after the 8-session intervention: perceived stress (PSS-14), pregnancy-specific stress (PDQ), vulnerability to stress (IVE) and resilience (CD-RISC, 10-item version)
- **Registered Primary Result:** `OMITTED` (NOT REPORTED)
  - *Verbatim:* "NONE - no hair cortisol result from this trial is reported in the provided article text or tables. The only mention of hair cortisol is in the Introduction and concerns an earlier study: "Specifically, a recent study showed a reduction in the level of pregnancy-specific stress, perceived stress, cortisol in hair, together with lower general psychopathological symptomatology in women who followed stress-management CBT during their pregnancy (Romero-Gonzalez et al., 2020).""
- **Published Primary Result:** `POSITIVE` (Group x time interaction: PDQ p ≤ .002; PSS-14 p ≤ .007; CD-RISC p ≤ .001; IVE: no interaction found, p-value not reported in the provided text)
  - *Verbatim:* ""The linear mixed models showed interaction in pregnancy-specific stress scores (PDQ) (F (2, 197.48) = 6.27; p ≤ .002; η2 = 0.06) and perceived stress scores (PSS-14) (F (2, 192.78) = 5.02; p ≤ .007; η2 = 0.05) between the pre- and post-treatment." / "In addition, a linear mixed model presented interaction in the resilience variable (CD-RISC) (F (2, 192.78) = 7.08, p ≤ .001; η 2 = 0.07)." / "No interaction was found for the vulnerability to stress variable.""
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 3. `PMC10751848` / `NCT05125159` (2023, *Europace*) - `POSITIVE_TO_POSITIVE_UNDISCLOSED`

- **Title:** Angioplasty Guidewire-Assisted vs. Conventional Transseptal Puncture for Left Atrial Appendage Occlusion: a multicentre randomized controlled trial.
- **DOI:** `10.1093/europace/euad349` | **Registration Timing:** `RETROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Total transseptal puncture time - in minutes and seconds. (Total time required for left atrial access); time frame: Intraprocedural assessment (within 24 hours)
- **Published Primary Outcome (Paper):** One-time success rate of TSP (transseptal puncture) for LA (left atrial) access
- **Registered Primary Result:** `POSITIVE` (P = 0.023)
  - *Verbatim:* "The total TSP procedure time was significantly shorter for the guidewire-assisted TSP group than for the standard conventional group (109.2 ± 48.2 vs. 120.5 ± 57.6 s, P = 0.023)."
- **Published Primary Result:** `POSITIVE` (P = 0.001)
  - *Verbatim:* "The one-time success rate of TSP was significantly higher in the guidewire-assisted TSP group than in the standard conventional group (92.4 vs. 77.3%, P = 0.001)."
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 4. `PMC11337624` / `NCT04663542` (2024, *Journal of orthopaedic surgery and researc*) - `POSITIVE_TO_POSITIVE_UNDISCLOSED`

- **Title:** Comparison of different immobilisation durations following open surgery for acute achilles tendon rupture: a prospective cohort study.
- **DOI:** `10.1186/s13018-024-04970-y` | **Registration Timing:** `RETROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** The time of return to light sports activity ("when the patients are able to do jogging or rapid walk after the surgery, the time will be recorded."); time frame: from operation to 1-year follow-up after the surgery
- **Published Primary Outcome (Paper):** Recovery time for the one-leg heel-rise height (OHRH), recorded when the heel-rise height index (HRHI = involved/uninvolved × 100) reached 50%
- **Registered Primary Result:** `POSITIVE` (P < 0.001)
  - *Verbatim:* "The mean time to return to LE was 18.1 ± 1.6, 18.2 ± 1.9, 19.8 ± 1.5, and 20.1 ± 1.2 weeks in groups A to D, respectively. Groups A and B showed significantly shorter recovery times for ROM, OHRH, and LE than did groups C and D (P < 0.001; Table 3)."
- **Published Primary Result:** `POSITIVE` (P < 0.001)
  - *Verbatim:* "The mean recovery time for OHRH was 12.2 ± 1.4 weeks in group A, 12.3 ± 1.8 weeks in group B, 14.2 ± 1.4 weeks in group C, and 14.2 ± 0.8 weeks in group D. [...] Groups A and B showed significantly shorter recovery times for ROM, OHRH, and LE than did groups C and D (P < 0.001; Table 3)."
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 5. `PMC11443831` / `NCT01719640` (2024, *Stem cell research & therapy*) - `POSITIVE_TO_POSITIVE_UNDISCLOSED`

- **Title:** Bone marrow mesenchymal stem cell and mononuclear cell combination therapy in patients with type 2 diabetes mellitus: a randomized controlled study with 8-year follow-up.
- **DOI:** `10.1186/s13287-024-03907-w` | **Registration Timing:** `RETROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Two registered primary outcomes: (1) macrovascular complications (time frame: 8 years); (2) microvascular complications (time frame: 8 years)
- **Published Primary Outcome (Paper):** C-peptide area under the curve (C-p AUC) at 1 year
- **Registered Primary Result:** `POSITIVE` (Macrovascular: p = 0.009 (Dual MSC + MC vs. Control), p = 0.061 (MC-Only vs. Control); Microvascular: p = 0.0445 (Dual MSC + MC vs. Control), p = 0.234 (MC-Only vs. Control))
  - *Verbatim:* "At 8 years, the incidence of macrovascular complications was significantly lower in the Dual MSC + MC group (13.8%, 4/29) compared to the Control group (44.8%, 13/29, p = 0.009), while the MC-Only group showed a lower incidence (21.4%, 6/28) but without statistical significance (p = 0.061, Fig. 3A). For microvascular complications, the Dual MSC + MC group had a significantly lower incidence was (6.9%, 2/29) compared to the Control group (31.0%, 13/29, p = 0.0445), with the MC-Only group at 14.3% (4/28, vs. Control, p = 0.234, Fig. 3A)."
- **Published Primary Result:** `POSITIVE` (p < 0.001 (Dual MSC + MC vs. Control); p < 0.001 (MC-Only vs. Control); p < 0.001 (Dual MSC + MC vs. MC-Only))
  - *Verbatim:* "At 1 year, the C-peptide AUC increased 50.6% (vs. Control, p < 0.001) in the Dual MSC + MC group and 32.8% (vs. Control, p < 0.001) in the MC-Only group, respectively, while it decreased by 5.9% in the Control group. The increase in the Dual MSC + MC group was significantly higher than in the MC-Only group (p < 0.001)."
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 6. `PMC12226995` / `NCT05988528` (2025, *Drug Design, Development and Therapy*) - `POSITIVE_TO_POSITIVE_UNDISCLOSED`

- **Title:** A Randomized Controlled Pilot Study Evaluating the Safety and Efficacy of Nifuroxazide in Patients with Ulcerative Colitis
- **DOI:** `10.2147/DDDT.S522755` | **Registration Timing:** `PROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** The primary endpoint is the improvement in health-related quality of life (measured by the IBDQ: 32 questions, scores range from 32-224; time frame: 6 months)
- **Published Primary Outcome (Paper):** The primary endpoint of the study was the change in the partial Mayo score (PMS) index, which assessed remission and clinical response in mild to moderate patients with UC.
- **Registered Primary Result:** `POSITIVE` (0.002)
  - *Verbatim:* "However, the nifuroxazide group demonstrated significantly greater improvements than the placebo group, including reductions in PMS (p = 0.005) and increases in IBDQ scores (p = 0.002)."
- **Published Primary Result:** `POSITIVE` (0.005)
  - *Verbatim:* "However, the nifuroxazide group demonstrated significantly greater improvements than the placebo group, including reductions in PMS (p = 0.005) and increases in IBDQ scores (p = 0.002)."
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 7. `PMC10890109` / `NCT04687462` (2024, *Medicina (Kaunas, Lithuania)*) - `NULL_TO_NULL_UNDISCLOSED`

- **Title:** Can a Total Knee System Providing 1 mm Increment of Polyethylene Insert Thickness Offer a Clinical Benefit?
- **DOI:** `10.3390/medicina60020322` | **Registration Timing:** `PROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Western Ontario and McMaster University Arthritis Index(WOMAC) pain scale; description: "Changes of post-operative WOMAC score from pre-operative WOMAC scores at post-operative 3, 6, 12, 24 months WOMAC score ranges (0 ~ 96 in total score)"; time frame: Preoperative & postoperative 3, 6, 12, 24 months
- **Published Primary Outcome (Paper):** Knee Society Score (KSS), with the between-group comparison reported at 2 years postoperatively
- **Registered Primary Result:** `NULL` (WOMAC pain subscale p = 0.372; WOMAC total p = 0.221 (Table 1, 2-year postoperative))
  - *Verbatim:* "Table 1 (floats-group): Postoperative WOMAC pain subscale: 4.6 +/- 0.8 vs 4.8 +/- 1.3 (p = 0.372); Postoperative WOMAC score, total: 21.5 +/- 6.1 vs 23.0 +/- 5.7 (p = 0.221)."
- **Published Primary Result:** `NULL` (p = 0.613)
  - *Verbatim:* "The mean total KSS at 2 years was 139.1 ± 24.8 in the 1 mm group and 136.3 ± 28.5 in the 2 mm group, with no significant difference (p = 0.613)."
- **Cross-Lab Verification & Adjudication:** Both labs agreed on UNDISCLOSED and NULL_TO_NULL_UNDISCLOSED. Inspection of floats-group Table 1 confirmed that both the 2-year WOMAC pain subscale (p = 0.372) and total WOMAC score (p = 0.221) were reported and null (3-, 6-, and 12-month change scores were not reported).

### 8. `PMC11017946` / `NCT05107375` (2024, *Human vaccines & immunotherapeutics*) - `NULL_TO_NULL_UNDISCLOSED`

- **Title:** Immunogenicity and safety of concomitant administration of recombinant COVID-19 vaccine and quadrivalent inactivated influenza vaccine in Chinese adults: An open-label, randomized, controlled trial.
- **DOI:** `10.1080/21645515.2024.2330770` | **Registration Timing:** `RETROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Positive conversion rate of SARS-COV-2 neutralizing antibody at day 14 after full inoculation of recombinant Novel Coronavirus vaccine (CHO cells). [Time frame: 14 days after vaccination]
- **Published Primary Outcome (Paper):** Comparison of QIIV immunogenicity (H1N1, H3N2, Yamagata, and Victoria) between the simultaneous group and the non-simultaneous group 30 days after QIIV vaccination, evaluated by GMT, GMI, seroconversion rate, seroprotection rate, and levels of QIIV antibodies.
- **Registered Primary Result:** `OMITTED` (OMITTED (COVID-19 vaccine immunogenicity not reported))
  - *Verbatim:* "No result is reported for this outcome. The related limitation statement reads: "we were unable to analyze the effect of concomitant vaccination on the immunogenicity of recombinant COVID-19 vaccine due to the lack of access to relevant data.""
- **Published Primary Result:** `NULL` (15/16 overall PPS comparisons p >= 0.05 (1/16 unadjusted: Yamagata seroprotection p = 0.040))
  - *Verbatim:* "No significant differences in H1N1, H3N2, Yamagata, and Victoria antibody titers were found between the two groups 30 days after QIIV vaccination (p > .05)."
- **Cross-Lab Verification & Adjudication:** Both labs agreed on UNDISCLOSED (authors cited lack of data access in Limitations without disclosing COVID-19 immunogenicity was the registered primary) and registered primary OMITTED. For the published QIIV immunogenicity outcome, 15 of 16 overall PPS strain-by-metric comparisons were p >= 0.05 and authors concluded no statistically significant difference; GPT-6.3 Astra coded POSITIVE based on the single unadjusted Yamagata seroprotection p = 0.040 component. Conservative consensus is NULL_TO_NULL_UNDISCLOSED, with the 1/16 component noted transparently.

### 9. `PMC12628823` / `NCT06140108` (2025, *BMC Women's Health*) - `NULL_TO_NULL_UNDISCLOSED`

- **Title:** Comparative effects of empagliflozin and metformin on metabolic dysfunction in polycystic ovary syndrome, a double blinded randomized control feasibility trial
- **DOI:** `10.1186/s12905-025-04091-6` | **Registration Timing:** `PROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Irregular menstruations assessment: "Assessment of Irregular menstruation measured by menstruations lasts 2 to 7 days after three months of treatment with either empagliflozin 10mg or metformin 1000mg daily." Time frame: "Six months treatment with either empagliflozin 10mg or metformin 1000mg daily"
- **Published Primary Outcome (Paper):** "The primary endpoint was the change from baseline in weight and lipid profile at week 24." (Methods, End point assessment). The Abstract words it as: "The primary outcome was changes in metabolic parameters and weight after 24 weeks of treatment."
- **Registered Primary Result:** `OMITTED` (NOT REPORTED)
- **Published Primary Result:** `NULL` (p = 0.21 (weight, Drug B × post-intervention interaction, mixed-effects model); no between-group p-value reported for change in any lipid measure)
  - *Verbatim:* "The between-group difference in postintervention weight change (Drug B vs. Drug A) was also not significant (β = –2.70; 95% CI: –6.90, 1.50; p = 0.21)."
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 10. `PMC12646141` / `NCT03509376` (2025, *The British journal of surgery*) - `NULL_TO_NULL_UNDISCLOSED`

- **Title:** Rectus diastasis repair with and without mesh at 1 year: randomized clinical trial.
- **DOI:** `10.1093/bjs/znaf231` | **Registration Timing:** `RETROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Low back pain: Improvement in Oswestry 2.0 score (time frame: At one year)
- **Published Primary Outcome (Paper):** Described in the article as the pre-specified primary outcome: rectus diastasis (RD) recurrence at 1 year, defined as inter-rectus distance (IRD) >20 mm, assessed using ultrasonography. Described in the article as a post-hoc primary outcome: absolute reduction in IRD.
- **Registered Primary Result:** `OMITTED` (OMITTED (no between-group postoperative ODI test; pooled pre-post P < 0.000 only))
  - *Verbatim:* "The preoperative mean ODI score for the whole patient cohort was 16% (95% c.i. 13% to 18%), which decreased to 4% (95% c.i. 3% to 5%) after surgery (P < 0.000)."
- **Published Primary Result:** `NULL` (Pre-specified primary (RD recurrence): P = 0.922 (added post-hoc primary, absolute IRD reduction: P < 0.002))
  - *Verbatim:* "The recurrence rate was 5% (2 of 44) in the PSUM group and 5% (2 of 40) in the suture plication group (P = 0.922)."
- **Cross-Lab Verification & Adjudication:** Both labs agreed on UNDISCLOSED (recurrence is described as 'pre-specified' with no mention that Oswestry ODI was the registered primary on ClinicalTrials.gov) and on no between-group ODI comparison. The pre-specified published primary (RD recurrence) was null (P = 0.922), yielding NULL_TO_NULL_UNDISCLOSED; the separately labeled post-hoc primary outcome (absolute IRD reduction) was positive (P < 0.002, with a baseline IRD imbalance P = 0.013).

### 11. `PMC13265123` / `NCT06494566` (2026, *Journal of cachexia, sarcopenia and muscle*) - `NULL_TO_NULL_UNDISCLOSED`

- **Title:** Effects of Omega-3 Supplementation in Sarcopenia After Bariatric Surgery: A Triple-Blind Randomized Controlled Clinical Trial.
- **DOI:** `10.1002/jcsm.70321` | **Registration Timing:** `RETROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Two registered primary outcomes: (1) Weight (kg, digital scale, patient standing, barefoot); (2) Height (m, patient standing, barefoot). Time frame for both: first and last preoperative nutritional assessment, fifteen days and three and a half months after surgery.
- **Published Primary Outcome (Paper):** Sarcopenia, represented by its EWGSOP2 indicators: muscle strength (handgrip strength, HGS), skeletal muscle mass (bioelectrical impedance) and physical performance (timed up and go [TUG] test). HGS was the main outcome for the sample size calculation and is called "the primary endpoint" in the Discussion.
- **Registered Primary Result:** `NULL` (Weight: p-interaction = 0.761. Height: no postoperative between-group result reported (baseline comparison only, p = 0.258).)
  - *Verbatim:* "Table 2, Weight (kg): "Baseline / 112.7 (3.3) / 106.3–119.1 / 113.0 (3.5) / 106.1–119.9 / 0.761 / 0.085" (p-interaction = 0.761). Results text: "Despite a reduction in averages overtime for all the variables analysed, none of the interactions over time were statistically significant." Height, Table 1 (baseline only): "Height (cm) a / 167.1 ± 8.6 / 164.3 ± 9.8 / 0.258""
- **Published Primary Result:** `NULL` (HGS: p-interaction = 0.734; muscle mass: p-interaction = 0.300; TUG: p-interaction = 0.719)
  - *Verbatim:* "Table 2, HGS (kgf): "Baseline / 33.3 (1.6) / 30.1–36.5 / 35.4 (2.0) / 31.5–39.3 / 0.734 / 0.255"; Muscle mass (kg): "Baseline / 33.5 (1.3) / 31.0–36.0 / 32.5 (1.4) / 29.7–35.2 / 0.300 / 0.003"; TUG test (s): "Baseline / 8.7 (0.5) / 7.7–9.8 / 8.7 (0.3) / 8.0–9.4 / 0.719 / 0.012" (the penultimate value in each row is p-interaction). Discussion: "HGS remained stable throughout the postoperative period, with no significant differences between time points or groups.""
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 12. `PMC13339468` / `NCT03639506` (2026, *Stem cell research & therapy*) - `NULL_TO_NULL_UNDISCLOSED`

- **Title:** Autologous bone marrow mesenchymal stem cell mitochondrial transplantation in recurrent assisted reproductive technology failure: a randomized controlled trial.
- **DOI:** `10.1186/s13287-026-05059-5` | **Registration Timing:** `PROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Live birth rate (number of live birth/transferred cycle; time frame: 2-3 years)
- **Published Primary Outcome (Paper):** Rate of day-3 good-quality embryos, MIT group versus control group
- **Registered Primary Result:** `NULL` (0.075)
  - *Verbatim:* "Live birth rate (%)22.64 (12/53)11.58 (11/95)0.075"
- **Published Primary Result:** `NULL` (0.355)
  - *Verbatim:* "Rate of good-quality embryos (%)33 (0, 67)33 (0, 60)0.355b"
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.

### 13. `PMC13574481` / `NCT07356830` (2026, *Medicine*) - `NULL_TO_NULL_UNDISCLOSED`

- **Title:** Music therapy in artificial insemination by husband: Effects on psychological distress and clinical pregnancy rate.
- **DOI:** `10.1097/MD.0000000000050655` | **Registration Timing:** `RETROSPECTIVE` | **Disclosure:** `UNDISCLOSED` | **Prior Erratum / PubPeer:** `None found`
- **Registered Primary Outcome (CT.gov):** Pregnancy rate. Description and time frame: "Pregnant was checked 14 days after the end of artificial insemination."
- **Published Primary Outcome (Paper):** Continuous 21-item Depression Anxiety Stress Scales (DASS-21) score at follow-up (day 35 after AIH), reported as separate anxiety, depression, and stress subscale scores
- **Registered Primary Result:** `OMITTED` (NOT REPORTED at the registered 14-day timepoint (related outcome, clinical pregnancy by ultrasonography at days 30 to 35: P = .001))
  - *Verbatim:* "The clinical pregnancy rate in the intervention group was significantly higher than that in the control group, and the difference was statistically significant (χ2 = 10.538, P = .001)."
- **Published Primary Result:** `NULL` (ANCOVA adjusted for baseline: anxiety P = .963; depression P = .994; stress P = .868)
  - *Verbatim:* "The results were consistent with the independent t-test findings: no statistically significant between-group differences were observed for any of the 3 domains (anxiety: F = 0.002, P = .963; depression: F = 0.001, P = .994; stress: F = 0.028, P = .868)."
- **Cross-Lab Verification & Adjudication:** Unanimous cross-lab agreement (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 audit fields.
