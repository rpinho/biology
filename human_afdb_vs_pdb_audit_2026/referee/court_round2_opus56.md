# Round 2 referee report (Opus 5.6)

The v2 rerun fixes the main Round 1 problem, and the primary headline of 10/796 = 1.26% holds. I can't sign off yet: items 5 and 7 are incomplete, one all-chain claim is unsupported, and some README numbers don't match a saved output. The remaining fixes don't need the 2,166 chains rescored.

**How I checked:** I read the scripts and queried the saved JSON files. I did not rerun the Python pipeline or re-superpose coordinates.

## Status of items 1–14

| Item | Status | Evidence |
|---|---|---|
| 1. Reference mapping | Pass | Uses `_struct_ref_seq` + `label_seq_id`; tags and mismatched residues are excluded |
| 2. Full rerun | Pass | 2,093 scored + 73 rejected = 2,166 |
| 3. 9I0U / 9T2E | Pass | 9I0U is 0.773 Å. The 9T2E domain is 0.601 Å, and its 14.947 Å value is gone |
| 4. Hinge/tail re-audit | Pass | FASN, MUSK, DAPK1, SMC1A, MYLIP, JAK2 and UBC all fall to about 1 Å or less |
| 5. Contact replacement | **Partial** | The CA-only test is implemented, but ZMYND11 was never tested |
| 6. Primary promotion | Pass | 835 scored proteins, 835 primaries |
| 7. Denominators / clustering | **Partial** | Denominators are fixed; repeated chains of one protein are still treated as independent |
| 8. Family assignments | Pass | FN3K, CRYBB2, TJP1, BRD1 and TFG are corrected |
| 9. Model dates | Pass | 2,051 + 42 chains; 812 + 23 primary |
| 10. Calendar wording | Pass | Described as a descriptive split, with the training cutoff stated |
| 11. PAE / TM wording | Pass | The §4.3 heading "Exact Deterministic" should still exclude TM-score |
| 12. "Candidate misfold" removed | Pass | |
| 13. No family significant | Pass | |
| 14. Required conclusion text | Pass | |

## Blocking issues

**B1. The all-chain claim "0 / 2,018 misfolds" (`README.md:21`) is unsupported.** Only the 10 primary cases were adjudicated. Four proteins have all-chain hits above 3 Å but no dossier:

| PDB | Gene | Domain RMSD90 (Å) | lDDT90 | Annotation |
|---|---|---:|---:|---|
| 9M0U | ZMYND11 | 6.878 | 0.749 | hexameric |
| 9SYW | GABARAP | 4.453 | 0.953 | **monomeric** |
| 9NAC | MAP4K1 | 3.330 | 0.983 | dimeric |
| 9VGT | PRDX1 | 3.178 | 0.978 | dimeric, C52S/C83S |

- **ZMYND11:** I named this protein for the contact test in Round 1. 8XU6 now fails QC, and the primary became 9LOA, which covers a different region. The disagreement persists in 9M0U, but the README never mentions it.
- **Fix:** run `03b` on all 20 all-chain hits, adjudicate these four proteins, and disclose what happened to 8XU6. Otherwise, delete the all-chain zero.

**B2. The all-chain intervals ignore repeated proteins.**
- The bootstrap clusters by PDB entry, so the five FN3K entries still count as five independent hits.
- My linearized standard error for 20/2,018 is 0.33 points clustered by UniProt, versus 0.23 by PDB. That gives an approximate CI of **0.35–1.63%**, not 0.59–1.45%.
- **Fix:** bootstrap by UniProt, or label the all-chain intervals descriptive.

**B3. Not every README number matches a saved output.**
- **Fit values (lines 32–40):** 0.457, 1.035, 0.494, 0.865, 0.518, 0.840, 0.460, 0.512 and 1.598 Å are in no v2 JSON and no script computes them. They come from Astra's Round 1 report. Compute and save them, or attribute them there.
- **9FJ3 (line 53):** the README says 0.273 Å; the JSON value is 0.27247, so **0.272**.
- **"2/32 … (2.0–3.0 A)" (line 42 and figure panel B):** this is true only for SUPT5H (2.048 Å). PAF1 has **no evaluable domain** (null).
- **EPHX2 / PGK1 "4–6 A" (line 47):** the shifts are 6.473 and 3.964 Å, so write "4.0–6.5 A".

**B4. The README claims a sign-off that has not happened (line 55).** `court_round2_opus56.md` does not exist, and `court_round2_gpt63_astra.md` is 0 bytes. Record the actual Round 2 outcome.

## What matches
The remaining cohort, RMSD, TM, lDDT, Wilson, bootstrap, clustering, calendar, family, date and contact-replacement values match the JSON. The one rounding query is under Minor. `REPORT.md` is identical to `README.md`.

## Minor, non-blocking
- **Complete-linkage hits:** 5 of the 11 are proteins outside the adjudicated 10 (NRP1, ME2, PIK3CA, KIR3DL1, METTL1). Say so, and limit "10/10" to the average-linkage 5 Å definition.
- **Partner check (`03b:103`):** it matches `label_seq` without checking the entity, so a bound peptide could be miscounted as a partner. Restrict it to the same entity.
- **Tetramer labels:** 9HM2 is called both a "swapped tetramer" and a "swapped dimer". Check whether the tetramer counts for 9HM2 and 8ZEB include the peptides.
- **Figure panel C:** "0/308 contacts preserved" should read "0/308 broken contacts replaced". "Proof" should be "test".
- **Minimum q:** 0.701 looks double-rounded; the saved p-values imply 0.700.
- **Rejected chains:** report the 73 and why: 42 low identity, 18 too short after mapping, 11 with too few pLDDT≥70 residues, 2 with too few exact matches.

## Condition for acceptance
Fix B1–B4 and regenerate the affected text and figure. If a newly tested case turns out to be an unresolved monomer disagreement, report it as one; the primary 1.26% would not change.

**VERDICT: REVISE**