# Referee report: Human AFDB vs. RCSB PDB census (2024–2026, ≤2.0 Å)

**Referee:** Opus 5.6 (Blue/Red structural biology and biostatistics)

**VERDICT: REVISE**

The pipeline is sound in outline, and the main counts and statistics reproduce from the saved results. Four problems block acceptance:
- One of the 12 flagged cases (9I0U) is an expression-tag alignment artifact.
- A second (9T2E) is not a supported rigid-domain disagreement.
- The same artifact contaminates the global 42/802 headline.
- The statement that all models date from 2025-08-01 is false.

No case among the 12 demonstrates an AlphaFold misfold of a native monomer.

### Basis and limits of this audit
- **Checked:** the dossier, scripts 01, 02, 03 and 03b, and the saved JSON results, which I queried directly. I recalculated the headline Wilson CIs and the BH q-values by hand.
- **Not done:** I could not run Python or search the web in this session. I did not re-superpose coordinates, inspect density or read the primary papers.
- **Labels:** "Inferred" marks conclusions drawn from saved metrics or general structural knowledge, not from coordinates.

---

## 1. Methodological soundness

### What holds up
- The Kabsch implementation is correct, including the proper-rotation guard.
- The cohort accounting closes: 860 matched + 31 rejected = 891 proteins, and 2,117 scored + 49 rejected = 2,166 chains.
- Reporting global RMSD, PAE-domain RMSD and lDDT together is the right design.

### Major problems

**M1. The sequence mapping is not "exact" (`02_align_and_score.py:244-271`).**
- The code aligns only the *observed* residues to the full UniProt sequence, without SIFTS or SEQRES mapping. Tag and linker residues can therefore pair with distant residues.
- Mismatched pairs are kept in the RMSD, and the ≥95% identity gate does not remove them.
- 140 primary chains have identity <1 with no declared mutation. They need screening, though not all will be wrong.
- RMSD is very sensitive to this. In 9FJ3 (UBC), 30 of 31 residues fit at 0.212 Å, yet global RMSD is 15.945 Å. One residue about 90 Å away explains that.

**M2. The global >3 Å rate (42/802, 5.24%) and the "hinge/tail" class (26) are contaminated.**
- 9FJ3 is not a hinge.
- These also need checking, because the global RMSD is large while the main domain fits and TM is high:

| PDB | Gene | Global RMSD90 (Å) | Max domain RMSD90 (Å) | pLDDT≥90 residues outside scored domains |
|---|---|---:|---:|---:|
| 8ZEV | FASN | 13.06 | 0.317 | 7 |
| 9NWG | MUSK | 13.47 | 0.377 | 4 |
| 9N2M | DAPK1 | 8.44 | 0.422 | 4 |
| 8ROE | SMC1A | 8.81 | 0.495 | 1 |
| 9SA1 | MYLIP | 5.24 | 0.346 | 1 |
| 9TM5 | JAK2 | 10.20 | 0.501 | 9 |

- Some may be real tail movements. RAN (9X7O), for example, has a known mobile C-terminus.

**M3. The AFDB provenance statement is wrong.**
- All 2,117 chains use v6, but **43 chains (24 primary) have `modelCreatedDate` 2022-06-01**. The other 2,074 have 2025-08-01.
- None of the 12 flagged cases is affected.

**M4. The post-2025-08-01 check is not a training-leakage test.**
- AlphaFold Monomer v2.0 weights have a training cutoff of about April 2018, so the whole cohort post-dates training. A model file date does not change that.
- Earlier structures of the same or homologous proteins may still have been in training or used as templates.
- The result (13/257 vs 29/545, OR 0.948, p = 1.0) means "no difference detected". It does not show equivalence.

**M5. "PAE ≤5 Å rigid domain" is overstated.**
- Average linkage cut at 5 Å limits the *mean* PAE between merged clusters. Individual pairs can exceed 5 Å.
- Multi-module proteins such as CRYBB2 and KCMF1 can therefore become one "rigid domain".

**M6. The intermolecular-contact metric does not do what it says (`03b_forensic_case_dossier.py:128-153`).**
- It is described as CA–CA <8 Å, but it searches for *any atom* within 8 Å of a CA. Nothing excludes waters or ligands.
- High values therefore do not prove a domain swap. The proper test is whether AF *intrachain* contacts are replaced by equivalent *interchain* contacts.

### Minor problems
- **TM-score:** this is a heuristic multi-seed search, so it gives a lower bound. Do not call it "exact".
- **lDDT-CA:** it includes adjacent residues (|i−j| ≥ 1), which raises scores slightly. State this.
- **High-deviation spans:** these come from the *global* fit, not the domain fit. Leverage inflates them, as in 9T2E (96 residues) and 9CX8 (176).
- **Unique proteins:** the scored set contains **839** UniProt IDs, not 835. O14641, P29120, P50120 and Q7LC44 were lost because their primary chain failed QC and no substitute was promoted. Two of them have usable pLDDT≥90 scores.
- **"Non-redundant":** many HLA alleles have separate accessions, so 1-per-UniProt is not 1-per-gene.
- **"Apo":** Zn, Ca, Mg and other ions are ignored, so "apo" means only "no retained non-ion ligand".

---

## 2. Verdicts on the 12 flagged cases

| PDB | Protein | Domain RMSD90 (Å) / lDDT90 | Verdict | Confidence |
|---|---|---|---|---|
| **9WL6** | LECT2 | 21.73 / 0.449 | **Genuine fold switch**, native fold to patient-derived amyloid. Not a native-state misprediction. 9WL5 agrees. | High |
| **9ZMY** | COMMD10 | 18.55 / 0.987 | **Domain-swapped dimer**, stated in the title. Local structure is preserved. | High |
| **9D1V** | CRYBB2 | 15.74 / 0.939 | **Domain-swapped or extended-linker oligomer.** The largest local change is at 93–117, the inter-domain linker. βB2 is a classic swapped crystallin. | High on class; partner geometry unchecked |
| **8S1C** | PTK6 SH3 | 15.68 / 0.981 | **Intertwined, swapped dimer**, stated in the title. | High |
| **9HM2** | TJP1 PDZ2 | 14.76 / 0.946 | **Domain-swapped dimer**, stated in the title. The peptide is bound, but nothing shows it causes the swap. The tag mismatches (M1G, E264W) lie outside the pLDDT≥90 set. | High |
| **9UPZ** | KCMF1 | 12.26 / 0.930 | **Module rearrangement in an engineered construct.** Local fit is good (worst window 0.55 Å), but the inter-module linker is altered (E68G/A69G, shortened). 9JNI agrees at 12.33 Å. A swap or packing effect is not excluded, and peptide causation is not shown. | Moderate |
| **9CX8** | FN3K | 8.96 / 0.962 | **Probable N-terminal strand-exchanged dimer** (worst window 8–36; TM 0.927). All five FN3K entries agree (8.96–9.24 Å). L117G/R118S/E119S suggests a loop replacement, away from the main deviation. | Moderate–high, inferred |
| **9E7C** | TFG PB1 | 7.80 / 0.944 | **Mutant or crystal-lattice conformer**, possibly a symmetry-generated segment swap. D60A/D62R is engineered. Not a wild-type apo misfold. | Moderate, inferred |
| **8XU6** | ZMYND11 | 6.90 / 0.791 | **Real, reproducible local conformational difference; mechanism unresolved.** See below. | High that it is real; low on mechanism |
| **9SE9** | ULK2 | 5.59 / 0.959 | **Localized activation-segment rearrangement** (179–204), probably exchanged across the dimer. An inhibitor is bound, but that does not establish a ligand-induced switch. | Moderate, inferred |
| **9I0U** | PD-L1 | 3.60 / 0.964 | **ALIGNMENT ARTIFACT. Remove.** See below. | High |
| **9T2E** | BRD1 | 3.10 / 0.937 | **Global value is an artifact; domain value is borderline, in a mutant.** See below. | High on global; moderate on domain |

### 9I0U (PD-L1): false positive
- The mismatches N135A, E223A, R238H, T239H and L241H fit an `…A…A…HHH` C-terminal tag scattered onto the second Ig domain. No mutations are declared.
- Only **4 of 117** residues deviate by >3 Å, and the other 113 fit at 0.773 Å.
- The other four PD-L1 entries, 13DS, 13DT, 8ZNL and 9QSM, give domain RMSDs of 0.485, 0.664, 0.570 and 0.843 Å.
- It must not be described as an inhibitor-induced switch.

### 9T2E (BRD1): 184–675 is not a real structural span
- The bromodomain is one block, residues 556–676 (121 residues). The other two of the 123 aligned pairs are remote, at about residue 184.
- Those two pairs match the AF sequence, so they are not listed as mismatches. They are probably vector-tag residues (inferred).
- They alone raise the RMSD from 3.097 to **14.947 Å**. Delete the 14.9 Å value and the "96 high-deviation residues".
- The remaining 3.097 Å is only 0.097 Å above the cutoff. TM is 0.91, and just 5.1% of low-PAE pairs are in error by >3 Å.
- The worst window (559–578) contains both engineered mutations, P566E and V569R. The most this supports is a local N-terminal or crystal-epitope perturbation.

### 8XU6 (ZMYND11): not a tag artifact, but not a proven misfold
- The 75–150 span does include misplaced residues, probably from a tag (K77M). However, all 36 pLDDT≥90 residues lie inside the 100–148 domain, so they **do not** cause the 6.90 Å value.
- 9LOM gives 6.904 Å. 9M0U, with 100% sequence identity, gives 6.878 Å.
- 9LOM and 9M0U are annotated as **hexameric**. 8XU6 is labelled monomeric but crystallized in P6₃22 with extensive symmetry contacts. An oligomer-linked conformation or segment swap is therefore plausible.
- lDDT of 0.75–0.79 shows a real local difference, so this is the most interesting non-amyloid case.
- 9LOA (0.896 Å) covers residues 11–87, a different region, and is not a control.

### Resulting tally

| Class | n | Cases |
|---|---:|---|
| Amyloid fold switch | 1 | 9WL6 |
| Established swapped or intertwined forms | 4 | 9ZMY, 9D1V, 8S1C, 9HM2 |
| Probable segment exchange | 2 | 9CX8, 9SE9 |
| Engineered-construct or mutant/lattice conformers | 2 | 9UPZ, 9E7C |
| Reproducible, mechanism unresolved | 1 | 8XU6 |
| Borderline mutant perturbation | 1 | 9T2E |
| Alignment artifact | 1 | 9I0U |
| **Demonstrated native-monomer misfold** | **0** | none |

The automatic label `rigid_domain_apo_monomer_candidate_misfold` (9E7C, 8XU6, 9T2E) is unsupported for all three cases.

---

## 3. Statistical claims

### Family enrichment: no family is significant after correction

| Family | OR | Fisher p | BH q |
|---|---:|---:|---:|
| Protein kinases | 2.69 | 0.0165 | **0.1005** |
| Repeat / solenoid | 2.90 | 0.0218 | **0.1005** |
| Other human proteins (depleted) | 0.33 | 0.0251 | **0.1005** |
| Chaperones / HSPs | 5.38 | 0.0763 | **0.2289** |

- The BH calculation is correct for 12 tests. The dossier table shows q-values and does not itself overclaim. The paper must not say "enriched" or "significant".
- **Family labels are unreliable** (`03_uniprot_families_and_stats.py:132-161`):
  - FN3K is a small-molecule/protein-fructosamine kinase but is filed under "Protein kinases".
  - CRYBB2, TJP1 and BRD1 are "Repeat / solenoid" only because of the UniProt `Repeat` keyword. They supply all three rigid-domain hits in that class.
  - TFG is "Transmembrane / channels" because of the `Transport` keyword.
- All family tests must be rerun after the mapping fix, because the outcome counts will change.

### Wilson intervals: arithmetic is correct

| Quantity | k/n | Rate | Recalculated 95% CI |
|---|---:|---:|---:|
| Primary global >3 Å | 42/802 | 5.24% | 3.90–7.00% |
| Primary rigid-domain >3 Å | 12/797 | 1.51% | 0.86–2.61% |
| All-chain global >3 Å | 101/2051 | 4.92% | 4.07–5.95% |
| All-chain rigid-domain >3 Å | 27/2042 | 1.32% | 0.91–1.92% |
| Apo monomer rigid-domain | 3/76 | 3.95% | 1.35–10.97% |
| Ligand monomer rigid-domain | 0/206 | 0% | 0–1.83% |
| Oligomer/complex rigid-domain | 9/520 | 1.73% | 0.91–3.26% |

- **Provisional sensitivity:**
  - Without 9I0U: 11/797 = **1.38% (0.77–2.45%)**.
  - Also without 9T2E: 10/797 = **1.25% (0.68–2.29%)**.
  - Final values need a full rerun.
- **All-chain CIs:** up to five chains per protein are not independent (five FN3K entries contribute five hits). Use a protein-level cluster bootstrap or label these intervals descriptive.
- **Context rows:** five proteins with no scorable domain are counted as non-events (denominator 802, not 797). Use evaluable domains only.
- **Apo vs holo:** n = 60 and p = 0.797 mean no systematic shift was detected. They do not show that ligands have no effect.

---

## 4. Required changes

**Analysis**
1. Map residues with SIFTS or SEQRES. Exclude tags, linkers, isolated remote matches and mismatched residues from all scores.
2. Rerun all 2,117 chains, then regenerate every count, CI, family test and case list.
3. Remove 9I0U. Remove the 14.947 Å value and 184–675 span for 9T2E, and list its domain result only as borderline if it survives the rerun.
4. Re-audit all 26 "hinge/tail" cases, starting with 9FJ3 and the table in M2.
5. Replace the contact metric with an intrachain-to-interchain contact-replacement test. Apply it to 9CX8, 9SE9, 9E7C, 8XU6, 9UPZ and 9D1V.
6. Promote a valid substitute when a primary chain fails QC, or report 839 scored proteins, of which 835 have a valid primary.
7. Use evaluable-domain denominators, and handle clustering in the all-chain CIs.
8. Correct the family assignments before retesting.

**Wording**

9. Report both model dates: 2,074 chains at 2025-08-01 and 43 at 2022-06-01.
10. Call the date split a "deposition-date sensitivity analysis". State the ~2018 training cutoff and the possible homolog/template exposure.
11. Define the domains as "average-linkage PAE clusters (5 Å cut)", and drop "exact" for TM-score and "zero numbering-offset errors".
12. Replace "candidate misfold" with "unresolved conformational disagreement".
13. State that no family passes FDR 0.05.
14. Include this or equivalent text: *"Most rigid-domain disagreements reflect alternative assemblies, amyloid conversion, or engineered/crystal contexts. We did not demonstrate an AlphaFold misprediction of a native monomeric fold."*

**Acceptance condition:** items 1–5 completed with regenerated tables, and items 6–14 corrected in the manuscript. The central conclusion, that high-confidence rigid-domain disagreement is rare, will probably survive. The current numerical estimates should not be published as final.

**VERDICT: REVISE**