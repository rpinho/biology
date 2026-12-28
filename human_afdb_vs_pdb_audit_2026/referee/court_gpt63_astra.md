# VERDICT: REVISE

**Major revision required.** The structural comparisons are largely reproducible, but the residue-mapping procedure generates demonstrable false positives, the mechanistic classifications are overconfident, and the temporal analysis misinterprets AFDB version metadata.

I independently inspected the scripts, cached experimental coordinates, AFDB models, PAE matrices and statistical results. I reproduced all 12 original RMSD, TM-score and lDDT-CA calculations to reported precision.

## 1. Computational audit

| Component | Finding | Severity |
|---|---|---|
| Sequence alignment | Global alignment of resolved residues against full-length AFDB falsely assigns expression tags, linkers and repeated sequences to unrelated canonical positions. The 95% identity gate does not prevent this. | **Critical** |
| Kabsch | Correct covariance, rotation convention and determinant correction. Synthetic rotation and reflection tests passed. Weighted branch returns an unweighted RMSD, which currently does not affect TM optimization. | Minor |
| TM-score | The objective is reasonable, but “exact Zhang–Skolnick” is unjustified. Four refinement iterations using \(w=(1+d^2/d_0^2)^{-1}\) are heuristic. Squared weights and additional iterations improved 9WL6 from 0.12582 to 0.13383. Normalization is restricted to selected residues. | Moderate |
| lDDT-CA | Correct implementation of the stated masked, reference-distance-based metric. It ignores missing experimental residues and can reward domain-swapped conformations because separated experimental contacts disappear from the denominator. | Moderate |
| PAE clustering | Average linkage at 5 Å does **not** guarantee every intracluster pair has PAE ≤5 Å. The flagged ULK2 cluster contains symmetrized PAE up to 13.5 Å. Clusters are generated at pLDDT≥70 and subsequently subsetted. | Major |
| Chain selection | Longest resolved chain, first encountered on ties. No quality-based selection or analysis of alternative copies. 316/802 primary comparisons have multiple candidate chains. | Major |
| Contact analysis | `03b:128–153` searches against **all atoms**, including solvent and ligands, despite describing Cα–Cα contacts. It conflates crystallographic and biological interfaces. Deviations are computed after global fitting. | **Major** |

PAE estimates positional uncertainty under a specified alignment. A difference between two interresidue distances is a distinct observable. Rename `pae_viol_3A_90` accordingly. [AFDB documentation](https://alphafold.ebi.ac.uk/faq)

### The mapping defect materially changes the results

I independently remapped deposited `_struct_ref_seq` intervals using `label_seq_id`, excluding non-reference sequence and requiring compatible interval lengths and QC.

| Same 773 eligible primary comparisons | Global RMSD90 >3 Å |
|---|---:|
| Original alignment | 38/773 (4.92%) |
| Reference-based mapping | 28/773 (3.62%) |

**Ten flags disappeared. None appeared.** The remaining 29 primary comparisons require additional mapping adjudication, so this is a sensitivity analysis, not a replacement census.

Examples include MUSK 13.469→0.378 Å, JAK2 10.203→0.568 Å, FASN 13.060→0.317 Å and polyubiquitin 15.945→0.273 Å.

The claim of “zero numbering-offset errors” is falsified.

## 2. Individual adjudication of all 12 cases

I additionally tested whether replacing a displaced segment with its equivalent from another chain or crystallographic symmetry mate restores the predicted geometry. These exploratory fits establish structural compatibility, without independently establishing physiological oligomerization.

| PDB | Classification | Decisive evidence |
|---|---|---|
| [9WL6](https://www.nature.com/articles/s41467-026-73602-2) LECT2 | `AMYL_FOLD_SWITCH` | Patient-derived amyloid filament. All 133 mature residues participate. Correct mapping retains 21.733 Å. I58V corresponds to mature I40V. |
| [9ZMY](https://www.rcsb.org/structure/9ZMY) COMMD10 | `DOMAIN_SWAP_OLIGOMER` | Explicitly swapped HN dimer. Cross-chain reconstruction gives **0.457 Å**. |
| [9D1V](https://www.rcsb.org/structure/9D1V) CRYBB2 | `DOMAIN_SWAP_OLIGOMER` | Combining chain A's N-terminal domain with chain C's C-terminal domain gives **1.035 Å**. |
| [8S1C](https://www.rcsb.org/structure/8S1C) PTK6 | `DOMAIN_SWAP_OLIGOMER` | Intertwined SH3 dimer. Cross-chain reconstruction gives **0.494 Å**. |
| [9HM2](https://www.rcsb.org/structure/9HM2) TJP1 | `DOMAIN_SWAP_OLIGOMER` | Swapped PDZ2 dimer. Correct construct spans 186–263. Cross-chain reconstruction gives **0.865 Å**. |
| [9UPZ](https://www.rcsb.org/structure/9UPZ) KCMF1 | `DOMAIN_SWAP_OLIGOMER` | Engineered GGGG linker joins residues 2–55 and 77–136. Symmetry-mate reconstruction gives **0.518 Å**. Physiological relevance uncertain. |
| [9CX8](https://www.nature.com/articles/s41467-025-56207-z) FN3K | `DOMAIN_SWAP_OLIGOMER` | Published disulfide-linked, N-terminally swapped dimer. Reconstruction gives **0.840 Å**. Also contains an engineered deletion/linker. |
| [9E7C](https://www.rcsb.org/structure/9E7C) TFG | `CRYSTAL_PACKING_OR_MUTANT_ARTIFACT` | Engineered PB1 construct with crystallographic β-strand exchange. Symmetry reconstruction gives **0.512 Å**. |
| [8XU6](https://academic.oup.com/nar/article/54/3/gkag048/8442277) ZMYND11 | `LIGAND_OR_COMPLEX_SWITCH` | Intermolecular zinc coordination and experimentally supported PHD oligomerization. Also fails corrected ordered-residue QC. |
| [9SE9](https://rcsb.org/structure/9SE9) ULK2 | `DOMAIN_SWAP_OLIGOMER` | Replacing chain B residues 178–186 with chain A reduces RMSD to **1.598 Å**. Consistent with [published activation-segment exchange](https://pmc.ncbi.nlm.nih.gov/articles/PMC10275411/). |
| [9I0U](https://www.rcsb.org/structure/9I0U) CD274 | `ALIGNMENT_FALSE_ALARM` | Expression-tag contamination. Restricting to UniProt 18–134 reduces domain RMSD **3.602→0.773 Å**. |
| [9T2E](https://www.rcsb.org/experimental/9T2E) BRD1 | `CRYSTAL_PACKING_OR_MUTANT_ARTIFACT` | Engineered crystal epitope, displaced construct terminus and erroneous tag alignment. Residues ≥566 fit at **0.639 Å**. |

### Four cases requiring particular scrutiny

**8XU6 — ZMYND11.** The apparent K77M mutation is fictitious. The first three residues are a GSM expression tag. Their removal leaves 49 ordered residues, below the prespecified minimum of 50. The structural discrepancy itself persists. I verified symmetry-related Zn coordination by His123 and Cys126 at 2.216 and 2.270 Å. The published study independently supports intermolecular zinc-finger formation and solution oligomerization. Calling this an apo-monomer misfold is untenable.

**9E7C — TFG.** The 82–89 strand forms backbone contacts with a crystallographic neighbor, including 2.78–2.90 Å donor–acceptor distances. Residues through 80 fit at 0.460 Å. The D60A/D62R construct cannot establish a native monomeric folding failure.

**9T2E — BRD1.** The SM expression tag maps spuriously onto AFDB positions 184–185. Removing it reduces global RMSD from 14.947 to 3.097 Å. The residual disagreement concentrates at residues 556–564, with direct lattice contacts. Both crystallographic copies show it. The flag disappears under a 3 Å average-linkage PAE cutoff. Mutant/packing attribution is strongly plausible, although causality remains unproven.

**9WL6 — LECT2.** This is the strongest genuine alternative-fold observation. Its extreme disagreement survives correct mapping and alternative clustering. The experimental target is a pathological amyloid assembly. It cannot establish failure to predict the soluble native monomer.

**Confirmed `TRUE_AFDB_MISFOLD` cases: 0/12.** This does not establish a zero population misfold rate.

## 3. Statistical audit

### Family enrichment

The Fisher tables and BH implementation are arithmetically correct for the original global endpoint.

| Family | Nominal p | BH q |
|---|---:|---:|
| Kinases | 0.01646 | 0.10050 |
| Repeats/solenoids | 0.02175 | 0.10050 |
| Other human proteins | 0.02512 | 0.10050 |

**No family survives 5% or even 10% FDR.**

Additional findings:

- Separately testing the rigid-domain endpoint using its 797 eligible proteins gives minimum **q = 0.5262**.
- In my 773-protein remapping sensitivity analysis, kinase enrichment falls to 4/74, p=0.3326, q=0.6695. The minimum family q is 0.2198.
- `03:132–161` uses priority-ordered text matching. PGK1 and CDK2AP1 enter “Protein kinases,” and PTK6 contributes an SH3 structure. These are unreliable structural-family definitions.
- `03:287–300,322–333` incorrectly counts unavailable domain measurements as successes. Correct domain denominators are 75 apo, 206 ligand, 516 complex, 668 X-ray and 129 EM.
- Dependence remains substantial. Forty primary proteins come from PDB 29IW alone. Use PDB-clustered bootstrap uncertainty and family-aware sensitivity analyses.

### Temporal sensitivity

I reproduced the reported test exactly.

| Split | Earlier | Later | Fisher p |
|---|---:|---:|---:|
| Deposit date, 2025-08-01 | 29/545 | 13/257 | 1.000 |
| Initial release date, same cutoff | 19/291 | 23/511 | 0.2487 |
| Deposit date relative to individual model metadata | 29/529 | 13/273 | 0.7399 |

The original OR is 0.948, with exact 95% CI **0.444–1.921**. Mann–Whitney p=0.1987. There is insufficient evidence for equivalence or absence of leakage.

All manifest URLs specify v6, but 24/802 primary records report a 2022 creation date. All 12 flagged AFDB files have revision histories extending back to July 2021. EMBL-EBI explicitly confirms that unchanged v6 entries inherited v4 coordinates. [Official AFDB release notes](https://www.ebi.ac.uk/pdbe/news/alphafold-database-release-notes)

The August 2025 cutoff is therefore a descriptive calendar split. It cannot serve as a universal prediction-generation or training cutoff.

## 4. Mandatory revisions

1. **Rerun the entire census** using residue-level SIFTS or validated mmCIF mappings, with explicit tag, linker, deletion, isoform and repeat handling.
2. **Correct cohort accounting.** The 2,117 passing comparisons contain **839 unique accessions**, of which 835 retained their preselected primary representative. Define the fallback policy.
3. **Recompute structural endpoints** before rounding. Validate TM-score against a reference implementation. Report average-linkage thresholds of 3/5/7 Å and complete-linkage sensitivity.
4. **Replace automatic mechanistic labels** with evidence-based adjudication. Separate crystal contacts, biological assemblies, metal coordination and engineered constructs.
5. **Recompute enrichment and uncertainty** with endpoint-specific denominators, curated domain annotations, multiplicity correction and clustered resampling.
6. **Freeze model provenance** using versioned cache keys, checksums, model revision history and explicit template provenance. Withdraw leakage-free and equivalence claims.

The principal finding of close agreement across most resolved, high-confidence residues remains credible. The reported disagreement prevalence, proposed family enrichment and three candidate apo-monomer misfolds require correction before publication.