# Human Proteome AlphaFold DB vs. 2024-2026 Experimental RCSB PDB Structural Audit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25704899.svg)](https://doi.org/10.5281/zenodo.25704899)

**One-sentence summary:** Across **2,093** reference-mapped high-resolution (`<= 2.0 A`) human crystal and cryo-EM chains (**835** unique human UniProt proteins) deposited in 2024-2026, PAE-clustered domain alignment (average-linkage `<= 5.0 A`) cuts high-confidence (`pLDDT >= 90`) `> 3.0 A` C-alpha RMSD disagreements 3.2-fold from **4.00%** (32/800) to **1.26%** (10/796), and **10/10** surviving primary PAE-cluster disagreements are associated with quaternary assembly or crystallographic exchange (**9** domain-swapped/strand-exchanged structures with **68.0-97.9%** exact same-entity CA-CA interchain contact replacement, plus **1** patient-derived ALECT2 amyloid fibril fold-switch), with **0** demonstrated native-monomer misfolds (95% Wilson upper bound **0.48%** for this observed sample).

![Human Proteome AlphaFold DB vs. 2024-2026 Experimental Structures](figures/human_afdb_vs_pdb_audit_v1_pal256.png)

## 1. Key Findings

| Metric | Primary 1-per-UniProt Cohort | All Matched 2024-2026 Chains |
|---|---:|---:|
| Matched human structures (`<= 2.0 A`, `>= 50` ref-mapped ordered residues) | **835** unique UniProt proteins | **2,093** chains (73 rejected at QC) |
| Evaluable `pLDDT >= 90` core (`>= 30` residues) | **800** proteins | **2,025** chains |
| Median C-alpha RMSD (`pLDDT >= 90`) [IQR] | **0.566 A** [0.430, 0.867] | **0.530 A** [0.406, 0.776] |
| Median multi-seed iterative TM-score (`pLDDT >= 90`, lower bound) | **0.9865** | **0.9879** |
| Median superposition-free `lDDT-CA` (`pLDDT >= 90`, `\|i-j\| >= 1`) | **0.9828** | **0.9838** |
| Global `pLDDT >= 90` RMSD `> 3.0 A` (Wilson 95% CI / clustered boot 95% CI) | **32 / 800 = 4.00%** (2.85-5.59% / PDB boot 2.61-5.63%) | **66 / 2,025 = 3.26%** (UniProt boot 2.14-4.59%, PDB boot 2.48-4.14%) |
| PAE average-linkage `<= 5.0 A` cluster RMSD `> 3.0 A` (primary) | **10 / 796 = 1.26%** (0.68-2.30% / PDB boot 0.50-2.13%) | **20 / 2,018 = 0.99%** (UniProt boot 0.40-1.69%, PDB boot 0.59-1.45%) |
| PAE average-linkage `<= 3.0 A` cluster RMSD `> 3.0 A` | **9 / 766 = 1.17%** (PDB boot 0.49-2.01%) | **19 / 1,958 = 0.97%** (UniProt boot 0.41-1.67%) |
| PAE complete-linkage `<= 5.0 A` cluster RMSD `> 3.0 A` | **11 / 734 = 1.50%** (PDB boot 0.69-2.53%) | **21 / 1,889 = 1.11%** (UniProt boot 0.50-1.87%) |
| PAE average-linkage `<= 7.0 A` cluster RMSD `> 3.0 A` | **15 / 798 = 1.88%** (PDB boot 0.97-2.94%) | **26 / 2,021 = 1.29%** (UniProt boot 0.63-2.08%) |
| Demonstrated native-monomer AlphaFold DB misfolds (primary avg `<= 5.0 A`) | **0 / 796 = 0.00%** (Wilson 95% upper bound 0.48%) | Audited across all 20 hits below |

Most rigid-domain disagreements reflect alternative quaternary assemblies, amyloid conversion, or engineered/crystal contexts. We did not demonstrate an AlphaFold misprediction of a native monomeric fold; note that crystallographic or assembly contact exchange demonstrates structural compatibility rather than independently proving physiological oligomerization, and an observed 0/796 count does not imply a zero population misfold rate.

## 2. Forensic Adjudication of All 10 Primary (and 20 All-Chain) PAE-Cluster Disagreements (avg <= 5.0 A, pLDDT >= 90)

Every surviving `> 3.0 A` average-linkage PAE (`<= 5.0 A`) disagreement was audited with a strict same-entity, CA-only intrachain-to-interchain contact-replacement test (`scripts/03b_forensic_case_dossier.py`): identifying all AlphaFold intrachain CA-CA contacts (`d_af < 8.0 A`, `|i - j| >= 6`) broken in the experimental monomer (`d_exp > 10.0 A`) and measuring what fraction are replaced by the **exact same UniProt residue pair** on another chain of the same entity or a crystallographic symmetry mate (`d_exp_inter < 8.0 A`, CA atoms only, excluding waters and ligands). Cross-chain/symmetry reconstruction RMSDs noted below are from independent coordinate verification in `referee/court_gpt63_astra.md`.

| PDB | UniProt (Gene) | Res / Method | PAE-Cluster RMSD90 (A) | `lDDT-CA` (pLDDT >= 90) | Broken Intra -> Exact Same-Entity Partner Repl. | Mechanistic Adjudication |
|---|---|---:|---:|---:|---:|---|
| **9WL6** | O14960 (LECT2) | 1.95 A EM | **21.684** | **0.450** | 0 / 308 (**0.0%**) | **Pathogenic amyloid fold-switch:** patient renal-biopsy ALECT2 cross-beta filament vs. native globular fold |
| **9ZMY** | Q9Y6G5 (COMMD10) | 1.62 A X-ray | **18.551** | 0.988 | 28 / 31 (**90.3%**) | **Domain-swapped dimer:** explicit swapped HN domain (referee cross-chain fit 0.457 A) |
| **9D1V** | P43320 (CRYBB2) | 2.00 A X-ray | **15.740** | 0.938 | 17 / 25 (**68.0%**) | **Domain-swapped tetramer:** canonical beta-crystallin B2 domain swap (referee cross-chain fit 1.035 A) |
| **8S1C** | Q13882 (PTK6) | 1.75 A X-ray | **15.678** | 0.981 | 37 / 42 (**88.1%**) | **Domain-swapped dimer:** intertwined SH3 dimer (referee cross-chain fit 0.494 A) |
| **9HM2** | Q07157 (TJP1) | 1.72 A X-ray | **14.756** | 0.946 | 31 / 32 (**96.9%**) | **Domain-swapped dimer (4-chain assembly with 2 peptides):** swapped ZO-1 PDZ2 dimer (referee cross-chain fit 0.865 A) |
| **9UPZ** | Q9P0J7 (KCMF1) | 1.71 A X-ray | **12.263** | 0.930 | 28 / 33 (**84.8%**) | **Engineered domain-swapped dimer:** GGGG linker construct (referee symmetry-mate fit 0.518 A) |
| **9CX8** | Q9H479 (FN3K) | 1.67 A X-ray | **8.997** | 0.967 | 24 / 25 (**96.0%**) | **Domain-swapped dimer:** disulfide-linked N-terminally swapped apo dimer (referee cross-chain fit 0.840 A) |
| **8ZEB** | Q07817 (BCL2L1) | 1.95 A X-ray | **8.963** | 0.962 | 29 / 30 (**96.7%**) | **Domain-swapped dimer (4-chain assembly with 2 peptides):** Bcl-xL bound to cyclic peptide cp-B6X-4 |
| **9E7C** | Q92734 (TFG) | 1.91 A X-ray | **7.886** | 0.948 | 46 / 47 (**97.9%**) | **Crystal-packing / mutant strand exchange:** D60A/D62R PB1 variant (residues <= 80 fit 0.460 A; referee symmetry fit 0.512 A) |
| **9SE9** | Q8IYT8 (ULK2) | 1.97 A X-ray | **5.593** | 0.959 | 31 / 34 (**91.2%**) | **Domain-swapped kinase dimer:** inhibitor-bound activation-segment exchange (referee cross-chain fit 1.598 A) |

- **Remaining 22/32 primary global `> 3.0 A` disagreements:** **20/32 (62.5%)** are PAE-expected inter-domain hinge or terminal-tail motions where every rigid PAE cluster fits within `<= 2.0 A`, and **2/32 (6.2%)** are intermediate/unclustered cases (`SUPT5H` `2.048 A` and `PAF1` `9HVQ`, which has no `>= 30`-residue `pLDDT >= 90` PAE cluster). Note that under the stricter complete-linkage `<= 5.0 A` sensitivity definition (`11/734 = 1.50%`), 5 additional proteins (`NRP1`, `ME2`, `PIK3CA`, `KIR3DL1`, `METTL1`) cross `3.0 A` as smaller sub-clusters while 4 of the primary 10 have no evaluable complete-linkage cluster.
- **All-chain audit (`20/2,018 = 0.99%`, `data/forensic_dossiers_v2_all20_chains.json`):** Ten non-primary chains also cross `3.0 A`: 6 additional structures of already-adjudicated proteins (`9WL5` LECT2 amyloid filament, `9JNI` KCMF1 87.9% swap, and 4 nucleotide-bound FN3K dimers `9CXM`/`9CXW`/`9CXV`/`9CXN` all at 96.0% swap), plus 4 additional proteins: **`9M0U` ZMYND11** (hexameric PHD finger, `6.878 A`, `lDDT 0.749`, **17/25 = 68.0%** exact same-entity partner replacement; note its shorter construct `8XU6` had 49 ordered residues after GSM-tag removal and was excluded at the 50-residue QC gate), **`9NAC` MAP4K1/HPK1** (dimeric kinase, `3.330 A`, `lDDT 0.983`, **7/8 = 87.5%** exact partner replacement), **`9SYW` GABARAP** (monomeric extended N-terminal helix conformer, `4.453 A`, `lDDT 0.953`, 4 broken intrachain contacts; GABARAP's higher-resolution primary structure fits `< 1.0 A`), and **`9VGT` PRDX1** (dimeric C52S/C83S double-mutant redox-loop conformer, `3.178 A`, `lDDT 0.978`, 4 broken intrachain contacts).

## 3. Protein Family Audit, Context Stratification, and Calendar Sensitivity

- **No protein family is significantly enriched for disagreement after multiple-testing correction:** Across 12 curated Pfam and UniProt-SIMILARITY/keyword human protein families (`n = 800` primary proteins, 100% annotated in `data/uniprot_annotations_cache.json`), **no family passes BH-FDR `q < 0.05`** (minimum `q = 0.701` for global `> 3.0 A`; minimum `q = 1.000` for PAE-cluster `> 3.0 A`). Specifically, Protein kinases (`4/66 = 6.1%`, `q = 0.701`), Other transferases (`5/64 = 7.8%`, `q = 0.701`), Nucleic-acid/transcription regulators (`8/153 = 5.2%`, `q = 0.701`), Transmembrane/channels (`2/66 = 3.0%`, `q = 1.000`), Proteases (`0/54 = 0.0%`), Ig/MHC (`0/43 = 0.0%`), and Oxidoreductases (`0/43 = 0.0%`) show no statistically significant family-level concentration once expression-tag artifacts are removed.
- **Paired within-protein apo vs. holo comparison (`n = 60` proteins with both apo and holo/complex 2024-2026 structures):** Median apo RMSD90 **0.567 A** vs. holo **0.497 A** (Wilcoxon `p = 0.760`, no systematic directional shift detected, though individual allosteric hinges such as `EPHX2` and `PGK1` shift by `4.0-6.5 A` globally).
- **AlphaFold DB v6 provenance and descriptive calendar split:** All 2,093 scored chains use current AlphaFold DB v6 (`AlphaFold Monomer v2.0 pipeline`), with `modelCreatedDate` **2025-08-01** for 2,051 chains (812 primary) and **2022-06-01** for 42 chains (23 primary); per EMBL-EBI release notes, unchanged v6 entries inherit v4 coordinates, and AlphaFold2 monomer weights have an ~April 2018 training cutoff (earlier homologs or templates may still exist for many human proteins). As a descriptive calendar split at `2025-08-01`, disagreement rates do not differ detectably by deposit date (`<=`: 21/544 = 3.86% vs. `>`: 11/256 = 4.30%, Fisher `p = 0.847`, Mann-Whitney `p = 0.192`) or initial release date (`<=`: 14/289 = 4.84% vs. `>`: 18/511 = 3.52%, Fisher `p = 0.355`).

## 4. Methods and Cross-Lab Adversarial Court History

1. **RCSB PDB & AlphaFold DB Cohort Construction (`scripts/01_fetch_census.py`):** Queried RCSB Search v2 and GraphQL APIs for all `Homo sapiens` (taxId 9606) protein polymer entities deposited `2024-01-01` to `2026-12-31` at `<= 2.0 A` resolution (X-ray or Cryo-EM) with UniProt cross-references (`4,708` entities). Excluded `< 50` aa constructs, `> 5%` mutated constructs, multi-UniProt chimeras, and non-human sources; deduplicated to 1 entity per `(PDB_ID, UniProt)` capped at max 5 distinct PDB entries per UniProt prioritizing resolution plus apo/holo/complex diversity; matched to canonical single-fragment `AF-{uniprot}-F1` models (`860` unique UniProt proteins, `2,166` chains; 100% download success across `3,465` structure/PAE files; `73` chains rejected at QC: `42` sequence identity `< 95%`, `18` `< 50` reference-mapped residues, `11` `< 50` `pLDDT >= 70` residues, `2` `< 50` exact matched residues, leaving `2,093` chains across `835` unique UniProt proteins).
2. **Validated Reference-Sequence Mapping (`scripts/02_align_and_score.py`):** Following Round 1 Cross-Lab Adversarial Court review (`Opus 5.6` + `GPT-6.3 Astra`), we replaced global observed-residue alignment with mmCIF `_struct_ref_seq` + `label_seq_id` reference mapping, strictly excluding non-reference expression tags, linkers, and mismatched residues from all structural scores. This eliminated expression-tag alignment false positives (including `9I0U` CD274, dropping from 3.602 A to 0.773 A, and `9FJ3` UBC, dropping from 15.945 A to 0.272 A) and reduced the primary global `> 3.0 A` rate from 5.24% to **4.00%**.
3. **Structural Metrics and Clustered Uncertainty:** Exact Kabsch C-alpha superposition (`det(R) = +1`), multi-seed iterative TM-score (heuristic lower bound normalized by core length), superposition-free `lDDT-CA` (`|i - j| >= 1`, 15.0 A inclusion radius), and hierarchical PAE clustering across 4 definitions (`average 3/5/7 A` + `complete 5 A`). Uncertainty is reported using Wilson 95% CIs, PDB-clustered nonparametric bootstrap 95% CIs (`B = 2,000`), and UniProt-clustered nonparametric bootstrap 95% CIs (`B = 2,000`).
4. **Cross-Lab Adversarial Court (`referee/`):** Audited independently across two rounds by **Claude Opus 5.6** (`referee/court_opus56.md`, `referee/court_round2_opus56.md`) and **OpenAI GPT-6.3 Astra** (`referee/court_gpt63_astra.md`, `referee/court_round2_gpt63_astra.md`). Round 1 (`REVISE`) triggered the v2 `_struct_ref_seq` remapping, PAE clustering sensitivity, same-entity CA-only contact-replacement test, curated family audit, and AFDB provenance corrections; Round 2 verified reproducibility of all core metrics (`4.00% -> 1.26%`, 10/10 contact-replacement fractions, null family FDR) and surfaced final documentation and all-20-chain adjudication refinements incorporated in this release.

## 5. Reproducibility

```bash
python3 scripts/01_fetch_census.py
python3 scripts/02_align_and_score.py
python3 scripts/03_uniprot_families_and_stats.py
python3 scripts/03b_forensic_case_dossier.py
python3 scripts/04_make_figures.py
```

- Author: Ricardo Pinho, PhD (ORCID: 0009-0006-2744-2599). AI-assisted research and cross-lab adversarial refereeing disclosed transparently. License: CC-BY-4.0.
