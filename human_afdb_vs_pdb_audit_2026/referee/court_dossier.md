# Cross-Lab Blue/Red Adversarial Court Dossier
## Human Proteome AlphaFold DB vs. Experimental RCSB PDB Structural Disagreement Census (2024-2026, <= 2.0 A)

### 1. Study Design & Exact Cohort Counts
- **RCSB PDB Query**: Homo sapiens (taxId 9606), deposit_date 2024-01-01 to 2026-12-31, resolution <= 2.0 A, X-ray or Cryo-EM, Protein with UniProt cross-reference -> 4,708 polymer entities.
- **Filtering**: Excluded < 50 aa (313), > 5% mutations (27), multi-UniProt chimeras (56), non-X-ray/EM (6), non-human primary source (13). Deduplicated to 1 entity per (PDB_ID, UniProt), capped at max 5 distinct PDBs per UniProt prioritizing highest resolution + apo/holo/complex diversity -> 2,224 chains across 891 unique UniProt IDs.
- **AlphaFold DB Pairing**: Official API `https://alphafold.ebi.ac.uk/api/prediction/{uniprot}` (canonical single-fragment `AF-{uniprot}-F1`, current release `v6`, `toolUsed: AlphaFold Monomer v2.0 pipeline`, `modelCreatedDate: 2025-08-01`). Matched 860 unique human UniProt IDs (2,166 chains). 100% file download success (3,465/3,465).
- **Alignment & QC Gates**: Exact sequence alignment (gemmi Gotoh affine-gap) between AFDB and resolved PDB CA atoms; required >= 50 aligned residues, >= 95% exact sequence identity, >= 50 ordered (`pLDDT >= 70`) residues.
- **Final Audited Census**: **2117 matched human protein chains** across **835 unique human UniProt proteins** (802 with >= 30 `pLDDT >= 90` residues; 797 with >= 30 `pLDDT >= 90` residues inside a single PAE <= 5.0 A rigid domain).

### 2. Core Quantitative Results (Primary 1-per-UniProt vs. All Chains)
```json
{
  "primary_1_per_uniprot": {
    "label": "Non-redundant 1-per-UniProt human proteins",
    "n_total": 835,
    "n_with_plddt90_core": 802,
    "n_with_pae_domain90": 797,
    "median_rmsd_plddt70": 0.894,
    "iqr_rmsd_plddt70": [
      0.591,
      1.445
    ],
    "median_tm_plddt70": 0.978,
    "median_lddt_plddt70": 0.9677,
    "rmsd_plddt70_gt3_count": 78,
    "rmsd_plddt70_gt3_pct": 9.34,
    "median_rmsd_plddt90": 0.572,
    "iqr_rmsd_plddt90": [
      0.431,
      0.897
    ],
    "median_tm_plddt90": 0.9862,
    "median_lddt_plddt90": 0.9824,
    "rmsd_plddt90_gt3_count": 42,
    "rmsd_plddt90_gt3_pct": 5.24,
    "rmsd_plddt90_gt3_wilson95": [
      3.9,
      7.0
    ],
    "rmsd_plddt90_gt5_count": 33,
    "rmsd_plddt90_gt5_pct": 4.11,
    "pae_rigid_domain_rmsd90_gt3_count": 12,
    "pae_rigid_domain_rmsd90_gt3_pct": 1.51,
    "pae_rigid_domain_rmsd90_gt3_wilson95": [
      0.86,
      2.61
    ],
    "pae_rigid_domain_rmsd90_gt2_count": 34,
    "pae_rigid_domain_rmsd90_gt2_pct": 4.27,
    "disagreement_breakdown_plddt90": {
      "concordant": 760,
      "mixed_or_fragmented_pae_shift": 4,
      "rigid_domain_complex_or_oligomer_switch": 9,
      "pae_expected_hinge_or_tail_flexibility": 26,
      "rigid_domain_apo_monomer_candidate_misfold": 3
    }
  },
  "all_chains": {
    "label": "All 2024-2026 matched human <=2.0A chains",
    "n_total": 2117,
    "n_with_plddt90_core": 2051,
    "n_with_pae_domain90": 2042,
    "median_rmsd_plddt70": 0.821,
    "iqr_rmsd_plddt70": [
      0.55,
      1.283
    ],
    "median_tm_plddt70": 0.9804,
    "median_lddt_plddt70": 0.9704,
    "rmsd_plddt70_gt3_count": 174,
    "rmsd_plddt70_gt3_pct": 8.22,
    "median_rmsd_plddt90": 0.538,
    "iqr_rmsd_plddt90": [
      0.407,
      0.806
    ],
    "median_tm_plddt90": 0.9877,
    "median_lddt_plddt90": 0.9835,
    "rmsd_plddt90_gt3_count": 101,
    "rmsd_plddt90_gt3_pct": 4.92,
    "rmsd_plddt90_gt3_wilson95": [
      4.07,
      5.95
    ],
    "rmsd_plddt90_gt5_count": 69,
    "rmsd_plddt90_gt5_pct": 3.36,
    "pae_rigid_domain_rmsd90_gt3_count": 27,
    "pae_rigid_domain_rmsd90_gt3_pct": 1.32,
    "pae_rigid_domain_rmsd90_gt3_wilson95": [
      0.91,
      1.92
    ],
    "pae_rigid_domain_rmsd90_gt2_count": 68,
    "pae_rigid_domain_rmsd90_gt2_pct": 3.33,
    "disagreement_breakdown_plddt90": {
      "concordant": 1950,
      "mixed_or_fragmented_pae_shift": 10,
      "rigid_domain_complex_or_oligomer_switch": 21,
      "pae_expected_hinge_or_tail_flexibility": 65,
      "rigid_domain_ligand_or_allosteric_switch": 2,
      "rigid_domain_apo_monomer_candidate_misfold": 3
    }
  },
  "temporal_post_2025_08_01_check": {
    "pre_or_eq_2025_08_01_n": 545,
    "pre_gt3_count": 29,
    "pre_gt3_pct": 5.32,
    "pre_median_rmsd90": 0.582,
    "post_2025_08_01_n": 257,
    "post_gt3_count": 13,
    "post_gt3_pct": 5.06,
    "post_median_rmsd90": 0.552,
    "fisher_or": 0.948,
    "fisher_p": 1.0,
    "mannwhitney_p": 0.1987
  },
  "context_stratification_primary": {
    "apo_monomer": {
      "n": 76,
      "median_rmsd90": 0.473,
      "global_gt3_count": 4,
      "global_gt3_pct": 5.26,
      "global_gt3_ci95": [
        2.07,
        12.77
      ],
      "rigid_dom_gt3_count": 3,
      "rigid_dom_gt3_pct": 3.95,
      "rigid_dom_gt3_ci95": [
        1.35,
        10.97
      ]
    },
    "ligand_monomer": {
      "n": 206,
      "median_rmsd90": 0.544,
      "global_gt3_count": 11,
      "global_gt3_pct": 5.34,
      "global_gt3_ci95": [
        3.01,
        9.31
      ],
      "rigid_dom_gt3_count": 0,
      "rigid_dom_gt3_pct": 0.0,
      "rigid_dom_gt3_ci95": [
        0.0,
        1.83
      ]
    },
    "oligomer_or_complex": {
      "n": 520,
      "median_rmsd90": 0.588,
      "global_gt3_count": 27,
      "global_gt3_pct": 5.19,
      "global_gt3_ci95": [
        3.59,
        7.45
      ],
      "rigid_dom_gt3_count": 9,
      "rigid_dom_gt3_pct": 1.73,
      "rigid_dom_gt3_ci95": [
        0.91,
        3.26
      ]
    },
    "xray": {
      "n": 670,
      "median_rmsd90": 0.579,
      "global_gt3_count": 35,
      "global_gt3_pct": 5.22,
      "global_gt3_ci95": [
        3.78,
        7.18
      ],
      "rigid_dom_gt3_count": 11,
      "rigid_dom_gt3_pct": 1.64,
      "rigid_dom_gt3_ci95": [
        0.92,
        2.92
      ]
    },
    "cryo_em": {
      "n": 132,
      "median_rmsd90": 0.556,
      "global_gt3_count": 7,
      "global_gt3_pct": 5.3,
      "global_gt3_ci95": [
        2.59,
        10.54
      ],
      "rigid_dom_gt3_count": 1,
      "rigid_dom_gt3_pct": 0.76,
      "rigid_dom_gt3_ci95": [
        0.13,
        4.17
      ]
    }
  },
  "paired_apo_vs_holo": {
    "n_paired_proteins": 60,
    "median_apo_rmsd90": 0.567,
    "median_holo_rmsd90": 0.497,
    "median_delta": -0.005,
    "wilcoxon_p": 0.79667
  }
}
```

### 3. Protein Family Enrichment (Primary 1-per-UniProt, pLDDT >= 90)
| Family | n | Global >3A (%) | Rigid PAE-Dom >3A (%) | Median RMSD90 (A) | OR | Fisher p | BH-FDR q |
|---|---:|---:|---:|---:|---:|---:|---:|
| Chaperones / HSPs | 9 | 2 (22.22%) | 0 (0.0%) | 1.975 | 5.38 | 0.07631 | 0.22892 |
| Repeat / solenoid proteins | 56 | 7 (12.5%) | 3 (5.36%) | 0.551 | 2.9 | 0.02175 | 0.1005 |
| Protein kinases | 79 | 9 (11.39%) | 3 (3.8%) | 0.655 | 2.69 | 0.01646 | 0.1005 |
| Transcription / nucleic-acid binding | 92 | 8 (8.7%) | 2 (2.17%) | 0.559 | 1.89 | 0.13136 | 0.26271 |
| Other transferases | 64 | 4 (6.25%) | 1 (1.56%) | 0.586 | 1.23 | 0.76699 | 1.0 |
| Transmembrane / channels / transporters | 108 | 5 (4.63%) | 1 (0.93%) | 0.655 | 0.86 | 1.0 | 1.0 |
| Ig / MHC / immune receptors | 30 | 1 (3.33%) | 1 (3.33%) | 0.88 | 0.61 | 1.0 | 1.0 |
| Oxidoreductases | 45 | 1 (2.22%) | 0 (0.0%) | 0.475 | 0.4 | 0.50556 | 0.75834 |
| Other human proteins | 189 | 4 (2.12%) | 1 (0.53%) | 0.53 | 0.33 | 0.02512 | 0.1005 |
| Other hydrolases | 68 | 1 (1.47%) | 0 (0.0%) | 0.625 | 0.25 | 0.24789 | 0.42496 |
| Proteases / peptidases | 50 | 0 (0.0%) | 0 (0.0%) | 0.428 | 0.0 | 0.10237 | 0.24569 |
| Nuclear receptors | 12 | 0 (0.0%) | 0 (0.0%) | 0.49 | 0.0 | 1.0 | 1.0 |

### 4. All 12 Rigid PAE-Domain (`PAE <= 5.0 A`, `pLDDT >= 90`) Disagreements > 3.0 A (Primary 1-per-UniProt Cohort)
Note: Across ALL 2,117 chains, only 8 chains have superposition-free `lDDT-CA(pLDDT>=90) < 0.85`: LECT2 (`9WL6`, `9WL5`: lDDT 0.449-0.454), ZMYND11 (`9M0U`, `8XU6`, `9LOM`: lDDT 0.749-0.794), RPS27A (`8YOO`: lDDT 0.798, 81-meric ribosome), GNAS (`9XXT`: lDDT 0.844), HSPB8 (`8S7A`: lDDT 0.850).
```json
[
  {
    "pdb_id": "9WL6",
    "uniprot": "O14960",
    "gene": "LECT2",
    "protein_name": "Leukocyte cell-derived chemotaxin-2",
    "pdb_title": "ALECT2 type Ib filament from renal biopsy tissue of an individual with ALECT2 amyloidosis",
    "method": "EM",
    "resolution": 1.95,
    "r_free": null,
    "spacegroup": "P 1",
    "deposit_date": "2025-09-02",
    "oligomeric_details": "trimeric",
    "oligomeric_count": 3,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 3,
    "n_aligned": 133,
    "af_span": "19-151",
    "seq_identity": 0.9925,
    "mismatches": [
      "I58V"
    ],
    "n_plddt90": 127,
    "mean_plddt_90": 97.88,
    "rmsd_plddt90": 21.624,
    "max_domain_rmsd_90": 21.733,
    "lddt_plddt90": 0.4494,
    "pae_viol_3A_90": 0.874,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 12.209,
    "worst_20res_range_90": "100-119",
    "n_high_dev_gt3A_res": 127,
    "high_dev_res_span": "21-151",
    "high_seg_internal_rmsd": 21.624,
    "low_seg_internal_rmsd": null,
    "inter_chain_contact_frac_high_dev": 1.0,
    "sym_mate_contact_frac_high_dev": 0.0,
    "inter_chain_contact_frac_low_dev": 0.0
  },
  {
    "pdb_id": "9ZMY",
    "uniprot": "Q9Y6G5",
    "gene": "COMMD10",
    "protein_name": "COMM domain-containing protein 10",
    "pdb_title": "Crystal structure of the human Commd10 HN domain in domain swapped conformation",
    "method": "X-ray",
    "resolution": 1.619,
    "r_free": 0.2411,
    "spacegroup": "P 21 21 21",
    "deposit_date": "2025-12-11",
    "oligomeric_details": "dimeric",
    "oligomeric_count": 2,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 2,
    "n_aligned": 114,
    "af_span": "12-125",
    "seq_identity": 1.0,
    "mismatches": [],
    "n_plddt90": 69,
    "mean_plddt_90": 92.15,
    "rmsd_plddt90": 18.73,
    "max_domain_rmsd_90": 18.551,
    "lddt_plddt90": 0.9877,
    "pae_viol_3A_90": 0.4615,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 0.375,
    "worst_20res_range_90": "87-107",
    "n_high_dev_gt3A_res": 68,
    "high_dev_res_span": "16-116",
    "high_seg_internal_rmsd": 18.865,
    "low_seg_internal_rmsd": null,
    "inter_chain_contact_frac_high_dev": 0.897,
    "sym_mate_contact_frac_high_dev": 0.456,
    "inter_chain_contact_frac_low_dev": 1.0
  },
  {
    "pdb_id": "9D1V",
    "uniprot": "P43320",
    "gene": "CRYBB2",
    "protein_name": "Beta-crystallin B2",
    "pdb_title": "Human Beta-B2 Crystallin",
    "method": "X-ray",
    "resolution": 2.0,
    "r_free": 0.2621,
    "spacegroup": "P 21 21 21",
    "deposit_date": "2024-08-07",
    "oligomeric_details": "tetrameric",
    "oligomeric_count": 4,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 4,
    "n_aligned": 187,
    "af_span": "15-201",
    "seq_identity": 1.0,
    "mismatches": [],
    "n_plddt90": 168,
    "mean_plddt_90": 96.83,
    "rmsd_plddt90": 15.789,
    "max_domain_rmsd_90": 15.74,
    "lddt_plddt90": 0.9376,
    "pae_viol_3A_90": 0.4784,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 10.388,
    "worst_20res_range_90": "93-117",
    "n_high_dev_gt3A_res": 163,
    "high_dev_res_span": "17-190",
    "high_seg_internal_rmsd": 16.024,
    "low_seg_internal_rmsd": null,
    "inter_chain_contact_frac_high_dev": 0.669,
    "sym_mate_contact_frac_high_dev": 0.282,
    "inter_chain_contact_frac_low_dev": 0.6
  },
  {
    "pdb_id": "8S1C",
    "uniprot": "Q13882",
    "gene": "PTK6",
    "protein_name": "Protein-tyrosine kinase 6",
    "pdb_title": "Intertwined dimer of the PTK6 SH3 domain",
    "method": "X-ray",
    "resolution": 1.75,
    "r_free": 0.2226,
    "spacegroup": "P 21 21 21",
    "deposit_date": "2024-02-15",
    "oligomeric_details": "dimeric",
    "oligomeric_count": 2,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 2,
    "n_aligned": 61,
    "af_span": "11-71",
    "seq_identity": 1.0,
    "mismatches": [],
    "n_plddt90": 40,
    "mean_plddt_90": 93.42,
    "rmsd_plddt90": 15.678,
    "max_domain_rmsd_90": 15.678,
    "lddt_plddt90": 0.9805,
    "pae_viol_3A_90": 0.5985,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 14.829,
    "worst_20res_range_90": "30-56",
    "n_high_dev_gt3A_res": 40,
    "high_dev_res_span": "12-69",
    "high_seg_internal_rmsd": 15.678,
    "low_seg_internal_rmsd": null,
    "inter_chain_contact_frac_high_dev": 1.0,
    "sym_mate_contact_frac_high_dev": 0.875,
    "inter_chain_contact_frac_low_dev": 0.0
  },
  {
    "pdb_id": "9HM2",
    "uniprot": "Q07157",
    "gene": "TJP1",
    "protein_name": "Tight junction protein 1",
    "pdb_title": "A swapped dimeric form of ZO1/TJP1 PDZ2 in complex with the C-terminal peptide from protein E of SARS-CoV-2",
    "method": "X-ray",
    "resolution": 1.72,
    "r_free": 0.2727,
    "spacegroup": "P 21 21 21",
    "deposit_date": "2024-12-06",
    "oligomeric_details": "tetrameric",
    "oligomeric_count": 4,
    "protein_entity_count": 2,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 4,
    "n_aligned": 83,
    "af_span": "1-1680",
    "seq_identity": 0.9759,
    "mismatches": [
      "M1G",
      "E264W"
    ],
    "n_plddt90": 43,
    "mean_plddt_90": 92.3,
    "rmsd_plddt90": 14.756,
    "max_domain_rmsd_90": 14.756,
    "lddt_plddt90": 0.9463,
    "pae_viol_3A_90": 0.3799,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 0.699,
    "worst_20res_range_90": "230-258",
    "n_high_dev_gt3A_res": 41,
    "high_dev_res_span": "186-260",
    "high_seg_internal_rmsd": 15.105,
    "low_seg_internal_rmsd": null,
    "inter_chain_contact_frac_high_dev": 0.902,
    "sym_mate_contact_frac_high_dev": 0.146,
    "inter_chain_contact_frac_low_dev": 1.0
  },
  {
    "pdb_id": "9UPZ",
    "uniprot": "Q9P0J7",
    "gene": "KCMF1",
    "protein_name": "E3 ubiquitin-protein ligase KCMF1",
    "pdb_title": "KCMF1 Zn-coordinating domains with RTGG peptide",
    "method": "X-ray",
    "resolution": 1.71,
    "r_free": 0.2357,
    "spacegroup": "P 43 3 2",
    "deposit_date": "2025-04-29",
    "oligomeric_details": "dimeric",
    "oligomeric_count": 2,
    "protein_entity_count": 2,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 2,
    "n_aligned": 124,
    "af_span": "2-381",
    "seq_identity": 0.9677,
    "mismatches": [
      "E68G",
      "A69G",
      "R137E",
      "A138L"
    ],
    "n_plddt90": 106,
    "mean_plddt_90": 95.78,
    "rmsd_plddt90": 12.263,
    "max_domain_rmsd_90": 12.263,
    "lddt_plddt90": 0.9301,
    "pae_viol_3A_90": 0.4405,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 0.554,
    "worst_20res_range_90": "94-115",
    "n_high_dev_gt3A_res": 102,
    "high_dev_res_span": "3-135",
    "high_seg_internal_rmsd": 12.497,
    "low_seg_internal_rmsd": null,
    "inter_chain_contact_frac_high_dev": 0.922,
    "sym_mate_contact_frac_high_dev": 0.892,
    "inter_chain_contact_frac_low_dev": 1.0
  },
  {
    "pdb_id": "9CX8",
    "uniprot": "Q9H479",
    "gene": "FN3K",
    "protein_name": "Fructosamine-3-kinase",
    "pdb_title": "Crystal structure of Human FN3K in apo-state",
    "method": "X-ray",
    "resolution": 1.67,
    "r_free": 0.2048,
    "spacegroup": "P 21 21 21",
    "deposit_date": "2024-07-30",
    "oligomeric_details": "dimeric",
    "oligomeric_count": 2,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 2,
    "n_aligned": 290,
    "af_span": "1-309",
    "seq_identity": 0.9897,
    "mismatches": [
      "L117G",
      "R118S",
      "E119S"
    ],
    "n_plddt90": 275,
    "mean_plddt_90": 96.77,
    "rmsd_plddt90": 8.938,
    "max_domain_rmsd_90": 8.962,
    "lddt_plddt90": 0.9616,
    "pae_viol_3A_90": 0.0681,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 13.524,
    "worst_20res_range_90": "8-36",
    "n_high_dev_gt3A_res": 176,
    "high_dev_res_span": "3-309",
    "high_seg_internal_rmsd": 11.061,
    "low_seg_internal_rmsd": 0.429,
    "inter_chain_contact_frac_high_dev": 0.506,
    "sym_mate_contact_frac_high_dev": 0.153,
    "inter_chain_contact_frac_low_dev": 0.263
  },
  {
    "pdb_id": "9E7C",
    "uniprot": "Q92734",
    "gene": "TFG",
    "protein_name": "Protein TFG",
    "pdb_title": "TRK-fused Gene (TFG) PB1 Domain D60A/D62R Variant",
    "method": "X-ray",
    "resolution": 1.906,
    "r_free": 0.25406,
    "spacegroup": "C 1 2 1",
    "deposit_date": "2024-11-01",
    "oligomeric_details": "monomeric",
    "oligomeric_count": 1,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 1,
    "n_aligned": 87,
    "af_span": "10-96",
    "seq_identity": 0.977,
    "mismatches": [
      "D60A",
      "D62R"
    ],
    "n_plddt90": 63,
    "mean_plddt_90": 94.66,
    "rmsd_plddt90": 7.802,
    "max_domain_rmsd_90": 7.802,
    "lddt_plddt90": 0.9437,
    "pae_viol_3A_90": 0.2147,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 5.049,
    "worst_20res_range_90": "66-86",
    "n_high_dev_gt3A_res": 32,
    "high_dev_res_span": "14-89",
    "high_seg_internal_rmsd": 10.602,
    "low_seg_internal_rmsd": 0.374,
    "inter_chain_contact_frac_high_dev": 0.906,
    "sym_mate_contact_frac_high_dev": 0.906,
    "inter_chain_contact_frac_low_dev": 0.742
  },
  {
    "pdb_id": "8XU6",
    "uniprot": "Q15326",
    "gene": "ZMYND11",
    "protein_name": "Zinc finger MYND domain-containing protein 11",
    "pdb_title": "Structural Insights into the Tumor Suppressor ZMYND11 Reveal Diverse Recognition Mechanisms",
    "method": "X-ray",
    "resolution": 1.628,
    "r_free": 0.2265,
    "spacegroup": "P 63 2 2",
    "deposit_date": "2024-01-12",
    "oligomeric_details": "monomeric",
    "oligomeric_count": 1,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 1,
    "n_aligned": 54,
    "af_span": "75-150",
    "seq_identity": 0.9815,
    "mismatches": [
      "K77M"
    ],
    "n_plddt90": 36,
    "mean_plddt_90": 94.72,
    "rmsd_plddt90": 6.902,
    "max_domain_rmsd_90": 6.902,
    "lddt_plddt90": 0.7914,
    "pae_viol_3A_90": 0.419,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 6.638,
    "worst_20res_range_90": "100-119",
    "n_high_dev_gt3A_res": 32,
    "high_dev_res_span": "100-146",
    "high_seg_internal_rmsd": 7.267,
    "low_seg_internal_rmsd": null,
    "inter_chain_contact_frac_high_dev": 0.969,
    "sym_mate_contact_frac_high_dev": 0.969,
    "inter_chain_contact_frac_low_dev": 1.0
  },
  {
    "pdb_id": "9SE9",
    "uniprot": "Q8IYT8",
    "gene": "ULK2",
    "protein_name": "Serine/threonine-protein kinase ULK2",
    "pdb_title": "Crystal structure of ULK2 in complex with inhibitor SBP-5147",
    "method": "X-ray",
    "resolution": 1.97,
    "r_free": 0.22975,
    "spacegroup": "P 1 21 1",
    "deposit_date": "2025-08-15",
    "oligomeric_details": "dimeric",
    "oligomeric_count": 2,
    "protein_entity_count": 1,
    "ligands": [
      "A1JNH (~{N}4-cyclopropyl-~{N}2-(1,2,3,4-te)"
    ],
    "used_chain": "B(B)",
    "n_chains_in_asu": 4,
    "n_aligned": 264,
    "af_span": "1-274",
    "seq_identity": 1.0,
    "mismatches": [],
    "n_plddt90": 201,
    "mean_plddt_90": 95.35,
    "rmsd_plddt90": 5.593,
    "max_domain_rmsd_90": 5.593,
    "lddt_plddt90": 0.9593,
    "pae_viol_3A_90": 0.1122,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 11.275,
    "worst_20res_range_90": "179-204",
    "n_high_dev_gt3A_res": 23,
    "high_dev_res_span": "10-232",
    "high_seg_internal_rmsd": 13.428,
    "low_seg_internal_rmsd": 0.708,
    "inter_chain_contact_frac_high_dev": 0.783,
    "sym_mate_contact_frac_high_dev": 0.217,
    "inter_chain_contact_frac_low_dev": 0.612
  },
  {
    "pdb_id": "9I0U",
    "uniprot": "Q9NZQ7",
    "gene": "CD274",
    "protein_name": "Programmed cell death 1 ligand 1",
    "pdb_title": "Structure of human PD-L1 in complex with clinically evaluated inhibitor",
    "method": "X-ray",
    "resolution": 1.46,
    "r_free": 0.202,
    "spacegroup": "P 2 21 21",
    "deposit_date": "2025-01-15",
    "oligomeric_details": "dimeric",
    "oligomeric_count": 2,
    "protein_entity_count": 1,
    "ligands": [
      "A1IZJ ((5~{S})-5-[[[5-[2-chloranyl-3-[2-ch)"
    ],
    "used_chain": "A(A)",
    "n_chains_in_asu": 2,
    "n_aligned": 126,
    "af_span": "18-241",
    "seq_identity": 0.9603,
    "mismatches": [
      "N135A",
      "E223A",
      "R238H",
      "T239H",
      "L241H"
    ],
    "n_plddt90": 117,
    "mean_plddt_90": 96.39,
    "rmsd_plddt90": 3.579,
    "max_domain_rmsd_90": 3.602,
    "lddt_plddt90": 0.9637,
    "pae_viol_3A_90": 0.0347,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 0.47,
    "worst_20res_range_90": "56-76",
    "n_high_dev_gt3A_res": 4,
    "high_dev_res_span": "135-224",
    "high_seg_internal_rmsd": null,
    "low_seg_internal_rmsd": 0.773,
    "inter_chain_contact_frac_high_dev": 1.0,
    "sym_mate_contact_frac_high_dev": 1.0,
    "inter_chain_contact_frac_low_dev": 0.788
  },
  {
    "pdb_id": "9T2E",
    "uniprot": "O95696",
    "gene": "BRD1",
    "protein_name": "Bromodomain-containing protein 1",
    "pdb_title": "Bromodomain containing protein 1 with crystal epitope mutations P566E:V569R",
    "method": "X-ray",
    "resolution": 1.71,
    "r_free": 0.2358,
    "spacegroup": "P 21 21 21",
    "deposit_date": "2025-10-22",
    "oligomeric_details": "monomeric",
    "oligomeric_count": 1,
    "protein_entity_count": 1,
    "ligands": [],
    "used_chain": "A(A)",
    "n_chains_in_asu": 2,
    "n_aligned": 123,
    "af_span": "184-676",
    "seq_identity": 0.9837,
    "mismatches": [
      "P566E",
      "V569R"
    ],
    "n_plddt90": 119,
    "mean_plddt_90": 96.05,
    "rmsd_plddt90": 14.947,
    "max_domain_rmsd_90": 3.097,
    "lddt_plddt90": 0.93,
    "pae_viol_3A_90": 0.0511,
    "n_pae_domains": 1,
    "worst_20res_rmsd_90": 3.281,
    "worst_20res_range_90": "559-578",
    "n_high_dev_gt3A_res": 96,
    "high_dev_res_span": "184-675",
    "high_seg_internal_rmsd": 16.601,
    "low_seg_internal_rmsd": 1.597,
    "inter_chain_contact_frac_high_dev": 0.719,
    "sym_mate_contact_frac_high_dev": 0.531,
    "inter_chain_contact_frac_low_dev": 0.609
  }
]
```
