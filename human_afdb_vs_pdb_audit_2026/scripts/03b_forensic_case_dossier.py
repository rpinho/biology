#!/usr/bin/env python3
"""
Step 3b (v2 - Court-Revised):
For every v2 reference-mapped PAE-cluster (avg 5.0 A) disagreement > 3.0 A,
perform a strict CA-only intrachain-to-interchain contact-replacement test:
  - Identify all AFDB intrachain CA-CA contacts (d_af < 8.0 A, |i-j| >= 6)
    that are broken in the experimental monomer (d_exp_intra > 10.0 A).
  - Test what fraction of those broken intrachain contacts are replaced in the
    experimental crystal/assembly by an equivalent interchain or crystallographic
    symmetry-mate CA-CA contact (d_exp_inter < 8.0 A, strictly CA atoms of the
    same UniProt residue index j on another chain or symmetry mate, excluding
    all waters, ions, and ligands).
"""
import json
import os
from pathlib import Path

import gemmi
import numpy as np
import requests

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
CACHE_DIR = Path(os.environ.get("AFDB_AUDIT_CACHE_DIR", str(BASE_DIR / ".cache")))
PDB_CACHE = CACHE_DIR / "pdb"
AFDB_CACHE = CACHE_DIR / "afdb"

# Import mapping helper from 02
import sys
sys.path.insert(0, str(BASE_DIR / "scripts"))
from importlib import import_module
s02 = import_module("02_align_and_score")

def contact_replacement_audit(rec, title):
    pdb_id = rec["pdb_id"]
    uniprot = rec["uniprot"]
    pdb_path = PDB_CACHE / f"{pdb_id}.cif.gz"
    af_cif_path = AFDB_CACHE / f"{uniprot}.cif"
    af_pae_path = AFDB_CACHE / f"{uniprot}_pae.json"

    intervals = s02.parse_struct_ref_seq_intervals(pdb_path, rec["entity_id"], uniprot)
    exp_data, _ = s02.extract_exp_chain(pdb_path, rec.get("asym_ids"), rec.get("auth_asym_ids"))
    exp_rows, used_chain = exp_data
    af_data, _ = s02.extract_afdb_chain(af_cif_path, af_pae_path)
    af_seq, af_xyz, af_plddt, af_resnums, resnum_to_idx, pae = af_data
    pairs, total_ref, seq_id, map_mode = s02.map_residues_via_ref_seq(exp_rows, af_seq, resnum_to_idx, intervals)

    af_idx = np.array([p[0] for p in pairs], dtype=np.int32)
    exp_idx = np.array([p[1] for p in pairs], dtype=np.int32)
    exp_xyz = np.array([r[1] for r in exp_rows], dtype=np.float64)

    # Restrict to pLDDT >= 90
    m90 = af_plddt[af_idx] >= 90.0
    af_idx90 = af_idx[m90]
    exp_idx90 = exp_idx[m90]
    P90 = af_xyz[af_idx90]
    Q90 = exp_xyz[exp_idx90]
    af_nums90 = af_resnums[af_idx90]

    # Map label_seq -> UniProt resnum directly from the validated reference pairs
    lseq_to_unp = {int(exp_rows[i_exp][2]): int(af_resnums[i_af]) for i_af, i_exp in pairs}

    st = gemmi.read_structure(str(pdb_path))
    model = st[0]
    target_chain_name = used_chain.split("(")[0]
    asym_set = set(rec.get("asym_ids") or [])
    auth_set = set(rec.get("auth_asym_ids") or [])

    # Build NeighborSearch strictly on CA atoms (copy model with CA-only)
    st_ca = st.clone()
    for ch in st_ca[0]:
        for res in ch:
            for i in range(len(res) - 1, -1, -1):
                if res[i].name != "CA":
                    del res[i]
    ns = gemmi.NeighborSearch(st_ca[0], st_ca.cell, 8.5).populate()

    # Check AFDB intrachain CA-CA contacts (< 8.0 A, |u_i - u_j| >= 6) broken in exp monomer (> 10.0 A)
    n = len(P90)
    D_af = np.linalg.norm(P90[:, None, :] - P90[None, :, :], axis=-1)
    D_exp = np.linalg.norm(Q90[:, None, :] - Q90[None, :, :], axis=-1)
    sep = np.abs(af_nums90[:, None] - af_nums90[None, :])

    broken_pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if sep[i, j] >= 6 and D_af[i, j] < 8.0 and D_exp[i, j] > 10.0:
                broken_pairs.append((i, j))

    replaced_exact_partner = 0
    replaced_any_inter_ca = 0
    for i, j in broken_pairs:
        ui, uj = int(af_nums90[i]), int(af_nums90[j])
        pos_i = gemmi.Position(*Q90[i])
        marks = ns.find_atoms(pos_i, '\0', radius=8.0)
        found_exact = False
        found_any = False
        for mk in marks:
            cra = mk.to_cra(st_ca[0])
            is_other = (mk.image_idx != 0) or (cra.chain.name != target_chain_name)
            if not is_other:
                continue
            # Strictly restrict exact partner check to chains belonging to the SAME entity
            if auth_set and cra.chain.name not in auth_set:
                continue
            found_any = True
            if lseq_to_unp.get(int(cra.residue.label_seq)) == uj:
                found_exact = True
                break
        if found_exact:
            replaced_exact_partner += 1
        if found_any:
            replaced_any_inter_ca += 1

    n_broken = len(broken_pairs)
    return {
        "pdb_id": pdb_id,
        "uniprot": uniprot,
        "gene": rec.get("uniprot_gene"),
        "pdb_title": title,
        "method": rec["method"],
        "resolution": rec["resolution"],
        "deposit_date": rec["deposit_date"],
        "oligomeric_details": rec.get("oligomeric_details"),
        "af_res_span": rec["af_res_span"],
        "n_plddt90": rec["n_plddt90"],
        "rmsd_plddt90": round(rec["rmsd_plddt90"], 3),
        "max_domain_rmsd_90_avg5": round(rec["max_domain_rmsd_90"], 3),
        "max_domain_rmsd_90_avg3": round(rec["max_domain_rmsd_90_avg3"], 3) if rec["max_domain_rmsd_90_avg3"] is not None else None,
        "max_domain_rmsd_90_comp5": round(rec["max_domain_rmsd_90_comp5"], 3) if rec["max_domain_rmsd_90_comp5"] is not None else None,
        "lddt_plddt90": round(rec["lddt_plddt90"], 4),
        "n_broken_af_intrachain_contacts": n_broken,
        "n_replaced_by_exact_interchain_partner_res": replaced_exact_partner,
        "frac_exact_domain_swap_replacement": round(replaced_exact_partner / n_broken, 3) if n_broken > 0 else None,
        "frac_any_interchain_ca_contact": round(replaced_any_inter_ca / n_broken, 3) if n_broken > 0 else None,
    }

def main():
    with open(DATA_DIR / "enriched_results.json") as f:
        all_rows = json.load(f)["results"]
    cases = [r for r in all_rows if r.get("max_domain_rmsd_90") is not None and r["max_domain_rmsd_90"] > 3.0]
    cases.sort(key=lambda x: (not x.get("is_primary_uniprot_rep_v2", False), -x["max_domain_rmsd_90"]))
    pdbs = sorted({r["pdb_id"] for r in cases})
    gql = """query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id struct { title } } }"""
    resp = requests.post("https://data.rcsb.org/graphql", json={"query": gql, "variables": {"ids": pdbs}}, timeout=30).json()
    titles = {e["rcsb_id"]: (e.get("struct") or {}).get("title", "") for e in resp["data"]["entries"]}

    out = []
    for r in cases:
        d = contact_replacement_audit(r, titles.get(r["pdb_id"], ""))
        d["is_primary"] = bool(r.get("is_primary_uniprot_rep_v2", False))
        out.append(d)
        tag = "PRI" if d["is_primary"] else "ALL"
        print(f"[{tag}] {d['pdb_id']} ({d['gene']:8s}) | avg5={d['max_domain_rmsd_90_avg5']:6.3f}A | lDDT90={d['lddt_plddt90']:.4f} | "
              f"brokenIntra={d['n_broken_af_intrachain_contacts']:3d} exactSwapRepl={d['n_replaced_by_exact_interchain_partner_res']:3d} "
              f"({d['frac_exact_domain_swap_replacement']}) | oligo={d['oligomeric_details']} | {d['pdb_title'][:50]}")

    with open(DATA_DIR / "forensic_dossiers_v2_contact_replacement.json", "w") as f:
        json.dump([d for d in out if d["is_primary"]], f, indent=2)
    with open(DATA_DIR / "forensic_dossiers_v2_all20_chains.json", "w") as f:
        json.dump(out, f, indent=2)

if __name__ == "__main__":
    main()
