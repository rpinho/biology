#!/usr/bin/env python3
"""
Step 1: Fetch all 2024-2026 high-resolution (<= 2.0 A) human protein polymer entities
from RCSB PDB Search + GraphQL Data API, pair with canonical AlphaFold DB predictions,
and output both the non-redundant 1-per-UniProt cohort and the full multi-state chain cohort
(capped at max 5 distinct PDB entries per UniProt to prevent fragment-screen dominance,
prioritizing highest resolution + apo/holo/complex diversity).
"""
import json
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import requests

OUT_DIR = Path(__file__).resolve().parent.parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
GQL_URL = "https://data.rcsb.org/graphql"
AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"

COMMON_CRYSTALLANTS = {
    "HOH", "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "DMS", "ACT",
    "CL", "NA", "K", "MG", "CA", "ZN", "MN", "FE", "CU", "NI", "CO", "BR", "IOD",
    "FMT", "MES", "TRS", "EPE", "CIT", "TAR", "MPD", "BME", "DTT", "NO3", "ACY",
    "NH4", "UNX", "UNL", "IMD", "MLI", "SUC", "TRE", "BCT", "SCN", "AZI", "FLC",
    "ACE", "NME", "MSE", "TRS", "HEZ", "P6G", "1PG", "2PE", "PG0"
}

def fetch_all_rcsb_entity_ids():
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entity_source_organism.taxonomy_lineage.id", "operator": "exact_match", "value": "9606"}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.deposit_date", "operator": "greater_or_equal", "value": "2024-01-01T00:00:00Z"}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.deposit_date", "operator": "less_or_equal", "value": "2026-12-31T23:59:59Z"}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 2.0}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "entity_poly.rcsb_entity_polymer_type", "operator": "exact_match", "value": "Protein"}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name", "operator": "exact_match", "value": "UniProt"}}
            ]
        },
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 10000}}
    }
    r = requests.post(SEARCH_URL, json=query, timeout=60)
    r.raise_for_status()
    data = r.json()
    ids = [x["identifier"] for x in data.get("result_set", [])]
    print(f"[RCSB Search] total_count={data.get('total_count')}, fetched={len(ids)}")
    return ids

GQL_QUERY = """
query($ids: [String!]!) {
  polymer_entities(entity_ids: $ids) {
    rcsb_id
    rcsb_polymer_entity {
      pdbx_description
      pdbx_mutation
      formula_weight
    }
    rcsb_polymer_entity_container_identifiers {
      entry_id
      entity_id
      auth_asym_ids
      asym_ids
      uniprot_ids
      reference_sequence_identifiers {
        database_name
        database_accession
      }
    }
    entity_poly {
      pdbx_seq_one_letter_code_can
      rcsb_sample_sequence_length
      rcsb_mutation_count
    }
    rcsb_entity_source_organism {
      ncbi_taxonomy_id
      ncbi_scientific_name
    }
    entry {
      rcsb_id
      rcsb_accession_info {
        deposit_date
        initial_release_date
      }
      rcsb_entry_info {
        resolution_combined
        experimental_method
        polymer_entity_count_protein
        nonpolymer_entity_count
        polymer_composition
      }
      refine {
        ls_R_factor_R_free
        ls_R_factor_R_work
      }
      assemblies {
        rcsb_assembly_info {
          polymer_entity_instance_count_protein
        }
        pdbx_struct_assembly {
          oligomeric_details
          oligomeric_count
        }
      }
      nonpolymer_entities {
        nonpolymer_comp {
          chem_comp {
            id
            name
            type
          }
        }
      }
    }
  }
}
"""

def fetch_graphql_metadata(entity_ids, batch_size=200):
    results = []
    sess = requests.Session()
    for i in range(0, len(entity_ids), batch_size):
        batch = entity_ids[i:i+batch_size]
        for attempt in range(3):
            try:
                r = sess.post(GQL_URL, json={"query": GQL_QUERY, "variables": {"ids": batch}}, timeout=60)
                r.raise_for_status()
                j = r.json()
                if "errors" in j and not j.get("data"):
                    raise RuntimeError(j["errors"])
                ents = j["data"]["polymer_entities"]
                results.extend([e for e in ents if e is not None])
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(2)
        if (i // batch_size) % 5 == 0:
            print(f"[GraphQL] fetched {min(i+batch_size, len(entity_ids))}/{len(entity_ids)}")
    return results

def filter_and_select(entities, max_per_uniprot=5):
    by_pdb_uniprot = {}
    stats = defaultdict(int)
    stats["total_entities"] = len(entities)

    for e in entities:
        cid = e["rcsb_polymer_entity_container_identifiers"]
        u_ids = cid.get("uniprot_ids") or []
        if not u_ids:
            refs = cid.get("reference_sequence_identifiers") or []
            u_ids = [x["database_accession"] for x in refs if x.get("database_name") == "UniProt" and x.get("database_accession")]
        u_ids = sorted(set(u_ids))
        if len(u_ids) == 0:
            stats["skipped_no_uniprot"] += 1
            continue
        if len(u_ids) > 1:
            stats["skipped_multi_uniprot"] += 1
            continue
        uniprot_raw = u_ids[0]
        uniprot = uniprot_raw.split("-")[0]

        orgs = e.get("rcsb_entity_source_organism") or []
        tax_ids = {o.get("ncbi_taxonomy_id") for o in orgs if o.get("ncbi_taxonomy_id") is not None}
        if tax_ids and tax_ids != {9606}:
            stats["skipped_non_human_primary"] += 1
            continue

        entry = e.get("entry") or {}
        einfo = entry.get("rcsb_entry_info") or {}
        method = einfo.get("experimental_method") or ""
        if method not in ("X-ray", "EM"):
            stats["skipped_method"] += 1
            continue
        res_list = einfo.get("resolution_combined") or []
        if not res_list:
            stats["skipped_no_res"] += 1
            continue
        resolution = float(res_list[0])
        if resolution > 2.0:
            stats["skipped_res_gt_2"] += 1
            continue

        epoly = e.get("entity_poly") or {}
        seq = (epoly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "").strip()
        seq_len = len(seq)
        if seq_len < 50:
            stats["skipped_short_seq"] += 1
            continue
        mut_count = epoly.get("rcsb_mutation_count") or 0
        if mut_count / max(seq_len, 1) > 0.05:
            stats["skipped_high_mutation"] += 1
            continue

        acc_info = entry.get("rcsb_accession_info") or {}
        dep_date = (acc_info.get("deposit_date") or "")[:10]
        rel_date = (acc_info.get("initial_release_date") or "")[:10]

        refine = entry.get("refine") or []
        r_free = refine[0].get("ls_R_factor_R_free") if (refine and isinstance(refine, list)) else None

        assemblies = entry.get("assemblies") or []
        oligo_count = None
        oligo_details = None
        if assemblies:
            psa = assemblies[0].get("pdbx_struct_assembly") or {}
            oligo_count = psa.get("oligomeric_count")
            oligo_details = psa.get("oligomeric_details")

        nonpoly = entry.get("nonpolymer_entities") or []
        ligands = []
        for np_e in nonpoly:
            cc = ((np_e.get("nonpolymer_comp") or {}).get("chem_comp") or {})
            lid = cc.get("id")
            if lid and lid not in COMMON_CRYSTALLANTS:
                ligands.append({"id": lid, "name": cc.get("name", "")})

        rec = {
            "uniprot": uniprot,
            "uniprot_raw": uniprot_raw,
            "entity_rcsb_id": e["rcsb_id"],
            "pdb_id": cid["entry_id"],
            "entity_id": cid["entity_id"],
            "auth_asym_ids": cid.get("auth_asym_ids") or [],
            "asym_ids": cid.get("asym_ids") or [],
            "description": (e.get("rcsb_polymer_entity") or {}).get("pdbx_description", ""),
            "mutation_note": (e.get("rcsb_polymer_entity") or {}).get("pdbx_mutation"),
            "mutation_count": mut_count,
            "seq_len": seq_len,
            "resolution": resolution,
            "method": method,
            "r_free": r_free,
            "deposit_date": dep_date,
            "release_date": rel_date,
            "protein_entity_count": einfo.get("polymer_entity_count_protein"),
            "oligomeric_count": oligo_count,
            "oligomeric_details": oligo_details,
            "ligands": ligands,
            "has_drug_or_cofactor_ligand": len(ligands) > 0,
            "is_complex": (einfo.get("polymer_entity_count_protein") or 1) > 1 or (oligo_count is not None and int(oligo_count) > 1),
        }

        pk = (rec["pdb_id"], uniprot)
        rank_key = (round(resolution, 3), -seq_len, mut_count, rec["entity_id"])
        if pk not in by_pdb_uniprot or rank_key < by_pdb_uniprot[pk][0]:
            by_pdb_uniprot[pk] = (rank_key, rec)

    # Group by UniProt
    by_uniprot = defaultdict(list)
    for (_, rec) in by_pdb_uniprot.values():
        by_uniprot[rec["uniprot"]].append(rec)

    stats["unique_pdb_uniprot_pairs"] = len(by_pdb_uniprot)
    stats["unique_uniprot_total"] = len(by_uniprot)

    selected = []
    for u in sorted(by_uniprot.keys()):
        recs = by_uniprot[u]
        recs.sort(key=lambda r: (round(r["resolution"], 3), -r["seq_len"], r["mutation_count"], r["pdb_id"]))
        # Primary 1-per-UniProt representative is always recs[0]
        recs[0]["is_primary_uniprot_rep"] = True
        chosen = [recs[0]]
        chosen_pdbs = {recs[0]["pdb_id"]}

        # Add state diversity (apo monomer, holo ligand, protein complex) up to max_per_uniprot
        for pred in [
            lambda r: not r["has_drug_or_cofactor_ligand"] and not r["is_complex"],
            lambda r: r["has_drug_or_cofactor_ligand"],
            lambda r: r["is_complex"],
        ]:
            if len(chosen) >= max_per_uniprot:
                break
            for r in recs[1:]:
                if r["pdb_id"] not in chosen_pdbs and pred(r):
                    r["is_primary_uniprot_rep"] = False
                    chosen.append(r)
                    chosen_pdbs.add(r["pdb_id"])
                    break

        for r in recs[1:]:
            if len(chosen) >= max_per_uniprot:
                break
            if r["pdb_id"] not in chosen_pdbs:
                r["is_primary_uniprot_rep"] = False
                chosen.append(r)
                chosen_pdbs.add(r["pdb_id"])

        selected.extend(chosen)

    stats["selected_chains_before_afdb"] = len(selected)
    print(f"[Filter] {json.dumps(dict(stats), indent=2)}")
    return selected, sorted(by_uniprot.keys()), dict(stats)

def query_afdb_one(u):
    try:
        r = requests.get(AFDB_API.format(uniprot=u), timeout=20)
        if r.status_code != 200:
            return u, None, f"http_{r.status_code}"
        arr = r.json()
        if not arr:
            return u, None, "empty"
        # Look strictly for canonical non-fragmented model AF-{u}-F1 (no AF-{u}-F2)
        canonical_frags = [x for x in arr if x.get("uniprotAccession") == u]
        if not canonical_frags:
            return u, None, "no_canonical_acc"
        if len(canonical_frags) > 1:
            return u, None, f"multi_frag_{len(canonical_frags)}"
        af = canonical_frags[0]
        if af.get("taxId") != 9606:
            return u, None, f"tax_{af.get('taxId')}"
        return u, {
            "afdb_entry_id": af.get("entryId"),
            "afdb_version": af.get("latestVersion"),
            "afdb_model_created_date": (af.get("modelCreatedDate") or "")[:10],
            "afdb_tool_used": af.get("toolUsed"),
            "afdb_gene": af.get("gene"),
            "afdb_uniprot_desc": af.get("uniprotDescription"),
            "afdb_seq_len": len(af.get("uniprotSequence") or ""),
            "afdb_global_plddt": af.get("globalMetricValue"),
            "afdb_cif_url": af.get("cifUrl"),
            "afdb_pae_url": af.get("paeDocUrl"),
            "afdb_is_reviewed": af.get("isReviewed"),
        }, "ok"
    except Exception as exc:
        return u, None, f"err_{type(exc).__name__}"

def main():
    ids = fetch_all_rcsb_entity_ids()
    entities = fetch_graphql_metadata(ids)
    selected, unique_uniprots, filter_stats = filter_and_select(entities, max_per_uniprot=5)

    print(f"[AFDB] Querying AlphaFold DB API for {len(unique_uniprots)} unique human UniProt IDs...")
    afdb_map = {}
    afdb_status = defaultdict(int)
    with ThreadPoolExecutor(max_workers=24) as ex:
        futs = [ex.submit(query_afdb_one, u) for u in unique_uniprots]
        done = 0
        for f in as_completed(futs):
            u, info, status = f.result()
            afdb_status[status] += 1
            if info is not None:
                afdb_map[u] = info
            done += 1
            if done % 250 == 0 or done == len(unique_uniprots):
                print(f"[AFDB] {done}/{len(unique_uniprots)} queried (matched={len(afdb_map)})")

    matched = []
    for rec in selected:
        if rec["uniprot"] in afdb_map:
            rec.update(afdb_map[rec["uniprot"]])
            matched.append(rec)

    n_primary = sum(1 for r in matched if r["is_primary_uniprot_rep"])
    summary = {
        "rcsb_total_entities_2024_2026_human_le2A": len(ids),
        "filter_stats": filter_stats,
        "afdb_query_status": dict(afdb_status),
        "matched_unique_uniprots": n_primary,
        "matched_total_chains": len(matched),
    }
    print(f"[DONE] {json.dumps(summary, indent=2)}")
    with open(OUT_DIR / "census_manifest.json", "w") as f:
        json.dump({"summary": summary, "pairs": matched}, f, indent=2)

if __name__ == "__main__":
    main()
