#!/usr/bin/env python3
"""
Fetch the complete 2022-2026 RCSB PDB census of X-ray diffraction and
Electron Microscopy entries declaring an initial refinement model
('in silico model' or 'experimental model').

Zero synthetic data. 100% live RCSB PDB Search v2 + GraphQL API.
"""
import concurrent.futures
import datetime
import hashlib
import json
import os
import sys
import time
import urllib.request

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
os.makedirs(OUT_DIR, exist_ok=True)

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
GQL_URL = "https://data.rcsb.org/graphql"

GQL_QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    exptl { method }
    rcsb_accession_info {
      deposit_date
      initial_release_date
    }
    pdbx_deposit_group {
      group_id
    }
    rcsb_entry_info {
      resolution_combined
      molecular_weight
      deposited_polymer_monomer_count
      polymer_entity_count_protein
      polymer_entity_count_nucleic_acid
      nonpolymer_entity_count
      cis_peptide_count
      experimental_method_count
    }
    pdbx_initial_refinement_model {
      type
      source_name
      accession_code
    }
    pdbx_vrpt_summary_geometry {
      clashscore
      percent_ramachandran_outliers
      percent_rotamer_outliers
      bonds_RMSZ
      angles_RMSZ
    }
    pdbx_vrpt_summary_diffraction {
      DCC_R
      DCC_Rfree
      EDS_R
      Fo_Fc_correlation
      EDS_res_high
      percent_RSRZ_outliers
    }
    pdbx_vrpt_summary_em {
      Q_score
      atom_inclusion_all_atoms
      atom_inclusion_backbone
      author_provided_fsc_resolution_by_cutoff_pt_143
    }
    refine {
      ls_R_factor_R_work
      ls_R_factor_R_free
      B_iso_mean
    }
    software {
      name
      classification
    }
  }
}
"""


def post_json(url, payload, retries=4, timeout=45):
    data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, data=data, headers={"Content-Type": "application/json"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))


def fetch_ids(method, mtype, date_from="2022-01-01T00:00:00Z", date_to="2026-12-31T23:59:59Z"):
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": method,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "pdbx_initial_refinement_model.type",
                        "operator": "exact_match",
                        "value": mtype,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_accession_info.deposit_date",
                        "operator": "range",
                        "value": {
                            "from": date_from,
                            "include_lower": True,
                            "to": date_to,
                            "include_upper": True,
                        },
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"return_all_hits": True},
    }
    res = post_json(SEARCH_URL, q, timeout=60)
    ids = [r["identifier"] for r in res.get("result_set", [])]
    return ids, res.get("total_count", len(ids))


def fetch_batch(batch_ids):
    res = post_json(GQL_URL, {"query": GQL_QUERY, "variables": {"ids": batch_ids}}, timeout=60)
    if "errors" in res:
        raise RuntimeError(f"GraphQL errors: {res['errors'][:2]}")
    return res["data"]["entries"]


def main():
    t0 = time.time()
    all_ids = set()
    query_counts = {}
    for method in ["X-RAY DIFFRACTION", "ELECTRON MICROSCOPY"]:
        for mtype in ["in silico model", "experimental model"]:
            ids, total = fetch_ids(method, mtype)
            query_counts[f"{method}|{mtype}"] = {"returned": len(ids), "total_count": total}
            all_ids.update(ids)
            print(f"[SEARCH] {method:20s} | {mtype:20s} -> {len(ids)} (total={total})", flush=True)

    sorted_ids = sorted(all_ids)
    print(f"[SEARCH] Unique PDB IDs to fetch: {len(sorted_ids)}", flush=True)

    batch_size = 400
    batches = [sorted_ids[i : i + batch_size] for i in range(0, len(sorted_ids), batch_size)]
    entries = []
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(fetch_batch, b) for b in batches]
        for fut in concurrent.futures.as_completed(futs):
            chunk = fut.result()
            entries.extend([e for e in chunk if e is not None])
            done += 1
            if done % 20 == 0 or done == len(batches):
                print(f"[GQL] Batch {done}/{len(batches)} | entries={len(entries)}", flush=True)

    entries.sort(key=lambda e: e["rcsb_id"])
    raw_path = os.path.join(OUT_DIR, "rcsb_census_2022_2026.jsonl")
    with open(raw_path, "w", encoding="utf-8") as f:
        for e in entries:
            f.write(json.dumps(e, separators=(",", ":")) + "\n")

    h = hashlib.sha256()
    with open(raw_path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)

    meta = {
        "fetched_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "elapsed_sec": round(time.time() - t0, 2),
        "query_counts": query_counts,
        "unique_ids_requested": len(sorted_ids),
        "entries_written": len(entries),
        "raw_jsonl": raw_path,
        "sha256": h.hexdigest(),
    }
    meta_path = os.path.join(OUT_DIR, "fetch_receipt.json")
    with open(meta_path, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)
    print(json.dumps(meta, indent=2), flush=True)


if __name__ == "__main__":
    main()
