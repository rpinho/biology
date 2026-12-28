#!/usr/bin/env python3
"""
Fetch supplementary metadata for the 43,501 RCSB PDB census entries:
- Paper/citation cluster key (DOI or PubMed ID, falling back to hashed senior author + release year)
- Hashed senior-author lab cluster key (SHA256-truncated, zero personal names stored)
- Cryo-EM refinement software (em_software)
- X-ray solvent content (exptl_crystal.density_percent_sol)
"""
import concurrent.futures
import hashlib
import json
import os
import time
import urllib.request

RAW_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/rcsb_census_2022_2026.jsonl")
OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/rcsb_cluster_meta.jsonl")
GQL_URL = "https://data.rcsb.org/graphql"

GQL_QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    rcsb_primary_citation {
      pdbx_database_id_DOI
      pdbx_database_id_PubMed
      title
    }
    audit_author {
      name
    }
    exptl_crystal {
      density_percent_sol
    }
    em_software {
      name
      category
    }
  }
}
"""


def post_json(payload, retries=4, timeout=45):
    data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(GQL_URL, data=data, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))


def short_hash(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:12]


def extract_em_sw(sw_list):
    if not sw_list:
        return "unknown"
    ref_names = []
    for s in sw_list:
        cat = (s.get("category") or "").upper()
        nm = (s.get("name") or "").upper()
        if ("REFINEMENT" in cat or "MODEL" in cat) and nm:
            ref_names.append(nm)
    joined = "|".join(ref_names)
    if "PHENIX" in joined:
        return "PHENIX"
    if "REFMAC" in joined or "SERVALCAT" in joined:
        return "REFMAC_SERVALCAT"
    if "ISOLDE" in joined:
        return "ISOLDE"
    if "COOT" in joined:
        return "COOT"
    if "ROSETTA" in joined:
        return "ROSETTA"
    return "OTHER" if ref_names else "unknown"


def fetch_batch(batch_ids):
    res = post_json({"query": GQL_QUERY, "variables": {"ids": batch_ids}})
    if "errors" in res:
        raise RuntimeError(f"GQL errors: {res['errors'][:2]}")
    out = []
    for e in res["data"]["entries"]:
        if not e:
            continue
        cit = e.get("rcsb_primary_citation") or {}
        doi = (cit.get("pdbx_database_id_DOI") or "").strip().lower()
        pmid = str(cit.get("pdbx_database_id_PubMed") or "").strip()
        title = (cit.get("title") or "").strip().lower()
        authors = e.get("audit_author") or []
        last_author = (authors[-1].get("name") or "").strip().lower() if authors else ""
        lab_cluster = "lab_" + short_hash(last_author) if last_author else "lab_unk_" + e["rcsb_id"]
        if doi:
            paper_cluster = "doi_" + short_hash(doi)
        elif pmid:
            paper_cluster = "pmid_" + pmid
        elif title and title != "to be published":
            paper_cluster = "title_" + short_hash(title)
        else:
            paper_cluster = lab_cluster

        cryst = e.get("exptl_crystal") or []
        solv = cryst[0].get("density_percent_sol") if cryst and isinstance(cryst[0], dict) else None
        em_sw = extract_em_sw(e.get("em_software"))
        out.append({
            "rcsb_id": e["rcsb_id"],
            "paper_cluster": paper_cluster,
            "lab_cluster": lab_cluster,
            "solvent_pct": solv,
            "em_refinement_sw": em_sw,
        })
    return out


def main():
    t0 = time.time()
    ids = []
    with open(RAW_PATH, "r", encoding="utf-8") as f:
        for line in f:
            ids.append(json.loads(line)["rcsb_id"])
    ids.sort()
    batches = [ids[i : i + 400] for i in range(0, len(ids), 400)]
    rows = []
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for chunk in ex.map(fetch_batch, batches):
            rows.extend(chunk)
            done += 1
            if done % 25 == 0 or done == len(batches):
                print(f"[META] {done}/{len(batches)} | rows={len(rows)}", flush=True)
    rows.sort(key=lambda r: r["rcsb_id"])
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r, separators=(",", ":")) + "\n")
    print(f"Done in {time.time() - t0:.1f}s -> {OUT_PATH} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
