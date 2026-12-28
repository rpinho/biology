#!/usr/bin/env python3
"""Query total released RCSB PDB entries per method and deposit year (2022-2026) for tag coverage."""
import json
import os
import urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(BASE, "data", "tag_coverage.json")
SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"


def total_released(method, yr):
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "text", "parameters": {"attribute": "exptl.method", "operator": "exact_match", "value": method}},
                {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.deposit_date", "operator": "range", "value": {"from": f"{yr}-01-01T00:00:00Z", "include_lower": True, "to": f"{yr}-12-31T23:59:59Z", "include_upper": True}}},
            ],
        },
        "return_type": "entry",
        "request_options": {"return_counts": True},
    }
    req = urllib.request.Request(SEARCH_URL, data=json.dumps(q).encode("utf-8"), headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=20) as r:
        return json.loads(r.read().decode("utf-8")).get("total_count", 0)


def main():
    cov = {m: {str(y): total_released(m, y) for y in range(2022, 2027)} for m in ["X-RAY DIFFRACTION", "ELECTRON MICROSCOPY"]}
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(cov, f, indent=2)
    print("Wrote:", OUT_PATH)


if __name__ == "__main__":
    main()
