#!/usr/bin/env python3
"""
Step 2b: Build verified-context dossiers for Check A (including single-cell table
fractions & CI impossibilities) and Check B (all 67 candidate outcome-drift trials)
for independent cross-lab Blue/Red Court review (Opus 5.6 + GPT-6.3 Astra).
"""

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
DATA_DIR = BASE_DIR / "data"


def clean_cell(elem):
    if elem is None:
        return ""
    txt = " ".join(s for s in elem.itertext() if s)
    txt = re.sub(r"\s+", " ", txt).strip()
    txt = re.sub(r"\s+([,.;:)\]])", r"\1", txt)
    txt = re.sub(r"([(\[])\s+", r"\1", txt)
    return txt


def scan_table_cells_strict(pmcid):
    """Scan individual XML table cells (zero colspan ambiguity) for k/N (pct%) and est (lo-hi) impossibilities."""
    path = RAW_DIR / "pmc_xml" / f"{pmcid}.xml"
    root = ET.parse(path).getroot()

    frac_pat = re.compile(r"\b(\d{1,5})\s*/\s*(\d{1,5})\s*\(\s*(\d{1,3}(?:\.\d{1,2})?)\s*%?\s*\)")
    ci_pat = re.compile(
        r"(\d+\.\d+)\s*\(\s*(?:95%\s*CI\s*[:=,]?\s*)?(\d+\.\d+)\s*(?:–|—|-|to|,)\s*(\d+\.\d+)\s*\)"
    )

    hits = []
    for tw in root.findall(".//table-wrap"):
        label = clean_cell(tw.find("label"))
        caption = clean_cell(tw.find("caption"))
        # Check if table caption/headers mention HR/OR/RR/ratio/95% CI
        tbl_text_head = caption + " " + " ".join(clean_cell(th) for th in tw.findall(".//thead//th"))
        has_ci_context = bool(re.search(r"95%\s*CI|confidence interval|hazard ratio|odds ratio|risk ratio|relative risk", tbl_text_head, re.I))

        for tr in tw.findall(".//tbody//tr"):
            cells = [clean_cell(c) for c in list(tr) if c.tag in ("th", "td")]
            if not cells:
                continue
            row_label = cells[0]
            for ci_idx, cell in enumerate(cells[1:], start=1):
                # 1. Exact k/N (pct%) inside a single cell
                for m in frac_pat.finditer(cell):
                    k, n, pct_s = int(m.group(1)), int(m.group(2)), m.group(3)
                    pct = float(pct_s)
                    if n < 10 or k > n or n > 50000:
                        if k > n and n >= 10 and n <= 50000:
                            hits.append({
                                "type": "A1_TABLE_CELL_K_GT_N",
                                "table": label, "caption": caption[:140],
                                "row_label": row_label[:120], "cell": cell,
                                "k": k, "n": n, "reported_pct": pct,
                            })
                        continue
                    calc = 100.0 * k / n
                    diff = abs(pct - calc)
                    if diff >= 1.5:
                        hits.append({
                            "type": "A1_TABLE_CELL_FRACTION_PCT",
                            "table": label, "caption": caption[:140],
                            "row_label": row_label[:120], "cell": cell,
                            "k": k, "n": n, "reported_pct": pct,
                            "calc_pct": round(calc, 3), "abs_diff_pp": round(diff, 3),
                        })

                # 2. Exact est (lo-hi) inside a single cell when table has CI context
                if has_ci_context:
                    for m in ci_pat.finditer(cell):
                        est, lo, hi = float(m.group(1)), float(m.group(2)), float(m.group(3))
                        # Skip median (IQR) or range if row label says median/IQR/range/age/mean
                        if re.search(r"\b(median|iqr|interquartile|range|mean|sd|age|duration|follow-up|months|years|days)\b", row_label, re.I):
                            continue
                        if lo > hi and not (lo > 10 and hi < 10):  # avoid weird formatting
                            hits.append({
                                "type": "A2_TABLE_CELL_INVERTED_CI",
                                "table": label, "caption": caption[:140],
                                "row_label": row_label[:120], "cell": cell,
                                "est": est, "ci_low": lo, "ci_high": hi,
                            })
                        elif lo <= hi and (est < lo - 0.01 or est > hi + 0.01) and est < 50 and hi < 100:
                            hits.append({
                                "type": "A2_TABLE_CELL_EST_OUTSIDE_CI",
                                "table": label, "caption": caption[:140],
                                "row_label": row_label[:120], "cell": cell,
                                "est": est, "ci_low": lo, "ci_high": hi,
                            })
    return hits


def main():
    with open(DATA_DIR / "forensics_raw_candidates.json") as f:
        raw = json.load(f)

    check_a_dossier = []
    check_b_dossier = []

    for t in raw["trials"]:
        tbl_hits = scan_table_cells_strict(t["pmcid"])
        a_items = t["check_a1"] + t["check_a2"] + t["check_a3"] + tbl_hits
        if a_items:
            check_a_dossier.append({
                "nct_id": t["nct_id"],
                "pmid": t["pmid"],
                "pmcid": t["pmcid"],
                "pub_year": t["pub_year"],
                "journal": t["journal"],
                "doi": t["doi"],
                "article_title": t["article_title"],
                "flags": a_items,
            })

        b = t["check_b"]
        if b.get("drift_flags"):
            check_b_dossier.append({
                "nct_id": t["nct_id"],
                "pmid": t["pmid"],
                "pmcid": t["pmcid"],
                "pub_year": t["pub_year"],
                "journal": t["journal"],
                "doi": t["doi"],
                "article_title": t["article_title"],
                "ctgov_study_first_post": t["ctgov_study_first_post"],
                "ctgov_primary_completion": t["ctgov_primary_completion"],
                "ctgov_last_update_post": t["ctgov_last_update_post"],
                "ctgov_sponsor": t["ctgov_sponsor"],
                "ctgov_sponsor_class": t["ctgov_sponsor_class"],
                "drift_flags": b["drift_flags"],
                "ctgov_primary_count": b["ctgov_primary_count"],
                "ctgov_primary_measures": b["ctgov_primary_measures"],
                "ctgov_primary_timeframes": b["ctgov_primary_timeframes"],
                "best_secondary_match": b["best_secondary_match"],
                "timeframe_mismatch": b["timeframe_mismatch"],
                "pmc_primary_sentences": b["pmc_primary_sentences"],
            })

    with open(DATA_DIR / "court_dossier_check_a.json", "w") as f:
        json.dump(check_a_dossier, f, indent=2)
    with open(DATA_DIR / "court_dossier_check_b.json", "w") as f:
        json.dump(check_b_dossier, f, indent=2)

    print(f"Check A strict dossier: {len(check_a_dossier)} trials ({sum(len(x['flags']) for x in check_a_dossier)} flags)")
    for item in check_a_dossier:
        print(f"  {item['nct_id']} | {item['pmcid']} | {len(item['flags'])} flags:")
        for fl in item["flags"][:3]:
            print(f"    - {fl['type']}: {fl.get('match') or fl.get('cell')} ({fl.get('row_label', '')[:50]})")
    print(f"\nCheck B dossier: {len(check_b_dossier)} candidate trials")


if __name__ == "__main__":
    main()
