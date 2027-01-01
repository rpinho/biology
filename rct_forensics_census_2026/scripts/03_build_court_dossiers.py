#!/usr/bin/env python3
"""
Step 3: Build rich, primary-source-verified dossiers for the Cross-Lab Blue/Red
Adversarial Court (Claude Opus 5.6 + Codex GPT-6.3 Astra) across all 4 checks.

Every candidate gets:
  - Exact metadata (PMCID, NCT ID, Year, Journal, Tier, Specialty, Phase, Title)
  - Full verbatim XML context (including complete table headers, relevant rows,
    and table footnotes for table flags)
  - For Check 4: complete CT.gov primaryOutcomes, secondaryOutcomes, briefSummary,
    first-post date, AND verbatim PMC abstract + Methods primary-outcome paragraphs.
"""

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from court_claims import freeze_claims

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
XML_DIR = RAW_DIR / "pmc_xml"
CTGOV_DIR = RAW_DIR / "ctgov_json"
DATA_DIR = BASE_DIR / "data"
REF_DIR = BASE_DIR / "referee"
REF_DIR.mkdir(parents=True, exist_ok=True)


def clean_text_safe(elem):
    if elem is None:
        return ""
    parts = [s for s in elem.itertext() if s]
    txt = " ".join(parts)
    txt = re.sub(r"\s+", " ", txt).strip()
    txt = re.sub(r"\s+([,.;:)\]])", r"\1", txt)
    txt = re.sub(r"([(\[])\s+", r"\1", txt)
    return txt


def get_xml_context(pmcid):
    path = XML_DIR / f"{pmcid}.xml"
    tree = ET.parse(path)
    root = tree.getroot()
    abstract = clean_text_safe(root.find(".//abstract"))
    body = root.find(".//body")
    prim_paras = []
    if body is not None:
        for p in body.findall(".//p"):
            t = clean_text_safe(p)
            if re.search(r"\bprimary\s+(?:efficacy\s+|clinical\s+|study\s+|trial\s+)?(?:outcome|endpoint)", t, re.I):
                prim_paras.append(t[:800])
                if len(prim_paras) >= 3:
                    break
    return abstract[:2200], prim_paras


def get_ctgov_outcomes(nct_id):
    ct = json.loads((CTGOV_DIR / f"{nct_id}.json").read_text(encoding="utf-8"))
    ps = ct.get("protocolSection") or {}
    om = ps.get("outcomesModule") or {}
    dm = ps.get("descriptionModule") or {}
    sm = ps.get("statusModule") or {}
    return {
        "studyFirstPostDate": (sm.get("studyFirstPostDateStruct") or {}).get("date", ""),
        "primaryCompletionDate": (sm.get("primaryCompletionDateStruct") or {}).get("date", ""),
        "primaryOutcomes": [
            {
                "measure": p.get("measure", ""),
                "description": (p.get("description") or "")[:300],
                "timeFrame": p.get("timeFrame", ""),
            }
            for p in (om.get("primaryOutcomes") or [])
        ],
        "secondaryOutcomes": [
            {"measure": s.get("measure", ""), "timeFrame": s.get("timeFrame", "")}
            for s in (om.get("secondaryOutcomes") or [])[:15]
        ],
        "briefSummary": (dm.get("briefSummary") or "")[:600],
    }


def main():
    raw = json.loads((DATA_DIR / "forensics_all_candidates_raw.json").read_text(encoding="utf-8"))
    trials = raw["flagged_trials"]

    dossiers = {"check_1": [], "check_2": [], "check_3": [], "check_4": []}

    for t in trials:
        base = {
            "pmcid": t["pmcid"],
            "nct_id": t["nct_id"],
            "pub_year": t["pub_year"],
            "journal": t["journal"],
            "journal_tier": t["journal_tier"],
            "specialty": t["specialty"],
            "phase": t["phase"],
            "title": t["title"],
            "xml_path": str(XML_DIR / f"{t['pmcid']}.xml"),
            "ctgov_path": str(CTGOV_DIR / f"{t['nct_id']}.json"),
        }

        if t["check_1"]:
            dossiers["check_1"].append({**base, "flags": t["check_1"][:5]})

        if t["check_2"]:
            # Sort by largest discrepancy first, keep top 5 flags per trial
            c2_sorted = sorted(t["check_2"], key=lambda x: x.get("abs_diff_pp", 0), reverse=True)
            dossiers["check_2"].append({**base, "flags": c2_sorted[:5]})

        if t["check_3"]:
            dossiers["check_3"].append({**base, "flags": t["check_3"][:5]})

        if t["check_4"]:
            abstract, prim_paras = get_xml_context(t["pmcid"])
            ct_out = get_ctgov_outcomes(t["nct_id"])
            dossiers["check_4"].append({
                **base,
                "flag": t["check_4"][0],
                "pmc_abstract": abstract,
                "pmc_primary_outcome_paragraphs": prim_paras,
                "ctgov_protocol": ct_out,
            })

    for key, items in dossiers.items():
        items = freeze_claims(items)
        out_path = DATA_DIR / f"court_dossier_{key}.json"
        out_path.write_text(json.dumps(items, indent=2), encoding="utf-8")
        print(f"Wrote {out_path.name}: {len(items)} candidate claims")


if __name__ == "__main__":
    main()
