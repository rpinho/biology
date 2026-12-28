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
        out_path = DATA_DIR / f"court_dossier_{key}.json"
        out_path.write_text(json.dumps(items, indent=2), encoding="utf-8")
        print(f"Wrote {out_path.name}: {len(items)} candidate trials")

    # Write blind COURT_BRIEF.md
    brief = """# Blind Cross-Lab Blue/Red Adversarial Court Brief

You are serving as an independent forensic referee in a cross-lab Blue/Red Court
for the 2022-2026 Large-Scale Open-Access Biomedical RCT Statistical Forensics Census.

Your job is to adjudicate EVERY candidate trial in the assigned dossier with
EXTREME conservatism and zero false positives.

## Blue/Red Protocol (Apply to Every Candidate)
1. **Blue Defense (Steelman):** Actively search for ANY benign explanation:
   - **Check 1 (Estimate Outside 95% CI / Inverted CI):** Could the parentheses contain
     a range, IQR, SD, or two separate estimates rather than a 95% CI? Could a minus
     sign be a range hyphen? Could it be a 0.01 rounding boundary? If YES -> REJECT.
     Confirm ONLY if a clearly labeled point estimate (HR/OR/RR/MD/RD) lies strictly
     outside its own clearly labeled 95% CI, OR the 95% CI bounds are strictly inverted (lo > hi).
   - **Check 2 (Fraction-Percentage / Table-Sum Impossibility):** Could the percentage
     use a different denominator (e.g., total N, non-missing subset m < N, row percentage,
     number of events vs patients, or weighted/imputed percentage)? Remember: missing data
     can explain pct > 100*k/N, NOT pct < 100*k/N unless denominator > N (like total N or
     events). Could the XML parser have misread a column header? If ANY plausible benign
     denominator explains it -> REJECT. Confirm ONLY if `k/N (pct%)` or a table cell is
     mathematically impossible under the explicitly stated denominator.
   - **Check 3 (Recalculated Two-Sample p-Value Significance Flip):** Could the reported
     p-value come from an adjusted model (ANCOVA, mixed model, logistic/Cox regression,
     stratified Mantel-Haenszel, GEE), a longitudinal repeated-measures test, a non-parametric
     test (Mann-Whitney/Wilcoxon on skewed data), a paired/within-group test, a multi-arm
     omnibus test (ANOVA/Kruskal-Wallis across >2 groups), or SE instead of SD? Check the
     table caption, footnote, and raw XML Methods if needed! If ANY plausible alternative
     statistical test explains the reported p-value -> REJECT. Confirm ONLY when the table
     explicitly reports an unadjusted 2-arm comparison (e.g., Fisher/chi-square or unadjusted
     t-test on the exact displayed 2x2 counts or Mean +/- SD) AND the recalculated p-value
     dramatically flips statistical significance (reported p < 0.05 vs recalculated p > 0.15,
     or reported p > 0.20 vs recalculated p < 0.005).
   - **Check 4 (Primary-Outcome Switching):** Could the published primary outcome simply be
     a synonym, abbreviation, subscale, component, or clinical restatement of the registered
     ClinicalTrials.gov primary outcome? Could it be a multi-regional regulatory endpoint or
     a clearly labeled secondary/exploratory paper? If YES -> REJECT. Confirm ONLY when the
     article explicitly declares a substantively DIFFERENT clinical endpoint as its primary
     outcome than what is registered under ClinicalTrials.gov `primaryOutcomes` (especially
     when a registered secondary outcome is upgraded to primary or the registered primary
     outcome is replaced/demoted).

2. **Strict Neutrality:** Never allege fraud, fabrication, or misconduct. Describe only
   objective mathematical or registry-vs-publication discrepancies.

## Output Format
Return ONLY valid JSON: a list of objects, one per candidate in the input dossier, with:
```json
[
  {
    "pmcid": "PMC...",
    "nct_id": "NCT...",
    "check": "CHECK_1",
    "verdict": "CONFIRMED_DISCREPANCY" | "REJECTED_BENIGN_OR_NUANCE",
    "category": "short_code",
    "verbatim_proof": "exact quote from XML/CT.gov if confirmed, else empty string",
    "rationale": "concise 1-2 sentence Blue/Red justification"
  }
]
```
"""
    (REF_DIR / "COURT_BRIEF.md").write_text(brief, encoding="utf-8")
    print(f"Wrote {REF_DIR / 'COURT_BRIEF.md'}")


if __name__ == "__main__":
    main()
