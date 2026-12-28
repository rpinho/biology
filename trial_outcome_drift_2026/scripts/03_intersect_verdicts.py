#!/usr/bin/env python3
"""
Step 3: Programmatically intersect independent Blue/Red Court adjudications from
Claude Opus 5.6 and Codex GPT-6.3 Astra, compute inter-rater agreement, and archive
full ClinicalTrials.gov v2 JSON records for all unanimous bulletproof cases.
"""

import json
import requests
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
RAW_DIR = BASE_DIR / "raw_sources"
REF_DIR = BASE_DIR / "referee"
(RAW_DIR / "ctgov_studies").mkdir(parents=True, exist_ok=True)


def cohens_kappa(y1, y2):
    n = len(y1)
    if n == 0:
        return 1.0
    a = sum(1 for u, v in zip(y1, y2) if u and v)
    b = sum(1 for u, v in zip(y1, y2) if u and not v)
    c = sum(1 for u, v in zip(y1, y2) if not u and v)
    d = sum(1 for u, v in zip(y1, y2) if not u and not v)
    po = (a + d) / n
    pe = ((a + b) * (a + c) + (c + d) * (b + d)) / (n * n)
    if pe == 1.0:
        return 1.0
    return (po - pe) / (1.0 - pe)


def main():
    with open(DATA_DIR / "cohort_linked_oa.json") as f:
        cohort = json.load(f)
    cohort_by_nct = {p["nct_id"]: p for p in cohort["pairs"]}

    with open(REF_DIR / "referee_opus56_adjudication.json") as f:
        opus = json.load(f)
    with open(REF_DIR / "referee_gpt63astra_adjudication.json") as f:
        astra = json.load(f)

    opus_a = {r["nct_id"]: r for r in opus["check_a_adjudication"]}
    astra_a = {r["nct_id"]: r for r in astra["check_a_adjudication"]}
    opus_b = {r["nct_id"]: r for r in opus["check_b_adjudication"]}
    astra_b = {r["nct_id"]: r for r in astra["check_b_adjudication"]}

    # Intersect Check A
    a_ncts = sorted(set(opus_a) & set(astra_a))
    a_y1 = [opus_a[k]["verdict"] == "BULLETPROOF_CONFIRMED" for k in a_ncts]
    a_y2 = [astra_a[k]["verdict"] == "BULLETPROOF_CONFIRMED" for k in a_ncts]
    a_agree = sum(u == v for u, v in zip(a_y1, a_y2))
    a_kappa = cohens_kappa(a_y1, a_y2)

    confirmed_a = []
    rejected_a = []
    for nct in a_ncts:
        o, g = opus_a[nct], astra_a[nct]
        meta = cohort_by_nct[nct]
        entry = {
            "nct_id": nct,
            "pmcid": meta["pmcid"],
            "pmid": meta["pmid"],
            "doi": meta["doi"],
            "pub_year": meta["pub_year"],
            "journal": meta["journal"],
            "article_title": meta["article_title"],
            "ctgov_sponsor": meta["ctgov_sponsor"],
            "ctgov_sponsor_class": meta["ctgov_sponsor_class"],
            "opus_verdict": o["verdict"],
            "astra_verdict": g["verdict"],
            "category": g["category"],
            "verbatim_quote": g["verbatim_quote"],
            "exact_math_proof_opus": o["exact_math_proof"],
            "exact_math_proof_astra": g["exact_math_proof"],
        }
        if o["verdict"] == "BULLETPROOF_CONFIRMED" and g["verdict"] == "BULLETPROOF_CONFIRMED":
            confirmed_a.append(entry)
        else:
            rejected_a.append(entry)

    # Intersect Check B
    b_ncts = sorted(set(opus_b) & set(astra_b))
    b_y1 = [opus_b[k]["verdict"] == "BULLETPROOF_CONFIRMED" for k in b_ncts]
    b_y2 = [astra_b[k]["verdict"] == "BULLETPROOF_CONFIRMED" for k in b_ncts]
    b_agree = sum(u == v for u, v in zip(b_y1, b_y2))
    b_kappa = cohens_kappa(b_y1, b_y2)

    confirmed_b = []
    split_b = []
    for nct in b_ncts:
        o, g = opus_b[nct], astra_b[nct]
        meta = cohort_by_nct[nct]
        o_conf = o["verdict"] == "BULLETPROOF_CONFIRMED"
        g_conf = g["verdict"] == "BULLETPROOF_CONFIRMED"
        if o_conf and g_conf:
            confirmed_b.append({
                "nct_id": nct,
                "pmcid": meta["pmcid"],
                "pmid": meta["pmid"],
                "doi": meta["doi"],
                "pub_year": meta["pub_year"],
                "journal": meta["journal"],
                "article_title": meta["article_title"],
                "ctgov_sponsor": meta["ctgov_sponsor"],
                "ctgov_sponsor_class": meta["ctgov_sponsor_class"],
                "ctgov_study_first_post": meta["ctgov_study_first_post"],
                "ctgov_primary_completion": meta["ctgov_primary_completion"],
                "category": g["category"],
                "ctgov_primary_verbatim": g["ctgov_primary_verbatim"],
                "ctgov_timeframe_verbatim": g["ctgov_timeframe_verbatim"],
                "pmc_primary_verbatim": g["pmc_primary_verbatim"],
                "opus_rebuttal": o["red_rebuttal"],
                "astra_rebuttal": g["red_rebuttal"],
            })
        elif o_conf or g_conf:
            split_b.append({
                "nct_id": nct,
                "pmcid": meta["pmcid"],
                "pmid": meta["pmid"],
                "doi": meta["doi"],
                "article_title": meta["article_title"],
                "opus_verdict": o["verdict"],
                "astra_verdict": g["verdict"],
                "opus_note": o["blue_defense_considered"] + " | " + o["red_rebuttal"],
                "astra_note": g["blue_defense_considered"] + " | " + g["red_rebuttal"],
            })

    # Download full live ClinicalTrials.gov v2 JSON for all confirmed + split cases
    all_key_ncts = sorted({x["nct_id"] for x in confirmed_a + confirmed_b + split_b})
    for nct in all_key_ncts:
        out_p = RAW_DIR / "ctgov_studies" / f"{nct}.json"
        if not out_p.exists():
            r = requests.get(f"https://clinicaltrials.gov/api/v2/studies/{nct}", timeout=30)
            if r.status_code == 200:
                out_p.write_text(json.dumps(r.json(), indent=2), encoding="utf-8")

    # Compute overall cohort stats
    total_audited = len(cohort["pairs"])
    with open(DATA_DIR / "forensics_raw_candidates.json") as f:
        raw_sum = json.load(f)["summary"]

    consensus = {
        "census_phase3_completed_randomized_2024_2026": cohort["census_total_phase3_completed_2024_2026"],
        "trials_with_result_or_derived_pmid": cohort["trials_with_result_or_derived_pmid"],
        "linked_oa_fulltext_cohort_n": total_audited,
        "check_b_explicit_primary_text_n": raw_sum["check_b_checked"],
        "inter_rater": {
            "check_a_reviewed": len(a_ncts),
            "check_a_exact_agreement": f"{a_agree}/{len(a_ncts)} ({100*a_agree/len(a_ncts):.1f}%)",
            "check_a_cohens_kappa": round(a_kappa, 4),
            "check_b_reviewed": len(b_ncts),
            "check_b_exact_agreement": f"{b_agree}/{len(b_ncts)} ({100*b_agree/len(b_ncts):.1f}%)",
            "check_b_cohens_kappa": round(b_kappa, 4),
        },
        "confirmed_counts": {
            "check_a_unanimous_bulletproof": len(confirmed_a),
            "check_a_rate_pct": round(100 * len(confirmed_a) / total_audited, 2),
            "check_b_unanimous_bulletproof": len(confirmed_b),
            "check_b_rate_of_checked_pct": round(100 * len(confirmed_b) / raw_sum["check_b_checked"], 2),
            "check_b_rate_of_all_audited_pct": round(100 * len(confirmed_b) / total_audited, 2),
            "check_b_borderline_split_excluded": len(split_b),
            "unique_trials_any_unanimous_discrepancy": len({x["nct_id"] for x in confirmed_a + confirmed_b}),
        },
        "confirmed_check_a": confirmed_a,
        "rejected_check_a": rejected_a,
        "confirmed_check_b": confirmed_b,
        "borderline_split_check_b": split_b,
    }

    with open(DATA_DIR / "consensus_verified_findings.json", "w") as f:
        json.dump(consensus, f, indent=2)

    print("=== CROSS-LAB CONSENSUS SUMMARY ===")
    print(json.dumps({
        "census": consensus["census_phase3_completed_randomized_2024_2026"],
        "cohort_oa_xml": consensus["linked_oa_fulltext_cohort_n"],
        "check_b_evaluable": consensus["check_b_explicit_primary_text_n"],
        "inter_rater": consensus["inter_rater"],
        "confirmed_counts": consensus["confirmed_counts"],
    }, indent=2))
    print("\n=== UNANIMOUS CHECK A CASES ===")
    for x in confirmed_a:
        print(f"  {x['nct_id']} | {x['pmcid']} | {x['category']} | {x['verbatim_quote'][:90]}")
    print("\n=== UNANIMOUS CHECK B CASES ===")
    for x in confirmed_b:
        print(f"  {x['nct_id']} | {x['pmcid']} | {x['category']}")
        print(f"    CT.gov: {x['ctgov_primary_verbatim']}")
        print(f"    PMC   : {x['pmc_primary_verbatim'][:160]}")
    print("\n=== BORDERLINE 1/2 SPLIT (EXCLUDED FROM UNANIMOUS COUNT) ===")
    for x in split_b:
        print(f"  {x['nct_id']} | {x['pmcid']} | Opus={x['opus_verdict']} | Astra={x['astra_verdict']}")


if __name__ == "__main__":
    main()
