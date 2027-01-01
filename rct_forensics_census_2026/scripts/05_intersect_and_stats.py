#!/usr/bin/env python3
"""
Step 5: Intersect independent Cross-Lab Blue/Red Court adjudications
(Claude Opus 5.6 + Codex GPT-6.3 Astra), compute exact Cohen's kappa,
archive primary-source XML/CT.gov files for all unanimous verified cases,
and compute prevalence with 10,000-resample bootstrap 95% CIs by Check,
Journal Tier, Specialty, Phase, and Year.
"""

import csv
import json
import math
import re
import shutil
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

from consensus_cell_gate import CONFIRM, MISMATCH, adjudicate, clean
from court_claims import validate_batch

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
RAW_DIR = BASE_DIR / "raw_sources"
REF_DIR = BASE_DIR / "referee"
VER_XML_DIR = RAW_DIR / "verified_pmc_xml"
VER_CT_DIR = RAW_DIR / "verified_ctgov_json"

VER_XML_DIR.mkdir(parents=True, exist_ok=True)
VER_CT_DIR.mkdir(parents=True, exist_ok=True)

RNG = np.random.default_rng(20261228)


def cohens_kappa(a_pos_b_pos, a_pos_b_neg, a_neg_b_pos, a_neg_b_neg):
    n = a_pos_b_pos + a_pos_b_neg + a_neg_b_pos + a_neg_b_neg
    if n == 0:
        return None, 0.0
    p_o = (a_pos_b_pos + a_neg_b_neg) / n
    p_a_pos = (a_pos_b_pos + a_pos_b_neg) / n
    p_b_pos = (a_pos_b_pos + a_neg_b_pos) / n
    p_e = p_a_pos * p_b_pos + (1 - p_a_pos) * (1 - p_b_pos)
    if abs(1.0 - p_e) < 1e-12:
        return 1.0, p_o
    return (p_o - p_e) / (1.0 - p_e), p_o


def bootstrap_prevalence_ci(k, n, n_boot=10000):
    if n == 0:
        return {"k": 0, "n": 0, "pct": 0.0, "boot_ci_lo": 0.0, "boot_ci_hi": 0.0, "wilson_lo": 0.0, "wilson_hi": 0.0}
    p = k / n
    # Exact binomial bootstrap (equivalent to 10,000 resamples with replacement of binary vector)
    draws = RNG.binomial(n, p, size=n_boot) / n
    lo, hi = np.percentile(draws, [2.5, 97.5])
    # Wilson score 95% CI
    z = 1.959963984540054
    denom = 1 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return {
        "k": int(k),
        "n": int(n),
        "pct": round(100.0 * p, 3),
        "boot_ci_lo": round(100.0 * float(lo), 3),
        "boot_ci_hi": round(100.0 * float(hi), 3),
        "wilson_lo": round(100.0 * max(0.0, center - half), 3),
        "wilson_hi": round(100.0 * min(1.0, center + half), 3),
    }


def main():
    with open(DATA_DIR / "cohort_manifest.csv", newline="", encoding="utf-8") as f:
        cohort = list(csv.DictReader(f))
    cohort_by_pmc = {r["pmcid"]: r for r in cohort}
    scan_summary = json.loads((DATA_DIR / "forensics_scan_summary.json").read_text(encoding="utf-8"))

    opus_raw = json.loads((REF_DIR / "referee_opus56_adjudication.json").read_text(encoding="utf-8"))
    gpt_raw = json.loads((REF_DIR / "referee_gpt63astra_adjudication.json").read_text(encoding="utf-8"))

    irr = {}
    unanimous = {}
    splits = {}
    tot_tp = tot_fp = tot_fn = tot_tn = 0

    for check_key in ("check_1", "check_2", "check_3", "check_4"):
        dossier = json.loads((DATA_DIR / f"court_dossier_{check_key}.json").read_text(encoding="utf-8"))
        code = check_key.upper()
        ballots = [lab[check_key] for lab in (opus_raw, gpt_raw)]
        frozen = any("claim_id" in x for x in dossier)
        if frozen:
            for votes in ballots:
                validate_batch(code, dossier, votes)
        elif any("claim_id" in x or "cell_anchor" in x for votes in ballots for x in votes):
            raise ValueError("Need the original frozen dossiers for cell-level adjudications")

        # Legacy dossiers supply metadata only. The gate must identify the
        # common cell from both proofs before a pair can enter unanimous.
        metadata = {(x["pmcid"], x.get("claim_id")): x for x in dossier}
        decisions = list(adjudicate(*({code: votes} for votes in ballots)))
        if len(decisions) != len(dossier) or len(metadata) != len(dossier):
            raise ValueError("Referee coverage differs from dossier")

        tp = fp = fn = tn = 0
        unanimous[check_key] = []
        splits[check_key] = []
        for decision in decisions:
            pmcid = decision["doc_id"]
            claim_id = decision["claim_id"]
            item = metadata[pmcid, claim_id if frozen else None]
            reasons = decision["reasons"]
            pivots = decision["pivots"]
            if reasons and (frozen or len(pivots) != 1 or not decision["raw_unanimous"]
                            or set(reasons) - {"rationale_pivot", "proof_anchor_disagreement"}):
                raise ValueError(f"{MISMATCH} {pmcid} {code} {reasons}")
            o, g = decision["rows"]
            if any(row["nct_id"] != item["nct_id"] for row in (o, g)):
                raise ValueError(f"Conflicting registration for {pmcid}")
            # A legacy pivot is a split only when the pivoting referee
            # explicitly rejects a dossier cell quoted by the other referee.
            if pivots:
                rationale = clean(decision["rows"][pivots[0]]["rationale"])
                proof = clean(decision["rows"][1 - pivots[0]]["verbatim_proof"])
                targets = [clean(f["match"]) for f in item.get("flags", []) if f.get("match")]
                matched = [t for t in targets if t in proof and t in rationale]
                if len(matched) != 1 or not re.search(r"\breject(?:ed)?\b", rationale):
                    raise ValueError(f"Unresolved {MISMATCH} {pmcid} {code}")
            o_conf = o["verdict"] in CONFIRM and 0 not in pivots
            g_conf = g["verdict"] in CONFIRM and 1 not in pivots

            if decision["unanimous"]:
                tp += 1
                meta = cohort_by_pmc[pmcid]
                unanimous[check_key].append({
                    "pmcid": pmcid,
                    "nct_id": item["nct_id"],
                    "check": code,
                    "claim_id": claim_id,
                    "pub_year": meta.get("pub_year", item.get("pub_year", "")),
                    "journal": meta.get("journal", item.get("journal", "")),
                    "journal_tier": meta.get("journal_tier", item.get("journal_tier", "")),
                    "specialty": meta.get("specialty", item.get("specialty", "")),
                    "phase": meta.get("phase", item.get("phase", "")),
                    "title": meta.get("title", item.get("title", "")),
                    "opus_category": o.get("category", ""),
                    "gpt_category": g.get("category", ""),
                    "opus_proof": o.get("verbatim_proof", ""),
                    "gpt_proof": g.get("verbatim_proof", ""),
                    "opus_rationale": o.get("rationale", ""),
                    "gpt_rationale": g.get("rationale", ""),
                })
            elif o_conf != g_conf:
                fp += int(o_conf)
                fn += int(g_conf)
                split = {
                    "pmcid": pmcid, "nct_id": item["nct_id"],
                    "confirmed_by": "opus56" if o_conf else "gpt63astra",
                    "opus_rationale": o.get("rationale", ""), "gpt_rationale": g.get("rationale", ""),
                }
                if frozen:
                    split["claim_id"] = claim_id
                if pivots:
                    other = decision["rows"][pivots[0]]
                    split.update({
                        "reason": MISMATCH,
                        "cell_anchor": matched[0],
                        "flagged_proof": (o if o_conf else g)["verbatim_proof"],
                        "incidental_findings": [{
                            "referee": "opus56" if pivots == [0] else "gpt63astra",
                            "verbatim_proof": other["verbatim_proof"],
                        }],
                    })
                splits[check_key].append(split)
            else:
                tn += 1

        tot_tp += tp
        tot_fp += fp
        tot_fn += fn
        tot_tn += tn

        kap, p_o = cohens_kappa(tp, fp, fn, tn)
        irr[check_key] = {
            "n_candidates": len(dossier),
            "missing_opus": 0,
            "missing_gpt": 0,
            "unanimous_confirm": tp,
            "opus_only": fp,
            "gpt_only": fn,
            "unanimous_reject": tn,
            "exact_agreement_pct": round(100.0 * p_o, 2),
            "cohens_kappa": round(float(kap), 4) if kap is not None else None,
        }

    tot_kap, tot_po = cohens_kappa(tot_tp, tot_fp, tot_fn, tot_tn)
    irr["overall_all_4_checks"] = {
        "n_candidates": tot_tp + tot_fp + tot_fn + tot_tn,
        "unanimous_confirm": tot_tp,
        "opus_only": tot_fp,
        "gpt_only": tot_fn,
        "unanimous_reject": tot_tn,
        "exact_agreement_pct": round(100.0 * tot_po, 2),
        "cohens_kappa": round(float(tot_kap), 4) if tot_kap is not None else None,
    }

    # Unique unanimous verified trials across all 4 checks
    unanimous_pmcids_by_check = {k: {x["pmcid"] for x in v} for k, v in unanimous.items()}
    all_unanimous_pmcids = set().union(*unanimous_pmcids_by_check.values())

    # Archive primary-source XML and CT.gov JSON for every unanimous verified trial
    archived_xml = 0
    archived_ct = 0
    for pmcid in sorted(all_unanimous_pmcids):
        nct_id = cohort_by_pmc[pmcid]["nct_id"]
        src_xml = RAW_DIR / "pmc_xml" / f"{pmcid}.xml"
        src_ct = RAW_DIR / "ctgov_json" / f"{nct_id}.json"
        if src_xml.exists():
            shutil.copy2(src_xml, VER_XML_DIR / f"{pmcid}.xml")
            archived_xml += 1
        if src_ct.exists():
            shutil.copy2(src_ct, VER_CT_DIR / f"{nct_id}.json")
            archived_ct += 1

    # Prevalence with 10,000-resample bootstrap 95% CIs
    n_total = len(cohort)
    n_c4_eval = scan_summary["check_4_evaluable_n"]

    prevalence = {
        "overall_any_check": bootstrap_prevalence_ci(len(all_unanimous_pmcids), n_total),
        "check_1": bootstrap_prevalence_ci(len(unanimous_pmcids_by_check["check_1"]), n_total),
        "check_2": bootstrap_prevalence_ci(len(unanimous_pmcids_by_check["check_2"]), n_total),
        "check_3": bootstrap_prevalence_ci(len(unanimous_pmcids_by_check["check_3"]), n_total),
        "check_4_of_evaluable": bootstrap_prevalence_ci(len(unanimous_pmcids_by_check["check_4"]), n_c4_eval),
        "check_4_of_total": bootstrap_prevalence_ci(len(unanimous_pmcids_by_check["check_4"]), n_total),
    }

    def stratified_stats(field):
        groups = defaultdict(list)
        for row in cohort:
            groups[row[field]].append(row["pmcid"])
        out = {}
        for g, pmcs in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            pmc_set = set(pmcs)
            k_any = len(pmc_set & all_unanimous_pmcids)
            out[g] = {
                "any_check": bootstrap_prevalence_ci(k_any, len(pmcs)),
                "check_1": len(pmc_set & unanimous_pmcids_by_check["check_1"]),
                "check_2": len(pmc_set & unanimous_pmcids_by_check["check_2"]),
                "check_3": len(pmc_set & unanimous_pmcids_by_check["check_3"]),
                "check_4": len(pmc_set & unanimous_pmcids_by_check["check_4"]),
            }
        return out

    by_tier = stratified_stats("journal_tier")
    by_specialty = stratified_stats("specialty")
    by_year = stratified_stats("pub_year")
    by_phase = stratified_stats("phase")

    # Statistical tests across journal tier and year
    tier_order = [
        "Tier 1: Top General Medical",
        "Tier 2: High-Impact Specialty",
        "Tier 3: Peer-Reviewed Specialty",
        "Tier 4: Broad / Mega-OA",
    ]
    tier_table = [[by_tier[t]["any_check"]["k"], by_tier[t]["any_check"]["n"] - by_tier[t]["any_check"]["k"]] for t in tier_order if t in by_tier]
    chi2_tier, p_tier, _, _ = stats.chi2_contingency(tier_table)

    years_sorted = sorted(by_year.keys())
    year_table = [[by_year[y]["any_check"]["k"], by_year[y]["any_check"]["n"] - by_year[y]["any_check"]["k"]] for y in years_sorted]
    chi2_year, p_year, _, _ = stats.chi2_contingency(year_table)

    # Save flat CSV of all unanimous verified cases
    csv_path = DATA_DIR / "verified_discrepancies_table.csv"
    all_rows = []
    for ck in ("check_1", "check_2", "check_3", "check_4"):
        all_rows.extend(unanimous[ck])
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        columns = list(all_rows[0]) if all_rows else ["pmcid", "nct_id", "check", "claim_id"]
        w = csv.DictWriter(f, fieldnames=columns, lineterminator="\n")
        w.writeheader()
        w.writerows(all_rows)

    result = {
        "cohort_n": n_total,
        "check_4_evaluable_n": n_c4_eval,
        "unique_unanimous_trials": len(all_unanimous_pmcids),
        "total_unanimous_trial_check_findings": sum(map(len, unanimous_pmcids_by_check.values())),
        "total_unanimous_claims": len(all_rows),
        "archived_primary_xmls": archived_xml,
        "archived_primary_ctgovs": archived_ct,
        "inter_rater_reliability": irr,
        "prevalence": prevalence,
        "homogeneity_tests": {
            "journal_tier_chi2": round(float(chi2_tier), 4),
            "journal_tier_p": round(float(p_tier), 5),
            "year_chi2": round(float(chi2_year), 4),
            "year_p": round(float(p_year), 5),
        },
        "by_journal_tier": by_tier,
        "by_specialty": by_specialty,
        "by_year": by_year,
        "by_phase": by_phase,
        "unanimous_cases": unanimous,
        "excluded_split_cases": splits,
    }
    out_path = DATA_DIR / "consensus_verified_findings.json"
    out_path.write_text(json.dumps(result, indent=2), encoding="utf-8")

    print("=== CONSENSUS VERIFIED FINDINGS SUMMARY ===")
    print(json.dumps({
        "cohort_n": n_total,
        "check_4_evaluable_n": n_c4_eval,
        "unique_unanimous_trials": len(all_unanimous_pmcids),
        "total_unanimous_trial_check_findings": sum(map(len, unanimous_pmcids_by_check.values())),
        "total_unanimous_claims": len(all_rows),
        "inter_rater_reliability": irr,
        "prevalence": prevalence,
        "homogeneity_tests": result["homogeneity_tests"],
    }, indent=2))


if __name__ == "__main__":
    main()
