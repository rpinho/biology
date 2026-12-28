#!/usr/bin/env python3
"""
Step 2 (v2): Deterministic, XML-tag-safe forensic audit of 293 linked 2024-2026
Phase 3 RCTs (ClinicalTrials.gov v2 protocol vs. PubMed Central full-text JATS XML).

Check A (Arithmetic & Statistical Consistency Forensics):
  A1: Inline fraction/percentage impossibility k/N (pct%) using space-separated XML text
      (prevents superscript/footnote concatenation false positives).
  A2: Point estimate strictly outside 95% CI or inverted 95% CI (HR, OR, RR, IRR,
      mean difference, risk difference, rate difference).
  A3: 95% CI vs adjacent exact p-value contradiction (CI clearly excludes null while p > 0.08,
      or CI comfortably spans null while p < 0.03).
  A4: Table count/percentage impossibility (strictly requires explicit '%' in cell or 'n (%)'
      header, excludes mean/SD/median/IQR rows, requires |diff| >= 2.0 pp AND checks k > N).
  A5: 2x2 table unadjusted Fisher/Chi2 p-value check against reported exact p-value
      (flags extreme significance-crossing discrepancies for Blue/Red court review of adjusted models).

Check B (Registry Primary-Outcome Drift):
  Compares ClinicalTrials.gov v2 protocol primaryOutcomes & secondaryOutcomes against
  verbatim primary outcome declarations extracted from PMC Abstract/Methods/Results.
"""

import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
DATA_DIR = BASE_DIR / "data"

STOPWORDS = {
    "the", "of", "in", "to", "and", "or", "for", "a", "an", "with", "at", "by",
    "from", "on", "as", "is", "was", "were", "be", "are", "that", "this", "after",
    "between", "during", "over", "than", "into", "up", "per", "all", "no", "not",
    "patients", "participants", "subjects", "study", "trial", "group", "groups",
    "treatment", "primary", "outcome", "outcomes", "endpoint", "endpoints",
    "efficacy", "measure", "measured", "change", "baseline", "score", "scores",
    "rate", "rates", "number", "percentage", "proportion", "mean", "median",
    "time", "point", "day", "days", "week", "weeks", "month", "months", "year",
    "years", "assessed", "evaluated", "defined", "compared", "versus", "vs",
    "using", "through", "following", "post", "pre", "total", "overall",
}


def clean_text_safe(elem):
    """Extract text inserting spaces around child elements (e.g. <sup>, <td>) to prevent token gluing."""
    if elem is None:
        return ""
    parts = []
    for s in elem.itertext():
        if s:
            parts.append(s)
    txt = " ".join(parts)
    txt = re.sub(r"\s+", " ", txt).strip()
    # Clean spaces before punctuation created by inline tags like italics/bold
    txt = re.sub(r"\s+([,.;:)\]])", r"\1", txt)
    txt = re.sub(r"([(\[])\s+", r"\1", txt)
    return txt


def parse_pmc_xml(pmcid):
    path = RAW_DIR / "pmc_xml" / f"{pmcid}.xml"
    tree = ET.parse(path)
    root = tree.getroot()

    abstract = clean_text_safe(root.find(".//abstract"))
    body = root.find(".//body")
    # Extract body paragraphs separately from tables so table cells don't bleed into inline text checks
    body_paras = []
    if body is not None:
        for p in body.findall(".//p"):
            body_paras.append(clean_text_safe(p))
    body_text = "\n".join(body_paras)

    tables = []
    for tw in root.findall(".//table-wrap"):
        label = clean_text_safe(tw.find("label"))
        caption = clean_text_safe(tw.find("caption"))
        rows = []
        for tr in tw.findall(".//tr"):
            cells = []
            for c in list(tr):
                if c.tag in ("th", "td"):
                    cells.append(clean_text_safe(c))
            if cells:
                rows.append(cells)
        tables.append({"label": label, "caption": caption, "rows": rows})

    return {
        "abstract": abstract,
        "body_text": body_text,
        "tables": tables,
    }


def split_sentences(text):
    return re.split(r"(?<=[.!?])\s+(?=[A-Z(])", text)


def check_a1_inline_fractions(full_text):
    """Find inline k/N (pct%) in prose (not glued table cells) where |pct - 100*k/N| >= 1.5 pp."""
    flags = []
    pat = re.compile(
        r"(?<![\d.,])\b(\d{1,5})\s*(?:/|of)\s*(\d{1,5})\s*(?:patients|participants|subjects|eyes|lesions|cases|events|infants|children|adults|women|men)?\s*\(\s*(\d{1,3}(?:\.\d{1,2})?)\s*%\s*\)"
    )
    for m in pat.finditer(full_text):
        k = int(m.group(1))
        n = int(m.group(2))
        pct_str = m.group(3)
        pct = float(pct_str)
        if n < 10 or k > n or n > 50000:
            continue
        if 1900 <= n <= 2030 and k <= 31:
            continue
        calc = 100.0 * k / n
        diff = abs(pct - calc)
        dec = len(pct_str.split(".")[1]) if "." in pct_str else 0
        tol = 0.5 * (10 ** (-dec)) + 0.05
        if diff >= max(1.5, tol * 3):
            start = max(0, m.start() - 120)
            end = min(len(full_text), m.end() + 120)
            flags.append(
                {
                    "type": "A1_INLINE_FRACTION_PCT",
                    "k": k,
                    "n": n,
                    "reported_pct": pct,
                    "calc_pct": round(calc, 3),
                    "abs_diff_pp": round(diff, 3),
                    "match": m.group(0),
                    "context": full_text[start:end],
                }
            )
    return flags


def parse_signed_float(s):
    s = s.replace("−", "-").replace("–", "-").strip()
    return float(s)


def check_a2_a3_effect_ci(full_text):
    """
    Check HR/OR/RR/IRR/MD/RD point estimates vs 95% CIs, and 95% CI vs adjacent exact p-values.
    """
    flags = []
    # 1. Ratio metrics (null = 1.0)
    ratio_pat = re.compile(
        r"\b(HR|aHR|OR|aOR|RR|aRR|IRR|hazard ratio|odds ratio|risk ratio|relative risk|rate ratio)"
        r"\s*(?:[=:,]|of|was)?\s*(\d+\.\d+)\s*"
        r"(?:\(|\[|,)?\s*(?:95%\s*(?:CI|confidence interval)\s*[:=,]?\s*)"
        r"(\d+\.\d+)\s*(?:–|—|-|to|,)\s*(\d+\.\d+)\s*(?:\)|\])?"
        r"(?:[^.;]{0,40}?\b[pP]\s*([=<>≤≥])\s*(0?\.\d+))?",
        re.IGNORECASE,
    )
    for m in ratio_pat.finditer(full_text):
        metric = m.group(1)
        est = float(m.group(2))
        lo = float(m.group(3))
        hi = float(m.group(4))
        p_op = m.group(5)
        p_raw = m.group(6)
        ctx = full_text[max(0, m.start() - 100) : min(len(full_text), m.end() + 120)]

        if lo > hi:
            flags.append({"type": "A2_INVERTED_CI", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "match": m.group(0), "context": ctx})
        elif est < lo - 0.005 or est > hi + 0.005:
            flags.append({"type": "A2_EST_OUTSIDE_CI", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "match": m.group(0), "context": ctx})

        if p_op == "=" and p_raw and lo <= hi:
            p_val = float(p_raw)
            if (hi < 0.98 or lo > 1.02) and p_val > 0.08:
                flags.append({"type": "A3_CI_EXCLUDES_NULL_BUT_P_NS", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "p_val": p_val, "match": m.group(0), "context": ctx})
            elif lo < 0.96 and hi > 1.04 and p_val < 0.03:
                flags.append({"type": "A3_CI_SPANS_NULL_BUT_P_SIG", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "p_val": p_val, "match": m.group(0), "context": ctx})

    # 2. Difference metrics (mean difference / risk difference / treatment difference; null = 0.0)
    diff_pat = re.compile(
        r"\b(mean difference|risk difference|rate difference|treatment difference|least-squares mean difference|LSM difference|difference)\s*"
        r"(?:[=:,]|of|was)?\s*([−–-]?\d+\.\d+)\s*(?:%|points|pp|mmHg|kg|cm|g/dL|mg/dL|mmol/L)?\s*"
        r"(?:\(|\[|,)\s*(?:95%\s*(?:CI|confidence interval)\s*[:=,]?\s*)"
        r"([−–-]?\d+\.\d+)\s*(?:to|,)\s*([−–-]?\d+\.\d+)\s*(?:%|points|pp)?\s*(?:\)|\])"
        r"(?:[^.;]{0,40}?\b[pP]\s*([=<>≤≥])\s*(0?\.\d+))?",
        re.IGNORECASE,
    )
    for m in diff_pat.finditer(full_text):
        metric = m.group(1)
        est = parse_signed_float(m.group(2))
        lo = parse_signed_float(m.group(3))
        hi = parse_signed_float(m.group(4))
        p_op = m.group(5)
        p_raw = m.group(6)
        ctx = full_text[max(0, m.start() - 100) : min(len(full_text), m.end() + 120)]

        if lo > hi:
            flags.append({"type": "A2_DIFF_INVERTED_CI", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "match": m.group(0), "context": ctx})
        elif est < lo - 0.02 or est > hi + 0.02:
            flags.append({"type": "A2_DIFF_EST_OUTSIDE_CI", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "match": m.group(0), "context": ctx})

        if p_op == "=" and p_raw and lo <= hi:
            p_val = float(p_raw)
            if (hi < -0.05 or lo > 0.05) and p_val > 0.08:
                flags.append({"type": "A3_DIFF_CI_EXCLUDES_0_BUT_P_NS", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "p_val": p_val, "match": m.group(0), "context": ctx})
            elif lo < -0.05 and hi > 0.05 and p_val < 0.03:
                flags.append({"type": "A3_DIFF_CI_SPANS_0_BUT_P_SIG", "metric": metric, "est": est, "ci_low": lo, "ci_high": hi, "p_val": p_val, "match": m.group(0), "context": ctx})

    return flags


def check_a4_a5_tables(tables):
    """
    Strict table checks:
    A4: Only checks cells that EXPLICITLY contain '%' (e.g. '45 (32.1%)') or tables whose header
        says 'n (%)' AND row label does NOT mention mean/median/SD/IQR/range/age/score/BMI/duration.
    A5: In 2-arm tables with explicit N1, N2 and exact p-value column, recalculate Fisher & Chi2
        for binary rows with explicit k1 (pct1%) and k2 (pct2%) where both pcts match k/N within 1pp.
    """
    a4_flags = []
    a5_flags = []
    n_pat = re.compile(r"\b[Nn]\s*=\s*(\d{2,5})\b")
    cell_pct_explicit = re.compile(r"^(\d{1,5})\s*\(\s*(\d{1,3}(?:\.\d{1,2})?)\s*%\s*\)$")
    p_exact_pat = re.compile(r"^(?:[pP]\s*=\s*)?(0\.\d{2,4})$")
    cont_words = re.compile(r"\b(mean|median|sd|iqr|range|age|bmi|weight|height|score|duration|time|index|concentration|level|volume|pressure|rate|months|years|days|weeks|hours)\b", re.IGNORECASE)

    for tbl in tables:
        rows = tbl["rows"]
        if len(rows) < 3:
            continue
        col_N = {}
        p_col = None
        for hrow in rows[:2]:
            for ci, cell in enumerate(hrow):
                m = n_pat.search(cell)
                if m:
                    n_val = int(m.group(1))
                    if 15 <= n_val <= 50000:
                        col_N[ci] = n_val
                if re.search(r"\b[pP][\s-]*value\b|^P$", cell.strip()):
                    p_col = ci
        if not col_N:
            continue

        arm_cols = sorted(col_N.keys())
        for row in rows[2:]:
            if not row:
                continue
            row_label = row[0]
            if re.search(r"\b[nN]\s*=\s*\d+", row_label) or cont_words.search(row_label):
                continue

            parsed_arms = {}
            for ci in arm_cols:
                if ci >= len(row):
                    continue
                val = row[ci].strip()
                m = cell_pct_explicit.match(val)
                if not m:
                    continue
                k = int(m.group(1))
                pct = float(m.group(2))
                N = col_N[ci]
                if k > N:
                    a4_flags.append({
                        "type": "A4_TABLE_K_GT_N",
                        "table": tbl["label"],
                        "caption": tbl["caption"][:120],
                        "row_label": row_label[:120],
                        "k": k, "N": N, "reported_pct": pct, "cell": val,
                    })
                    continue
                calc = 100.0 * k / N
                diff = abs(pct - calc)
                if diff >= 2.0:
                    a4_flags.append({
                        "type": "A4_TABLE_PCT_MISMATCH",
                        "table": tbl["label"],
                        "caption": tbl["caption"][:120],
                        "row_label": row_label[:120],
                        "k": k, "N": N, "reported_pct": pct, "calc_pct": round(calc, 2),
                        "abs_diff_pp": round(diff, 2), "cell": val,
                    })
                elif diff < 1.0:
                    parsed_arms[ci] = (k, N, pct)

            # A5: 2x2 p-value check if exactly 2 valid binary arm cells + exact p-value column
            if p_col is not None and p_col < len(row) and len(parsed_arms) == 2:
                pm = p_exact_pat.match(row[p_col].strip())
                if pm:
                    p_rep = float(pm.group(1))
                    c1, c2 = sorted(parsed_arms.keys())[:2]
                    k1, n1, _ = parsed_arms[c1]
                    k2, n2, _ = parsed_arms[c2]
                    table_2x2 = [[k1, n1 - k1], [k2, n2 - k2]]
                    if min(k1, n1 - k1, k2, n2 - k2) >= 0 and (k1 + k2) > 0 and (k1 + k2) < (n1 + n2):
                        _, p_fisher = stats.fisher_exact(table_2x2)
                        _, p_chi2_ny, _, _ = stats.chi2_contingency(table_2x2, correction=False)
                        _, p_chi2_y, _, _ = stats.chi2_contingency(table_2x2, correction=True)
                        p_min = min(p_fisher, p_chi2_ny, p_chi2_y)
                        p_max = max(p_fisher, p_chi2_ny, p_chi2_y)
                        # Flag ONLY strong significance-crossing discrepancy
                        sig_cross = (p_rep < 0.03 and p_min > 0.10) or (p_rep > 0.15 and p_max < 0.02)
                        if sig_cross:
                            a5_flags.append({
                                "type": "A5_2X2_PVAL_CROSSING",
                                "table": tbl["label"],
                                "caption": tbl["caption"][:120],
                                "row_label": row_label[:120],
                                "arm1": f"{k1}/{n1}",
                                "arm2": f"{k2}/{n2}",
                                "p_reported": p_rep,
                                "p_fisher": round(float(p_fisher), 5),
                                "p_chi2_uncorr": round(float(p_chi2_ny), 5),
                                "p_chi2_yates": round(float(p_chi2_y), 5),
                            })
    return a4_flags, a5_flags


def extract_timeframes(text):
    if not text:
        return []
    t = text.lower()
    out = []
    for m in re.finditer(r"\b(\d{1,3})\s*(?:-|\s)?(day|days|week|weeks|month|months|year|years|hour|hours)\b", t):
        num = int(m.group(1))
        unit = m.group(2).rstrip("s")
        mult = {"hour": 1 / 24, "day": 1, "week": 7, "month": 30, "year": 365}[unit]
        out.append((num, unit, round(num * mult, 1)))
    for m in re.finditer(r"\b(day|week|month|year)\s*(\d{1,3})\b", t):
        unit = m.group(1)
        num = int(m.group(2))
        mult = {"day": 1, "week": 7, "month": 30, "year": 365}[unit]
        out.append((num, unit, round(num * mult, 1)))
    return sorted(set(out))


def tokenize_medical(text):
    toks = re.findall(r"[a-z0-9]{3,}", (text or "").lower())
    return {t for t in toks if t not in STOPWORDS and not t.isdigit()}


def check_b_outcome_drift(pair, parsed):
    ct_primaries = pair.get("ctgov_primary_outcomes", [])
    ct_secondaries = pair.get("ctgov_secondary_outcomes", [])
    if not ct_primaries:
        return {"status": "no_ctgov_primary"}

    prim_pat = re.compile(
        r"\b(co-?primary|primary)\s+(efficacy\s+|safety\s+|clinical\s+|composite\s+)?(outcome|endpoint|end point|end-point|measure)s?\b",
        re.IGNORECASE,
    )
    abs_sents = [s for s in split_sentences(parsed["abstract"]) if prim_pat.search(s)]
    body_sents = [s for s in split_sentences(parsed["body_text"]) if prim_pat.search(s)]
    all_prim_sents = (abs_sents + body_sents)[:12]

    if not all_prim_sents:
        return {"status": "no_pmc_primary_sentence_found"}

    pmc_prim_text = " ".join(all_prim_sents[:6])
    pmc_tokens = tokenize_medical(pmc_prim_text)

    ct_prim_measures = [o.get("measure", "") for o in ct_primaries]
    ct_prim_timeframes = [o.get("timeFrame", "") for o in ct_primaries]
    ct_prim_tokens = tokenize_medical(" ".join(ct_prim_measures))

    overlap = ct_prim_tokens & pmc_tokens
    jaccard_recall = len(overlap) / max(1, len(ct_prim_tokens))

    best_sec_match = None
    best_sec_recall = 0.0
    for sec in ct_secondaries:
        stoks = tokenize_medical(sec)
        if len(stoks) < 3:
            continue
        rec = len(stoks & pmc_tokens) / len(stoks)
        if rec > best_sec_recall:
            best_sec_recall = rec
            best_sec_match = sec

    tf_mismatch = None
    if len(ct_primaries) == 1:
        ct_tfs = extract_timeframes(ct_prim_timeframes[0] + " " + ct_prim_measures[0])
        pmc_tfs = extract_timeframes(" ".join(all_prim_sents[:4]))
        if ct_tfs and pmc_tfs:
            matched_tf = False
            for _, _, d1 in ct_tfs:
                for _, _, d2 in pmc_tfs:
                    if d1 == d2 or (max(d1, d2) > 0 and abs(d1 - d2) / max(d1, d2) <= 0.15):
                        matched_tf = True
                        break
            if not matched_tf:
                tf_mismatch = {
                    "ctgov_timeframe_raw": ct_prim_timeframes[0],
                    "ctgov_tfs": ct_tfs,
                    "pmc_tfs": pmc_tfs,
                }

    drift_flags = []
    if len(ct_prim_tokens) >= 3 and jaccard_recall < 0.25:
        drift_flags.append("B1_LOW_PRIMARY_OVERLAP")
    if best_sec_recall >= 0.60 and jaccard_recall < 0.35:
        drift_flags.append("B2_SECONDARY_MATCHES_BETTER")
    if tf_mismatch is not None:
        drift_flags.append("B3_TIMEFRAME_MISMATCH")

    return {
        "status": "checked",
        "ctgov_primary_count": len(ct_primaries),
        "ctgov_primary_measures": ct_prim_measures,
        "ctgov_primary_timeframes": ct_prim_timeframes,
        "pmc_primary_sentences": all_prim_sents[:5],
        "primary_token_recall": round(jaccard_recall, 3),
        "best_secondary_recall": round(best_sec_recall, 3),
        "best_secondary_match": best_sec_match,
        "timeframe_mismatch": tf_mismatch,
        "drift_flags": drift_flags,
    }


def main():
    with open(DATA_DIR / "cohort_linked_oa.json") as f:
        cohort_data = json.load(f)
    pairs = cohort_data["pairs"]

    results = []
    counts = {
        "total_audited": len(pairs),
        "check_a1_trials": 0,
        "check_a2_trials": 0,
        "check_a3_trials": 0,
        "check_a4_trials": 0,
        "check_a5_trials": 0,
        "check_b_checked": 0,
        "check_b_flagged_trials": 0,
        "check_b1_low_overlap": 0,
        "check_b2_sec_upgrade": 0,
        "check_b3_tf_mismatch": 0,
    }

    for pair in pairs:
        pmcid = pair["pmcid"]
        parsed = parse_pmc_xml(pmcid)
        full_text = parsed["abstract"] + "\n" + parsed["body_text"]

        a1 = check_a1_inline_fractions(full_text)
        a23 = check_a2_a3_effect_ci(full_text)
        a2 = [x for x in a23 if x["type"].startswith("A2_")]
        a3 = [x for x in a23 if x["type"].startswith("A3_")]
        a4, a5 = check_a4_a5_tables(parsed["tables"])
        b_res = check_b_outcome_drift(pair, parsed)

        if a1: counts["check_a1_trials"] += 1
        if a2: counts["check_a2_trials"] += 1
        if a3: counts["check_a3_trials"] += 1
        if a4: counts["check_a4_trials"] += 1
        if a5: counts["check_a5_trials"] += 1
        if b_res.get("status") == "checked":
            counts["check_b_checked"] += 1
            df = b_res.get("drift_flags", [])
            if df:
                counts["check_b_flagged_trials"] += 1
                if "B1_LOW_PRIMARY_OVERLAP" in df: counts["check_b1_low_overlap"] += 1
                if "B2_SECONDARY_MATCHES_BETTER" in df: counts["check_b2_sec_upgrade"] += 1
                if "B3_TIMEFRAME_MISMATCH" in df: counts["check_b3_tf_mismatch"] += 1

        results.append(
            {
                "nct_id": pair["nct_id"],
                "pmid": pair["pmid"],
                "pmcid": pmcid,
                "pub_year": pair["pub_year"],
                "journal": pair["journal"],
                "doi": pair["doi"],
                "article_title": pair["article_title"],
                "ctgov_brief_title": pair["ctgov_brief_title"],
                "ctgov_sponsor": pair["ctgov_sponsor"],
                "ctgov_sponsor_class": pair["ctgov_sponsor_class"],
                "ctgov_primary_completion": pair["ctgov_primary_completion"],
                "ctgov_study_first_post": pair["ctgov_study_first_post"],
                "ctgov_last_update_post": pair["ctgov_last_update_post"],
                "check_a1": a1,
                "check_a2": a2,
                "check_a3": a3,
                "check_a4": a4,
                "check_a5": a5,
                "check_b": b_res,
            }
        )

    out_path = DATA_DIR / "forensics_raw_candidates.json"
    with open(out_path, "w") as f:
        json.dump({"summary": counts, "trials": results}, f, indent=2)

    print("=== DETERMINISTIC SCAN SUMMARY (v2 XML-TAG-SAFE) ===")
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
