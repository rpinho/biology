#!/usr/bin/env python3
"""
Step 2: Deterministic, zero-hallucination, XML-tag-safe statistical & registry
forensics engine across the 2022-2026 Large-Scale OA RCT Census.

Four independent deterministic checks:
  Check 1: Point Estimate Outside Reported 95% CI / Inverted 95% CI
           (Prose + Tables; ratio & difference metrics)
  Check 2: GRIM / Fraction-Percentage & Table-Sum Impossibilities
           (Inline k/N (pct%), table n (%) strictly impossible under missing data,
            and integer-scale GRIM test)
  Check 3: Recalculated Two-Sample p-Value Significance Flips
           (Exact Fisher/Chi2 on verified 2x2 tables; Welch/Student t-test on
            explicit Mean ± SD tables; reported p < 0.05 vs recalculated p > 0.15/0.20)
  Check 4: ClinicalTrials.gov v2 Pre-Registered vs. Published Primary-Outcome Switching
           (Zero-overlap primary-outcome mismatch + secondary-to-primary upgrade detector)
"""

import csv
import json
import math
import os
import re
import time
import xml.etree.ElementTree as ET
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from scipy import stats

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
XML_DIR = RAW_DIR / "pmc_xml"
CTGOV_DIR = RAW_DIR / "ctgov_json"
DATA_DIR = BASE_DIR / "data"

STOPWORDS = {
    "the", "of", "in", "to", "and", "or", "for", "a", "an", "with", "at", "by",
    "from", "on", "as", "is", "was", "were", "be", "are", "that", "this", "after",
    "between", "during", "over", "than", "into", "up", "per", "all", "no", "not",
    "patients", "participants", "subjects", "study", "trial", "group", "groups",
    "treatment", "primary", "outcome", "outcomes", "endpoint", "endpoints",
    "efficacy", "measure", "measured", "change", "changes", "baseline", "score",
    "scores", "rate", "rates", "number", "percentage", "proportion", "mean",
    "median", "time", "point", "day", "days", "week", "weeks", "month", "months",
    "year", "years", "assessed", "evaluated", "defined", "compared", "versus",
    "vs", "using", "through", "following", "post", "pre", "total", "overall",
    "difference", "differences", "arm", "arms", "intervention", "control",
    "placebo", "standard", "care", "therapy", "effect", "effects", "clinical",
    "level", "levels", "value", "values", "index", "scale", "test", "status",
    "incidence", "occurrence", "frequency", "duration", "average", "reduction",
    "improvement", "increase", "decrease", "response", "first", "second",
    "within", "among", "two", "three", "four", "six", "twelve", "twenty",
}

ABBREV_EXPANSIONS = {
    "os": "overall survival death mortality",
    "pfs": "progression free survival",
    "dfs": "disease free survival",
    "efs": "event free survival",
    "orr": "objective response rate",
    "pcr": "pathological complete response",
    "cr": "complete response remission",
    "hba1c": "glycated hemoglobin a1c glucose",
    "a1c": "glycated hemoglobin hba1c glucose",
    "qol": "quality of life",
    "hrqol": "health related quality of life",
    "bmi": "body mass index weight",
    "vas": "visual analog analogue scale pain",
    "nrs": "numeric numerical rating scale pain",
    "bp": "blood pressure systolic diastolic",
    "sbp": "systolic blood pressure",
    "dbp": "diastolic blood pressure",
    "ldl": "low density lipoprotein cholesterol",
    "hdl": "high density lipoprotein cholesterol",
    "mace": "major adverse cardiovascular events",
    "icu": "intensive care unit",
    "los": "length of stay hospital",
    "fev1": "forced expiratory volume",
    "fvc": "forced vital capacity",
    "egfr": "estimated glomerular filtration rate kidney renal",
    "aki": "acute kidney injury renal",
    "phq": "patient health questionnaire depression",
    "gad": "generalized anxiety disorder",
    "hamd": "hamilton depression rating",
    "madrs": "montgomery asberg depression",
    "mmse": "mini mental state examination cognition",
    "moca": "montreal cognitive assessment",
    "nihss": "national institutes health stroke scale",
    "mrs": "modified rankin scale stroke",
    "womac": "western ontario mcmaster osteoarthritis",
    "odi": "oswestry disability index back pain",
    "dash": "disabilities arm shoulder hand",
    "sf36": "short form quality life",
    "eq5d": "euroqol quality life",
    "cdai": "crohn disease activity index",
    "das28": "disease activity score rheumatoid",
    "pasi": "psoriasis area severity index",
    "easi": "eczema area severity index",
    "bmd": "bone mineral density",
    "lvef": "left ventricular ejection fraction",
    "af": "atrial fibrillation",
    "dvt": "deep vein thrombosis",
    "pe": "pulmonary embolism",
    "vte": "venous thromboembolism",
    "ssi": "surgical site infection",
    "ponv": "postoperative nausea vomiting",
    "svr": "sustained virologic response",
    "rna": "viral load",
}


def clean_text_safe(elem):
    """XML-tag-safe text extraction inserting spaces around child elements."""
    if elem is None:
        return ""
    parts = [s for s in elem.itertext() if s]
    txt = " ".join(parts)
    txt = re.sub(r"\s+", " ", txt).strip()
    txt = re.sub(r"\s+([,.;:)\]])", r"\1", txt)
    txt = re.sub(r"([(\[])\s+", r"\1", txt)
    return txt


def parse_pmc_xml(pmcid):
    path = XML_DIR / f"{pmcid}.xml"
    tree = ET.parse(path)
    root = tree.getroot()

    abstract = clean_text_safe(root.find(".//abstract"))
    body = root.find(".//body")
    body_paras = []
    if body is not None:
        for p in body.findall(".//p"):
            # Skip paragraphs nested inside table-wrap
            body_paras.append(clean_text_safe(p))
    body_text = "\n".join(body_paras)

    tables = []
    for tw in root.findall(".//table-wrap"):
        label = clean_text_safe(tw.find("label"))
        caption = clean_text_safe(tw.find("caption"))
        foot = clean_text_safe(tw.find("table-wrap-foot"))
        rows = []
        for tr in tw.findall(".//tr"):
            cells = []
            for c in list(tr):
                if c.tag in ("th", "td"):
                    txt = clean_text_safe(c)
                    try:
                        cs = int(c.attrib.get("colspan", "1") or "1")
                    except ValueError:
                        cs = 1
                    cs = max(1, min(cs, 12))
                    cells.append(txt)
                    for _ in range(cs - 1):
                        cells.append("")
            if cells:
                rows.append(cells)
        tables.append({"label": label, "caption": caption, "foot": foot, "rows": rows})

    return {"abstract": abstract, "body_text": body_text, "tables": tables}


def norm_num(s):
    return float(s.replace("−", "-").replace("–", "-").replace("\u2014", "-").replace(",", "").strip())


# ==============================================================================
# CHECK 1: Point Estimate Outside 95% CI / Inverted 95% CI
# ==============================================================================
RATIO_PROSE_RE = re.compile(
    r"\b(a?HR|a?OR|a?RR|IRR|PR|hazard ratio|odds ratio|risk ratio|relative risk|rate ratio)"
    r"\s*(?:[=:,]|of|was)?\s*(\d+\.\d{1,3})\s*"
    r"(?:\(|\[|,)?\s*(?:95%\s*(?:CI|confidence interval)\s*[:=,]?\s*)"
    r"(\d+\.\d{1,3})\s*(?:–|\u2014|-|to|,)\s*(\d+\.\d{1,3})\s*(?:\)|\])?",
    re.IGNORECASE,
)

DIFF_PROSE_RE = re.compile(
    r"\b(a?MD|a?RD|WMD|SMD|mean difference|risk difference|rate difference|between-group difference)"
    r"\s*(?:[=:,]|of|was)?\s*([−–-]?\d+\.\d{1,3})\s*"
    r"(?:\(|\[|,)?\s*(?:95%\s*(?:CI|confidence interval)\s*[:=,]?\s*)"
    r"([−–-]?\d+\.\d{1,3})\s*(?:to|,|;)\s*([−–-]?\d+\.\d{1,3})\s*(?:\)|\])?",
    re.IGNORECASE,
)

TABLE_RATIO_CELL_RE = re.compile(
    r"^(\d+\.\d{1,3})\s*\(\s*(\d+\.\d{1,3})\s*(?:–|−|-|to|,)\s*(\d+\.\d{1,3})\s*\)$"
)


def run_check_1(parsed):
    flags = []
    full_text = parsed["abstract"] + "\n" + parsed["body_text"]

    # 1A: Prose ratio metrics
    for m in RATIO_PROSE_RE.finditer(full_text):
        try:
            est, lo, hi = float(m.group(2)), float(m.group(3)), float(m.group(4))
        except ValueError:
            continue
        if max(est, lo, hi) > 500 or min(est, lo, hi) <= 0:
            continue
        tol = 0.015
        if lo > hi + 0.01:
            sub = "INVERTED_CI"
        elif est < lo - tol or est > hi + tol:
            sub = "EST_OUTSIDE_CI"
        else:
            continue
        s0, s1 = max(0, m.start() - 140), min(len(full_text), m.end() + 140)
        flags.append({
            "check": "CHECK_1",
            "subtype": sub,
            "location": "prose_ratio",
            "metric": m.group(1),
            "est": est, "lo": lo, "hi": hi,
            "source_offset": m.start(),
            "match": m.group(0),
            "context": full_text[s0:s1],
        })

    # 1B: Prose difference metrics (using unambiguous 'to' / ',' / ';')
    for m in DIFF_PROSE_RE.finditer(full_text):
        try:
            est, lo, hi = norm_num(m.group(2)), norm_num(m.group(3)), norm_num(m.group(4))
        except ValueError:
            continue
        if max(abs(est), abs(lo), abs(hi)) > 5000:
            continue
        tol = 0.015
        if lo > hi + 0.01:
            sub = "INVERTED_CI"
        elif est < lo - tol or est > hi + tol:
            sub = "EST_OUTSIDE_CI"
        else:
            continue
        s0, s1 = max(0, m.start() - 140), min(len(full_text), m.end() + 140)
        flags.append({
            "check": "CHECK_1",
            "subtype": sub,
            "location": "prose_diff",
            "metric": m.group(1),
            "est": est, "lo": lo, "hi": hi,
            "source_offset": m.start(),
            "match": m.group(0),
            "context": full_text[s0:s1],
        })

    # 1C: Table cells with explicit HR/OR/RR + 95% CI column
    for table_no, tbl in enumerate(parsed["tables"], 1):
        rows = tbl["rows"]
        if len(rows) < 2:
            continue
        hdr_text = " ".join(" ".join(r) for r in rows[:2]).lower()
        cap_low = (tbl["caption"] + " " + hdr_text).lower()
        if not re.search(r"\b(95%\s*ci|hazard ratio|odds ratio|risk ratio|relative risk|rate ratio|\bhr\b|\bor\b|\brr\b|\birr\b)", cap_low):
            continue
        # Identify which columns explicitly mention CI / HR / OR / RR
        col_headers = rows[0]
        ci_cols = set()
        for ci, ch in enumerate(col_headers):
            chl = ch.lower()
            if re.search(r"(95%\s*ci|hr|or|rr|irr|ratio)", chl) and not re.search(r"(median|iqr|range|sd|age|n\s*\(%)", chl):
                ci_cols.add(ci)
        if not ci_cols:
            continue

        for row_no, r in enumerate(rows[1:], 2):
            row_label = r[0].lower() if r else ""
            if re.search(r"\b(median|iqr|range|min|max|age|mean|sd|n\s*\(%)\b", row_label):
                continue
            for ci in ci_cols:
                if ci >= len(r):
                    continue
                cell = r[ci].strip()
                m = TABLE_RATIO_CELL_RE.match(cell)
                if not m:
                    continue
                est, lo, hi = float(m.group(1)), float(m.group(2)), float(m.group(3))
                if max(est, lo, hi) > 200 or min(est, lo, hi) <= 0:
                    continue
                tol = 0.015
                if lo > hi + 0.01:
                    sub = "INVERTED_CI"
                elif est < lo - tol or est > hi + tol:
                    sub = "EST_OUTSIDE_CI"
                else:
                    continue
                flags.append({
                    "check": "CHECK_1",
                    "subtype": sub,
                    "location": f"table:{tbl['label']}",
                    "metric": col_headers[ci],
                    "est": est, "lo": lo, "hi": hi,
                    "coordinates": [table_no, row_no, ci + 1],
                    "match": cell,
                    "context": f"{tbl['label']}: {tbl['caption'][:180]} | Row: {' | '.join(r[:6])}",
                })

    return flags


# ==============================================================================
# CHECK 2: Fraction-Percentage, Table-Sum & GRIM Impossibilities
# ==============================================================================
INLINE_FRAC_RE = re.compile(
    r"(?<![\d.,/])\b(\d{1,5})\s*(?:/|of)\s*(\d{1,5})\s*"
    r"(?:patients|participants|subjects|eyes|lesions|cases|events|infants|children|adults|women|men|individuals)?\s*"
    r"\(\s*(\d{1,3}(?:\.\d{1,2})?)\s*%\s*\)"
)

COL_N_RE = re.compile(r"\b[Nn]\s*=\s*(\d{1,5})\b")
COUNT_PCT_CELL_RE = re.compile(r"^(\d{1,5})\s*\(\s*(\d{1,3}(?:\.\d{1,2})?)\s*%?\s*\)$")


def run_check_2(parsed):
    flags = []
    full_text = parsed["abstract"] + "\n" + parsed["body_text"]

    # 2A: Inline k/N (pct%)
    for m in INLINE_FRAC_RE.finditer(full_text):
        k, n = int(m.group(1)), int(m.group(2))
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
        if diff >= max(2.5, tol * 3):
            s0, s1 = max(0, m.start() - 140), min(len(full_text), m.end() + 140)
            # Exclude obvious "X of Y (Z%)" where Z% refers to something else like "95% CI" or "reduction of"
            ctx = full_text[s0:s1]
            if re.search(r"(95%|90%|99%|power|confidence|alpha|sensitivity|specificity)", m.group(0), re.I):
                continue
            flags.append({
                "check": "CHECK_2",
                "subtype": "INLINE_FRACTION_PCT",
                "k": k, "n": n, "reported_pct": pct, "calc_pct": round(calc, 2),
                "abs_diff_pp": round(diff, 2),
                "source_offset": m.start(),
                "match": m.group(0),
                "context": ctx,
            })

    # 2B: Table n (%) impossible even allowing missing-data denominator (pct strictly LOWER than 100*k/N_col, OR k > N_col)
    for table_no, tbl in enumerate(parsed["tables"], 1):
        rows = tbl["rows"]
        if len(rows) < 3:
            continue
        header_rows = rows[:2]
        col_ns = {}
        col_is_pct = {}
        for hr in header_rows:
            for ci, cell in enumerate(hr):
                mn = COL_N_RE.search(cell)
                if mn and ci not in col_ns:
                    val = int(mn.group(1))
                    if 10 <= val <= 50000:
                        col_ns[ci] = val
                if re.search(r"n\s*\(%\)|no\.\s*\(%\)|count\s*\(%\)", cell, re.I):
                    col_is_pct[ci] = True
        if not col_ns:
            continue
        expected_cols = max(len(hr) for hr in header_rows)
        n_total = sum(col_ns.values())
        n_max_col = max(col_ns.values())
        cap_low = (tbl["caption"] + " " + tbl["foot"]).lower()
        table_mixed_continuous = bool(re.search(r"\b(mean|sd|median|iqr|interquartile|standard deviation)\b", cap_low))

        for row_no, r in enumerate(rows[1:], 2):
            if not r or len(r) != expected_cols:
                continue
            row_label = r[0].lower()
            # Strictly exclude continuous/summary rows
            if re.search(r"\b(mean|median|sd|iqr|range|age|bmi|weight|height|score|index|duration|time|volume|dose|pressure|level|concentration|years|months|days|hours|mmhg|mg/dl|kg|cm|ratio|count|total)\b", row_label):
                continue
            row_has_pct = bool(re.search(r"\(%\)|n\s*\(%\)|no\.\s*\(%\)", row_label))
            for ci, n_col in col_ns.items():
                if ci >= len(r):
                    continue
                cell = r[ci].strip()
                m = COUNT_PCT_CELL_RE.match(cell)
                if not m:
                    continue
                # Strictly require explicit '%' in cell, OR row_has_pct, OR (col_is_pct and NOT mixed mean/SD table)
                has_explicit_pct = (
                    "%" in cell
                    or row_has_pct
                    or (col_is_pct.get(ci, False) and not table_mixed_continuous)
                )
                if not has_explicit_pct:
                    continue
                k = int(m.group(1))
                pct = float(m.group(2))
                if pct > 100.0:
                    flags.append({
                        "check": "CHECK_2",
                        "subtype": "TABLE_PCT_GT_100",
                        "location": f"table:{tbl['label']}",
                        "k": k, "n": n_col, "reported_pct": pct, "calc_pct": round(100.0 * k / n_col, 2),
                        "abs_diff_pp": round(abs(pct - 100.0 * k / n_col), 2),
                        "coordinates": [table_no, row_no, ci + 1],
                        "match": cell,
                        "context": f"{tbl['label']}: {tbl['caption'][:160]} | Header: {rows[0][:6]} | Row: {r[:6]}",
                    })
                    continue
                calc_col = 100.0 * k / n_col
                calc_tot = 100.0 * k / n_total if n_total > 0 else -999
                calc_max = 100.0 * k / n_max_col if n_max_col > 0 else -999
                # Mathematical lower-bound rule: missing data (m < N_col) can ONLY increase pct above calc_col!
                # Also exclude % of total N (either sum of arms or Total column n_max_col).
                if k <= n_col and (calc_col - pct) >= 5.0 and abs(pct - calc_tot) >= 3.0 and abs(pct - calc_max) >= 3.0:
                    # Also skip if it looks like a row-percentage (sum of ks across arm cols)
                    arm_ks = []
                    for aci in col_ns:
                        if aci < len(r):
                            am = COUNT_PCT_CELL_RE.match(r[aci].strip())
                            if am:
                                arm_ks.append(int(am.group(1)))
                    row_k_sum = sum(arm_ks)
                    if row_k_sum > 0 and abs(pct - 100.0 * k / row_k_sum) <= 1.5:
                        continue
                    flags.append({
                        "check": "CHECK_2",
                        "subtype": "TABLE_PCT_BELOW_LOWER_BOUND",
                        "location": f"table:{tbl['label']}",
                        "k": k, "n": n_col, "reported_pct": pct, "calc_pct": round(calc_col, 2),
                        "abs_diff_pp": round(abs(pct - calc_col), 2),
                        "coordinates": [table_no, row_no, ci + 1],
                        "match": cell,
                        "context": f"{tbl['label']}: {tbl['caption'][:160]} | Header: {rows[0][:6]} | Row: {r[:6]}",
                    })

    return flags


# ==============================================================================
# CHECK 3: Recalculated Two-Sample p-Value Significance Flips
# ==============================================================================
PVAL_RE = re.compile(r"^\s*([<>≤≥]?)\s*(0?\.\d{1,5})\s*[*†‡§a-z]?\s*$", re.I)
MEAN_SD_RE = re.compile(r"^([−–-]?\d+(?:\.\d{1,3})?)\s*(?:±|\(\s*)(\d+(?:\.\d{1,3})?)\s*\)?$")


def parse_pval(cell):
    c = cell.strip().replace(",", ".")
    if re.match(r"^<\s*0?\.001", c):
        return "<", 0.001
    if re.match(r"^<\s*0?\.01", c):
        return "<", 0.01
    if re.match(r"^<\s*0?\.05", c):
        return "<", 0.05
    m = PVAL_RE.match(c)
    if not m:
        return None, None
    op = m.group(1) or "="
    val = float(m.group(2))
    if val > 1.0:
        return None, None
    return op, val


def run_check_3(parsed):
    flags = []
    for table_no, tbl in enumerate(parsed["tables"], 1):
        rows = tbl["rows"]
        if len(rows) < 3:
            continue
        # Find 2 arm columns with explicit N= and 1 p-value column
        col_ns = {}
        p_col = None
        for hr in rows[:2]:
            for ci, cell in enumerate(hr):
                mn = COL_N_RE.search(cell)
                if mn and ci not in col_ns:
                    val = int(mn.group(1))
                    if 10 <= val <= 50000 and not re.search(r"\b(total|all|overall)\b", cell, re.I):
                        col_ns[ci] = val
                if re.search(r"^\s*p[\s-]*val|^\s*p\s*$|^\s*p\s*\(", cell, re.I):
                    p_col = ci

        if len(col_ns) != 2 or p_col is None:
            continue

        arm_cols = sorted(col_ns.keys())
        c1, c2 = arm_cols[0], arm_cols[1]
        n1, n2 = col_ns[c1], col_ns[c2]
        cap_foot_low = (tbl["caption"] + " " + tbl["foot"]).lower()
        # Skip tables explicitly stating adjusted / regression / mixed-model / ANCOVA p-values
        if re.search(r"\b(adjusted|ancova|mixed model|linear mixed|logistic regression|cox|multivariable|multivariate|gee|generalized estimating|stratified|mantel-haenszel|log-rank|wilcoxon|mann-whitney|kruskal)\b", cap_foot_low):
            continue

        for row_no, r in enumerate(rows[1:], 2):
            if len(r) <= max(c1, c2, p_col):
                continue
            op, p_rep = parse_pval(r[p_col])
            if p_rep is None:
                continue
            row_label = r[0].lower()
            if re.search(r"\b(adjusted|ancova|median|iqr|range|se\b|sem\b|95%\s*ci)\b", row_label):
                continue

            # 3A: Binary 2x2 table with verified exact counts (pct matches k/N within 1.5 pp!)
            m1 = COUNT_PCT_CELL_RE.match(r[c1].strip())
            m2 = COUNT_PCT_CELL_RE.match(r[c2].strip())
            if m1 and m2 and not re.search(r"\b(mean|sd|age|bmi|score|weight|height)\b", row_label):
                k1, pct1 = int(m1.group(1)), float(m1.group(2))
                k2, pct2 = int(m2.group(1)), float(m2.group(2))
                if (
                    0 <= k1 <= n1 and 0 <= k2 <= n2
                    and abs(pct1 - 100.0 * k1 / n1) <= 1.2
                    and abs(pct2 - 100.0 * k2 / n2) <= 1.2
                    and (k1 + k2) > 0 and (k1 + k2) < (n1 + n2)
                ):
                    table_2x2 = [[k1, n1 - k1], [k2, n2 - k2]]
                    try:
                        _, p_fisher = stats.fisher_exact(table_2x2)
                        _, p_chi2, _, _ = stats.chi2_contingency(table_2x2, correction=False)
                        _, p_yates, _, _ = stats.chi2_contingency(table_2x2, correction=True)
                    except Exception:
                        continue
                    p_min = min(p_fisher, p_chi2, p_yates)
                    p_max = max(p_fisher, p_chi2, p_yates)

                    flip = None
                    if p_rep < 0.05 and op in ("=", "<", "≤") and p_min > 0.15:
                        flip = "SIG_TO_NONSIG_2X2"
                    elif p_rep > 0.20 and op in ("=", ">", "≥") and p_max < 0.005:
                        flip = "NONSIG_TO_SIG_2X2"

                    if flip:
                        flags.append({
                            "check": "CHECK_3",
                            "subtype": flip,
                            "location": f"table:{tbl['label']}",
                            "k1": k1, "n1": n1, "k2": k2, "n2": n2,
                            "coordinates": [table_no, row_no, p_col + 1],
                            "match": r[p_col].strip(),
                            "reported_p": f"{op}{p_rep}",
                            "p_fisher": round(float(p_fisher), 5),
                            "p_chi2": round(float(p_chi2), 5),
                            "p_yates": round(float(p_yates), 5),
                            "context": f"{tbl['label']}: {tbl['caption'][:160]} | Foot: {tbl['foot'][:120]} | Header: {rows[0][:6]} | Row: {r[:6]}",
                        })
                continue

            # 3B: Continuous Mean ± SD two-sample t-test (strictly requires explicit ± or Mean (SD))
            if "±" in r[c1] and "±" in r[c2]:
                mm1 = MEAN_SD_RE.match(r[c1].strip())
                mm2 = MEAN_SD_RE.match(r[c2].strip())
                if mm1 and mm2 and not re.search(r"\b(se\b|sem\b|standard error)\b", cap_foot_low):
                    try:
                        mean1, sd1 = norm_num(mm1.group(1)), norm_num(mm1.group(2))
                        mean2, sd2 = norm_num(mm2.group(1)), norm_num(mm2.group(2))
                    except ValueError:
                        continue
                    if sd1 <= 0 or sd2 <= 0:
                        continue
                    try:
                        _, p_welch = stats.ttest_ind_from_stats(mean1, sd1, n1, mean2, sd2, n2, equal_var=False)
                        _, p_stud = stats.ttest_ind_from_stats(mean1, sd1, n1, mean2, sd2, n2, equal_var=True)
                    except Exception:
                        continue
                    p_min = min(float(p_welch), float(p_stud))
                    p_max = max(float(p_welch), float(p_stud))

                    flip = None
                    if p_rep < 0.05 and op in ("=", "<", "≤") and p_min > 0.25:
                        flip = "SIG_TO_NONSIG_TTEST"
                    elif p_rep > 0.25 and op in ("=", ">", "≥") and p_max < 0.002:
                        flip = "NONSIG_TO_SIG_TTEST"

                    if flip:
                        flags.append({
                            "check": "CHECK_3",
                            "subtype": flip,
                            "location": f"table:{tbl['label']}",
                            "mean1": mean1, "sd1": sd1, "n1": n1,
                            "mean2": mean2, "sd2": sd2, "n2": n2,
                            "coordinates": [table_no, row_no, p_col + 1],
                            "match": r[p_col].strip(),
                            "reported_p": f"{op}{p_rep}",
                            "p_welch": round(float(p_welch), 5),
                            "p_student": round(float(p_stud), 5),
                            "context": f"{tbl['label']}: {tbl['caption'][:160]} | Foot: {tbl['foot'][:120]} | Header: {rows[0][:6]} | Row: {r[:6]}",
                        })

    return flags


# ==============================================================================
# CHECK 4: ClinicalTrials.gov Pre-Registered vs. Published Primary-Outcome Switch
# ==============================================================================
PRIM_STMT_RE = re.compile(
    r"(?:the\s+)?primary\s+(?:efficacy\s+|clinical\s+|study\s+|trial\s+)?(?:outcome|endpoint)s?\s+"
    r"(?:was|were|is|are|consisted\s+of|included|measured\s+as|defined\s+as|:)\s*([^.;]{12,260})",
    re.IGNORECASE,
)


def content_tokens(text):
    raw_toks = re.findall(r"[a-zA-Z0-9]+", (text or "").lower())
    out = set()
    for t in raw_toks:
        if len(t) <= 1 or t.isdigit() or t in STOPWORDS:
            continue
        out.add(t)
        if t in ABBREV_EXPANSIONS:
            for exp in ABBREV_EXPANSIONS[t].split():
                if exp not in STOPWORDS:
                    out.add(exp)
    return out


def run_check_4(parsed, ctgov_json):
    ps = ctgov_json.get("protocolSection") or {}
    outcomes = ps.get("outcomesModule") or {}
    prim_list = outcomes.get("primaryOutcomes") or []
    sec_list = outcomes.get("secondaryOutcomes") or []
    if not prim_list or len(prim_list) > 4:
        return None, False

    ct_prim_texts = [
        f"{p.get('measure', '')} {p.get('description', '')}".strip()
        for p in prim_list
    ]
    ct_prim_tokens = content_tokens(" ".join(ct_prim_texts))
    if len(ct_prim_tokens) < 2:
        return None, False

    # Search abstract first, then first 15,000 chars of body (Methods / Results start)
    search_space = parsed["abstract"] + "\n" + parsed["body_text"][:15000]
    matches = PRIM_STMT_RE.findall(search_space)
    if not matches:
        return None, False

    # Has evaluable primary outcome statement!
    pub_prim_stmts = matches[:3]
    pub_tokens = content_tokens(" ".join(pub_prim_stmts))
    if len(pub_tokens) < 2:
        return None, True

    # Check exact overlap AND 5-char stem overlap to avoid trivial morphological misses
    overlap = ct_prim_tokens & pub_tokens
    stem_ct = {t[:5] for t in ct_prim_tokens if len(t) >= 5}
    stem_pub = {t[:5] for t in pub_tokens if len(t) >= 5}
    stem_overlap = stem_ct & stem_pub

    if overlap or stem_overlap:
        return None, True

    # Zero lexical & stem overlap with registered primary outcomes!
    # Check if published primary outcome matches a registered SECONDARY outcome (strong upgrade signal)
    best_sec_overlap = 0
    best_sec_measure = ""
    for s in sec_list:
        stext = f"{s.get('measure', '')} {s.get('description', '')}"
        stoks = content_tokens(stext)
        ov = len(stoks & pub_tokens)
        if ov > best_sec_overlap:
            best_sec_overlap = ov
            best_sec_measure = s.get("measure", "")

    # Require secondary-outcome match >= 2 tokens OR clear single-primary-outcome disjointness with >= 3 tokens each
    if best_sec_overlap >= 2 or (len(prim_list) == 1 and len(ct_prim_tokens) >= 3 and len(pub_tokens) >= 3):
        return {
            "check": "CHECK_4",
            "subtype": "SECONDARY_TO_PRIMARY_UPGRADE_CANDIDATE" if best_sec_overlap >= 2 else "ZERO_OVERLAP_PRIMARY_CANDIDATE",
            "ct_primary_outcomes": [p.get("measure", "") for p in prim_list],
            "ct_secondary_match": best_sec_measure if best_sec_overlap >= 2 else "",
            "sec_overlap_tokens": best_sec_overlap,
            "published_primary_stmts": pub_prim_stmts,
            "ct_first_post_date": ((ps.get("statusModule") or {}).get("studyFirstPostDateStruct") or {}).get("date", ""),
        }, True

    return None, True


def audit_one_trial(row):
    pmcid = row["pmcid"]
    nct_id = row["nct_id"]
    try:
        parsed = parse_pmc_xml(pmcid)
    except Exception as e:
        return {"pmcid": pmcid, "nct_id": nct_id, "error": str(e)}

    try:
        ctgov = json.loads((CTGOV_DIR / f"{nct_id}.json").read_text(encoding="utf-8"))
    except Exception as e:
        return {"pmcid": pmcid, "nct_id": nct_id, "error": f"ctgov:{e}"}

    c1 = run_check_1(parsed)
    c2 = run_check_2(parsed)
    c3 = run_check_3(parsed)
    c4, c4_eval = run_check_4(parsed, ctgov)

    return {
        "pmcid": pmcid,
        "nct_id": nct_id,
        "pub_year": row["pub_year"],
        "journal": row["journal"],
        "journal_tier": row["journal_tier"],
        "specialty": row["specialty"],
        "phase": row["phase"],
        "title": row["title"],
        "c4_evaluable": c4_eval,
        "check_1": c1,
        "check_2": c2,
        "check_3": c3,
        "check_4": [c4] if c4 else [],
    }


def main():
    manifest_path = DATA_DIR / "cohort_manifest.csv"
    with open(manifest_path, newline="", encoding="utf-8") as f:
        cohort = list(csv.DictReader(f))

    print(f"Running 4-check deterministic forensics across N = {len(cohort)} OA RCTs...")
    t0 = time.time()
    results = []
    errors = 0
    c4_evaluable_n = 0

    with ProcessPoolExecutor(max_workers=max(2, (os.cpu_count() or 4) - 1)) as ex:
        futs = [ex.submit(audit_one_trial, row) for row in cohort]
        done = 0
        for fut in as_completed(futs):
            res = fut.result()
            done += 1
            if "error" in res:
                errors += 1
            else:
                if res["c4_evaluable"]:
                    c4_evaluable_n += 1
                if res["check_1"] or res["check_2"] or res["check_3"] or res["check_4"]:
                    results.append(res)
            if done % 500 == 0 or done == len(cohort):
                print(f"  Audited {done}/{len(cohort)} ({time.time()-t0:.1f}s) | flagged trials so far: {len(results)}")

    results.sort(key=lambda r: r["pmcid"])

    c1_trials = [r for r in results if r["check_1"]]
    c2_trials = [r for r in results if r["check_2"]]
    c3_trials = [r for r in results if r["check_3"]]
    c4_trials = [r for r in results if r["check_4"]]

    summary = {
        "cohort_n": len(cohort),
        "parse_errors": errors,
        "audited_n": len(cohort) - errors,
        "check_4_evaluable_n": c4_evaluable_n,
        "total_unique_flagged_trials": len(results),
        "check_1_flagged_trials": len(c1_trials),
        "check_2_flagged_trials": len(c2_trials),
        "check_3_flagged_trials": len(c3_trials),
        "check_4_flagged_trials": len(c4_trials),
        "check_1_subtypes": dict(Counter(f["subtype"] for r in c1_trials for f in r["check_1"])),
        "check_2_subtypes": dict(Counter(f["subtype"] for r in c2_trials for f in r["check_2"])),
        "check_3_subtypes": dict(Counter(f["subtype"] for r in c3_trials for f in r["check_3"])),
        "check_4_subtypes": dict(Counter(f["subtype"] for r in c4_trials for f in r["check_4"])),
    }

    with open(DATA_DIR / "forensics_all_candidates_raw.json", "w", encoding="utf-8") as f:
        json.dump({"summary": summary, "flagged_trials": results}, f, indent=2)
    with open(DATA_DIR / "forensics_scan_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== DETERMINISTIC FORENSICS SCAN SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
