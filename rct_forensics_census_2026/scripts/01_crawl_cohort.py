#!/usr/bin/env python3
"""
Step 1: Polite, checkpointed, resumable crawler for the 2022-2026 Large-Scale
Open-Access Biomedical RCT Statistical Forensics Census (target N >= 3,500-4,200).

Data Sources (100% official public APIs, $0.00 cost):
  1. Europe PMC REST API (search + fullTextXML)
  2. ClinicalTrials.gov v2 REST API (/api/v2/studies/{NCT_ID})

Strictly excludes the 293 PMCIDs previously audited in ../trial_outcome_drift_2026/.
"""

import csv
import json
import os
import random
import re
import sys
import time
import xml.etree.ElementTree as ET
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
XML_DIR = RAW_DIR / "pmc_xml"
CTGOV_DIR = RAW_DIR / "ctgov_json"
DATA_DIR = BASE_DIR / "data"
POP_FILE = RAW_DIR / "epmc_population_2022_2026.json"
SAMPLE_FILE = DATA_DIR / "sampled_candidates_5200.json"

XML_DIR.mkdir(parents=True, exist_ok=True)
CTGOV_DIR.mkdir(parents=True, exist_ok=True)
DATA_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {
    "User-Agent": "BiomedicalRCTForensicsCensus/1.0 (Academic Open-Science Audit)"
}

EPMC_QUERY = (
    'PUB_TYPE:"Randomized Controlled Trial" '
    "AND OPEN_ACCESS:Y AND IN_PMC:Y "
    "AND FIRST_PDATE:[2022-01-01 TO 2026-12-31] "
    "AND ACCESSION_TYPE:nct"
)

TITLE_EXCLUDE_RE = re.compile(
    r"\b(study protocol|trial protocol|protocol for|protocol of|"
    r"systematic review|meta-analysis|meta analysis|scoping review|narrative review|"
    r"secondary analysis|post-hoc|post hoc|subgroup analysis|exploratory analysis|"
    r"ancillary study|cost-effectiveness|economic evaluation|budget impact|"
    r"qualitative study|process evaluation|erratum|corrigendum|correction to|"
    r"retraction|editorial|commentary|letter to the editor|statistical analysis plan)\b",
    re.IGNORECASE,
)

NCT_RE = re.compile(r"\bNCT\d{8}\b")

SEED = 20261228
TARGET_SAMPLE = 5200


def load_previous_pmcids():
    prev_csv = BASE_DIR.parent / "trial_outcome_drift_2026" / "data" / "cohort_manifest.csv"
    prev = set()
    if prev_csv.exists():
        with open(prev_csv, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row.get("pmcid"):
                    prev.add(row["pmcid"].strip())
    return prev


def fetch_epmc_population():
    if POP_FILE.exists():
        print(f"[1/4] Loading cached Europe PMC population from {POP_FILE}...")
        with open(POP_FILE, encoding="utf-8") as f:
            return json.load(f)

    print("[1/4] Querying Europe PMC for complete 2022-2026 OA NCT-linked RCT population...")
    session = requests.Session()
    session.headers.update(HEADERS)
    cursor = "*"
    records = []
    page = 0
    while True:
        page += 1
        params = {
            "query": EPMC_QUERY,
            "format": "json",
            "pageSize": 1000,
            "resultType": "core",
            "cursorMark": cursor,
        }
        for attempt in range(5):
            try:
                r = session.get(
                    "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                    params=params,
                    timeout=60,
                )
                if r.status_code == 200:
                    break
                time.sleep(2 ** attempt)
            except Exception as e:
                print(f"  page {page} attempt {attempt+1} error: {e}")
                time.sleep(2 ** attempt)
        else:
            raise RuntimeError(f"Failed to fetch Europe PMC page {page}")

        data = r.json()
        hit_count = data.get("hitCount", 0)
        results = data.get("resultList", {}).get("result", [])
        if not results:
            break

        for x in results:
            pmcid = x.get("pmcid")
            if not pmcid:
                continue
            jinfo = (x.get("journalInfo") or {}).get("journal") or {}
            mesh = [
                m.get("descriptorName", "")
                for m in ((x.get("meshHeadingList") or {}).get("meshHeading") or [])
                if m.get("descriptorName")
            ]
            ptypes = (x.get("pubTypeList") or {}).get("pubType") or []
            records.append(
                {
                    "pmcid": pmcid,
                    "pmid": x.get("pmid", ""),
                    "doi": x.get("doi", ""),
                    "title": x.get("title", ""),
                    "pub_year": str(x.get("pubYear", "")),
                    "first_pdate": x.get("firstPublicationDate", ""),
                    "journal": jinfo.get("title", "") or x.get("journalTitle", ""),
                    "journal_iso": jinfo.get("isoabbreviation", ""),
                    "issn": jinfo.get("essn", "") or jinfo.get("issn", ""),
                    "language": x.get("language", ""),
                    "cited_by": int(x.get("citedByCount", 0) or 0),
                    "pub_types": ptypes,
                    "mesh": mesh,
                    "abstract_ncts": sorted(set(NCT_RE.findall(x.get("abstractText") or ""))),
                }
            )

        next_cursor = data.get("nextCursorMark")
        if page % 5 == 0 or not next_cursor or next_cursor == cursor:
            print(f"  Page {page}: collected {len(records)} / {hit_count} records")
        if not next_cursor or next_cursor == cursor:
            break
        cursor = next_cursor
        time.sleep(0.15)

    with open(POP_FILE, "w", encoding="utf-8") as f:
        json.dump(records, f)
    print(f"  Saved {len(records)} total Europe PMC records to {POP_FILE}")
    return records


def filter_and_sample(records, prev_pmcids):
    if SAMPLE_FILE.exists():
        print(f"[2/4] Loading fixed-seed sample from {SAMPLE_FILE}...")
        with open(SAMPLE_FILE, encoding="utf-8") as f:
            return json.load(f)

    seen_pmc = set()
    eligible = []
    excluded_counts = Counter()

    for rec in records:
        pmcid = rec["pmcid"]
        if pmcid in seen_pmc:
            excluded_counts["duplicate_pmcid"] += 1
            continue
        seen_pmc.add(pmcid)

        if pmcid in prev_pmcids:
            excluded_counts["overlap_trial_outcome_drift_2026"] += 1
            continue

        lang = (rec.get("language") or "eng").lower()
        if lang and lang not in ("eng", "en"):
            excluded_counts["non_english"] += 1
            continue

        yr = rec.get("pub_year", "")
        if yr not in ("2022", "2023", "2024", "2025", "2026"):
            excluded_counts["year_out_of_range"] += 1
            continue

        title = rec.get("title") or ""
        if TITLE_EXCLUDE_RE.search(title):
            excluded_counts["excluded_title_type"] += 1
            continue

        ptypes_lower = {p.lower() for p in (rec.get("pub_types") or [])}
        if any(
            bad in ptypes_lower
            for bad in ("published erratum", "retracted publication", "comment", "editorial", "letter", "review", "meta-analysis")
        ):
            excluded_counts["excluded_pubtype"] += 1
            continue

        eligible.append(rec)

    # Sort deterministically by pmcid before fixed-seed sampling
    eligible.sort(key=lambda r: r["pmcid"])
    rng = random.Random(SEED)
    if len(eligible) > TARGET_SAMPLE:
        sample = rng.sample(eligible, TARGET_SAMPLE)
    else:
        sample = list(eligible)
    sample.sort(key=lambda r: r["pmcid"])

    meta = {
        "epmc_total_raw": len(records),
        "eligible_pool": len(eligible),
        "excluded_breakdown": dict(excluded_counts),
        "seed": SEED,
        "target_sample": TARGET_SAMPLE,
        "sampled_count": len(sample),
        "records": sample,
    }
    with open(SAMPLE_FILE, "w", encoding="utf-8") as f:
        json.dump(meta, f)
    print(
        f"[2/4] Eligible pool: {len(eligible)} (from {len(records)} raw; "
        f"excluded={dict(excluded_counts)}). Sampled {len(sample)} (seed={SEED})."
    )
    return meta


def download_xml_batches(pmcids, batch_size=40):
    """Polite batched NCBI E-utilities efetch (40 PMCIDs/req, <= 2 req/s)."""
    session = requests.Session()
    session.headers.update(HEADERS)
    stats = Counter()
    todo = []
    for p in pmcids:
        out = XML_DIR / f"{p}.xml"
        if out.exists() and out.stat().st_size > 1500:
            stats["cached"] += 1
        else:
            todo.append(p)

    print(f"  XMLs cached: {stats['cached']}, to fetch via NCBI efetch batches: {len(todo)}")
    t0 = time.time()
    for i in range(0, len(todo), batch_size):
        batch = todo[i : i + batch_size]
        id_str = ",".join(batch)
        fetched_set = set()
        for attempt in range(4):
            try:
                r = session.get(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                    params={"db": "pmc", "id": id_str, "retmode": "xml"},
                    timeout=90,
                )
                if r.status_code == 200 and b"<article" in r.content[:5000]:
                    root = ET.fromstring(r.content)
                    for art in root.findall(".//article"):
                        if art.find(".//body") is None:
                            continue
                        pmcid_found = None
                        for el in art.findall(".//article-id"):
                            ptype = el.attrib.get("pub-id-type", "")
                            if ptype in ("pmc", "pmcid") and el.text:
                                txt = el.text.strip()
                                pmcid_found = txt if txt.startswith("PMC") else f"PMC{txt}"
                                break
                        if pmcid_found:
                            out = XML_DIR / f"{pmcid_found}.xml"
                            out.write_bytes(ET.tostring(art, encoding="utf-8", xml_declaration=True))
                            fetched_set.add(pmcid_found)
                            stats["downloaded_ncbi"] += 1
                    break
                elif r.status_code in (429, 500, 502, 503, 504):
                    time.sleep(2.0 * (2 ** attempt))
                else:
                    time.sleep(1.0)
            except Exception as e:
                print(f"  batch {i//batch_size} attempt {attempt+1} error: {e}")
                time.sleep(2.0 * (2 ** attempt))

        stats["missing_or_no_body"] += len(batch) - len(fetched_set)
        done = min(i + batch_size, len(todo))
        if (i // batch_size + 1) % 10 == 0 or done == len(todo):
            print(f"  XML batch progress: {done}/{len(todo)} ({time.time()-t0:.1f}s) | {dict(stats)}")
        time.sleep(0.45)

    return stats


def download_ctgov_batches(nct_ids, batch_size=100):
    """Polite batched ClinicalTrials.gov v2 /api/v2/studies?filter.ids=..."""
    session = requests.Session()
    session.headers.update(HEADERS)
    stats = Counter()
    todo = []
    for nct in nct_ids:
        out = CTGOV_DIR / f"{nct}.json"
        if out.exists() and out.stat().st_size > 200:
            stats["cached"] += 1
        else:
            todo.append(nct)

    print(f"  CT.gov cached: {stats['cached']}, to fetch via v2 batches: {len(todo)}")
    t0 = time.time()
    for i in range(0, len(todo), batch_size):
        batch = todo[i : i + batch_size]
        id_str = ",".join(batch)
        fetched = 0
        for attempt in range(4):
            try:
                r = session.get(
                    "https://clinicaltrials.gov/api/v2/studies",
                    params={"filter.ids": id_str, "pageSize": batch_size},
                    timeout=60,
                )
                if r.status_code == 200:
                    studies = r.json().get("studies") or []
                    for st in studies:
                        nct = ((st.get("protocolSection") or {}).get("identificationModule") or {}).get("nctId")
                        if nct:
                            (CTGOV_DIR / f"{nct}.json").write_text(json.dumps(st), encoding="utf-8")
                            fetched += 1
                            stats["downloaded_ctgov"] += 1
                    break
                elif r.status_code in (429, 500, 502, 503, 504):
                    time.sleep(2.0 * (2 ** attempt))
            except Exception as e:
                print(f"  CT.gov batch {i//batch_size} attempt {attempt+1} error: {e}")
                time.sleep(2.0 * (2 ** attempt))
        stats["not_found"] += max(0, len(batch) - fetched)
        done = min(i + batch_size, len(todo))
        if (i // batch_size + 1) % 10 == 0 or done == len(todo):
            print(f"  CT.gov batch progress: {done}/{len(todo)} ({time.time()-t0:.1f}s) | {dict(stats)}")
        time.sleep(0.25)

    return stats


def extract_primary_nct_from_xml(pmcid, abstract_ncts):
    """Extract clean 1-to-1 NCT ID from JATS XML (prioritizing registration/abstract)."""
    path = XML_DIR / f"{pmcid}.xml"
    if not path.exists():
        return None, "no_xml"
    try:
        raw = path.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        return None, "read_error"

    # Quick validity check
    if "<body" not in raw:
        return None, "no_body"

    all_ncts = sorted(set(NCT_RE.findall(raw)))
    if not all_ncts:
        return None, "no_nct_in_xml"
    if len(all_ncts) == 1:
        return all_ncts[0], "unique_xml"

    # If abstract explicitly cites exactly 1 NCT, use it
    if len(abstract_ncts) == 1 and abstract_ncts[0] in all_ncts:
        return abstract_ncts[0], "unique_abstract"

    # Check explicit trial registration sentence in abstract/front/methods
    reg_pat = re.compile(
        r"(?:trial registration|clinicaltrials\.gov|registered\s+(?:at|with|in|on)|registration\s+number|identifier)"
        r"[^.;\n]{0,120}?\b(NCT\d{8})\b",
        re.IGNORECASE,
    )
    reg_ncts = sorted(set(reg_pat.findall(raw[:40000])))
    if len(reg_ncts) == 1:
        return reg_ncts[0], "unique_registration_stmt"

    return None, f"multi_nct_{len(all_ncts)}"


def download_one_ctgov(nct_id):
    out = CTGOV_DIR / f"{nct_id}.json"
    if out.exists() and out.stat().st_size > 200:
        return nct_id, "cached"

    url = f"https://clinicaltrials.gov/api/v2/studies/{nct_id}"
    for attempt in range(4):
        try:
            r = requests.get(url, headers=HEADERS, timeout=30)
            if r.status_code == 200:
                out.write_bytes(r.content)
                return nct_id, "downloaded"
            elif r.status_code == 404:
                return nct_id, "not_found"
            elif r.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (2 ** attempt))
            else:
                return nct_id, f"http_{r.status_code}"
        except Exception:
            time.sleep(1.0 * (2 ** attempt))
    return nct_id, "failed"


def classify_journal_tier(journal_name):
    j = (journal_name or "").lower().strip()
    # Tier 1: Top General Medical
    t1 = (
        "new england journal of medicine",
        "the lancet",
        "lancet (london, england)",
        "jama",
        "bmj (clinical research ed.)",
        "the bmj",
        "nature medicine",
        "annals of internal medicine",
    )
    if j in t1 or j == "lancet" or j == "bmj":
        return "Tier 1: Top General Medical"

    # Tier 4: Mega / Broad OA Publishers
    t4_markers = (
        "plos one",
        "scientific reports",
        "bmj open",
        "trials",
        "medicine",
        "cureus",
        "frontiers in",
        "bmc ",
        "international journal of environmental research",
        "journal of clinical medicine",
        "nutrients",
        "cancers",
        "diagnostics",
        "healthcare",
        "pharmaceutics",
        "vaccines",
        "jmir",
        "peerj",
        "heliyon",
        "sage open",
        "springerplus",
    )
    if any(j == m or j.startswith(m) for m in t4_markers):
        return "Tier 4: Broad / Mega-OA"

    # Tier 2: High-Impact Specialty / Flagship Family
    t2_markers = (
        "lancet ",
        "jama ",
        "nature ",
        "journal of clinical oncology",
        "circulation",
        "european heart journal",
        "journal of the american college of cardiology",
        "gastroenterology",
        "gut",
        "hepatology",
        "diabetes care",
        "annals of oncology",
        "blood",
        "neurology",
        "american journal of respiratory",
        "intensive care medicine",
        "chest",
        "clinical infectious diseases",
        "annals of surgery",
        "british journal of surgery",
        "anesthesiology",
        "ophthalmology",
        "pediatrics",
        "american journal of psychiatry",
        "molecular psychiatry",
        "eclinicalmedicine",
        "plos medicine",
        "bmc medicine",
        "journal of hepatology",
        "kidney international",
        "arthritis & rheumatology",
        "annals of the rheumatic diseases",
        "european urology",
        "radiology",
        "brain",
    )
    if any(j.startswith(m) or j == m.strip() for m in t2_markers):
        return "Tier 2: High-Impact Specialty"

    return "Tier 3: Peer-Reviewed Specialty"


SPECIALTY_RULES = [
    ("Oncology", r"\b(cancer|carcinoma|tumor|tumour|neoplasm|leukemia|lymphoma|melanoma|sarcoma|myeloma|glioma|oncolog|chemotherapy|metastatic|malignan)\b"),
    ("Cardiology & Vascular", r"\b(cardiac|cardiovascular|heart|coronary|myocardial|atrial fibrillation|hypertension|stroke|thrombosis|vascular|aortic|angina|arrhythmia|heart failure|pci|stent)\b"),
    ("Neurology & Psychiatry", r"\b(depression|depressive|anxiety|schizophrenia|bipolar|ptsd|psychiatr|mental health|alzheimer|dementia|parkinson|epilepsy|migraine|multiple sclerosis|neurolog|insomnia|autism|adhd|substance use|opioid|alcohol)\b"),
    ("Infectious Disease", r"\b(covid|sars-cov|hiv|aids|hepatitis|tuberculosis|malaria|influenza|sepsis|infection|infectious|antibiotic|antimicrobial|vaccine|vaccination|viral|bacterial|pneumonia)\b"),
    ("Surgery & Anesthesiology", r"\b(surgery|surgical|postoperative|perioperative|anesthesia|anaesthesia|anesthesiol|laparoscopic|arthroplasty|resection|analgesia|intubation|nerve block|cesarean|caesarean|appendectomy|hernia)\b"),
    ("Endocrinology & Metabolic", r"\b(diabetes|diabetic|glycemic|insulin|obesity|overweight|weight loss|metabolic|thyroid|lipid|cholesterol|pcos|endocrine|osteoporosis)\b"),
    ("Musculoskeletal & Rehab", r"\b(osteoarthritis|rheumatoid|back pain|knee|hip|shoulder|spine|spinal|fracture|musculoskeletal|rehabilitation|physical therapy|physiotherapy|orthopedic|orthopaedic|fibromyalgia|tendon)\b"),
    ("Respiratory & Critical Care", r"\b(asthma|copd|pulmonary|respiratory|lung|ventilat|icu|intensive care|critical care|ards|sleep apnea|bronch)\b"),
    ("Gastroenterology & Hepatology", r"\b(gastro|bowel|colitis|crohn|ibs|liver|cirrhosis|nafld|mash|pancrea|colonoscopy|endoscopy|reflux|gerd|ulcer|celiac|microbiome)\b"),
    ("Pediatrics & OB-GYN", r"\b(pediatric|paediatric|infant|neonate|neonatal|newborn|children|adolescent|pregnan|maternal|obstetric|gynecolog|postpartum|preterm|fertility|ivf|menstrua)\b"),
    ("Public Health & Behavioral", r"\b(smoking|tobacco|exercise|physical activity|diet|nutrition|behavioral|behavioural|lifestyle|mindfulness|telemedicine|digital health|mhealth|preventive|screening|adherence)\b"),
]


def classify_specialty(conditions, mesh_list, journal, title):
    blob = " ".join(
        (conditions or [])
        + (mesh_list or [])
        + [journal or "", title or ""]
    ).lower()
    for spec, pat in SPECIALTY_RULES:
        if re.search(pat, blob):
            return spec
    return "Other Clinical"


def main():
    prev_pmcids = load_previous_pmcids()
    print(f"Loaded {len(prev_pmcids)} previous PMCIDs from trial_outcome_drift_2026 to exclude.")

    pop = fetch_epmc_population()
    sample_meta = filter_and_sample(pop, prev_pmcids)
    sampled = sample_meta["records"]

    # Step 3: Download full-text JATS XML via polite NCBI E-utilities batches
    print(f"[3/4] Downloading JATS XML for {len(sampled)} sampled OA RCTs (batched NCBI efetch, resumable)...")
    xml_stats = download_xml_batches([r["pmcid"] for r in sampled], batch_size=40)

    # Extract 1-to-1 NCT IDs from XML
    linked_xml = []
    nct_link_stats = Counter()
    for rec in sampled:
        nct_id, reason = extract_primary_nct_from_xml(rec["pmcid"], rec.get("abstract_ncts") or [])
        nct_link_stats[reason] += 1
        if nct_id:
            rec_copy = dict(rec)
            rec_copy["nct_id"] = nct_id
            rec_copy["nct_link_method"] = reason
            linked_xml.append(rec_copy)

    print(f"  1-to-1 NCT extraction: {len(linked_xml)} linked | breakdown: {dict(nct_link_stats)}")

    # Deduplicate by NCT ID (keep earliest publication date / lowest PMCID so 1-to-1)
    linked_xml.sort(key=lambda r: (r.get("first_pdate") or "9999", r["pmcid"]))
    unique_by_nct = {}
    dup_nct = 0
    for rec in linked_xml:
        nct = rec["nct_id"]
        if nct in unique_by_nct:
            dup_nct += 1
            continue
        unique_by_nct[nct] = rec
    linked_unique = list(unique_by_nct.values())
    print(f"  Unique NCT 1-to-1 articles: {len(linked_unique)} (dropped {dup_nct} duplicate-NCT articles)")

    # Step 4: Download ClinicalTrials.gov v2 JSONs via polite batches
    print(f"[4/4] Fetching ClinicalTrials.gov v2 records for {len(linked_unique)} unique NCT IDs (batched v2 API, resumable)...")
    ct_stats = download_ctgov_batches([r["nct_id"] for r in linked_unique], batch_size=100)

    # Verify CT.gov studyType == INTERVENTIONAL and randomized, build final cohort manifest
    final_cohort = []
    ct_filter_stats = Counter()

    for rec in linked_unique:
        nct_id = rec["nct_id"]
        ct_path = CTGOV_DIR / f"{nct_id}.json"
        if not ct_path.exists():
            ct_filter_stats["missing_ctgov_json"] += 1
            continue
        try:
            ct = json.loads(ct_path.read_text(encoding="utf-8"))
        except Exception:
            ct_filter_stats["corrupt_ctgov_json"] += 1
            continue

        ps = ct.get("protocolSection") or {}
        design = ps.get("designModule") or {}
        study_type = design.get("studyType", "")
        alloc = (design.get("designInfo") or {}).get("allocation", "")
        if study_type != "INTERVENTIONAL":
            ct_filter_stats[f"non_interventional_{study_type}"] += 1
            continue
        if alloc and alloc not in ("RANDOMIZED", "NA"):
            ct_filter_stats[f"non_randomized_{alloc}"] += 1
            continue

        phases = design.get("phases") or ["NA"]
        phase_str = "/".join(phases)
        status_mod = ps.get("statusModule") or {}
        first_post = (status_mod.get("studyFirstPostDateStruct") or {}).get("date", "")
        comp_date = (status_mod.get("primaryCompletionDateStruct") or {}).get("date", "")
        overall_status = status_mod.get("overallStatus", "")
        enrollment = (design.get("enrollmentInfo") or {}).get("count", "")
        conditions = (ps.get("conditionsModule") or {}).get("conditions") or []
        outcomes = ps.get("outcomesModule") or {}
        prim_outcomes = outcomes.get("primaryOutcomes") or []
        sec_outcomes = outcomes.get("secondaryOutcomes") or []
        sponsor = ((ps.get("sponsorCollaboratorsModule") or {}).get("leadSponsor") or {}).get("class", "")

        j_tier = classify_journal_tier(rec.get("journal", ""))
        specialty = classify_specialty(conditions, rec.get("mesh"), rec.get("journal"), rec.get("title"))

        final_cohort.append(
            {
                "pmcid": rec["pmcid"],
                "pmid": rec.get("pmid", ""),
                "doi": rec.get("doi", ""),
                "nct_id": nct_id,
                "nct_link_method": rec["nct_link_method"],
                "pub_year": rec["pub_year"],
                "first_pdate": rec.get("first_pdate", ""),
                "journal": rec.get("journal", ""),
                "journal_tier": j_tier,
                "specialty": specialty,
                "phase": phase_str,
                "allocation": alloc or "NA",
                "overall_status": overall_status,
                "ct_first_post_date": first_post,
                "ct_primary_completion": comp_date,
                "ct_enrollment": enrollment,
                "sponsor_class": sponsor,
                "n_ct_primary_outcomes": len(prim_outcomes),
                "n_ct_secondary_outcomes": len(sec_outcomes),
                "title": rec.get("title", ""),
            }
        )
        ct_filter_stats["included"] += 1

    final_cohort.sort(key=lambda r: r["pmcid"])

    manifest_path = DATA_DIR / "cohort_manifest.csv"
    fieldnames = [
        "pmcid", "pmid", "doi", "nct_id", "nct_link_method", "pub_year", "first_pdate",
        "journal", "journal_tier", "specialty", "phase", "allocation", "overall_status",
        "ct_first_post_date", "ct_primary_completion", "ct_enrollment", "sponsor_class",
        "n_ct_primary_outcomes", "n_ct_secondary_outcomes", "title",
    ]
    with open(manifest_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(final_cohort)

    summary = {
        "epmc_total_raw": sample_meta["epmc_total_raw"],
        "eligible_pool": sample_meta["eligible_pool"],
        "excluded_pre_sample": sample_meta["excluded_breakdown"],
        "seed": SEED,
        "sampled_count": len(sampled),
        "xml_download_stats": dict(xml_stats),
        "nct_link_stats": dict(nct_link_stats),
        "duplicate_nct_dropped": dup_nct,
        "ctgov_download_stats": dict(ct_stats),
        "ct_filter_stats": dict(ct_filter_stats),
        "final_cohort_n": len(final_cohort),
        "by_year": dict(sorted(Counter(r["pub_year"] for r in final_cohort).items())),
        "by_journal_tier": dict(Counter(r["journal_tier"] for r in final_cohort).most_common()),
        "by_specialty": dict(Counter(r["specialty"] for r in final_cohort).most_common()),
        "by_phase": dict(Counter(r["phase"] for r in final_cohort).most_common()),
    }
    with open(DATA_DIR / "cohort_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== FINAL COHORT SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
