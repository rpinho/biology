#!/usr/bin/env python3
"""
Step 1: Fetch the complete 2024-2026 Phase 3 Completed Randomized Interventional
Trial census from the official ClinicalTrials.gov v2 REST API and link to
Open-Access full-text JATS XML articles via the official Europe PMC REST API.

Zero hallucination, 100% primary-source reproducible.
"""

import json
import os
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path
import requests

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
DATA_DIR = BASE_DIR / "data"
RAW_DIR.mkdir(parents=True, exist_ok=True)
DATA_DIR.mkdir(parents=True, exist_ok=True)
(RAW_DIR / "pmc_xml").mkdir(exist_ok=True)
(RAW_DIR / "ctgov_studies").mkdir(exist_ok=True)

CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies"
EPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EPMC_XML_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

FILTER_QUERY = (
    "AREA[Phase]PHASE3 AND AREA[StudyType]INTERVENTIONAL AND "
    "AREA[DesignAllocation]RANDOMIZED AND AREA[OverallStatus]COMPLETED AND "
    "AREA[PrimaryCompletionDate]RANGE[2024-01-01,2026-12-31]"
)

FIELDS = (
    "NCTId,BriefTitle,OfficialTitle,OverallStatus,Phase,"
    "StartDate,PrimaryCompletionDate,CompletionDate,StudyFirstPostDate,LastUpdatePostDate,"
    "EnrollmentCount,EnrollmentType,LeadSponsorName,LeadSponsorClass,"
    "PrimaryOutcomeMeasure,PrimaryOutcomeDescription,PrimaryOutcomeTimeFrame,"
    "SecondaryOutcomeMeasure,ReferencePMID,ReferenceType,ReferenceCitation,HasResults"
)


def fetch_ctgov_census():
    out_path = DATA_DIR / "ctgov_census_2024_2026.json"
    if out_path.exists() and out_path.stat().st_size > 100_000:
        with open(out_path) as f:
            cached = json.load(f)
        print(f"[CT.gov] Loaded cached census: {cached['fetchedCount']}/{cached['totalCount']}")
        return cached["studies"], cached["totalCount"]
    studies = []
    next_token = None
    page = 0
    total_count = None
    while True:
        page += 1
        params = {
            "filter.advanced": FILTER_QUERY,
            "pageSize": 1000,
            "countTotal": "true",
            "fields": FIELDS,
        }
        if next_token:
            params["pageToken"] = next_token
        r = requests.get(CTGOV_URL, params=params, timeout=60)
        r.raise_for_status()
        payload = r.json()
        if total_count is None:
            total_count = payload.get("totalCount")
        batch = payload.get("studies", [])
        studies.extend(batch)
        print(f"[CT.gov] Page {page}: fetched {len(batch)} (cumulative {len(studies)}/{total_count})")
        next_token = payload.get("nextPageToken")
        if not next_token:
            break
        time.sleep(0.2)

    out_path = DATA_DIR / "ctgov_census_2024_2026.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "query": FILTER_QUERY,
                "totalCount": total_count,
                "fetchedCount": len(studies),
                "studies": studies,
            },
            f,
        )
    return studies, total_count


def extract_pmid_links(studies):
    """Map NCT -> list of RESULT/DERIVED PMIDs."""
    nct_to_pmids = {}
    pmid_to_ncts = {}
    for s in studies:
        proto = s.get("protocolSection", {})
        nct = proto.get("identificationModule", {}).get("nctId")
        refs = proto.get("referencesModule", {}).get("references", [])
        pmids = []
        for ref in refs:
            pmid = ref.get("pmid")
            rtype = ref.get("type", "")
            if pmid and rtype in ("RESULT", "DERIVED"):
                pmids.append((str(pmid).strip(), rtype, ref.get("citation", "")))
        if pmids:
            nct_to_pmids[nct] = pmids
            for pmid, rtype, cit in pmids:
                pmid_to_ncts.setdefault(pmid, []).append(nct)
    return nct_to_pmids, pmid_to_ncts


def query_epmc_by_pmids(pmids):
    """Batch query Europe PMC for PMIDs to find Open Access full-text PMCIDs."""
    pmid_list = sorted(set(pmids))
    results = {}
    batch_size = 40
    for i in range(0, len(pmid_list), batch_size):
        chunk = pmid_list[i : i + batch_size]
        q = " OR ".join(f"EXT_ID:{p}" for p in chunk)
        params = {
            "query": f"({q}) AND SRC:MED",
            "format": "json",
            "pageSize": 100,
            "resultType": "core",
        }
        r = requests.get(EPMC_SEARCH_URL, params=params, timeout=60)
        r.raise_for_status()
        data = r.json()
        for item in data.get("resultList", {}).get("result", []):
            pmid = str(item.get("pmid", "")).strip()
            if pmid:
                results[pmid] = item
        time.sleep(0.15)
    return results


def is_primary_results_article(epmc_item):
    """Exclude obvious protocols, errata, commentaries, editorials, reviews."""
    title = (epmc_item.get("title") or "").lower()
    pub_types = [
        pt.lower()
        for pt in (epmc_item.get("pubTypeList", {}).get("pubType", []) or [])
    ]
    bad_title_patterns = [
        r"\bstudy protocol\b",
        r"\bprotocol for\b",
        r"\bdesign and rationale\b",
        r"\brationale and design\b",
        r"\berratum\b",
        r"\bcorrigendum\b",
        r"\bcorrection to\b",
        r"\bretraction\b",
        r"\bcommentary\b",
        r"\beditorial\b",
        r"\bletter to the editor\b",
        r"\bsystematic review\b",
        r"\bmeta-analysis\b",
        r"\bpooled analysis\b",
        r"\bpost-hoc\b",
        r"\bpost hoc\b",
        r"\bsecondary analysis\b",
        r"\bsub-analysis\b",
        r"\bsubgroup analysis\b",
        r"\bexploratory analysis\b",
        r"\bpharmacokinetic\b",
        r"\bcost-effectiveness\b",
        r"\bhealth-related quality of life\b",
    ]
    for pat in bad_title_patterns:
        if re.search(pat, title):
            return False, f"title_excluded:{pat}"
    bad_types = {"review", "editorial", "letter", "comment", "published erratum", "meta-analysis"}
    if any(bt in pub_types for bt in bad_types):
        return False, "pubtype_excluded"
    return True, "ok"


def download_xml_batch_ncbi(pmcids):
    """Batch-download JATS XML via NCBI E-utilities efetch (15 PMCIDs/req)."""
    xml_ok = {}
    missing = []
    for pmcid in pmcids:
        out = RAW_DIR / "pmc_xml" / f"{pmcid}.xml"
        if out.exists() and out.stat().st_size > 1000:
            xml_ok[pmcid] = True
        else:
            missing.append(pmcid)

    batch_size = 15
    for i in range(0, len(missing), batch_size):
        chunk = missing[i : i + batch_size]
        ids_str = ",".join(chunk)
        try:
            r = requests.get(
                NCBI_EFETCH_URL,
                params={"db": "pmc", "id": ids_str, "retmode": "xml"},
                timeout=60,
            )
            if r.status_code == 200 and "<article" in r.text:
                root = ET.fromstring(r.content)
                for art in root.findall(".//article"):
                    pmcid_found = None
                    for aid in art.findall(".//article-meta/article-id"):
                        if aid.attrib.get("pub-id-type") in ("pmcid", "pmc"):
                            val = (aid.text or "").strip()
                            if val:
                                pmcid_found = val if val.startswith("PMC") else f"PMC{val}"
                                break
                    if pmcid_found and pmcid_found in chunk:
                        # Check if full body exists (not publisher-restricted stub)
                        body = art.find(".//body")
                        if body is not None:
                            out = RAW_DIR / "pmc_xml" / f"{pmcid_found}.xml"
                            out.write_bytes(ET.tostring(art, encoding="utf-8"))
                            xml_ok[pmcid_found] = True
        except Exception as e:
            print(f"[NCBI batch {i}] error: {e}")
        print(
            f"[XML-NCBI] Processed {min(i + batch_size, len(missing))}/{len(missing)} "
            f"(full-text ok so far: {sum(xml_ok.values())}/{len(pmcids)})",
            flush=True,
        )
        time.sleep(0.4)

    # Fallback to Europe PMC sequentially for any missing ones
    still_missing = [p for p in pmcids if not xml_ok.get(p)]
    if still_missing:
        print(f"[XML-EPMC fallback] Trying {len(still_missing)} remaining PMCIDs...", flush=True)
        for idx, pmcid in enumerate(still_missing, 1):
            try:
                r = requests.get(EPMC_XML_URL.format(pmcid=pmcid), timeout=20)
                if r.status_code == 200 and "<body" in r.text:
                    out = RAW_DIR / "pmc_xml" / f"{pmcid}.xml"
                    out.write_text(r.text, encoding="utf-8")
                    xml_ok[pmcid] = True
            except Exception:
                pass
            if idx % 10 == 0 or idx == len(still_missing):
                print(f"[XML-EPMC fallback] {idx}/{len(still_missing)} (total ok: {sum(xml_ok.values())})", flush=True)
            time.sleep(0.25)

    return xml_ok


def main():
    studies, total_count = fetch_ctgov_census()
    study_by_nct = {
        s["protocolSection"]["identificationModule"]["nctId"]: s for s in studies
    }
    nct_to_pmids, pmid_to_ncts = extract_pmid_links(studies)
    print(f"[Link] Trials with RESULT/DERIVED PMIDs: {len(nct_to_pmids)} (unique PMIDs: {len(pmid_to_ncts)})")

    epmc_map = query_epmc_by_pmids(list(pmid_to_ncts.keys()))
    print(f"[EPMC] Resolved metadata for {len(epmc_map)} PMIDs")

    # Filter to Open-Access PMC full-text articles published 2024-2026
    linked_pairs = []
    skipped_reasons = {}
    for nct, pmid_entries in sorted(nct_to_pmids.items()):
        # Prefer RESULT over DERIVED, and pick earliest/primary OA 2024-2026 article
        candidates = []
        for pmid, rtype, cit in pmid_entries:
            item = epmc_map.get(pmid)
            if not item:
                skipped_reasons["no_epmc"] = skipped_reasons.get("no_epmc", 0) + 1
                continue
            pmcid = item.get("pmcid")
            is_oa = item.get("isOpenAccess") == "Y"
            pub_year = int(item.get("pubYear") or 0)
            if not pmcid or not is_oa:
                skipped_reasons["not_oa_pmc"] = skipped_reasons.get("not_oa_pmc", 0) + 1
                continue
            if pub_year < 2024 or pub_year > 2026:
                skipped_reasons["outside_2024_2026"] = skipped_reasons.get("outside_2024_2026", 0) + 1
                continue
            ok, reason = is_primary_results_article(item)
            if not ok:
                skipped_reasons[reason] = skipped_reasons.get(reason, 0) + 1
                continue
            # Also exclude PMIDs linked to >1 NCT (pooled/umbrella multi-trial papers)
            if len(pmid_to_ncts.get(pmid, [])) > 1:
                skipped_reasons["multi_nct_paper"] = skipped_reasons.get("multi_nct_paper", 0) + 1
                continue
            candidates.append((0 if rtype == "RESULT" else 1, pub_year, pmid, pmcid, rtype, item))

        if candidates:
            candidates.sort(key=lambda x: (x[0], x[1], x[2]))
            _, pub_year, pmid, pmcid, rtype, item = candidates[0]
            proto = study_by_nct[nct]["protocolSection"]
            linked_pairs.append(
                {
                    "nct_id": nct,
                    "pmid": pmid,
                    "pmcid": pmcid,
                    "ref_type": rtype,
                    "pub_year": pub_year,
                    "journal": item.get("journalTitle", ""),
                    "doi": item.get("doi", ""),
                    "article_title": item.get("title", ""),
                    "ctgov_brief_title": proto.get("identificationModule", {}).get("briefTitle", ""),
                    "ctgov_primary_completion": proto.get("statusModule", {}).get("primaryCompletionDateStruct", {}).get("date", ""),
                    "ctgov_study_first_post": proto.get("statusModule", {}).get("studyFirstPostDateStruct", {}).get("date", ""),
                    "ctgov_last_update_post": proto.get("statusModule", {}).get("lastUpdatePostDateStruct", {}).get("date", ""),
                    "ctgov_enrollment": proto.get("designModule", {}).get("enrollmentInfo", {}).get("count"),
                    "ctgov_sponsor": proto.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", ""),
                    "ctgov_sponsor_class": proto.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("class", ""),
                    "ctgov_has_results": study_by_nct[nct].get("hasResults", False),
                    "ctgov_primary_outcomes": proto.get("outcomesModule", {}).get("primaryOutcomes", []),
                    "ctgov_secondary_outcomes": [
                        o.get("measure", "")
                        for o in proto.get("outcomesModule", {}).get("secondaryOutcomes", [])
                    ],
                }
            )

    print(f"[Cohort] Candidate 1-to-1 Phase 3 RCT <-> OA PMC pairs (2024-2026): {len(linked_pairs)}")
    print(f"[Skipped breakdown] {json.dumps(skipped_reasons, indent=2)}")

    # Download full-text JATS XML via NCBI batch efetch + EPMC fallback
    xml_ok = download_xml_batch_ncbi([p["pmcid"] for p in linked_pairs])

    final_cohort = [p for p in linked_pairs if xml_ok.get(p["pmcid"])]
    print(f"[Final Cohort] Trials with downloaded full-text PMC XML: {len(final_cohort)}")

    with open(DATA_DIR / "cohort_linked_oa.json", "w") as f:
        json.dump(
            {
                "census_total_phase3_completed_2024_2026": total_count,
                "trials_with_result_or_derived_pmid": len(nct_to_pmids),
                "unique_pmids_resolved_epmc": len(epmc_map),
                "candidate_oa_primary_pairs": len(linked_pairs),
                "final_xml_downloaded_cohort": len(final_cohort),
                "skipped_reasons": skipped_reasons,
                "pairs": final_cohort,
            },
            f,
            indent=2,
        )


if __name__ == "__main__":
    main()
