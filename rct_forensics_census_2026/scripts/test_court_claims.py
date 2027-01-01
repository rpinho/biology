"""Offline tests for the target freeze and the archived consensus release."""

import csv
import importlib
import json
from pathlib import Path

import pytest

from consensus_cell_gate import verify
from court_claims import freeze_claims, validate_batch

ROOT = Path(__file__).resolve().parents[1]


def test_repeated_values_in_different_columns_get_different_ids():
    detector = importlib.import_module("02_run_forensics")
    table = {"label": "Table 1", "caption": "", "foot": "", "rows": [
        ["Characteristic", "Group A n = 48", "Group B n = 48"],
        ["Male, n (%)", "39 (75)", "39 (75)"],
        ["Other", "0", "0"],
    ]}
    flags = detector.run_check_2({"abstract": "", "body_text": "", "tables": [table]})
    items = [{"pmcid": "PMC1", "nct_id": "NCT1", "flags": flags}]
    claims = freeze_claims(items)
    assert len(claims) == len({x["claim_id"] for x in claims}) == 2
    assert {x["cell_anchor"] for x in claims} == {"39 (75)"}
    assert [x["flag"]["coordinates"] for x in claims] == [[1, 2, 2], [1, 2, 3]]
    flags.reverse()
    assert freeze_claims(items) == claims[::-1]


def test_referee_batch_cannot_change_targets_or_reuse_stale_votes():
    flag = {"check": "CHECK_2", "match": "15 (0.17)", "coordinates": [3, 9, 3]}
    claims = freeze_claims([{"pmcid": "PMC1", "nct_id": "NCT1", "flag": flag}])
    row = {k: v for k, v in claims[0].items() if k != "flag"}
    row.update(check="CHECK_2", verdict="CONFIRMED_DISCREPANCY", verbatim_proof="15 (0.17)",
               rationale="Wrong scale", incidental_findings=[])
    validate_batch("CHECK_2", claims, [row])
    for invalid in ([], [row, row], [dict(row, claim_id="other")],
                    [dict(row, cell_anchor="10 (11)")], [dict(row, verbatim_proof="115 (0.17)")],
                    [dict(row, rationale="Would be rejected. A different error was found.")],
                    [{k: v for k, v in row.items() if k != "claim_id"}]):
        with pytest.raises(ValueError):
            validate_batch("CHECK_2", claims, invalid)
    flag["coordinates"][2] += 1
    with pytest.raises(ValueError):
        validate_batch("CHECK_2", claims, [row])


def test_release_matches_both_archived_referees():
    report = verify(*(json.loads((ROOT / "referee" / f"referee_{lab}_adjudication.json").read_text())
                      for lab in ("opus56", "gpt63astra")))
    assert (report["unanimous_pairs"], report["verified_count"], report["unique_documents"]) == (73, 72, 70)
    mismatch, = report["mismatches"]
    assert (mismatch["doc_id"], mismatch["check"], mismatch["pivot_referees"]) == ("PMC13282607", "check_2", [1])
    result = json.loads((ROOT / "data/consensus_verified_findings.json").read_text())
    rows = [row for group in result["unanimous_cases"].values() for row in group]
    with (ROOT / "data/verified_discrepancies_table.csv").open(newline="") as stream:
        assert list(csv.DictReader(stream)) == rows
    assert len(rows) == result["total_unanimous_trial_check_findings"] == 72
    assert {(r["pmcid"], r["check"].lower(), r["claim_id"]) for r in rows} == {
        (m["doc_id"], m["check"], m["claim_id"]) for m in report["verified"]
    }
    assert [r["check"] for r in rows if r["pmcid"] == "PMC13282607"] == ["CHECK_3"]
    split, = [r for r in result["excluded_split_cases"]["check_2"] if r["pmcid"] == "PMC13282607"]
    assert split["confirmed_by"] == "gpt63astra" and split["reason"] == mismatch["code"]
    assert "15 (0.17)" in split["flagged_proof"]
    assert "Motion sickness" in split["incidental_findings"][0]["verbatim_proof"]
