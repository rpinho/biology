"""Freeze one claim per distinct detector flag before either referee sees it."""

import re

from consensus_cell_gate import CONFIRM, PIVOT, clean, digest, records


def freeze_claims(items):
    result = {}
    for item in items:
        base = {k: v for k, v in item.items() if k not in ("flags", "flag")}
        flags = item["flags"] if "flags" in item else [item["flag"]]
        for flag in flags:
            claim_id = digest([item["pmcid"], flag["check"], flag])
            anchor = flag.get("match") or flag.get("reported_p") or flag["published_primary_stmts"][0]
            if claim_id in result:
                raise ValueError("Indistinguishable flags. Rerun step 2 to capture cell coordinates.")
            result[claim_id] = dict(base, flag=flag, claim_id=claim_id, cell_anchor=str(anchor))
    return list(result.values())


def validate_batch(check, items, votes):
    """Require exact coverage of the original claims for cached and live votes."""
    expected = {(x["pmcid"], x["claim_id"]): x for x in items}
    if len(expected) != len(items) or not isinstance(votes, list):
        raise ValueError("invalid batch")
    for item in items:
        flag = item["flag"]
        if flag["check"] != check or freeze_claims([item])[0] != item:
            raise ValueError("modified dossier target")
    for _, row in records({check: votes}):
        item = expected.pop((row.get("pmcid"), row.get("claim_id")), None)
        if (not item or row.get("check") != check or row.get("nct_id") != item["nct_id"]
                or row.get("cell_anchor") != item["cell_anchor"]
                or "incidental_findings" not in row):
            raise ValueError("missing, duplicate or retargeted claim")
        if row["verdict"] in CONFIRM:
            proof = clean(row.get("verbatim_proof", ""))
            if not proof or PIVOT.search(row.get("rationale", "")):
                raise ValueError("missing proof or pivot")
            anchor = clean(item["cell_anchor"])
            if not re.search(r"(?<![\d.])" + re.escape(anchor) + r"(?!\d|\.\d)", proof):
                raise ValueError("proof must quote the flagged cell or endpoint")
    if expected:
        raise ValueError("missing claims")
