#!/usr/bin/env python3
"""
Step 4: Independent, blind Cross-Lab Blue/Red Adversarial Court across all 277
deterministic trial-check candidates (266 unique trials from N = 4,612 OA RCTs).

Referees ($0.00 OpenRouter, native CLIs):
  - Lab A: Claude Opus 5.6 (`claude -p --model claude-opus-5-6`)
  - Lab B: Codex GPT-6.3 Astra (`codex exec -m gpt-6.3-astra -c model_reasoning_effort="high"`)

Each referee receives the exact same blind COURT_BRIEF.md and chunked JSON dossier,
with read-only access to raw PMC JATS XML and ClinicalTrials.gov v2 JSON files to
verify any borderline table footnote or methods sentence directly from primary sources.
"""

import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
REF_DIR = BASE_DIR / "referee"
CHUNKS_DIR = REF_DIR / "chunks"

CHECKS = [
    ("check_1", "CHECK_1", 25),
    ("check_2", "CHECK_2", 20),
    ("check_3", "CHECK_3", 25),
    ("check_4", "CHECK_4", 20),
]


def extract_json_array(text):
    """Robustly extract a JSON list from LLM output (raw or fenced markdown)."""
    text = (text or "").strip()
    # Try direct parse
    if text.startswith("["):
        try:
            obj = json.loads(text)
            if isinstance(obj, list):
                return obj
        except Exception:
            pass
    # Try ```json ... ``` fenced block
    for m in re.finditer(r"```(?:json)?\s*(\[[\s\S]*?\])\s*```", text):
        try:
            obj = json.loads(m.group(1))
            if isinstance(obj, list):
                return obj
        except Exception:
            pass
    # Fallback: outermost [ ... ]
    i0 = text.find("[")
    i1 = text.rfind("]")
    if i0 != -1 and i1 > i0:
        try:
            obj = json.loads(text[i0 : i1 + 1])
            if isinstance(obj, list):
                return obj
        except Exception:
            pass
    return None


def build_prompt(brief_text, check_code, chunk_items):
    # Trim bulky paths/fields only slightly while keeping full verbatim context + paths
    return (
        f"{brief_text}\n\n"
        f"## Assigned Dossier ({check_code}, N = {len(chunk_items)} candidate trials)\n"
        f"You MUST adjudicate ALL {len(chunk_items)} candidate trials below. "
        f"Return ONLY a valid JSON array of exactly {len(chunk_items)} objects, one per trial, "
        f"with keys: `pmcid`, `nct_id`, `check` (\"{check_code}\"), `verdict` "
        f"(\"CONFIRMED_DISCREPANCY\" or \"REJECTED_BENIGN_OR_NUANCE\"), `category`, "
        f"`verbatim_proof`, `rationale`. Do NOT omit any trial. Do NOT wrap in prose.\n\n"
        f"If you need to inspect a table footnote or Methods section to decide a borderline "
        f"candidate, you may read the `xml_path` or `ctgov_path` directly.\n\n"
        f"```json\n{json.dumps(chunk_items, indent=2)}\n```\n"
    )


def run_opus56(prompt, out_path, raw_log_path):
    cmd = [
        "claude",
        "-p",
        "--model", "claude-opus-5-6",
        "--output-format", "text",
        "--tools", "Read",
        "--permission-mode", "bypassPermissions",
    ]
    proc = subprocess.run(
        cmd,
        input=prompt,
        text=True,
        capture_output=True,
        cwd=str(BASE_DIR),
        timeout=420,
    )
    raw_log_path.write_text(
        f"RC={proc.returncode}\n--- STDOUT ---\n{proc.stdout}\n--- STDERR ---\n{proc.stderr}\n",
        encoding="utf-8",
    )
    if proc.returncode != 0:
        return None, f"rc={proc.returncode}: {proc.stderr[:200]}"
    arr = extract_json_array(proc.stdout)
    if arr is None:
        return None, "json_parse_failed"
    return arr, "ok"


def run_gpt63astra(prompt, out_path, raw_log_path):
    tmp_out = out_path.with_suffix(".codex_msg.txt")
    cmd = [
        "codex",
        "exec",
        "-m", "gpt-6.3-astra",
        "-c", 'model_reasoning_effort="high"',
        "-s", "read-only",
        "-C", str(BASE_DIR),
        "-o", str(tmp_out),
        "-",
    ]
    proc = subprocess.run(
        cmd,
        input=prompt,
        text=True,
        capture_output=True,
        cwd=str(BASE_DIR),
        timeout=480,
    )
    msg_txt = tmp_out.read_text(encoding="utf-8", errors="ignore") if tmp_out.exists() else proc.stdout
    raw_log_path.write_text(
        f"RC={proc.returncode}\n--- MSG ---\n{msg_txt}\n--- STDERR ---\n{proc.stderr[:1500]}\n",
        encoding="utf-8",
    )
    if proc.returncode != 0 and not msg_txt.strip():
        return None, f"rc={proc.returncode}: {proc.stderr[:200]}"
    arr = extract_json_array(msg_txt)
    if arr is None:
        arr = extract_json_array(proc.stdout)
    if arr is None:
        return None, "json_parse_failed"
    return arr, "ok"


def run_one_job(job):
    lab, check_key, check_code, chunk_idx, chunk_items, brief_text = job
    lab_dir = CHUNKS_DIR / lab
    lab_dir.mkdir(parents=True, exist_ok=True)
    out_path = lab_dir / f"{check_key}_chunk_{chunk_idx:02d}.json"
    raw_log_path = lab_dir / f"{check_key}_chunk_{chunk_idx:02d}.log"

    expected_pmcids = {x["pmcid"] for x in chunk_items}
    if out_path.exists():
        try:
            existing = json.loads(out_path.read_text(encoding="utf-8"))
            if isinstance(existing, list) and {x.get("pmcid") for x in existing} >= expected_pmcids:
                return lab, check_key, chunk_idx, "cached", len(existing)
        except Exception:
            pass

    prompt = build_prompt(brief_text, check_code, chunk_items)
    t0 = time.time()
    for attempt in range(2):
        try:
            if lab == "opus56":
                arr, status = run_opus56(prompt, out_path, raw_log_path)
            else:
                arr, status = run_gpt63astra(prompt, out_path, raw_log_path)
            if arr is not None:
                # Normalize check code and verify coverage
                got_pmcids = {x.get("pmcid") for x in arr if isinstance(x, dict)}
                if len(got_pmcids & expected_pmcids) >= len(expected_pmcids):
                    out_path.write_text(json.dumps(arr, indent=2), encoding="utf-8")
                    return lab, check_key, chunk_idx, f"ok({time.time()-t0:.1f}s)", len(arr)
                else:
                    status = f"incomplete({len(got_pmcids & expected_pmcids)}/{len(expected_pmcids)})"
        except subprocess.TimeoutExpired:
            status = "timeout"
        except Exception as e:
            status = f"err:{e}"
        print(f"  [retry {attempt+1}] {lab} {check_key} chunk {chunk_idx}: {status}")
        time.sleep(3)

    return lab, check_key, chunk_idx, f"FAILED:{status}", 0


def main():
    brief_text = (REF_DIR / "COURT_BRIEF.md").read_text(encoding="utf-8")
    jobs = []

    for check_key, check_code, chunk_size in CHECKS:
        dossier = json.loads((DATA_DIR / f"court_dossier_{check_key}.json").read_text(encoding="utf-8"))
        for ci in range(0, len(dossier), chunk_size):
            chunk = dossier[ci : ci + chunk_size]
            idx = ci // chunk_size
            jobs.append(("opus56", check_key, check_code, idx, chunk, brief_text))
            jobs.append(("gpt63astra", check_key, check_code, idx, chunk, brief_text))

    print(f"Launching {len(jobs)} independent Blue/Red Court jobs (Opus 5.6 + GPT-6.3 Astra, max_workers=4)...")
    t0 = time.time()
    failures = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_one_job, j) for j in jobs]
        done = 0
        for fut in as_completed(futs):
            lab, ck, idx, status, n_items = fut.result()
            done += 1
            print(f"  [{done}/{len(jobs)}] {lab:10s} {ck} chunk {idx:02d}: {status} (n={n_items})")
            if status.startswith("FAILED"):
                failures.append((lab, ck, idx, status))

    print(f"\nAll court jobs finished in {time.time()-t0:.1f}s. Failures: {len(failures)}")
    if failures:
        print("FAILURES:", failures)

    # Merge per lab
    for lab in ("opus56", "gpt63astra"):
        merged = {"check_1": [], "check_2": [], "check_3": [], "check_4": []}
        lab_dir = CHUNKS_DIR / lab
        for check_key, _, _ in CHECKS:
            for p in sorted(lab_dir.glob(f"{check_key}_chunk_*.json")):
                merged[check_key].extend(json.loads(p.read_text(encoding="utf-8")))
        out_file = REF_DIR / f"referee_{lab}_adjudication.json"
        out_file.write_text(json.dumps(merged, indent=2), encoding="utf-8")
        counts = {
            k: {
                "total": len(v),
                "confirmed": sum(1 for x in v if x.get("verdict") == "CONFIRMED_DISCREPANCY"),
            }
            for k, v in merged.items()
        }
        print(f"Merged {out_file.name}: {json.dumps(counts)}")


if __name__ == "__main__":
    main()
