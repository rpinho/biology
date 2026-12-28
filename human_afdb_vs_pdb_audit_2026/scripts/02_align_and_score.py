#!/usr/bin/env python3
"""
Step 2 (v2 - Court-Revised):
Score all matched RCSB PDB (2024-2026, <= 2.0 A) vs. canonical AlphaFold DB v6
human protein chains using:
  1. Reference-validated mmCIF _struct_ref_seq + label_seq_id residue mapping
     (eliminating expression tags, linkers, and spurious remote matches;
      strictly requiring exact amino-acid identity af_aa == exp_aa for RMSD).
  2. Exact Kabsch C-alpha RMSD (proper rotation det(R) = +1).
  3. Multi-seed iterative TM-score (normalized by aligned core length).
  4. Superposition-free lDDT-CA (|i-j| >= 1, cutoff 15.0 A, thresholds 0.5/1/2/4 A).
  5. PAE-clustered domain alignment across 4 clustering definitions:
     average-linkage 3.0 A, 5.0 A (primary), 7.0 A, and complete-linkage 5.0 A.
"""
import json
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import gemmi
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import cdist, squareform

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
CACHE_DIR = Path(os.environ.get("AFDB_AUDIT_CACHE_DIR", str(BASE_DIR / ".cache")))
PDB_CACHE = CACHE_DIR / "pdb"
AFDB_CACHE = CACHE_DIR / "afdb"

def kabsch_superpose(P, Q, weights=None):
    """Exact Kabsch algorithm rotating P onto Q (Nx3). Guarantees det(R) = +1."""
    if weights is None:
        p_mean = P.mean(axis=0)
        q_mean = Q.mean(axis=0)
        Pc = P - p_mean
        Qc = Q - q_mean
        H = Pc.T @ Qc
    else:
        w = weights / weights.sum()
        p_mean = (P * w[:, None]).sum(axis=0)
        q_mean = (Q * w[:, None]).sum(axis=0)
        Pc = P - p_mean
        Qc = Q - q_mean
        H = (Pc * w[:, None]).T @ Qc

    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    P_rot = (P - p_mean) @ R.T + q_mean
    diff = P_rot - Q
    rmsd = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
    return R, p_mean, q_mean, P_rot, rmsd

def tm_score(P, Q):
    """Multi-seed iterative TM-score normalized by L = len(P) (heuristic lower bound)."""
    L = len(P)
    if L < 5:
        return 0.0
    d0 = 1.24 * ((L - 15.0) ** (1.0 / 3.0)) - 1.8 if L > 21 else 0.5
    d0 = max(d0, 0.5)
    d0_sq = d0 * d0

    best_tm = 0.0
    seeds = [(0, L)]
    for frac in (2, 4):
        frag = max(12, L // frac)
        if frag < L:
            step = max(8, frag // 2)
            for s in range(0, L - frag + 1, step):
                seeds.append((s, s + frag))

    for s, e in seeds:
        R, p_m, q_m, _, _ = kabsch_superpose(P[s:e], Q[s:e])
        P_aligned = (P - p_m) @ R.T + q_m
        d2 = np.sum((P_aligned - Q) ** 2, axis=1)
        tm = float(np.mean(1.0 / (1.0 + d2 / d0_sq)))
        if tm > best_tm:
            best_tm = tm
        for _ in range(8):
            w = 1.0 / ((1.0 + d2 / d0_sq) ** 2)
            R, p_m, q_m, P_aligned, _ = kabsch_superpose(P, Q, weights=w)
            d2 = np.sum((P_aligned - Q) ** 2, axis=1)
            tm_new = float(np.mean(1.0 / (1.0 + d2 / d0_sq)))
            if tm_new > best_tm:
                best_tm = tm_new
            if abs(tm_new - tm) < 1e-5:
                break
            tm = tm_new
    return best_tm

def compute_lddt_ca(P_af, Q_exp, af_indices, cutoff=15.0):
    """Superposition-free lDDT-CA (|i_af - j_af| >= 1, experimental d_exp < 15.0 A)."""
    n = len(P_af)
    if n < 5:
        return None
    D_exp = cdist(Q_exp, Q_exp)
    D_af = cdist(P_af, P_af)
    idx_diff = np.abs(af_indices[:, None] - af_indices[None, :])
    mask = (D_exp < cutoff) & (idx_diff >= 1)
    if not np.any(mask):
        return None
    err = np.abs(D_af[mask] - D_exp[mask])
    score = 0.25 * (
        np.mean(err < 0.5) +
        np.mean(err < 1.0) +
        np.mean(err < 2.0) +
        np.mean(err < 4.0)
    )
    return float(score)

def parse_struct_ref_seq_intervals(cif_path, entity_id, uniprot):
    """
    Parse _struct_ref and _struct_ref_seq from mmCIF to extract exact UniProt
    reference alignment intervals for (entity_id, uniprot):
    returns list of (seq_beg, seq_end, db_beg, db_end) in 1-based label_seq / UniProt numbering.
    """
    doc = gemmi.cif.read(str(cif_path))
    block = doc.sole_block()

    # Map ref_id -> (entity_id, db_name, db_acc)
    ref_ids = set()
    t_ref = block.find("_struct_ref.", ["id", "entity_id", "db_name", "pdbx_db_accession"])
    for row in t_ref:
        rid, eid, dbn, acc = row[0], row[1], row[2].upper(), row[3].split("-")[0]
        if eid == str(entity_id) and dbn == "UNP" and acc == uniprot:
            ref_ids.add(rid)

    intervals = []
    t_seq = block.find("_struct_ref_seq.", ["ref_id", "seq_align_beg", "seq_align_end", "db_align_beg", "db_align_end"])
    for row in t_seq:
        if row[0] in ref_ids:
            try:
                sb, se, db, de = int(row[1]), int(row[2]), int(row[3]), int(row[4])
                if sb <= se and db <= de:
                    intervals.append((sb, se, db, de))
            except ValueError:
                continue
    return intervals

def extract_exp_chain(cif_path, asym_ids, auth_asym_ids):
    st = gemmi.read_structure(str(cif_path))
    if len(st) == 0:
        return None, "no_models"
    model = st[0]
    best = None
    best_chain_id = None
    asym_set = set(asym_ids or [])
    auth_set = set(auth_asym_ids or [])

    for chain in model:
        poly = chain.get_polymer()
        if not poly:
            continue
        sub_id = poly.subchain_id()
        if (asym_set and sub_id in asym_set) or (auth_set and chain.name in auth_set):
            rows = []
            for res in poly:
                info = gemmi.find_tabulated_residue(res.name)
                if not info.is_amino_acid():
                    continue
                ca = res.find_atom("CA", "*")
                if ca is None:
                    continue
                aa = info.one_letter_code.upper()
                if not aa or aa == " ":
                    aa = "X"
                rows.append((aa, [ca.pos.x, ca.pos.y, ca.pos.z], int(res.label_seq), f"{res.seqid.num}{res.seqid.icode.strip()}"))
            if best is None or len(rows) > len(best):
                best = rows
                best_chain_id = f"{chain.name}({sub_id})"
    if best is None:
        return None, "chain_not_found"
    return (best, best_chain_id), "ok"

def extract_afdb_chain(cif_path, pae_path):
    st = gemmi.read_structure(str(cif_path))
    if len(st) == 0:
        return None, "af_no_models"
    model = st[0]
    if len(model) == 0:
        return None, "af_no_chains"
    poly = model[0].get_polymer()
    seq = []
    coords = []
    plddts = []
    resnums = []
    resnum_to_idx = {}
    for res in poly:
        info = gemmi.find_tabulated_residue(res.name)
        if not info.is_amino_acid():
            continue
        ca = res.find_atom("CA", "*")
        if ca is None:
            continue
        aa = info.one_letter_code.upper()
        if not aa or aa == " ":
            aa = "X"
        idx = len(seq)
        rnum = int(res.seqid.num)
        seq.append(aa)
        coords.append([ca.pos.x, ca.pos.y, ca.pos.z])
        plddts.append(float(ca.b_iso))
        resnums.append(rnum)
        resnum_to_idx[rnum] = idx
    with open(pae_path) as f:
        pj = json.load(f)
    pae = np.array(pj[0]["predicted_aligned_error"], dtype=np.float32)
    if pae.shape[0] != len(seq):
        return None, f"pae_shape_mismatch_{pae.shape[0]}_vs_{len(seq)}"
    return (seq, np.array(coords, dtype=np.float64), np.array(plddts, dtype=np.float64), np.array(resnums, dtype=np.int32), resnum_to_idx, pae), "ok"

def map_residues_via_ref_seq(exp_rows, af_seq, resnum_to_idx, intervals):
    """
    Strictly map resolved experimental CA residues to canonical AFDB indices
    using mmCIF _struct_ref_seq intervals + label_seq_id.
    - Non-reference residues (expression tags, linkers) are excluded.
    - Equal-length intervals map 1-to-1 directly by offset.
    - Unequal-length intervals (rare internal indel) align strictly within the
      interval bounds, pruning any isolated < 8M block separated by > 10 gap.
    - Returns (exact_match_pairs, total_ref_pairs, seq_identity, map_mode).
    """
    if not intervals:
        return [], 0, 0.0, "no_struct_ref_seq"

    exp_by_lseq = {row[2]: i for i, row in enumerate(exp_rows) if row[2] is not None and row[2] > 0}
    exact_pairs = []
    total_ref = 0
    used_af = set()
    used_exp = set()
    modes = set()

    for sb, se, db, de in sorted(intervals):
        if (se - sb) == (de - db):
            modes.add("direct_ref_seq")
            for lseq in range(sb, se + 1):
                if lseq not in exp_by_lseq:
                    continue
                i_exp = exp_by_lseq[lseq]
                db_pos = db + (lseq - sb)
                if db_pos not in resnum_to_idx:
                    continue
                i_af = resnum_to_idx[db_pos]
                if i_af in used_af or i_exp in used_exp:
                    continue
                used_af.add(i_af)
                used_exp.add(i_exp)
                total_ref += 1
                if af_seq[i_af] == exp_rows[i_exp][0]:
                    exact_pairs.append((i_af, i_exp))
        else:
            modes.add("bounded_interval_align")
            sub_exp_idx = [exp_by_lseq[ls] for ls in range(sb, se + 1) if ls in exp_by_lseq]
            sub_af_idx = [resnum_to_idx[dp] for dp in range(db, de + 1) if dp in resnum_to_idx]
            if len(sub_exp_idx) < 8 or len(sub_af_idx) < 8:
                continue
            sc = gemmi.AlignmentScoring()
            sc.match, sc.mismatch, sc.gapo, sc.gape = 2, -2, -5, -1
            al = gemmi.align_string_sequences(
                [af_seq[i] for i in sub_af_idx],
                [exp_rows[j][0] for j in sub_exp_idx],
                [], sc
            )
            blocks = re.findall(r'(\d+)([MID])', al.cigar_str())
            ia = ie = 0
            for ls_s, op in blocks:
                n = int(ls_s)
                if op == "M":
                    if n >= 8:
                        for _ in range(n):
                            i_af = sub_af_idx[ia]
                            i_exp = sub_exp_idx[ie]
                            if i_af not in used_af and i_exp not in used_exp:
                                used_af.add(i_af)
                                used_exp.add(i_exp)
                                total_ref += 1
                                if af_seq[i_af] == exp_rows[i_exp][0]:
                                    exact_pairs.append((i_af, i_exp))
                            ia += 1
                            ie += 1
                    else:
                        ia += n
                        ie += n
                elif op == "I":
                    ia += n
                elif op == "D":
                    ie += n

    if total_ref == 0:
        return [], 0, 0.0, "empty_ref_map"
    exact_pairs.sort(key=lambda x: x[0])
    return exact_pairs, total_ref, len(exact_pairs) / total_ref, "+".join(sorted(modes))

def pae_cluster_metrics(P70, Q70, idx70, res70, plddt70, pae70_sym, method="average", threshold=5.0):
    cond = squareform(pae70_sym, checks=False)
    Z = linkage(cond, method=method)
    labels = fcluster(Z, t=threshold, criterion="distance")

    domains = []
    for lab in np.unique(labels):
        dmask = labels == lab
        dsize = int(dmask.sum())
        if dsize < 30:
            continue
        Pd, Qd = P70[dmask], Q70[dmask]
        idxd = idx70[dmask]
        pld = plddt70[dmask]
        pae_d = pae70_sym[np.ix_(dmask, dmask)]
        _, _, _, _, d_rmsd70 = kabsch_superpose(Pd, Qd)
        d_tm70 = tm_score(Pd, Qd)
        d_lddt70 = compute_lddt_ca(Pd, Qd, idxd)

        dm90 = pld >= 90.0
        dn90 = int(dm90.sum())
        if dn90 >= 30:
            _, _, _, _, d_rmsd90 = kabsch_superpose(Pd[dm90], Qd[dm90])
            d_lddt90 = compute_lddt_ca(Pd[dm90], Qd[dm90], idxd[dm90])
        else:
            d_rmsd90 = None
            d_lddt90 = None

        domains.append({
            "size": dsize,
            "n_plddt90": dn90,
            "res_start": int(res70[dmask].min()),
            "res_end": int(res70[dmask].max()),
            "mean_plddt": round(float(pld.mean()), 2),
            "mean_intra_pae": round(float(pae_d.mean()), 2),
            "max_intra_pae": round(float(pae_d.max()), 2),
            "rmsd_70": float(d_rmsd70),
            "tm_70": float(d_tm70),
            "lddt_70": float(d_lddt70) if d_lddt70 is not None else None,
            "rmsd_90": float(d_rmsd90) if d_rmsd90 is not None else None,
            "lddt_90": float(d_lddt90) if d_lddt90 is not None else None,
        })

    doms_90 = [d for d in domains if d["rmsd_90"] is not None]
    max_dom_rmsd_90 = max((d["rmsd_90"] for d in doms_90), default=None)
    min_dom_lddt_90 = min((d["lddt_90"] for d in doms_90 if d["lddt_90"] is not None), default=None)
    return domains, max_dom_rmsd_90, min_dom_lddt_90

def score_one_pair(rec):
    pdb_id = rec["pdb_id"]
    uniprot = rec["uniprot"]
    pdb_path = PDB_CACHE / f"{pdb_id}.cif.gz"
    af_cif_path = AFDB_CACHE / f"{uniprot}.cif"
    af_pae_path = AFDB_CACHE / f"{uniprot}_pae.json"

    if not (pdb_path.exists() and af_cif_path.exists() and af_pae_path.exists()):
        return {"status": "missing_file", "pdb_id": pdb_id, "uniprot": uniprot}

    try:
        intervals = parse_struct_ref_seq_intervals(pdb_path, rec["entity_id"], uniprot)
        exp_data, st_exp = extract_exp_chain(pdb_path, rec.get("asym_ids"), rec.get("auth_asym_ids"))
        if exp_data is None:
            return {"status": st_exp, "pdb_id": pdb_id, "uniprot": uniprot}
        exp_rows, used_chain = exp_data

        af_data, st_af = extract_afdb_chain(af_cif_path, af_pae_path)
        if af_data is None:
            return {"status": st_af, "pdb_id": pdb_id, "uniprot": uniprot}
        af_seq, af_xyz, af_plddt, af_resnums, resnum_to_idx, pae = af_data

        pairs, total_ref, seq_id, map_mode = map_residues_via_ref_seq(exp_rows, af_seq, resnum_to_idx, intervals)
        if total_ref < 50:
            return {"status": "too_short_ref_mapped", "n_ref": total_ref, "map_mode": map_mode, "pdb_id": pdb_id, "uniprot": uniprot}
        if seq_id < 0.95:
            return {"status": "low_seq_identity", "seq_id": round(seq_id, 4), "n_ref": total_ref, "pdb_id": pdb_id, "uniprot": uniprot}
        if len(pairs) < 50:
            return {"status": "too_short_exact_matched", "n_exact": len(pairs), "pdb_id": pdb_id, "uniprot": uniprot}

        exp_xyz = np.array([r[1] for r in exp_rows], dtype=np.float64)
        af_idx = np.array([p[0] for p in pairs], dtype=np.int32)
        exp_idx = np.array([p[1] for p in pairs], dtype=np.int32)

        P_all = af_xyz[af_idx]
        Q_all = exp_xyz[exp_idx]
        plddt_all = af_plddt[af_idx]
        af_res_all = af_resnums[af_idx]

        m70 = plddt_all >= 70.0
        n70 = int(m70.sum())
        if n70 < 50:
            return {"status": "too_few_plddt70", "n70": n70, "pdb_id": pdb_id, "uniprot": uniprot}

        P70, Q70 = P_all[m70], Q_all[m70]
        idx70 = af_idx[m70]
        res70 = af_res_all[m70]
        plddt70 = plddt_all[m70]

        _, _, _, _, rmsd_70 = kabsch_superpose(P70, Q70)
        tm_70 = tm_score(P70, Q70)
        lddt_70 = compute_lddt_ca(P70, Q70, idx70)

        m90 = plddt_all >= 90.0
        n90 = int(m90.sum())
        if n90 >= 30:
            P90, Q90 = P_all[m90], Q_all[m90]
            idx90 = af_idx[m90]
            res90 = af_res_all[m90]
            _, _, _, _, rmsd_90 = kabsch_superpose(P90, Q90)
            tm_90 = tm_score(P90, Q90)
            lddt_90 = compute_lddt_ca(P90, Q90, idx90)
            mean_plddt_90 = float(plddt_all[m90].mean())

            pae90 = pae[np.ix_(idx90, idx90)]
            pae90_sym = 0.5 * (pae90 + pae90.T)
            D_exp90 = cdist(Q90, Q90)
            D_af90 = cdist(P90, P90)
            rigid_pairs = (pae90_sym <= 5.0) & (np.abs(idx90[:, None] - idx90[None, :]) >= 5)
            if np.any(rigid_pairs):
                dist_err = np.abs(D_af90[rigid_pairs] - D_exp90[rigid_pairs])
                rigid_pair_dist_err_gt3A_90 = float(np.mean(dist_err > 3.0))
            else:
                rigid_pair_dist_err_gt3A_90 = None
        else:
            rmsd_90 = tm_90 = lddt_90 = mean_plddt_90 = rigid_pair_dist_err_gt3A_90 = None

        # PAE clustering across 4 definitions (average 3/5/7 A + complete 5 A)
        pae70 = pae[np.ix_(idx70, idx70)]
        pae70_sym = 0.5 * (pae70 + pae70.T)
        np.fill_diagonal(pae70_sym, 0.0)

        doms_avg5, max_dom90_avg5, min_lddt90_avg5 = pae_cluster_metrics(P70, Q70, idx70, res70, plddt70, pae70_sym, "average", 5.0)
        _, max_dom90_avg3, _ = pae_cluster_metrics(P70, Q70, idx70, res70, plddt70, pae70_sym, "average", 3.0)
        _, max_dom90_avg7, _ = pae_cluster_metrics(P70, Q70, idx70, res70, plddt70, pae70_sym, "average", 7.0)
        _, max_dom90_comp5, _ = pae_cluster_metrics(P70, Q70, idx70, res70, plddt70, pae70_sym, "complete", 5.0)

        out = dict(rec)
        out.update({
            "status": "ok",
            "map_mode": map_mode,
            "used_chain": used_chain,
            "n_ref_mapped": total_ref,
            "n_exact_aligned": len(pairs),
            "seq_identity": round(seq_id, 4),
            "af_res_span": f"{int(af_res_all[0])}-{int(af_res_all[-1])}",
            "n_plddt70": n70,
            "n_plddt90": n90,
            "mean_plddt_70": round(float(plddt70.mean()), 2),
            "mean_plddt_90": round(mean_plddt_90, 2) if mean_plddt_90 is not None else None,
            "rmsd_plddt70": rmsd_70,
            "tm_plddt70": tm_70,
            "lddt_plddt70": lddt_70,
            "rmsd_plddt90": rmsd_90,
            "tm_plddt90": tm_90,
            "lddt_plddt90": lddt_90,
            "rigid_pair_dist_err_gt3A_90": rigid_pair_dist_err_gt3A_90,
            "n_pae_domains": len(doms_avg5),
            "max_domain_rmsd_90": max_dom90_avg5,
            "min_domain_lddt_90": min_lddt90_avg5,
            "max_domain_rmsd_90_avg3": max_dom90_avg3,
            "max_domain_rmsd_90_avg7": max_dom90_avg7,
            "max_domain_rmsd_90_comp5": max_dom90_comp5,
            "pae_domains": doms_avg5,
        })
        return out
    except Exception as exc:
        return {"status": f"err_{type(exc).__name__}", "err": str(exc)[:200], "pdb_id": pdb_id, "uniprot": uniprot}

def main():
    with open(DATA_DIR / "census_manifest.json") as f:
        manifest = json.load(f)
    pairs = manifest["pairs"]
    print(f"[Step 2 v2] Re-scoring {len(pairs)} chains using validated mmCIF _struct_ref_seq + label_seq_id mapping...")
    t0 = time.time()
    results = []
    status_counts = {}
    with ProcessPoolExecutor(max_workers=min(10, os.cpu_count() or 4)) as ex:
        futs = [ex.submit(score_one_pair, r) for r in pairs]
        done = 0
        for f in as_completed(futs):
            res = f.result()
            st = res.get("status", "unknown")
            status_counts[st] = status_counts.get(st, 0) + 1
            if st == "ok":
                results.append(res)
            done += 1
            if done % 500 == 0 or done == len(pairs):
                print(f"[Score v2] {done}/{len(pairs)} (ok={len(results)}, {time.time()-t0:.1f}s)")

    results.sort(key=lambda x: (x["uniprot"], x["pdb_id"]))
    unique_u = len({r["uniprot"] for r in results})
    print(f"[DONE v2] Scored {len(results)} valid chains across {unique_u} unique human UniProt proteins.")
    print(f"Statuses: {json.dumps(status_counts)}")

    with open(DATA_DIR / "alignment_results.json", "w") as f:
        json.dump({
            "version": "v2_ref_seq_mapped",
            "status_counts": status_counts,
            "n_chains": len(results),
            "n_unique_uniprots": unique_u,
            "results": results,
        }, f, indent=2)

if __name__ == "__main__":
    main()
