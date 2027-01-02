"""Rebuild Table E4 contrasts, nasal sensitivity tests and skin transport from primary files."""

import argparse
import ast
import csv
import gzip
import hashlib
import json
import re
import subprocess
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import optimize, special, stats

ROOT = Path(__file__).resolve().parents[1]
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/"
SINUS = GEO + "series/GSE267nnn/GSE267331/"
SOURCES = {
    "nasal": (
        SINUS + "matrix/GSE267331_series_matrix.txt.gz",
        "9b91b0bc773f5435e3e1e003528331d43661a97f651a27738c462dc08897d9b9",
    ),
    "raw": (
        SINUS + "suppl/GSE267331_RAW.tar",
        "8047fdcd0bc6d07a4859504c8efd6da8a587109233c2e8a717d32137f4fcdc3f",
    ),
    "skin": (
        GEO + "series/GSE130nnn/GSE130588/matrix/GSE130588_series_matrix.txt.gz",
        "a701025aa98264ce264fa1e909f1d6a47969ef9b94df65a38ac3973cba24b2d9",
    ),
    "annotation": (
        GEO + "platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
        "d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394",
    ),
    "e4": (
        "https://ars.els-cdn.com/content/image/1-s2.0-S0091674924006067-mmc5.xlsx",
        "91f8c043cef88fe870d42c197659bee0505e00e6523eb149e2240864f3cc50ff",
    ),
}
NAMED = [
    "AKR1B10",
    "CDH26",
    "CPA3",
    "CST1",
    "CST2",
    "CST4",
    "CYP1B1",
    "DPYSL3",
    "EGLN3",
    "FETUB",
    "GCNT4",
    "HHLA2",
    "IGFBP5",
    "ITLN1",
    "KCNJ16",
    "ME1",
    "NOS2",
    "NTRK2",
    "POSTN",
    "PP7080",
    "PTHLH",
    "SEC14L3",
    "SERPINB10",
    "SPRR3",
    "TFF3",
    "TNC",
    "TPSAB1",
    "TPSB2",
]
N_PERM, N_BOOT = 10000, 2000


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def acquire(folder):
    folder.mkdir(parents=True, exist_ok=True)
    files = {}
    for key, (url, sha) in SOURCES.items():
        path = folder / url.split("/")[-1]
        if not path.exists():
            part = path.with_suffix(path.suffix + ".part")
            subprocess.run(
                ["curl", "-fsSL", "--retry", "3", "-o", part, url], check=True
            )
            check(digest(part) == sha, "Download changed: " + key)
            part.rename(path)
        check(digest(path) == sha, "Checksum failed: " + key)
        files[key] = path
    return files


def matrix(path):
    meta = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith(
                ("!Sample_geo_accession", "!Sample_characteristics_ch1")
            ):
                key, *values = next(csv.reader([line], delimiter="\t"))
                if key == "!Sample_geo_accession":
                    meta["gsm"] = values
                else:
                    meta[values[0].split(": ")[0]] = [
                        x.partition(": ")[2] for x in values
                    ]
        df = pd.read_csv(f, sep="\t", index_col=0, comment="!")
    m = pd.DataFrame(meta)
    check(df.index.is_unique and df.columns.tolist() == meta["gsm"], "GEO keys")
    check(len(df) == 54675 and np.isfinite(df.values).all(), "Matrix coverage")
    check(m.groupby("subject id").treatment.nunique().max() == 1, "Inconsistent arm")
    return m, df


def indices(m, arm, skin=False):
    tab = m[m.treatment.eq(arm)].copy()
    if skin:
        tab = tab[tab.tissue.eq("LS")]
    tab["position"] = tab.index
    visits = (
        ["Week0", "Week16", "Week4"]
        if skin
        else ["Pre-Treatment", "Post-Treatment", "Early Termination"]
    )
    return (
        tab.pivot(index="subject id", columns="time", values="position")
        .reindex(columns=visits)
        .dropna(subset=visits[:2])
        .fillna(-1)
        .to_numpy(int)
        .T
    )


def scan_days(path, m):
    dates = {}
    with tarfile.open(path) as raw:
        for item in raw:
            with gzip.GzipFile(fileobj=raw.extractfile(item)) as f:
                header = f.read(20000).replace(b"\0", b"")
            check(b"HG-U133_Plus_2" in header, "Unexpected chip")
            dates[item.name.split("_")[0]] = re.search(rb"\d{4}-\d\d-\d\dT", header)[0][
                :-1
            ]
    check(len(dates) == len(m), "CEL coverage")
    return np.array([dates[k] for k in m.gsm])


def patient_model(m, y):
    # Separate visits within each arm, with one intercept per subject.
    dummy = pd.get_dummies(m["subject id"], dtype=float).values
    visit = np.column_stack(
        [
            (m.treatment.eq(arm) & m.time.eq(v)).values
            for arm in ["Dupilumab", "Placebo"]
            for v in ["Post-Treatment", "Early Termination"]
        ]
    )
    x = np.column_stack((dummy, visit))
    inv = np.linalg.pinv(x)
    coef = inv @ y
    df = len(x) - np.linalg.matrix_rank(x)
    s2 = ((y - x @ coef) ** 2).sum(0) / df
    old = inv[-4] - inv[-2] + inv[-1]
    new = inv[-4] - inv[-2]
    return coef[-2] - coef[-1], new @ y, s2, df, old @ old, new @ new


def reference(y, triplet, change):
    b, w, e = triplet
    return (y[b] + y[w] + change) / 2 - y[e]


def bh(p):
    return stats.false_discovery_control(p, method="bh")


def moderated(effect, s2, df, scale):
    # Scaled inverse-chi-square prior, method of log moments.
    s2 = np.maximum(s2, 1e-5 * np.median(s2))
    logv = np.log(s2)
    excess = max(logv.var(ddof=1) - special.polygamma(1, df / 2), 1e-7)
    half = optimize.brentq(lambda v: special.polygamma(1, v) - excess, 1e-5, 1e9)
    prior = np.exp(
        logv.mean()
        - special.digamma(df / 2)
        + np.log(df / 2)
        + special.digamma(half)
        - np.log(half)
    )
    post = (2 * half * prior + df * s2) / (2 * half + df)
    se = np.sqrt(post * scale)
    return 2 * stats.t.sf(abs(effect) / se, df + 2 * half), se, df + 2 * half


def adjusted(a, b, baseline=None, batch=None):
    y = np.vstack([a, b])
    treat = np.arange(len(y)) < len(a)
    x = np.column_stack([np.ones(len(y)), treat])
    if batch is not None:
        x = np.column_stack([x, batch])
    pin = np.linalg.pinv(x)
    check(np.allclose((pin @ x)[1], np.eye(x.shape[1])[1]), "Aliased treatment")
    df = len(y) - np.linalg.matrix_rank(x)
    coef = pin @ y
    e, residual, scale = coef[1], y - x @ coef, pin[1] @ pin[1]
    constant = 0
    if baseline is not None:
        z = baseline - x @ (pin @ baseline)
        ss = (z * z).sum(0)
        constant = (ss <= 1e-12).sum()
        ss[ss <= 1e-12] = np.inf
        slope = (residual * z).sum(0) / ss
        weight = pin[1] @ baseline
        e = e - slope * weight
        scale = scale + weight**2 / ss
        residual -= z * slope
        df -= 1
    return e, moderated(e, (residual**2).sum(0) / df, df, scale)[0], df, constant


def permutations(na, nb, seed):
    rng = np.random.default_rng(seed)
    order = rng.random((N_PERM, na + nb)).argsort(axis=1)
    return np.where(order < na, 1.0 / na, -1.0 / nb)


def perm_p(a, b):
    weights = permutations(len(a), len(b), 65)
    obs = abs(a.mean(0) - b.mean(0))
    counts = np.zeros(len(obs), dtype=int)
    y = np.vstack((a, b))
    for i in range(0, N_PERM, 256):
        counts += (abs(weights[i : i + 256] @ y) >= obs - 1e-12).sum(0)
    return (1 + counts) / (1 + N_PERM)


def dist(x):
    return dict(zip(["q1", "median", "q3"], np.quantile(x, [0.25, 0.5, 0.75])))


def ci(x):
    return np.quantile(x, [0.025, 0.975]).tolist()


def delta(old, new):
    test = stats.wilcoxon(abs(old), abs(new), method="asymptotic")
    return {
        "published": dist(old),
        "paired": dist(new),
        "shift": dist(new - old),
        "absolute_before": dist(abs(old)),
        "absolute_after": dist(abs(new)),
        "absolute_shift": dist(abs(new) - abs(old)),
        "smaller": sum(abs(new) < abs(old)),
        "sign_changes": sum(old * new < 0),
        "W": test.statistic,
        "p": test.pvalue,
    }


def boot(a, b, seed):
    rng = np.random.default_rng(seed)

    def means(x):
        return rng.multinomial(len(x), np.ones(len(x)) / len(x), N_BOOT) @ x / len(x)

    return means(a) - means(b)


def positive_control():
    rng = np.random.default_rng(920)
    n = 240
    arm = ["Dupilumab"] * 16 + ["Placebo"] * 12
    rows = [
        (i, k, v)
        for i, k in enumerate(arm)
        for v in ["Pre-Treatment", "Post-Treatment"]
        + (["Early Termination"] if i in [0, 16] else [])
    ]
    m = pd.DataFrame(rows, columns=["subject id", "treatment", "time"])
    y = rng.normal(6, 1, (len(m), n))
    expected = np.r_[np.full(20, 2.0), np.zeros(n - 20)]
    changes = []
    for k in dict.fromkeys(arm):
        b, w, et = indices(m, k)
        z = rng.normal(0, 0.4, (len(b), n))
        y[w] = y[b] + z - z.mean(0) + (expected if k == "Dupilumab" else 0)
        changes.append(y[w] - y[b])
    wrong, right, *_ = patient_model(m, y)
    y[et[0]] += 3
    perturbed, stable, *_ = patient_model(m, y)
    effect, p, _, _ = adjusted(*changes)
    good = bh(p) < 0.05
    check(
        np.allclose(right, expected)
        and np.allclose(stable, effect)
        and np.allclose(wrong - perturbed, 3)
        and good[:20].all()
        and not good[20:].any(),
        "Injection recovery",
    )
    return {
        "injected": 20,
        "recovered": good[:20].sum(),
        "false_hits": good[20:].sum(),
        "placebo_shift": np.median(perturbed - wrong),
        "paired_max_error": max(abs(stable - expected)),
    }


def fingerprints(y, annot, groups):
    symbols = annot["Gene symbol"]

    def marker(names):
        z = y[:, symbols.isin(names.split()).values]
        return np.median(stats.zscore(z, axis=0), axis=1)

    x = marker("XIST")
    male = marker("RPS4Y1 DDX3Y KDM5D EIF1AY UTY")
    calls = np.where((x > 0) & (male < 0), 1, np.where((x < 0) & (male > 0), -1, 0))
    b, w, t = np.hstack(groups)
    k = np.flatnonzero(t >= 0).item()
    triple = [b[k], w[k], t[k]]
    autosome = (
        annot["Chromosome location"]
        .fillna("")
        .str.match(r"^(?:[1-9]|1\d|2[0-2])[pq]")
        .values
    )
    z = y[:, autosome]
    z = stats.zscore(z[:, z.std(0) > 0.15], axis=0)
    # Blind similarity screen. Deflate leading expression PCs to reduce tissue composition effects.
    gram = z @ z.T
    vals, vec = np.linalg.eigh(gram)
    gram -= (vec[:, -5:] * vals[-5:]) @ vec[:, -5:].T
    norm = np.sqrt(gram.diagonal())
    sim = gram / np.outer(norm, norm)
    rank = lambda i, j: (sim[i, b] > sim[i, j] + 1e-12).sum() + 1
    ranks = np.array([rank(i, j) for i, j in zip(w, b)])
    bad = calls[b] * calls[w] == -1
    return (
        {
            "marker_calls": calls[triple].tolist(),
            "x_scores": x[triple].tolist(),
            "y_scores": male[triple].tolist(),
            "ambiguous": (calls == 0).sum(),
            "inconsistent": bad.sum(),
            "autosomal_probes": z.shape[1],
            "nearest": (ranks == 1).sum(),
            "rank_median": np.median(ranks),
            "post_rank": ranks[k],
            "et_rank": rank(t[k], b[k]),
            "et_baseline_similarity": sim[t[k], b[k]],
            "post_baseline_similarity": sim[w[k], b[k]],
        },
        bad,
        ranks,
    )


def corr(a, b):
    return np.mean(stats.zscore(a, axis=-1) * stats.zscore(b, axis=-1), axis=-1)


def spearman(a, b):
    return corr(stats.rankdata(a, axis=-1), stats.rankdata(b, axis=-1))


def external(path, nasal, ix, printed, paired, rounded):
    m, d = matrix(path)
    check(d.index.sort_values().equals(nasal.index.sort_values()), "Platform mismatch")
    y = d.loc[nasal.index].values.T
    arrays = np.vstack((nasal.values.T, y))
    unique = len({hashlib.sha256(row.tobytes()).digest() for row in arrays})
    groups = [indices(m, k, True) for k in ["Dupilumab", "Placebo"]]
    a, b = [(y[w] - y[s])[:, ix] for s, w, _ in groups]
    check((len(a), len(b)) == (17, 11), "Skin eligibility")
    obs = a.mean(0) - b.mean(0)
    samples = boot(a, b, 77)
    null = permutations(len(a), len(b), 78) @ np.vstack([a, b])

    def pval(x, v):
        return (1 + sum(abs(x) >= abs(v) - 1e-12)) / (1 + len(x))

    def metrics(vec):
        rho = spearman(vec, obs)
        return {
            "rho": rho,
            "rho_ci": ci(spearman(vec, samples)),
            "pearson": corr(vec, obs),
            "same_sign": sum(vec * obs > 0),
            "mae": abs(vec - obs).mean(),
            "p_rank": pval(spearman(vec, null), rho),
        }

    diff = spearman(paired, obs) - spearman(printed, obs)
    stress, random_stress, random_correct = [], [], []
    s, w, t = groups[1]
    for j in np.flatnonzero(t >= 0):
        offset = (y[s[j], ix] + y[w[j], ix]) / 2 - y[t[j], ix]
        stress.append(np.median(abs(a.mean(0) - b.mean(0) / 2 - offset)))
        # Hold the extra-visit donor in placebo while permuting all remaining labels.
        z = np.vstack((a, np.delete(b, j, axis=0)))
        mask = permutations(len(a), len(b) - 1, 90 + j) > 0
        drug = mask @ z / len(a)
        placebo = (z.sum(0) + b[j] - drug * len(a)) / len(b)
        random_correct.append(np.median(abs(drug - placebo), axis=1))
        random_stress.append(np.median(abs(drug - placebo / 2 - offset), axis=1))
    return {
        "arrays": len(m),
        "pairs": [len(a), len(b)],
        "duplicate_arrays": len(arrays) - unique,
        "printed": metrics(printed),
        "paired": metrics(paired),
        "rounded_arms": metrics(rounded),
        "delta_rho": diff,
        "delta_ci": ci(spearman(paired, samples) - spearman(printed, samples)),
        "delta_null_p": pval(spearman(paired, null) - spearman(printed, null), diff),
        "zero_predictor_mae": abs(obs).mean(),
        "ordinary_median": np.median(abs(obs)),
        "stress_medians": stress,
        "permuted_ordinary": np.median(random_correct),
        "permuted_stress": np.median(random_stress),
    }, obs


def analyze(files, output):
    checks = positive_control()
    m, d = matrix(files["nasal"])
    y = d.values.T
    ann = pd.read_csv(
        files["annotation"],
        sep="\t",
        skiprows=27,
        index_col=0,
        encoding="latin1",
        usecols=[0, 2, 13],
        quoting=csv.QUOTE_NONE,
    ).reindex(d.index)
    days = scan_days(files["raw"], m)
    e4 = pd.read_excel(files["e4"], header=2, nrows=197, usecols="A:H").set_index(
        "Probe"
    )
    full = d.index.get_indexer(e4.index)
    check(min(full) >= 0 and e4.index.is_unique, "Probe join")
    numeric = e4["logFC.pbo"].notna().values
    ix = full[numeric]
    rows = e4[numeric]
    check(
        len(ix) == 187 and rows[["dFC", "dFC.p"]].notna().all().all(), "E4 missingness"
    )
    printed, placebo, pubp = [rows[k].values for k in ["dFC", "logFC.pbo", "dFC.p"]]
    rounded = rows["logFC.dupi"].values - placebo
    groups = [indices(m, k) for k in ["Dupilumab", "Placebo"]]
    a, b = [y[w] - y[s] for s, w, _ in groups]
    check((len(a), len(b)) == (47, 19), "Nasal eligibility")
    identity, bad, ranks = fingerprints(y, ann, groups)
    start, end, extra = groups[1]
    j = np.flatnonzero(extra >= 0).item()
    triplet = groups[1][:, j]
    baseline, post, et = y[triplet]
    drug, pbo = a.mean(0), b.mean(0)
    oldp = reference(y, triplet, pbo)
    old, new = drug - oldp, drug - pbo
    fit, correct, s2, df, vold, vnew = patient_model(m, y)
    check(
        np.allclose(oldp, fit, atol=1e-9, rtol=0)
        and np.allclose(new, correct, atol=1e-9, rtol=0),
        "Patient fixed effects",
    )

    def matches(x, target=placebo):
        error = abs(x - target)
        return {"matches": sum(error < 0.005), "max_abs": error.max()}

    other = np.delete(b, j, axis=0)
    alternatives = {
        "paired": pbo,
        "drop_triplet": other.mean(0),
        "median": np.median(b, axis=0),
        "et_as_baseline": (other.sum(0) + post - et) / len(b),
        "et_as_followup": (other.sum(0) + et - baseline) / len(b),
        "zero_change_for_triplet": other.sum(0) / len(b),
        "zero_change_for_missing_post": b.sum(0)
        / len(m[(m.treatment == "Placebo") & (m.time == "Pre-Treatment")]),
        "unpaired": y[(m.treatment == "Placebo") & (m.time == "Post-Treatment")].mean(0)
        - y[(m.treatment == "Placebo") & (m.time == "Pre-Treatment")].mean(0),
    }
    reassign = [
        matches(reference(y, [s, w, extra[j]], pbo)[ix])["matches"]
        for s, w in zip(start, end)
    ]
    arithmetic = {
        "drug": matches(drug[full], e4["logFC.dupi"].values),
        "et": matches(oldp[ix]),
        "paired": matches(pbo[ix]),
        "paired_dfc": matches(new[ix], printed),
        "dfc": matches(old[ix], printed),
        "different_from_rounded": sum(abs(printed - rounded) > 0.001),
        "alternatives": {k: matches(v[ix])["matches"] for k, v in alternatives.items()},
        "reassignments": reassign,
        "et_scan_order": np.argsort(days[triplet]).tolist(),
        "fe_max_error": max(abs(oldp - fit)),
        "arrays": len(m),
        "subjects": m["subject id"].nunique(),
        "pairs": [len(a), len(b)],
        "post_only": int((m.time == "Post-Treatment").sum() - len(a) - len(b)),
    }
    print("Placebo matches", arithmetic["et"], flush=True)
    paired = new[ix]
    draws = boot(a[:, ix], b[:, ix], 66)
    contrast = {
        "dfc": delta(printed, paired),
        "rounded_arms": delta(rounded, paired),
        "unrounded": delta(old[ix], paired),
        "median_abs_ci": ci(np.median(abs(draws), axis=1)),
        "fixed_print_shift_ci": ci(np.median(abs(draws) - abs(printed), axis=1)),
    }
    p_old, se_old, _df_old = moderated(old, s2, df, vold)
    p_new, se_new, df_new = moderated(new, s2, df, vnew)
    p_perm = perm_p(a, b)
    q_new, q_old, q_perm = bh(p_new), bh(p_old), bh(p_perm)
    genome = pd.DataFrame(
        {
            "probe": d.index,
            "symbol": ann["Gene symbol"].values,
            "et_dfc": old,
            "paired_dfc": new,
            "et_se": se_old,
            "paired_se": se_new,
            "et_moderated_q": q_old,
            "paired_moderated_q": q_new,
            "permutation_p": p_perm,
            "permutation_q": q_perm,
        }
    )
    genome.to_csv(
        output / "data/genome.tsv.gz",
        sep="\t",
        index=False,
        float_format="%.10g",
        na_rep="NA",
        compression={"method": "gzip", "mtime": 0},
    )
    genes = e4.Gene.to_numpy()

    def named(mask):
        return sorted(set(genes[mask[full]]) & set(NAMED))

    def summary(effect, p):
        q = bh(p)
        rule = (p < 0.05) & (abs(effect) >= 1.5)
        return {
            "genome": (q < 0.05).sum(),
            "panel_genome": (q[ix] < 0.05).sum(),
            "panel_only": (bh(p[ix]) < 0.05).sum(),
            "min_q": q.min(),
            "nominal_panel": (p[ix] < 0.05).sum(),
            "genome_large_q": ((q < 0.05) & (abs(effect) >= 1.5)).sum(),
            "rule_genes": sorted(set(rows.Gene[rule[ix]])),
            "rule": rule.sum(),
            "panel_rule": rule[ix].sum(),
            "named_q": named(q < 0.05),
            "named_rule": named(rule),
            "median_abs_panel": np.median(abs(effect[ix])),
        }

    pubrule = (abs(printed) >= 1.5) & (pubp < 0.05)
    qp = bh(pubp)
    published = {
        "rule_genes": sorted(set(rows.Gene[pubrule])),
        "nominal_panel": (pubp < 0.05).sum(),
        "zeros": (pubp == 0).sum(),
        "panel_only": (qp < 0.05).sum(),
        "lower": (bh(np.minimum(pubp + 0.0005, 1)) < 0.05).sum(),
        "upper": (bh(np.maximum(pubp - 0.0005, 0)) < 0.05).sum(),
        "survive": ((qp < 0.05) & (bh(p_perm[ix]) < 0.05)).sum(),
        "panel_rule": pubrule.sum(),
        "named_rule": sorted(set(rows.Gene[pubrule]) & set(NAMED)),
        "named_in_table": sorted(set(genes) & set(NAMED)),
        "named_in_panel": sorted(set(rows.Gene) & set(NAMED)),
    }
    models = {
        "reconstructed_et": summary(old, p_old),
        "paired": summary(new, p_new),
        "permutation": summary(new, p_perm),
    }
    s, w, _ = np.hstack(groups)
    batch = pd.get_dummies(days, dtype=float).values
    baseline_matrix, day_delta = y[s], batch[w] - batch[s]
    omit = bad.copy()
    omit[len(a) + j] = True
    for name, keep, base, day in [
        ("baseline", ~np.zeros(len(s), bool), True, False),
        ("scan_day", ~np.zeros(len(s), bool), False, True),
        ("both", ~np.zeros(len(s), bool), True, True),
        ("omit_discordant", ~omit, False, False),
        ("rank_half", ranks <= len(s) // 2, False, False),
    ]:
        aa, bb = a[keep[: len(a)]], b[keep[len(a) :]]
        eff, p, resid, constant = adjusted(
            aa,
            bb,
            baseline_matrix[keep] if base else None,
            day_delta[keep] if day else None,
        )
        models[name] = dict(
            **summary(eff, p),
            pairs=[len(aa), len(bb)],
            df=resid,
            constant_baseline=constant,
        )
    info = {
        "panel_rule_overlap": (
            pubrule & (abs(paired) >= 1.5) & (p_perm[ix] < 0.05)
        ).sum(),
        "panel_genes": rows.Gene.nunique(),
        "et_and_paired_panel_overlap": (
            (bh(p_old[ix]) < 0.05) & (bh(p_new[ix]) < 0.05)
        ).sum(),
        "et_and_paired_all_q_on_panel": ((q_old[ix] < 0.05) & (q_new[ix] < 0.05)).sum(),
        "permutation_control_hits": sum(
            d.index.str.startswith("AFFX") & (abs(new) >= 1.5) & (p_perm < 0.05)
        ),
        "et_floor_hits": ((s2 < 1e-5 * np.median(s2)) & (q_old < 0.05)).sum(),
        "floor_probes": (s2 < 1e-5 * np.median(s2)).sum(),
        "scan_days": len(np.unique(days)),
        "fe_df": df,
        "moderated_df": df_new,
        "et_variance_factor": vold,
        "paired_variance_factor": vnew,
        "et_and_paired_genome_overlap": ((bh(p_old) < 0.05) & (bh(p_new) < 0.05)).sum(),
        "paired_and_printed_panel_overlap": (
            (bh(p_new[ix]) < 0.05) & (qp < 0.05)
        ).sum(),
        "discordant_by_arm": [bad[: len(a)].sum(), bad[len(a) :].sum()],
    }
    print("Genome-wide paired moderated hits", models["paired"]["genome"], flush=True)
    skin, skin_effect = external(files["skin"], d, ix, printed, paired, rounded)
    table = pd.DataFrame(
        {
            "probe": e4.index,
            "gene": genes,
            "drug": drug[full],
            "placebo_et": oldp[full],
            "placebo_paired": pbo[full],
            "et_residual": oldp[full] - e4["logFC.pbo"].values,
            "printed_dfc": e4.dFC.values,
            "paired_dfc": new[full],
            "shift": new[full] - e4.dFC.values,
            "printed_p": e4["dFC.p"].values,
            "permutation_p": p_perm[full],
            "permutation_q_all": bh(p_perm)[full],
            "moderated_q_all": bh(p_new)[full],
            "et_model_q_all": bh(p_old)[full],
            "named": np.isin(genes, NAMED),
        }
    )
    for col, values in {
        "printed_q_panel": qp,
        "paired_perm_q_panel": bh(p_perm[ix]),
        "paired_mod_q_panel": bh(p_new[ix]),
        "skin_dfc": skin_effect,
        "ci_low": np.quantile(draws, 0.025, axis=0),
        "ci_high": np.quantile(draws, 0.975, axis=0),
    }.items():
        table.loc[numeric, col] = values
    table.to_csv(
        output / "data/probes.tsv",
        sep="\t",
        index=False,
        float_format="%.10g",
        na_rep="NA",
    )
    return {
        "inputs": {k: {"url": u, "sha256": h} for k, (u, h) in SOURCES.items()},
        "control": checks,
        "arithmetic": arithmetic,
        "identity": identity,
        "contrast": contrast,
        "published": published,
        "models": models,
        "design": info,
        "skin": skin,
    }, table


def figure(table, destination):
    import matplotlib

    matplotlib.use("Agg")
    from io import BytesIO

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.transforms import Bbox

    data = table.dropna(subset=["printed_dfc"]).sort_values("printed_dfc")
    u, v = data.printed_dfc.values, data.paired_dfc.values
    rank = np.arange(1, len(u) + 1)
    cream, ink, muted = "#FBF7EF", "#262D2B", "#5B625F"
    clay, teal, rule = "#B84925", "#006B68", "#D8D2C6"
    fig = plt.figure(figsize=(12, 7.5), dpi=200, facecolor=cream)

    def write(x, y, s, size, color=ink, bold=False, serif=False, align="left"):
        fig.text(
            x,
            y,
            s,
            fontsize=size,
            color=color,
            weight="bold" if bold else "normal",
            fontfamily="DejaVu Serif" if serif else "DejaVu Sans",
            ha=align,
            va="center",
        )

    def line(x1, y1, x2, y2, color=rule):
        fig.add_artist(Line2D([x1, x2], [y1, y2], color=color, lw=0.85))

    write(0.052, 0.944, "SINUS-52    /    NASAL GENE EXPRESSION", 9, clay, True)
    write(0.95, 0.944, "TABLE E4     •     187 PROBES", 9, muted, True, align="right")
    line(0.052, 0.91, 0.95, 0.91)
    smaller = sum(abs(v) < abs(u))
    write(
        0.049,
        0.846,
        f"Paired baselines narrow {smaller} of {len(u)} contrasts",
        23,
        serif=True,
    )
    write(
        0.052,
        0.784,
        "Each line joins two estimates of the same probe’s response to dupilumab relative to placebo.",
        12,
        muted,
    )
    ax = fig.add_axes([0.092, 0.207, 0.582, 0.442], facecolor=cream)
    ax.set_ylim(-14, 8)
    ax.set_xlim(-3, 191)
    ax.set_yticks(np.arange(-12, 9, 4))
    ax.set_xticks([1, 50, 100, 150, 187])
    ax.tick_params(colors=muted, length=0, pad=7, labelsize=9)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis="y", color="#E6DFD3", lw=0.65)
    ax.axhline(0, color="#86847E", lw=0.95)
    ax.vlines(rank, u, v, color="#BBB5AA", lw=0.72, zorder=3)
    for vals, color in [(u, clay), (v, teal)]:
        ax.scatter(rank, vals, s=13, color=color, lw=0.25, edgecolors=cream, zorder=4)
    ax.set_xlabel(
        "Probe rank by published contrast", color=muted, fontsize=10, labelpad=10
    )
    write(0.052, 0.709, "Drug minus placebo  (log₂ change)", 10, ink, True)
    write(0.422, 0.709, "●  Published", 10, clay, True)
    write(0.55, 0.709, "●  Corrected", 10, teal, True)
    line(0.705, 0.72, 0.705, 0.18)
    write(0.737, 0.701, "MEDIAN ABSOLUTE CONTRAST", 8.5, muted, True)
    for val, y, color, label in [
        (u, 0.62, clay, "Published"),
        (v, 0.46, teal, "Corrected"),
    ]:
        write(0.737, y, format(np.median(abs(val)), ".3g"), 27, color, serif=True)
        write(0.739, y - 0.062, label, 10, color, True)
    line(0.737, 0.351, 0.95, 0.351)
    write(0.737, 0.303, "The correction uses each", 10, ink)
    write(0.737, 0.263, "person’s own baseline across", 10, ink)
    write(0.737, 0.223, "47 drug and 19 placebo pairs.", 10, ink)
    line(0.052, 0.115, 0.95, 0.115)
    write(0.052, 0.083, "This study independently replicates Brian Hie’s Biomedical Bets V.65.", 10, ink, True)
    write(0.95, 0.083, "GSE267331  /  Gayvert et al., JACI (2024)", 8.5, muted, align="right")
    write(
        0.052, 0.052,
        "V.65 first reported 187/187 early-termination matches, 177/187 smaller contrasts, a drop in median absolute contrast from 2.53 to 0.635",
        9, muted,
    )
    write(
        0.052, 0.026,
        "and a fall from 140 to 23 qualifying probes. Hie also found 49 impossible paired means and a sex-marker mismatch.",
        9, muted,
    )
    write(0.052, 0.000, "He proposed that alphabetical sorting made “Early Termination” the default reference. The cause remains unconfirmed.", 9, muted)
    write(
        0.052, -0.037,
        "This study adds independent Python and R analyses with no shared code, genome-wide moderated BH and scan-day sensitivity,",
        9, ink,
    )
    write(
        0.052, -0.063,
        "a GSE130588 skin-trial transport test and recovery of 20/20 synthetic effects. Clinical outcomes were outside this analysis.",
        9, ink,
    )
    stream = BytesIO()
    # Extend the canvas below the plot to fit the replication credit.
    fig.savefig(stream, format="png", dpi=200, bbox_inches=Bbox.from_extents(0, -1, 12, 7.5))
    plt.close(fig)
    stream.seek(0)
    pal = Image.open(stream).convert("RGB").quantize(256, dither=Image.Dither.NONE)
    pal.save(destination, optimize=True, dpi=(200, 200))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache", type=Path, default=Path.home() / ".cache" / "sinus52-v65"
    )
    parser.add_argument("--output", type=Path, default=ROOT)
    args = parser.parse_args()
    for sub in ("data", "figures"):
        (args.output / sub).mkdir(parents=True, exist_ok=True)
    nodes = sum(
        isinstance(n, ast.Assert)
        for n in ast.walk(ast.parse(Path(__file__).read_text()))
    )
    check(nodes == 0, "Optimizable checks")
    result, table = analyze(acquire(args.cache), args.output)
    result["control"]["assert_nodes"] = nodes
    result["genome_sha256"] = digest(args.output / "data/genome.tsv.gz")
    result["probe_table_sha256"] = digest(args.output / "data/probes.tsv")
    (args.output / "data/v65_audit_results.json").write_text(
        json.dumps(
            result,
            indent=2,
            sort_keys=True,
            allow_nan=False,
            default=lambda x: x.item(),
        )
        + "\n"
    )
    figure(table, args.output / "figures/dupilumab_sinus52_v65_v2.png")


if __name__ == "__main__":
    main()
