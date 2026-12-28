"""Independent census audit. Run from any directory. Only raw JSONL and receipt are inputs."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

DATA = Path(__file__).resolve().parents[1] / "data"
HASH = "fa05738536b6a0821269a6701c1fd879cbcf05385e460c95ab654809a9d446b9"
XR, EM = "X-RAY DIFFRACTION", "ELECTRON MICROSCOPY"
IS, EXP = "in silico model", "experimental model"
PROGRAMS = ("PHENIX", "REFMAC", "BUSTER")
OUTCOMES = {XR: ["DCC_Rfree", "DCC_gap", "bonds_RMSZ", "rsrz_outliers"],
            EM: ["Q_score", "atom_inclusion_backbone", "clashscore"]}


def unpack(entry):
    methods = {item["method"] for item in entry["exptl"]}
    models = entry["pdbx_initial_refinement_model"]
    types = {m["type"] for m in models}
    if not types & {IS, EXP}:
        raise ValueError(entry["rcsb_id"])
    sources = sorted({m["source_name"] or "unknown" for m in models})
    info = entry["rcsb_entry_info"]
    dates = entry["rcsb_accession_info"]
    programs = {s["name"].upper() for s in entry["software"] or []
                if s["classification"] == "refinement"}
    software = next((p for p in PROGRAMS if any(p in s for s in programs)),
                    "Other" if programs else "Missing")
    row = dict(id=entry["rcsb_id"], method=next(iter(methods)) if len(methods) == 1 else "Multi",
               xr=XR in methods, em=EM in methods, ins=IS in types, exp=EXP in types,
               extra=bool(types - {IS, EXP}), source="|".join(sources),
               group=bool(entry["pdbx_deposit_group"]), na=info["polymer_entity_count_nucleic_acid"],
               proteins=info["polymer_entity_count_protein"], mw=info["molecular_weight"],
               deposit=dates["deposit_date"][:10], release=dates["initial_release_date"][:10],
               has_sw=bool(entry["software"]), sw=software, exclusive=programs == {software})
    if len(methods) == 1:
        row["res"], = info["resolution_combined"]
        for block in ("geometry", "diffraction", "em"):
            values = entry["pdbx_vrpt_summary_" + block]
            if values:
                summary, = values
                row.update(summary)
    return row


def census():
    receipt = json.loads((DATA / "fetch_receipt.json").read_text())
    raw = (DATA / "rcsb_census_2022_2026.jsonl").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != HASH or digest != receipt["sha256"]:
        raise ValueError(f"SHA256 mismatch: {digest}")
    print("SHA256 verified", digest, "snapshot", receipt["fetched_utc"])
    df = pd.DataFrame.from_records(unpack(json.loads(line)) for line in raw.splitlines())
    if not (df.id.is_unique and len(df) == receipt["entries_written"] == receipt["unique_ids_requested"]):
        raise ValueError("ID or length mismatch")
    df["year"] = df.deposit.str[:4].astype(int)
    df["arm"] = np.select([df.ins & df.exp, df.ins], ["Hybrid", "IS"], default="Exp")
    df["DCC_gap"] = df.DCC_Rfree - df.DCC_R
    df.rename(columns={"percent_RSRZ_outliers": "rsrz_outliers"}, inplace=True)
    print(pd.crosstab(df.method, df.arm, margins=True))
    print("Additional model types", df[df.extra].arm.value_counts().to_dict())
    print("IS sources", df[df.arm == "IS"].source.value_counts().head(10).to_dict())
    for method, flag in [(XR, df.xr), (EM, df.em)]:
        for label, member in [(IS, df.ins), (EXP, df.exp)]:
            count = int((flag & member).sum())
            check = receipt["query_counts"][method + "|" + label]
            print(method, label, count)
            if count != check["returned"] or count != check["total_count"]:
                raise ValueError("Receipt query counts disagree")
        s = df[df.method == method]
        print("Range", s.deposit.min(), s.deposit.max(), "latest release", s.release.max())
        print(s.groupby("year").ins.agg(["sum", "size"]))
        print("Grouped", s[s.group].arm.value_counts().to_dict(), "with software", s.has_sw.sum())
    return df


def cohort(df, method):
    xray = method == XR
    base = df[(df.method == method) & (df.arm != "Hybrid") & ~df.group &
              (df.na == 0) & df.year.between(2022 if xray else 2023, 2026)]
    if not xray:
        all_years = df[(df.method == EM) & (df.arm != "Hybrid") & ~df.group & (df.na == 0)]
        print("EM all years, uncapped", len(all_years), all_years.groupby("arm").res.mean().to_dict())
    d = base[base.res <= (6 if xray else 8)].copy()
    print(method, "before cutoff", len(base), base.arm.value_counts().to_dict(),
          "after", len(d), d.arm.value_counts().to_dict())
    if xray:
        print(base[base.res > 6][["id", "arm", "res", "DCC_Rfree"]].to_string(index=False))
    print("Zero protein", (d.proteins == 0).sum(), "extra type", d.extra.sum(),
          "non-PDB-only controls", ((d.arm == "Exp") & (d.source != "PDB")).sum())
    print("Control sources", d[d.exp].source.value_counts().to_dict())
    print("Primary resolution", d.groupby("arm").res.agg(["mean", "median"]))
    print(pd.crosstab(d.sw, d.arm))
    print(d.groupby("arm")[OUTCOMES[method]].count())
    if not (d.mw > 0).all():
        raise ValueError("Missing or nonpositive MW")
    d["logmw"] = np.log10(d.mw)
    return d


def indicators(series):
    return pd.get_dummies(series, drop_first=True, dtype=float).to_numpy()


def design(d, software):
    """Intercept and in-silico flag first. Year and software enter as fixed effects."""
    r = d.res.to_numpy() - 2
    cols = [np.ones(len(d)), d.ins, r, r**2, r**3, d.logmw, indicators(d.year)]
    if software:
        cols.append(indicators(d.sw))
    return np.column_stack(cols).astype(float)


def fit(d, key, x, contrast=1):
    """Thin QR and sandwich SE for one linear contrast, with two-sided normal tests."""
    y = d[key].to_numpy()
    n, k = x.shape
    if not np.isfinite(y).all() or np.linalg.matrix_rank(x) != k:
        raise ValueError(f"Invalid design or outcome for {key}")
    q, r = np.linalg.qr(x)
    c = np.eye(k)[contrast] if isinstance(contrast, int) else contrast
    weights = q @ np.linalg.solve(r.T, c)
    beta = weights @ y
    score = weights * (y - q @ (q.T @ y))
    se = np.linalg.norm(score) * np.sqrt(n / (n - k))  # HC1
    # CR1 by initial release date is a batch sensitivity check, not a lab identifier.
    labels, dates = pd.factorize(d.release)
    g = len(dates)
    batch = np.linalg.norm(np.bincount(labels, weights=score))
    cr1 = batch * np.sqrt(g / (g - 1) * (n - 1) / (n - k))
    z = beta / se
    half = norm.ppf(.975) * se
    print(f"n={n} {beta:+.9f} SE={se:.9f} z={z:+.5f} p={2*norm.sf(abs(z)):.6g} "
          f"CI=[{beta-half:+.8f},{beta+half:+.8f}] "
          f"dates={g} CR1_SE={cr1:.9f} CR1_p={2*norm.sf(abs(beta / cr1)):.6g}")
    return beta


def models(d, method):
    for key in OUTCOMES[method]:
        a = d.dropna(subset=[key])
        x = design(a, method == XR)
        print(key, "naive", end=" ")
        raw = fit(a, key, x[:, :2])
        np.testing.assert_allclose(raw, a.loc[a.ins, key].mean() - a.loc[a.exp, key].mean(),
                                   atol=1e-12, rtol=0)
        print(key, "full", end=" ")
        full = fit(a, key, x)
        if key in ("DCC_Rfree", "Q_score", "bonds_RMSZ"):
            print("Attenuation (%)", 100 * (1 - abs(full / raw)))


def interaction(d):
    both = d[d.sw.isin(PROGRAMS[:2])]
    for key in ("DCC_Rfree", "DCC_gap"):
        a = both.dropna(subset=[key])
        for label, b in [("priority", a), ("exclusive program", a[a.exclusive])]:
            # REFMAC baseline, common nuisance slopes, PHENIX x IS last.
            ph = b.sw == "PHENIX"
            x = np.column_stack([design(b, False), ph, ph & b.ins])
            print("Interaction", label, key, end=" ")
            fit(b, key, x, -1)
        for sw, b in a.groupby("sw"):
            print(sw, key, end=" ")
            fit(b, key, design(b, False))
    # Exact additivity is expected only on the same entries and design.
    complete = both.dropna(subset=["DCC_gap"])
    for sw, b in complete.groupby("sw"):
        x = design(b, False)
        coefficients = []
        for key in ("DCC_Rfree", "DCC_R", "DCC_gap"):
            print("Common sample", sw, key, end=" ")
            coefficients.append(fit(b, key, x))
        free, work, gap = coefficients
        np.testing.assert_allclose(free - work, gap, atol=1e-12, rtol=0)


def source_test(d, method):
    """Separate sole-source Other and AlphaFold, keeping experimental controls."""
    key = OUTCOMES[method][0]
    a = d.dropna(subset=[key])
    af = a[a.exp | (a.source == "AlphaFold")]
    print("AlphaFold restriction", key, end=" ")
    fit(af, key, design(af, method == XR))
    b = a[a.exp | a.source.isin(["AlphaFold", "Other"])]
    other = b.ins & (b.source == "Other")
    x = np.column_stack([design(b, method == XR), other])
    print("Joint model counts: experimental", b.exp.sum(), "AlphaFold", (b.ins & ~other).sum(),
          "Other", other.sum())
    print(key, "AlphaFold - experimental", end=" ")
    fit(b, key, x)
    print(key, "Other - experimental", end=" ")
    basis = np.eye(x.shape[1])
    fit(b, key, x, basis[1] + basis[-1])
    print(key, "Other - AlphaFold", end=" ")
    fit(b, key, x, -1)


if __name__ == "__main__":
    data = census()
    for method in OUTCOMES:
        primary = cohort(data, method)
        models(primary, method)
        if method == XR:
            interaction(primary)
        source_test(primary, method)
