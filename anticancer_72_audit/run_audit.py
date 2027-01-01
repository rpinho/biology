#!/usr/bin/env python3
import csv, glob, json, math, os, sys
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, QED, FilterCatalog, rdMolDescriptors, Lipinski, AllChem
from scipy.spatial import cKDTree

RDLogger.DisableLog("rdApp.*")

REPO = Path("./repo")
OUT = Path("./audit_results.json")

# 1. Chemical validity, PAINS, Brenk, QED, Ro5, bond lengths, chiral centers on all 72 primary SDFs
pains_params = FilterCatalog.FilterCatalogParams()
pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
pains_cat = FilterCatalog.FilterCatalog(pains_params)

brenk_params = FilterCatalog.FilterCatalogParams()
brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

nih_params = FilterCatalog.FilterCatalogParams()
nih_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.NIH)
nih_cat = FilterCatalog.FilterCatalog(nih_params)

primary_sdfs = sorted(REPO.glob("physical/P??_??.sdf"))
print(f"Found {len(primary_sdfs)} primary SDFs")

chem_stats = {
    "n_primary_sdfs": len(primary_sdfs),
    "sanitize_ok": 0,
    "sanitize_fail": [],
    "pains_hits": [],
    "brenk_hits": [],
    "nih_hits": [],
    "ro5_violations": [],
    "undef_stereo": [],
    "strained_small_rings": [],
    "weird_bond_lengths": [],
    "qed": [],
    "mw": [],
    "logp": [],
    "tpsa": [],
    "hbd": [],
    "hba": [],
    "rotb": [],
    "fsp3": [],
    "formal_charges": Counter(),
    "elements": Counter(),
    "ring_sizes": Counter(),
    "smiles_mismatch_with_leads_csv": [],
}

# Load leads.csv for comparison
leads_csv = {}
with open(REPO / "results/leads.csv") as f:
    for row in csv.DictReader(f):
        leads_csv[row["label"]] = row

for p in primary_sdfs:
    lead = p.stem
    suppl = Chem.SDMolSupplier(str(p), removeHs=False, sanitize=False)
    mol = suppl[0] if len(suppl) > 0 else None
    if mol is None:
        chem_stats["sanitize_fail"].append((lead, "None mol"))
        continue
    try:
        Chem.SanitizeMol(mol)
        chem_stats["sanitize_ok"] += 1
    except Exception as e:
        chem_stats["sanitize_fail"].append((lead, str(e)))
        continue

    mol_noH = Chem.RemoveHs(mol)
    # Check formal charges & elements
    for a in mol.GetAtoms():
        chem_stats["elements"][a.GetSymbol()] += 1
        if a.GetFormalCharge() != 0:
            chem_stats["formal_charges"][f"{a.GetSymbol()}{a.GetFormalCharge():+d}"] += 1

    # Check PAINS, BRENK, NIH
    if pains_cat.HasMatch(mol_noH):
        m = pains_cat.GetFirstMatch(mol_noH)
        chem_stats["pains_hits"].append((lead, m.GetDescription()))
    if brenk_cat.HasMatch(mol_noH):
        m = brenk_cat.GetFirstMatch(mol_noH)
        chem_stats["brenk_hits"].append((lead, m.GetDescription()))
    if nih_cat.HasMatch(mol_noH):
        m = nih_cat.GetFirstMatch(mol_noH)
        chem_stats["nih_hits"].append((lead, m.GetDescription()))

    # Descriptors (on neutral/stripped or as-is)
    mw = Descriptors.MolWt(mol_noH)
    logp = Descriptors.MolLogP(mol_noH)
    tpsa = Descriptors.TPSA(mol_noH)
    hbd = Lipinski.NumHDonors(mol_noH)
    hba = Lipinski.NumHAcceptors(mol_noH)
    rotb = Lipinski.NumRotatableBonds(mol_noH)
    qed_val = QED.qed(mol_noH)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol_noH)

    chem_stats["mw"].append(mw)
    chem_stats["logp"].append(logp)
    chem_stats["tpsa"].append(tpsa)
    chem_stats["hbd"].append(hbd)
    chem_stats["hba"].append(hba)
    chem_stats["rotb"].append(rotb)
    chem_stats["qed"].append(qed_val)
    chem_stats["fsp3"].append(fsp3)

    ro5 = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    if ro5 > 0:
        chem_stats["ro5_violations"].append((lead, ro5, round(mw,1), round(logp,2), hbd, hba))

    # Undefined stereocenters
    chiral = Chem.FindMolChiralCenters(mol_noH, includeUnassigned=True, useLegacyImplementation=False)
    undef = [c for c in chiral if c[1] == "?"]
    if undef:
        chem_stats["undef_stereo"].append((lead, len(undef), len(chiral)))

    # Rings
    ri = mol_noH.GetRingInfo()
    for ring in ri.AtomRings():
        chem_stats["ring_sizes"][len(ring)] += 1
        if len(ring) <= 4:
            chem_stats["strained_small_rings"].append((lead, len(ring)))

    # 3D bond lengths
    conf = mol.GetConformer()
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        s1, s2 = mol.GetAtomWithIdx(i).GetSymbol(), mol.GetAtomWithIdx(j).GetSymbol()
        p1, p2 = conf.GetAtomPosition(i), conf.GetAtomPosition(j)
        d = math.dist((p1.x, p1.y, p1.z), (p2.x, p2.y, p2.z))
        is_h = (s1 == "H" or s2 == "H")
        if is_h and (d < 0.85 or d > 1.25):
            chem_stats["weird_bond_lengths"].append((lead, f"{s1}-{s2}", round(d, 4)))
        elif (not is_h) and (d < 1.05 or d > 1.95):
            chem_stats["weird_bond_lengths"].append((lead, f"{s1}-{s2}", round(d, 4)))

# 2. Check all 372 PDB complexes for steric clashes (<1.5 A heavy-heavy nonbonded, <2.0 A prot-lig heavy-heavy)
pdbs = sorted(REPO.glob("physical/P??_??_*.pdb"))
print(f"Found {len(pdbs)} complex PDBs")

clash_stats = {
    "n_pdbs": len(pdbs),
    "prot_lig_heavy_lt_1_5": [],
    "prot_lig_heavy_lt_2_0": [],
    "prot_lig_heavy_lt_2_5": [],
    "min_prot_lig_heavy_dist_overall": 999.0,
    "min_prot_lig_heavy_pair": None,
    "coord_decimal_places_check": Counter(),
}

for pdb in pdbs:
    prot_coords = []
    prot_info = []
    lig_coords = []
    lig_info = []
    with open(pdb) as f:
        for line in f:
            if line.startswith(("ATOM  ", "HETATM")):
                elem = line[76:78].strip().upper()
                if elem == "H":
                    continue
                chain = line[21]
                x_s, y_s, z_s = line[30:38].strip(), line[38:46].strip(), line[46:54].strip()
                if len(clash_stats["coord_decimal_places_check"]) < 5:
                    for s in (x_s, y_s, z_s):
                        if "." in s:
                            clash_stats["coord_decimal_places_check"][len(s.split(".")[1])] += 1
                xyz = (float(x_s), float(y_s), float(z_s))
                info = f"{chain}:{line[17:20].strip()}{line[22:26].strip()}:{line[12:16].strip()}({elem})"
                if chain == "L":
                    lig_coords.append(xyz)
                    lig_info.append(info)
                else:
                    prot_coords.append(xyz)
                    prot_info.append(info)
    if not lig_coords or not prot_coords:
        continue
    pt = cKDTree(np.array(prot_coords))
    lt = np.array(lig_coords)
    dists, idxs = pt.query(lt, k=1)
    min_i = int(np.argmin(dists))
    min_d = float(dists[min_i])
    if min_d < clash_stats["min_prot_lig_heavy_dist_overall"]:
        clash_stats["min_prot_lig_heavy_dist_overall"] = round(min_d, 4)
        clash_stats["min_prot_lig_heavy_pair"] = (pdb.name, lig_info[min_i], prot_info[idxs[min_i]])
    if min_d < 1.5:
        clash_stats["prot_lig_heavy_lt_1_5"].append((pdb.name, round(min_d, 4), lig_info[min_i], prot_info[idxs[min_i]]))
    if min_d < 2.0:
        clash_stats["prot_lig_heavy_lt_2_0"].append((pdb.name, round(min_d, 4), lig_info[min_i], prot_info[idxs[min_i]]))
    if min_d < 2.5:
        clash_stats["prot_lig_heavy_lt_2_5"].append((pdb.name, round(min_d, 4), lig_info[min_i], prot_info[idxs[min_i]]))

# 3. Inspect MD trajectories summary from solvent.csv and raw trajectory JSONs
solvent_rows = list(csv.DictReader(open(REPO / "results/solvent.csv")))
traj_files = list((REPO / "physical/trajectories").rglob("*.json"))
sample_trajs = []
dt_vals = Counter()
nframes_vals = Counter()
nsamples_vals = Counter()
for tf in traj_files[:30]:
    d = json.load(open(tf))
    s = d.get("summary", {})
    dt_vals[s.get("dt_fs")] += 1
    nframes_vals[len(d.get("frames", []))] += 1
    nsamples_vals[len(d.get("samples", []))] += 1
    if len(sample_trajs) < 3:
        sample_trajs.append((str(tf.relative_to(REPO)), s))

# 4. Summarize results
summary = {
    "chem": {
        "n_primary_sdfs": chem_stats["n_primary_sdfs"],
        "sanitize_ok": chem_stats["sanitize_ok"],
        "sanitize_fail": chem_stats["sanitize_fail"],
        "pains_count": len(chem_stats["pains_hits"]),
        "pains_hits": chem_stats["pains_hits"][:10],
        "brenk_count": len(chem_stats["brenk_hits"]),
        "brenk_hits": chem_stats["brenk_hits"][:10],
        "nih_count": len(chem_stats["nih_hits"]),
        "nih_hits": chem_stats["nih_hits"][:10],
        "ro5_violations_count": len(chem_stats["ro5_violations"]),
        "ro5_violations": chem_stats["ro5_violations"],
        "undef_stereo_count": len(chem_stats["undef_stereo"]),
        "undef_stereo_sample": chem_stats["undef_stereo"][:10],
        "weird_bond_lengths_count": len(chem_stats["weird_bond_lengths"]),
        "weird_bond_lengths_sample": chem_stats["weird_bond_lengths"][:10],
        "qed_min_med_max": [round(min(chem_stats["qed"]),3), round(float(np.median(chem_stats["qed"])),3), round(max(chem_stats["qed"]),3)],
        "mw_min_med_max": [round(min(chem_stats["mw"]),1), round(float(np.median(chem_stats["mw"])),1), round(max(chem_stats["mw"]),1)],
        "logp_min_med_max": [round(min(chem_stats["logp"]),2), round(float(np.median(chem_stats["logp"])),2), round(max(chem_stats["logp"]),2)],
        "tpsa_min_med_max": [round(min(chem_stats["tpsa"]),1), round(float(np.median(chem_stats["tpsa"])),1), round(max(chem_stats["tpsa"]),1)],
        "fsp3_min_med_max": [round(min(chem_stats["fsp3"]),3), round(float(np.median(chem_stats["fsp3"])),3), round(max(chem_stats["fsp3"]),3)],
        "formal_charges": dict(chem_stats["formal_charges"]),
        "elements": dict(chem_stats["elements"]),
        "ring_sizes": dict(chem_stats["ring_sizes"]),
    },
    "clashes": {
        "n_pdbs": clash_stats["n_pdbs"],
        "prot_lig_heavy_lt_1_5_count": len(clash_stats["prot_lig_heavy_lt_1_5"]),
        "prot_lig_heavy_lt_2_0_count": len(clash_stats["prot_lig_heavy_lt_2_0"]),
        "prot_lig_heavy_lt_2_5_count": len(clash_stats["prot_lig_heavy_lt_2_5"]),
        "min_prot_lig_heavy_dist_overall": clash_stats["min_prot_lig_heavy_dist_overall"],
        "min_prot_lig_heavy_pair": clash_stats["min_prot_lig_heavy_pair"],
        "prot_lig_heavy_lt_2_5_sample": clash_stats["prot_lig_heavy_lt_2_5"][:10],
        "coord_decimals": dict(clash_stats["coord_decimal_places_check"]),
    },
    "md": {
        "solvent_csv_rows": len(solvent_rows),
        "traj_json_count": len(traj_files),
        "dt_fs_sample": dict(dt_vals),
        "nframes_sample": dict(nframes_vals),
        "nsamples_sample": dict(nsamples_vals),
        "sample_trajs": sample_trajs,
    }
}

OUT.write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
