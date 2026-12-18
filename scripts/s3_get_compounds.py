#!/usr/bin/env python3
"""Pull measured activities for a target from ChEMBL and curate them.

    python3 scripts/s3_get_compounds.py
    python3 scripts/s3_get_compounds.py --target CHEMBL206 --pages 4
    python3 scripts/s3_get_compounds.py --cache data/chembl_era_ic50_raw.csv

Writes:
    compounds_raw.csv       one row per measurement
    compounds_curated.csv   one row per molecule, with properties and flags

ChEMBL's API is open but slow: a page of 1000 records takes 30-60 seconds and
sometimes times out. If the download fails, or you pass --cache, the course
copy in data/ is used instead and the rest of the day is unaffected.
"""
import argparse
import csv
import os
import statistics
import sys
from collections import defaultdict

import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

API = "https://www.ebi.ac.uk/chembl/api/data/activity.json"


def from_chembl(target, activity_type, pages, per_page):
    """Download measurements. Only '=' values on a real concentration scale."""
    rows, offset = [], 0
    for page in range(pages):
        params = {
            "target_chembl_id": target,
            "standard_type": activity_type,
            "standard_relation": "=",
            "standard_units": "nM",
            "limit": per_page,
            "offset": offset,
        }
        print(f"  page {page + 1}/{pages} ...", end="", flush=True)
        r = requests.get(API, params=params, timeout=180)
        r.raise_for_status()
        batch = r.json()["activities"]
        print(f" {len(batch)} records")
        for a in batch:
            smi, val = a.get("canonical_smiles"), a.get("standard_value")
            if smi and val:
                try:
                    v = float(val)
                except (TypeError, ValueError):
                    continue
                if v > 0:
                    rows.append((a["molecule_chembl_id"], smi, v,
                                 a.get("assay_chembl_id", "")))
        if len(batch) < per_page:
            break
        offset += per_page
    return rows


def from_cache(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh):
            rows.append((r["molecule_chembl_id"], r["smiles"], float(r["ic50_nM"]),
                         r.get("assay_chembl_id", "")))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="CHEMBL206")
    ap.add_argument("--type", dest="activity_type", default="IC50")
    ap.add_argument("--pages", type=int, default=4)
    ap.add_argument("--per-page", type=int, default=1000)
    ap.add_argument("--cache", default=None,
                    help="skip the download and read this CSV instead")
    a = ap.parse_args()

    if a.cache:
        print(f"reading {a.cache}")
        rows = from_cache(a.cache)
    else:
        print(f"downloading {a.activity_type} values for {a.target} from ChEMBL")
        print("(this is the slow step - one to four minutes)")
        try:
            rows = from_chembl(a.target, a.activity_type, a.pages, a.per_page)
        except Exception as err:
            fallback = os.path.join("data", "chembl_era_ic50_raw.csv")
            print(f"\n  ChEMBL failed: {type(err).__name__}")
            if not os.path.exists(fallback):
                sys.exit("  and no local copy was found in data/ - stopping")
            print(f"  falling back to {fallback}")
            rows = from_cache(fallback)

    if not rows:
        sys.exit("no measurements returned")

    with open("compounds_raw.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["molecule_chembl_id", "smiles", "ic50_nM", "assay_chembl_id"])
        w.writerows(rows)
    print(f"\nwrote compounds_raw.csv  ({len(rows)} measurements)")

    # ---- one number per molecule -------------------------------------------
    by_mol = defaultdict(list)
    for cid, smi, val, _assay in rows:
        by_mol[cid].append((val, smi))

    repeated = {c: v for c, v in by_mol.items() if len(v) > 2}
    wide = {c: v for c, v in repeated.items()
            if max(x for x, _ in v) / max(min(x for x, _ in v), 1e-9) > 100}
    print(f"\nmolecules                        : {len(by_mol)}")
    print(f"  measured more than twice       : {len(repeated)}")
    print(f"  of those, spanning over 100x   : {len(wide)}")
    if wide:
        worst = max(wide.items(),
                    key=lambda kv: max(x for x, _ in kv[1]) / max(min(x for x, _ in kv[1]), 1e-9))
        lo = min(x for x, _ in worst[1])
        hi = max(x for x, _ in worst[1])
        print(f"  worst case                     : {worst[0]} ranges "
              f"{lo:.2f} nM to {hi:.1f} nM")
    print("\n  The same compound is measured in different assays by different groups.")
    print("  We take the MEDIAN per molecule: blunt, but it does not hide the spread.")
    print("  Where a compound's own measurements span 100x, no single number is honest.")

    # ---- properties and flags ----------------------------------------------
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog(params)

    out = []
    for cid, vals in by_mol.items():
        median = statistics.median([v for v, _ in vals])
        smi = sorted(vals)[0][1]
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
        viol = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
        out.append({
            "chembl_id": cid,
            "smiles": Chem.MolToSmiles(mol),
            "ic50_nM": round(median, 4),
            "mw": round(mw, 1),
            "logp": round(logp, 2),
            "hbd": hbd, "hba": hba,
            "tpsa": round(tpsa, 1),
            "rotb": rotb,
            "heavy": mol.GetNumHeavyAtoms(),
            "pains": pains.HasMatch(mol),
            "lipinski_viol": viol,
            "veber_ok": rotb <= 10 and tpsa <= 140,
        })

    fields = list(out[0].keys())
    with open("compounds_curated.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(out)
    print(f"\nwrote compounds_curated.csv  ({len(out)} molecules, one row each)")

    pot = sorted(out, key=lambda r: r["ic50_nM"])
    import math
    decades = math.log10(pot[-1]["ic50_nM"] / max(pot[0]["ic50_nM"], 1e-9))
    print(f"\npotency range: {pot[0]['ic50_nM']} nM to {pot[-1]['ic50_nM']:,.0f} nM"
          f"  - {decades:.0f} orders of magnitude")
    print("\nthe five most potent compounds in the set:")
    print(f"  {'ChEMBL id':<16}{'IC50 nM':>10}{'MW':>8}{'logP':>7}  PAINS")
    for r in pot[:5]:
        print(f"  {r['chembl_id']:<16}{r['ic50_nM']:>10}{r['mw']:>8}{r['logp']:>7}"
              f"  {'yes' if r['pains'] else 'no'}")


if __name__ == "__main__":
    main()
