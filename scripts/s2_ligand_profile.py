#!/usr/bin/env python3
"""Profile the ligand that is already bound to your structure, and compare it
with the drugs that are known to work on the same target.

    python3 scripts/s2_ligand_profile.py OBH

Looks the three-letter code up in the PDB's chemical component dictionary,
computes the properties a medicinal chemist checks first, applies Lipinski's
rule of five, and writes the ligand's SMILES to ligand_reference.smi.
"""
import sys

import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Draw, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

# Drugs and the natural hormone for estrogen receptor alpha, for comparison.
REFERENCE = {
    "estradiol (hormone)": "C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc34)[C@@H]1CC[C@@H]2O",
    "tamoxifen (oral)": "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
    "raloxifene (oral)": "Oc1ccc2c(c1)sc(-c1ccc(O)cc1)c2C(=O)c1ccc(OCCN2CCCCC2)cc1",
    "fulvestrant (injected)":
        "C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc34)[C@@H]1C[C@@H]"
        "(CCCCCCCCCS(=O)CCCC(F)(F)C(F)(F)F)[C@@H]2O",
}

FIELDS = ["MW", "logP", "HBD", "HBA", "TPSA", "RotB", "heavy", "rings"]


def profile(mol):
    return {
        "MW": round(Descriptors.MolWt(mol), 1),
        "logP": round(Crippen.MolLogP(mol), 2),
        "HBD": rdMolDescriptors.CalcNumHBD(mol),
        "HBA": rdMolDescriptors.CalcNumHBA(mol),
        "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 1),
        "RotB": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "heavy": mol.GetNumHeavyAtoms(),
        "rings": rdMolDescriptors.CalcNumRings(mol),
    }


def lipinski_violations(p):
    bad = []
    if p["MW"] > 500:
        bad.append(f"MW {p['MW']}")
    if p["logP"] > 5:
        bad.append(f"logP {p['logP']}")
    if p["HBD"] > 5:
        bad.append(f"HBD {p['HBD']}")
    if p["HBA"] > 10:
        bad.append(f"HBA {p['HBA']}")
    return bad


def main(het_code):
    het_code = het_code.upper()
    url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{het_code}"
    cc = requests.get(url, timeout=60).json()
    if "chem_comp" not in cc:
        raise SystemExit(f"{het_code}: not found in the PDB chemical component dictionary")

    comp = cc["chem_comp"]
    desc = cc["rcsb_chem_comp_descriptor"]
    smiles = desc.get("SMILES_stereo") or desc["SMILES"]

    print(f"--- {het_code}, as the PDB defines it ---")
    print("  chemical name :", comp["name"])
    print("  formula       :", comp["formula"], " formula weight", comp["formula_weight"])
    print("  SMILES        :", smiles)
    print("  InChIKey      :", desc.get("InChIKey"))

    with open("ligand_reference.smi", "w") as fh:
        fh.write(f"{smiles}\t{het_code}\n")
    print("\n  wrote ligand_reference.smi")

    mol = Chem.MolFromSmiles(smiles)
    try:
        Draw.MolToFile(mol, "ligand_reference.png", size=(500, 360))
        print("  wrote ligand_reference.png  (open it and look at the molecule)")
    except Exception as err:                       # drawing is optional
        print("  could not draw the molecule:", type(err).__name__)

    table = [(f"{het_code} (bound in your structure)", profile(mol))]
    for name, smi in REFERENCE.items():
        table.append((name, profile(Chem.MolFromSmiles(smi))))

    print("\n--- properties ---")
    print(f"  {'compound':<32}" + "".join(f"{f:>7}" for f in FIELDS))
    for name, p in table:
        print(f"  {name:<32}" + "".join(f"{p[f]:>7}" for f in FIELDS))

    print("\n--- Lipinski's rule of five (MW<=500, logP<=5, HBD<=5, HBA<=10) ---")
    for name, p in table:
        bad = lipinski_violations(p)
        verdict = "passes" if len(bad) <= 1 else "FAILS"
        print(f"  {name:<32}{verdict:<8}{', '.join(bad)}")

    print("\n  One of these approved drugs fails the rule badly. Find it, then find out")
    print("  how it is given to patients. A filter is a statement about what you are")
    print("  looking for, not a verdict on whether a molecule is any good.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "OBH")
