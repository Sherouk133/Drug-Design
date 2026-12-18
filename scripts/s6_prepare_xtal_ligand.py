#!/usr/bin/env python3
"""Rebuild the co-crystal ligand properly, so it can be redocked.

    python3 scripts/s6_prepare_xtal_ligand.py ligand_xtal.pdb OBH

A ligand taken out of a PDB file has coordinates but no bond orders and no
hydrogens - a PDB file does not record them. Docking needs both. We take the
correct connectivity from the PDB's chemical definition of the ligand and put
the crystal coordinates onto it.

Writes ligand_xtal.sdf, ready for mk_prepare_ligand.py.
"""
import sys

import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")


def main(pdb_file, het_code):
    het_code = het_code.upper()
    url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{het_code}"
    desc = requests.get(url, timeout=60).json()["rcsb_chem_comp_descriptor"]
    smiles = desc.get("SMILES_stereo") or desc["SMILES"]
    print(f"{het_code} reference SMILES: {smiles}")

    ref = Chem.MolFromPDBFile(pdb_file, removeHs=False)
    if ref is None:
        sys.exit(f"could not read {pdb_file}")
    print(f"crystal coordinates read: {ref.GetNumAtoms()} atoms")

    template = Chem.MolFromSmiles(smiles)
    mol = AllChem.AssignBondOrdersFromTemplate(template, ref)
    mol = Chem.AddHs(mol, addCoords=True)
    Chem.MolToMolFile(mol, "ligand_xtal.sdf")

    print("\nwrote ligand_xtal.sdf")
    print(f"  heavy atoms      : {mol.GetNumHeavyAtoms()}")
    print(f"  rotatable bonds  : {rdMolDescriptors.CalcNumRotatableBonds(mol)}")
    print(f"  formal charge    : {Chem.GetFormalCharge(mol)}")
    print("\nThe rotatable bond count matters: every rotatable bond multiplies the")
    print("number of shapes Vina has to search, and Vina penalises them in the score.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "ligand_xtal.pdb",
         sys.argv[2] if len(sys.argv) > 2 else "OBH")
