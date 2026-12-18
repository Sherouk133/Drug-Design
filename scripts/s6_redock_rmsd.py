#!/usr/bin/env python3
"""Measure how far each redocked pose is from the crystal pose.

    python3 scripts/s6_redock_rmsd.py redock_poses.sdf ligand_xtal.sdf

This is the most important number you produce all day. You took a ligand whose
real position is known, let Vina search the box freely, and now you ask whether
it put the ligand back where the crystallographers found it.

    RMSD below 2.0 A   the setup reproduces a known answer: you may believe it
    RMSD above 2.0 A   something is wrong - box, protonation, wrong chain, a
                       missing cofactor - and nothing downstream is worth
                       anything until you find out what
"""
import json
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign

RDLogger.DisableLog("rdApp.*")


def score_of(mol):
    for prop in ("meeko", "free_energy", "Score"):
        if mol.HasProp(prop):
            raw = mol.GetProp(prop)
            try:
                return json.loads(raw)["free_energy"]
            except (ValueError, KeyError, TypeError):
                try:
                    return float(raw)
                except ValueError:
                    pass
    return None


def main(poses_file, xtal_file):
    xtal = Chem.MolFromMolFile(xtal_file)
    if xtal is None:
        sys.exit(f"could not read {xtal_file}")
    poses = [m for m in Chem.SDMolSupplier(poses_file) if m is not None]
    if not poses:
        sys.exit(f"no poses in {poses_file}")

    print(f"{len(poses)} poses against the crystal position of {xtal.GetNumHeavyAtoms()} "
          f"heavy atoms\n")
    print(f"  {'pose':>5}{'score':>10}{'RMSD to crystal':>18}   verdict")
    best = None
    for i, m in enumerate(poses, 1):
        rms = rdMolAlign.CalcRMS(Chem.RemoveHs(m), Chem.RemoveHs(xtal))
        sc = score_of(m)
        verdict = "same pose as the crystal" if rms < 2 else "a different binding mode"
        print(f"  {i:>5}{('n/a' if sc is None else f'{sc:8.2f}'):>10}{rms:>18.2f}   {verdict}")
        if best is None:
            best = (sc, rms)

    sc, rms = best
    print()
    if rms < 2:
        print(f"  PASS - the top pose is {rms:.2f} A from the crystal pose.")
        print("  Your receptor, your box and your ligand preparation reproduce a")
        print("  result somebody measured experimentally. You may now believe what")
        print("  this setup tells you about compounds nobody has tested.")
    else:
        print(f"  FAIL - the top pose is {rms:.2f} A away. Do not dock anything else")
        print("  until you know why. Check: the box, the chain you kept, deleted")
        print("  residues near the site, the protonation of the ligand.")

    print("""
  Then look at the other poses. The second-best usually sits a few angstroms
  away in a completely different orientation, and often scores within 2-3
  kcal/mol of the right one. Remember that when you are reading score
  differences between compounds later: the same program, on the same molecule,
  separates right from wrong by about that much.""")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "redock_poses.sdf",
         sys.argv[2] if len(sys.argv) > 2 else "ligand_xtal.sdf")
