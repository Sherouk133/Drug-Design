#!/usr/bin/env python3
"""List the residues that line the pocket, and work out where a box would go.

    python3 scripts/s4_pocket_residues.py receptor_raw.pdb ligand_xtal.pdb

Prints the lining residues, how greasy the pocket is, whether the residue you
are watching is in it, and compares three ways of placing a docking box:
from the ligand, from every lining residue, and from a hand-picked few.

Writes pocket_residues.txt for PyMOL and for stop 6.
"""
import argparse

import numpy as np

HYDROPHOBIC = {"LEU", "ILE", "VAL", "ALA", "PHE", "MET", "TRP", "PRO", "GLY", "CYS"}


def coords(lines):
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("receptor", nargs="?", default="receptor_raw.pdb")
    ap.add_argument("ligand", nargs="?", default="ligand_xtal.pdb")
    ap.add_argument("--cutoff", type=float, default=4.5)
    ap.add_argument("--watch", type=int, default=537)
    a = ap.parse_args()

    rec = [l for l in open(a.receptor).read().splitlines() if l.startswith("ATOM")]
    lig = [l for l in open(a.ligand).read().splitlines()
           if l.startswith(("ATOM", "HETATM"))]
    rec_xyz, lig_xyz = coords(rec), coords(lig)

    dmin = np.linalg.norm(rec_xyz[:, None, :] - lig_xyz[None, :, :], axis=2).min(axis=1)
    idx = np.where(dmin < a.cutoff)[0]
    pocket = sorted({(int(rec[i][22:26]), rec[i][17:20].strip()) for i in idx})

    print(f"{len(pocket)} residues within {a.cutoff} A of the ligand:\n")
    for i in range(0, len(pocket), 6):
        print("   " + "  ".join(f"{n}{r}" for n, r in pocket[i:i + 6]))

    greasy = [p for p in pocket if p[1] in HYDROPHOBIC]
    print(f"\nhydrophobic residues: {len(greasy)} of {len(pocket)} "
          f"({100 * len(greasy) / len(pocket):.0f}%)")
    print("A pocket this greasy binds mostly by shape and hydrophobic contact,")
    print("not by hydrogen bonding. Expect very few polar contacts in PyMOL.")

    nums = [n for n, _ in pocket]
    print(f"\nis residue {a.watch} in the pocket? "
          f"{'YES' if a.watch in nums else 'NO - it does not touch the ligand at all'}")

    with open("pocket_residues.txt", "w") as fh:
        fh.write("+".join(str(n) for n in nums) + "\n")
    print("\nwrote pocket_residues.txt  (a PyMOL selection string: resi 343+346+...)")

    # ---- three ways to place a box ----------------------------------------
    print("\n" + "=" * 70)
    print("WHERE WOULD YOU PUT THE BOX?")
    print("=" * 70)

    def centre_of(resnums):
        sel = [i for i, l in enumerate(rec) if int(l[22:26]) in set(resnums)]
        return rec_xyz[sel].mean(axis=0)

    lig_centre = lig_xyz.mean(axis=0)
    # Eight residues taken from one side of the pocket: the kind of list you end
    # up with after skim-reading a single paper and copying the residues it names.
    handpicked = nums[:8]

    print(f"  {'method':<34}{'centre x, y, z':>26}{'off by':>9}")
    rows = [
        ("A: around the bound ligand", lig_centre),
        (f"B: all {len(nums)} lining residues", centre_of(nums)),
        (f"C: {len(handpicked)} residues from one side", centre_of(handpicked)),
    ]
    for name, c in rows:
        off = np.linalg.norm(c - lig_centre)
        print(f"  {name:<34}{c[0]:>8.2f}{c[1]:>9.2f}{c[2]:>9.2f}{off:>9.2f}")

    print("""
  Method A is the one to use whenever a ligand is bound: it needs no judgement
  at all. Meeko derives it for you at stop 6 with --box_enveloping.

  Method B is what you do when there is no ligand but you know the site. Notice
  how close it gets - the full ring of lining residues surrounds the pocket, so
  their average lands in the middle of it.

  Method C is the trap, and the number in the "off by" column is the whole
  lesson. It uses exactly the same method as B, on residues that all happen to
  sit on one side of the pocket - and the average is dragged several angstroms
  off centre. A box placed there can miss part of the real site entirely.

  The residue-based method is reliable ONLY if your residues surround the site
  evenly. On your own target you will have no ligand to check against, so the
  discipline is: list every residue you can justify, not the handful named in
  the first paper you read.""")


if __name__ == "__main__":
    main()
