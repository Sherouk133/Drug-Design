#!/usr/bin/env python3
"""Read the four levels of protein structure off a PDB file.

    python3 scripts/s1_structure_levels.py 5U2D.pdb

Prints, in order:
  1. primary     - the sequence of every chain
  2. secondary   - how much of the fold is helix and how much is strand
  3. tertiary    - size and extent of each chain's coordinates
  4. quaternary  - how many chains there are, what each one is, and what else
                   is in the file besides protein
"""
import sys
from collections import Counter

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def main(path, watch_residue=537):
    lines = open(path).read().splitlines()
    atoms = [l for l in lines if l.startswith("ATOM")]
    chains = sorted({l[21] for l in atoms})

    print("=" * 70)
    print("LEVEL 1 - PRIMARY STRUCTURE (the sequence, from the SEQRES records)")
    print("=" * 70)
    seqres = {}
    for l in lines:
        if l.startswith("SEQRES"):
            seqres.setdefault(l[11], []).extend(l[19:].split())
    for ch, res in seqres.items():
        seq = "".join(THREE_TO_ONE.get(r, "X") for r in res)
        print(f"  chain {ch}: {len(seq):>4} residues")
        for i in range(0, len(seq), 60):
            print(f"        {i + 1:>4} {seq[i:i + 60]}")
    print("\n  Note the lengths. Chains of very different length are usually "
          "different molecules.")

    print()
    print("=" * 70)
    print("LEVEL 2 - SECONDARY STRUCTURE (from the HELIX and SHEET records)")
    print("=" * 70)
    helix_lines = [l for l in lines if l.startswith("HELIX")]
    sheet_lines = [l for l in lines if l.startswith("SHEET")]
    print(f"  HELIX records: {len(helix_lines)}")
    print(f"  SHEET records: {len(sheet_lines)}")
    for ch in chains:
        modelled = {int(l[22:26]) for l in atoms if l[21] == ch}
        in_helix = set()
        for l in helix_lines:
            if l[19] == ch:
                in_helix.update(range(int(l[21:25]), int(l[33:37]) + 1))
        in_sheet = set()
        for l in sheet_lines:
            if len(l) > 37 and l[21] == ch:
                try:
                    in_sheet.update(range(int(l[22:26]), int(l[33:37]) + 1))
                except ValueError:
                    pass
        if modelled:
            print(f"  chain {ch}: {100 * len(in_helix & modelled) / len(modelled):5.1f}% helix, "
                  f"{100 * len(in_sheet & modelled) / len(modelled):5.1f}% strand")
    print("\n  A helix bundle means the walls of any pocket inside it are helices.")

    print()
    print("=" * 70)
    print("LEVEL 3 - TERTIARY STRUCTURE (the coordinates themselves)")
    print("=" * 70)
    for ch in chains:
        sel = [l for l in atoms if l[21] == ch]
        resnums = sorted({int(l[22:26]) for l in sel})
        bfac = [float(l[60:66]) for l in sel]
        print(f"  chain {ch}: {len(sel):>5} atoms, {len(resnums):>4} residues "
              f"(numbered {min(resnums)}-{max(resnums)}), mean B-factor {sum(bfac)/len(bfac):5.1f}")
    print("\n  Gaps in the residue numbering are residues the experiment could not see.")
    print("  A high B-factor means that atom's position is poorly pinned down.")

    print()
    print("=" * 70)
    print("LEVEL 4 - QUATERNARY STRUCTURE (what is actually in this file)")
    print("=" * 70)
    het = Counter(l[17:20].strip() for l in lines if l.startswith("HETATM"))
    print(f"  protein chains : {chains}")
    print(f"  hetero groups  : {dict(het)}")
    print()
    print(f"  {'chain':<7}{'residues':>10}{'atoms':>8}   non-water hetero groups in this chain")
    for ch in chains:
        sel = [l for l in atoms if l[21] == ch]
        n_res = len({int(l[22:26]) for l in sel})
        groups = sorted({l[17:20].strip() for l in lines
                         if l.startswith("HETATM") and l[21] == ch
                         and l[17:20].strip() != "HOH"})
        print(f"  {ch:<7}{n_res:>10}{len(sel):>8}   {', '.join(groups) if groups else '-'}")

    print("\n  Decide, before anything else: which of these chains is the protein")
    print("  you intend to drug, and what are the others?")

    print()
    print("=" * 70)
    print(f"THE RESIDUE THIS WORKSHOP IS ABOUT (position {watch_residue})")
    print("=" * 70)
    for ch in chains:
        names = {l[17:20].strip() for l in atoms
                 if l[21] == ch and int(l[22:26]) == watch_residue}
        print(f"  chain {ch}, residue {watch_residue}: "
              f"{', '.join(names) if names else 'not modelled'}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: python3 s1_structure_levels.py <file.pdb> [residue_number]")
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 537)
