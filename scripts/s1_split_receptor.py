#!/usr/bin/env python3
"""Keep one chain and its bound ligand; throw everything else away.

    python3 scripts/s1_split_receptor.py 5U2D.pdb --chain A --ligand OBH

Writes:
    receptor_raw.pdb   the chosen chain, protein atoms only, no water
    ligand_xtal.pdb    the bound ligand from that chain

It prints exactly what it discarded, so that line can go into your methods.
"""
import argparse
from collections import Counter


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdb")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--ligand", default=None,
                    help="three-letter code of the bound ligand, e.g. OBH")
    ap.add_argument("--receptor-out", default="receptor_raw.pdb")
    ap.add_argument("--ligand-out", default="ligand_xtal.pdb")
    a = ap.parse_args()

    lines = open(a.pdb).read().splitlines(True)

    rec = [l for l in lines if l.startswith("ATOM") and l[21] == a.chain]
    if not rec:
        raise SystemExit(f"no protein atoms found in chain {a.chain}")

    lig = []
    if a.ligand:
        lig = [l for l in lines
               if l.startswith("HETATM") and l[17:20].strip() == a.ligand.upper()
               and l[21] == a.chain]
        if not lig:
            raise SystemExit(f"ligand {a.ligand} not found in chain {a.chain}")

    with open(a.receptor_out, "w") as fh:
        fh.writelines(rec)
        fh.write("END\n")
    if lig:
        with open(a.ligand_out, "w") as fh:
            fh.writelines(lig)
            fh.write("END\n")

    # Report what went, so it can be written down.
    other_chains = sorted({l[21] for l in lines if l.startswith("ATOM")} - {a.chain})
    waters = sum(1 for l in lines if l.startswith("HETATM") and l[17:20].strip() == "HOH")
    lig_code = a.ligand.upper() if a.ligand else None
    same_lig_elsewhere = sum(1 for l in lines
                             if l.startswith("HETATM") and l[17:20].strip() == lig_code
                             and l[21] != a.chain)
    other_het = Counter(l[17:20].strip() for l in lines
                        if l.startswith("HETATM")
                        and l[17:20].strip() not in ("HOH", lig_code))
    altloc = sorted({(int(l[22:26]), l[17:20].strip()) for l in rec if l[16] != " "})

    print(f"KEPT    {a.receptor_out:<18} {len(rec):>6} atoms  (chain {a.chain}, protein only)")
    if lig:
        print(f"KEPT    {a.ligand_out:<18} {len(lig):>6} atoms  ({a.ligand.upper()}, chain {a.chain})")
    print()
    print("DISCARDED, and you must be able to justify each line:")
    print(f"  other protein chains : {', '.join(other_chains) if other_chains else 'none'}")
    print(f"  water molecules      : {waters} atoms")
    if lig_code:
        print(f"  copies of {lig_code} bound to the other chains : {same_lig_elsewhere} atoms")
    print(f"  other hetero groups  : {dict(other_het) if other_het else 'none'}")
    print()
    if altloc:
        print(f"WARNING: {len(altloc)} residues in the chain you kept have alternate")
        print("locations - the experiment saw two positions for the side chain:")
        print("  " + ", ".join(f"{num}{name}" for num, name in altloc))
        print("The receptor preparation at stop 6 will stop and ask you about these.")
    else:
        print("No alternate locations in the chain you kept.")


if __name__ == "__main__":
    main()
