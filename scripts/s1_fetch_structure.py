#!/usr/bin/env python3
"""Download a structure from the PDB and show what kind of records it contains.

    python3 scripts/s1_fetch_structure.py 5U2D

Writes <PDBID>.pdb into the current directory.
"""
import sys
from collections import Counter

import requests

RECORD_MEANING = {
    "HEADER": "what this entry is",
    "TITLE": "its full title",
    "EXPDTA": "the experimental method",
    "SEQRES": "primary structure: the sequence",
    "HELIX": "secondary structure: helices",
    "SHEET": "secondary structure: strands",
    "ATOM": "tertiary structure: protein atom coordinates",
    "HETATM": "everything that is not protein: ligands, ions, water",
    "SSBOND": "disulfide bridges",
    "REMARK": "metadata, including resolution and refinement",
}


def main(pdb_id):
    pdb_id = pdb_id.upper()
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    print(f"downloading {url}")
    text = requests.get(url, timeout=60).text
    if text.lstrip().startswith("<"):
        sys.exit(f"{pdb_id}: the PDB did not return a structure file. Check the ID.")

    out = f"{pdb_id}.pdb"
    with open(out, "w") as fh:
        fh.write(text)
    lines = text.splitlines()
    print(f"wrote {out}  ({len(lines)} lines)\n")

    print("--- the first lines of the file ---")
    for line in lines[:5]:
        print("   ", line[:76])

    print("\n--- what kinds of record are in it ---")
    counts = Counter(line[:6].strip() for line in lines)
    for rec, meaning in RECORD_MEANING.items():
        if counts.get(rec):
            print(f"   {rec:<7} {counts[rec]:>6}   {meaning}")

    print("\n--- the title ---")
    title = " ".join(line[10:].strip() for line in lines if line.startswith("TITLE"))
    print("   ", title)
    method = " ".join(line[10:].strip() for line in lines if line.startswith("EXPDTA"))
    print("    method:", method)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 s1_fetch_structure.py <PDB_ID>")
    main(sys.argv[1])
