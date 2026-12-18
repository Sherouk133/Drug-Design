#!/usr/bin/env python3
"""Fetch a predicted structure and decide how much of it you can trust.

    python3 scripts/s5_alphafold_check.py P03372
    python3 scripts/s5_alphafold_check.py P03372 --crystal 5U2D.pdb --chain A \
        --domain 306-547

Downloads the AlphaFold model for a UniProt accession, reports pLDDT per
region, and - if you give it a crystal structure of the same protein - measures
how far the prediction is from the experiment.

pLDDT is stored in the B-factor column of an AlphaFold file:
    > 90    as reliable as a crystal structure in that region
    70-90   backbone reliable, side chains uncertain
    50-70   doubtful
    < 50    probably disordered; the coordinates mean nothing
"""
import argparse

import numpy as np
import requests

AF_API = "https://alphafold.ebi.ac.uk/api/prediction/{}"

BANDS = [("very high  (>90)", 90, 1e9),
         ("confident  (70-90)", 70, 90),
         ("low        (50-70)", 50, 70),
         ("very low   (<50)", -1, 50)]


def ca_atoms(lines, chain=None):
    out = {}
    for l in lines:
        if l.startswith("ATOM") and l[12:16].strip() == "CA":
            if chain and l[21] != chain:
                continue
            out[int(l[22:26])] = (
                np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]),
                float(l[60:66]))
    return out


def kabsch_rmsd(P, Q):
    """Superpose P on Q and return per-point deviations."""
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, _S, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt
    return np.linalg.norm(Pc @ R - Qc, axis=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("accession", nargs="?", default="P03372")
    ap.add_argument("--crystal", default=None, help="a PDB file of the same protein")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--domain", default=None,
                    help="residue range of the part you care about, e.g. 306-547")
    ap.add_argument("--pocket", default=None,
                    help="comma-separated residue numbers, e.g. from pocket_residues.txt")
    a = ap.parse_args()

    print(f"asking AlphaFold DB about {a.accession}")
    meta = requests.get(AF_API.format(a.accession), timeout=90).json()[0]
    print("  entry        :", meta.get("uniprotDescription"))
    print("  gene         :", meta.get("gene"))
    print("  length       :", meta.get("uniprotEnd"), "residues")
    print("  model version:", meta.get("latestVersion"),
          " created", str(meta.get("modelCreatedDate"))[:10])

    text = requests.get(meta["pdbUrl"], timeout=180).text
    out = f"alphafold_{a.accession}.pdb"
    with open(out, "w") as fh:
        fh.write(text)
    print(f"  wrote {out}")

    model = ca_atoms(text.splitlines())
    plddt = np.array([v[1] for v in model.values()])

    print(f"\n--- confidence across the whole chain ({len(plddt)} residues) ---")
    print(f"  mean pLDDT: {plddt.mean():.1f}\n")
    for name, lo, hi in BANDS:
        mask = (plddt > lo) & (plddt <= hi)
        print(f"  {name:<20}{mask.sum():>5} residues  ({100 * mask.mean():5.1f}%)")

    if a.domain:
        lo_r, hi_r = (int(x) for x in a.domain.split("-"))
        dom = np.array([v[1] for r, v in model.items() if lo_r <= r <= hi_r])
        rest = np.array([v[1] for r, v in model.items() if not lo_r <= r <= hi_r])
        print(f"\n--- confidence where it matters ---")
        print(f"  your domain ({a.domain})      : mean pLDDT {dom.mean():5.1f}, "
              f"lowest {dom.min():5.1f}")
        if len(rest):
            print(f"  everything else                : mean pLDDT {rest.mean():5.1f}")
        print("\n  A global average hides this. ALWAYS read pLDDT where your pocket is.")

    if a.pocket:
        want = {int(x) for x in a.pocket.replace("+", ",").split(",") if x.strip()}
        pk = np.array([v[1] for r, v in model.items() if r in want])
        if len(pk):
            print(f"\n  the {len(pk)} pocket residues         : mean pLDDT {pk.mean():5.1f}, "
                  f"lowest {pk.min():5.1f}")

    if a.crystal:
        xtal = ca_atoms(open(a.crystal).read().splitlines(), a.chain)
        common = sorted(set(model) & set(xtal))
        if a.domain:
            lo_r, hi_r = (int(x) for x in a.domain.split("-"))
            common = [r for r in common if lo_r <= r <= hi_r]
        if len(common) < 10:
            print("\n  too few residues in common to compare")
            return
        P = np.array([model[r][0] for r in common])
        Q = np.array([xtal[r][0] for r in common])
        dev = kabsch_rmsd(P, Q)
        print(f"\n--- prediction against experiment ---")
        print(f"  residues compared        : {len(common)} "
              f"({min(common)}-{max(common)})")
        print(f"  backbone RMSD            : {np.sqrt((dev ** 2).mean()):.2f} A")
        print(f"  worst single residue     : {dev.max():.2f} A "
              f"at residue {common[int(dev.argmax())]}")
        if a.pocket:
            want = {int(x) for x in a.pocket.replace("+", ",").split(",") if x.strip()}
            pd = [dev[i] for i, r in enumerate(common) if r in want]
            if pd:
                print(f"  over the {len(pd)} pocket residues : mean {np.mean(pd):.2f} A, "
                      f"worst {max(pd):.2f} A")

    print("""
--- so should you dock into it? ---

  An excellent agreement here still does not make the model equivalent to the
  crystal structure, because the model comes with NO LIGAND. No ligand means:

    - no box you can justify without guessing
    - no way to validate your setup by redocking a known pose
    - a pocket in its empty shape, which has not moved to fit any compound

  Use a predicted model to see the fold, locate a site, plan mutations, or
  judge whether a target is worth pursuing. Prefer an experimental structure
  with a bound ligand to dock into, and say in your methods which you used. If
  you must dock into a prediction, check pLDDT IN THE POCKET, say that you did,
  and treat the ranking as weaker than it already is.""")


if __name__ == "__main__":
    main()
