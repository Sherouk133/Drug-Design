#!/usr/bin/env python3
"""Collect Vina scores out of a directory of docked poses.

    python3 scripts/s6_collect_scores.py candidates_out
    python3 scripts/s6_collect_scores.py candidates_out --out scores.csv

This replaces log_extraction.py. Vina 1.2 removed --log, so the score is read
from the 'REMARK VINA RESULT' line of each output PDBQT instead of from a log.

Scrubber may write more than one form of a molecule (tautomers, protonation
states), named ..._i0, ..._i1 and so on. Those are docked separately and this
script keeps the BEST score per molecule, which is the standard convention -
and which quietly biases scores downward, because the best of three tries beats
one try. That is one more reason not to read small score differences as real.
"""
import argparse
import csv
import glob
import os
import re
import sys

VINA_RESULT = re.compile(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("poses", help="directory of docked .pdbqt files")
    ap.add_argument("--out", default="scores.csv")
    ap.add_argument("--keep-isomers", action="store_true",
                    help="report every isomer instead of the best per molecule")
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.poses, "*.pdbqt")))
    if not files:
        sys.exit(f"no .pdbqt files in {a.poses}")

    rows = []
    for path in files:
        text = open(path).read()
        m = VINA_RESULT.search(text)
        if not m:
            print(f"  no score in {os.path.basename(path)} - docking probably failed")
            continue
        name = os.path.basename(path)[:-6]
        molecule = re.sub(r"_i\d+$", "", name)
        rows.append({"pose_file": name, "molecule": molecule,
                     "score": float(m.group(1))})

    if not rows:
        sys.exit("no scores found at all")

    if not a.keep_isomers:
        best = {}
        for r in rows:
            if r["molecule"] not in best or r["score"] < best[r["molecule"]]["score"]:
                best[r["molecule"]] = r
        n_iso = len(rows) - len(best)
        rows = sorted(best.values(), key=lambda r: r["score"])
        if n_iso:
            print(f"{n_iso} extra isomer poses collapsed into their parent molecules")
    else:
        rows.sort(key=lambda r: r["score"])

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["molecule", "score", "pose_file"])
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in ("molecule", "score", "pose_file")})

    print(f"\nwrote {a.out}  ({len(rows)} molecules)\n")
    print(f"  {'rank':>5}  {'molecule':<24}{'score':>9}")
    for i, r in enumerate(rows[:15], 1):
        print(f"  {i:>5}  {r['molecule']:<24}{r['score']:>9.2f}")
    if len(rows) > 15:
        print(f"  ... {len(rows) - 15} more in {a.out}")

    scores = [r["score"] for r in rows]
    print(f"\n  best {min(scores):.2f}   worst {max(scores):.2f}   "
          f"mean {sum(scores)/len(scores):.2f} kcal/mol")
    print("\n  A ranked list is not a result yet. The next script asks the only")
    print("  question that matters: is this ranking telling you anything true?")


if __name__ == "__main__":
    main()
