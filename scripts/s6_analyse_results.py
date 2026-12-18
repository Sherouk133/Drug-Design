#!/usr/bin/env python3
"""Compare docking scores with measured potency. This is the experiment.

    python3 scripts/s6_analyse_results.py scores.csv candidates.csv

You docked compounds whose real potency is known: twelve that bind tightly and
twelve that barely bind, matched by hand for size. Now find out whether the
scores could have told them apart.

Writes results_table.csv - the ranked table you will need for your report.
"""
import argparse
import csv
import math
import statistics


def load_scores(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out[r["molecule"]] = float(r["score"])
    return out


def load_candidates(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out[r["chembl_id"]] = {
                "label": r["label"],
                "ic50_nM": float(r["ic50_nM"]),
                "mw": float(r["mw"]),
                "heavy": int(r["heavy"]),
                "smiles": r["smiles"],
            }
    return out


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0] * len(v)
        for pos, idx in enumerate(order):
            rk[idx] = pos + 1
        return rk
    rx, ry = rank(xs), rank(ys)
    n = len(xs)
    return 1 - 6 * sum((a - b) ** 2 for a, b in zip(rx, ry)) / (n * (n * n - 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scores", nargs="?", default="scores.csv")
    ap.add_argument("candidates", nargs="?", default="candidates.csv")
    ap.add_argument("--control", type=float, default=None,
                    help="score of the redocked co-crystal ligand, for reference")
    a = ap.parse_args()

    scores = load_scores(a.scores)
    cands = load_candidates(a.candidates)

    rows = []
    for key, score in scores.items():
        cid = key.split("_", 1)[1] if key[:2] in ("S_", "W_") else key
        meta = cands.get(cid)
        if not meta:
            continue
        rows.append({
            "chembl_id": cid,
            "label": meta["label"],
            "ic50_nM": meta["ic50_nM"],
            "score": score,
            "heavy": meta["heavy"],
            "mw": meta["mw"],
            "LE": round(-score / meta["heavy"], 3),
        })
    if len(rows) < 6:
        raise SystemExit("too few compounds matched between the two files")
    rows.sort(key=lambda r: r["score"])

    strong = [r["score"] for r in rows if r["label"] == "strong"]
    weak = [r["score"] for r in rows if r["label"] == "weak"]

    print("=" * 74)
    print("THE TWO GROUPS")
    print("=" * 74)
    for name, grp in (("STRONG binders", strong), ("WEAK binders  ", weak)):
        print(f"  {name}  n={len(grp):2d}   mean {statistics.mean(grp):6.2f}   "
              f"sd {statistics.pstdev(grp):4.2f}   "
              f"range {min(grp):6.2f} to {max(grp):6.2f}")
    gap = statistics.mean(weak) - statistics.mean(strong)
    print(f"\n  difference between the means: {gap:.2f} kcal/mol")
    print("  Docking does see a difference, and it points the right way.")
    print("  Now look at how much the two ranges overlap.")

    print()
    print("=" * 74)
    print("THE RANKING, AS A SCREEN WOULD PRODUCE IT")
    print("=" * 74)
    half = len(rows) // 2
    print(f"  {'rank':>4}  {'truth':<7}{'compound':<16}{'measured IC50':>15}"
          f"{'score':>8}{'LE':>7}")
    for i, r in enumerate(rows, 1):
        flag = ""
        if r["label"] == "weak" and i <= half:
            flag = "   <-- a 'hit' that is not one"
        print(f"  {i:>4}  {r['label']:<7}{r['chembl_id']:<16}{r['ic50_nM']:>12,.2f} nM"
              f"{r['score']:>8.2f}{r['LE']:>7.3f}{flag}")

    top = rows[:half]
    n_strong_top = sum(1 for r in top if r["label"] == "strong")
    first_weak = next((i for i, r in enumerate(rows, 1) if r["label"] == "weak"), None)
    outranked = sum(1 for r in rows[first_weak:] if r["label"] == "strong") if first_weak else 0
    rho = spearman([math.log10(r["ic50_nM"]) for r in rows], [r["score"] for r in rows])

    print()
    print("=" * 74)
    print("WHAT THE NUMBERS SAY")
    print("=" * 74)
    print(f"  genuinely potent compounds in the top {half} by score : "
          f"{n_strong_top} / {half}   (chance gives {half // 2})")
    if first_weak:
        print(f"  the best-scoring WEAK compound ranks #{first_weak}, and outranks "
              f"{outranked} potent ones")
    print(f"  Spearman correlation, log(IC50) against score       : {rho:+.2f}")
    if a.control is not None:
        beat = sum(1 for r in rows if r["score"] < a.control)
        print(f"  co-crystal ligand control                           : {a.control:.2f}")
        print(f"  compounds in this set that beat the control         : {beat}")

    lo = min(r["ic50_nM"] for r in rows if r["label"] == "strong")
    hi = max(r["ic50_nM"] for r in rows if r["label"] == "weak")
    print(f"\n  Real potency spanned {lo:.2f} nM to {hi:,.0f} nM: about "
          f"{math.log10(hi / lo):.0f} orders of magnitude.")
    print(f"  Vina compressed all of it into {gap:.1f} kcal/mol of mean score.")

    with open("results_table.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["chembl_id", "label", "ic50_nM", "score",
                                           "heavy", "mw", "LE"])
        w.writeheader()
        w.writerows(rows)
    print("\n  wrote results_table.csv")

    print("""
======================================================================
  AND THIS IS ON EASY MODE
======================================================================
  A clean 1.86 A structure. A validated setup that redocks to 0.2 A. A pocket
  with a ligand already in it. Compound sizes matched by hand so that bulk
  cannot do the work. On your own project you will have none of that.

  So the honest reading of your own numbers is:

    - a docking score is a cheap filter that is right more often than chance
    - it is NOT a prediction of affinity, and a 1 kcal/mol difference between
      two compounds means essentially nothing
    - the value of the whole workflow sits in the judgement you exercised
      BEFORE Vina ran: which structure, which chain, which box, which compounds

  Three rules to take away:

    1. Never report a Vina score as an affinity. Say "Vina score", give the
       units, and call it a score.
    2. Always look at the pose, not only the number.
    3. Always quote your controls: your redocking RMSD, and the score of a
       known binder. A reader cannot judge -9.2 without them.""")


if __name__ == "__main__":
    main()
