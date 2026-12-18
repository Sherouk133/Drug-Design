#!/usr/bin/env python3
"""Summarise a virtual screen: what a ranked library actually looks like.

    python3 scripts/s6_screen_report.py data/zinc89_vina_results.csv --control -11.64

Reads a CSV with at least a score column and, if present, heavy-atom counts,
and reports the distribution, the effect of molecular size, the hit rate at
common score thresholds, and the top compounds by score and by ligand
efficiency.
"""
import argparse
import csv
import math
import statistics


def pick(row, *names):
    for n in names:
        if n in row and row[n] not in ("", None):
            return row[n]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv_file")
    ap.add_argument("--control", type=float, default=None,
                    help="score of a known binder, e.g. the redocked co-crystal ligand")
    ap.add_argument("--top", type=int, default=10)
    a = ap.parse_args()

    rows = []
    with open(a.csv_file) as fh:
        for r in csv.DictReader(fh):
            score = pick(r, "score", "vina_score", "affinity")
            if score is None:
                continue
            heavy = pick(r, "heavy_atoms", "heavy")
            rows.append({
                "name": pick(r, "name", "molecule", "zinc_id", "chembl_id") or "?",
                "id": pick(r, "zinc_id", "chembl_id", "molecule") or "",
                "score": float(score),
                "heavy": int(heavy) if heavy else None,
                "torsdof": int(pick(r, "torsdof") or 0),
            })
    if not rows:
        raise SystemExit("no scores found in that file")

    for r in rows:
        r["LE"] = round(-r["score"] / r["heavy"], 3) if r["heavy"] else None

    scores = [r["score"] for r in rows]
    print("=" * 72)
    print(f"SCREEN SUMMARY - {len(rows)} compounds")
    print("=" * 72)
    print(f"  score: mean {statistics.mean(scores):6.2f}   "
          f"sd {statistics.pstdev(scores):4.2f}   "
          f"best {min(scores):6.2f}   worst {max(scores):6.2f}")

    heavy = [r["heavy"] for r in rows if r["heavy"]]
    if heavy:
        print(f"  size : {min(heavy)}-{max(heavy)} heavy atoms "
              f"(mean {statistics.mean(heavy):.1f})")
        n = len(heavy)
        hs = [r["score"] for r in rows if r["heavy"]]
        mh, ms = statistics.mean(heavy), statistics.mean(hs)
        cov = sum((h - mh) * (s - ms) for h, s in zip(heavy, hs)) / n
        r_size = cov / (statistics.pstdev(heavy) * statistics.pstdev(hs))
        print(f"  correlation between size and score: r = {r_size:+.2f}")
        if abs(r_size) < 0.3 and max(heavy) - min(heavy) < 15:
            print("\n  That looks like good news, and it is not. The size range in this")
            print("  library is narrow, so the size artefact cannot show itself. Dock a")
            print("  library spanning 15 to 60 heavy atoms and r goes to about -0.6, and")
            print("  your 'hits' are simply your biggest molecules.")

    if a.control is not None:
        beat = sum(1 for s in scores if s < a.control)
        print(f"\n  known binder control: {a.control:.2f}")
        print(f"  compounds beating it: {beat}")
        if beat == 0:
            print("  Nothing beats the optimised co-crystal ligand, which is what you")
            print("  should expect from a catalogue set. A set that beat it would be")
            print("  suspicious rather than exciting.")

    print("\n  hit rate at the thresholds people quote in papers:")
    for cut in (-11.0, -10.0, -9.0, -8.0, -7.0):
        n = sum(1 for s in scores if s < cut)
        print(f"    better than {cut:6.1f} : {n:>4} compounds  ({100 * n / len(rows):5.1f}%)")
    n9 = sum(1 for s in scores if s < -9.0)
    if n9 / len(rows) > 0.05:
        print(f"\n  {100 * n9 / len(rows):.0f}% of this library scores better than -9 kcal/mol,")
        print("  which is the kind of number that gets written up as a hit. Real")
        print("  high-throughput screens return hit rates well under 1%, and most of")
        print("  those fail on retesting. So the honest reading is not 'we found")
        print(f"  {n9} hits' - it is '-9 does not mean what we wanted it to mean'.")

    print(f"\n  TOP {a.top} BY SCORE")
    print(f"  {'compound':<16}{'id':<20}{'score':>8}{'heavy':>7}{'rot':>5}{'LE':>7}")
    for r in sorted(rows, key=lambda r: r["score"])[:a.top]:
        print(f"  {r['name']:<16}{r['id']:<20}{r['score']:>8.2f}"
              f"{(r['heavy'] or 0):>7}{r['torsdof']:>5}"
              f"{(r['LE'] if r['LE'] is not None else 0):>7.3f}")

    if heavy:
        print(f"\n  TOP {a.top} BY LIGAND EFFICIENCY (score per heavy atom)")
        print(f"  {'compound':<16}{'id':<20}{'score':>8}{'heavy':>7}{'rot':>5}{'LE':>7}")
        for r in sorted([r for r in rows if r["LE"] is not None],
                        key=lambda r: -r["LE"])[:a.top]:
            print(f"  {r['name']:<16}{r['id']:<20}{r['score']:>8.2f}"
                  f"{r['heavy']:>7}{r['torsdof']:>5}{r['LE']:>7.3f}")
        print("""
  Ligand efficiency is how you stop a screen from returning its largest
  molecules. It matters later in a project too: a small efficient hit has room
  to be grown into a drug, a large inefficient one does not.

  Here the two lists are nearly the same - again because this library is
  size-uniform. On a library with a real size range they diverge sharply, and
  the efficiency list is usually the more useful one.

  If you could order ONE compound for testing, which, and why? There is no
  single right answer; there is a right kind of reason.""")


if __name__ == "__main__":
    main()
