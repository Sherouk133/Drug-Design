#!/usr/bin/env python3
"""Choose the compounds to dock, as a controlled experiment rather than a list.

    python3 scripts/s3_select_candidates.py compounds_filtered.csv

Picks the most potent compounds, then for each one finds a WEAK compound of
almost the same size, so that the two groups differ in chemistry and not in
bulk. Docking is biased towards big molecules; matching on size by hand is the
only way to find out whether a score is seeing anything else.

Writes:
    candidates.csv   the chosen compounds, labelled strong or weak
    candidates.smi   the same compounds as SMILES, ready for stop 6
"""
import argparse
import csv
import statistics


def load(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        r["ic50_nM"] = float(r["ic50_nM"])
        r["mw"] = float(r["mw"])
        r["logp"] = float(r["logp"])
        r["heavy"] = int(r["heavy"])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("filtered", nargs="?", default="compounds_filtered.csv")
    ap.add_argument("--n", type=int, default=12, help="compounds per group")
    ap.add_argument("--strong-nM", type=float, default=10.0)
    ap.add_argument("--weak-nM", type=float, default=10000.0)
    a = ap.parse_args()

    rows = load(a.filtered)
    strong_pool = [r for r in rows if r["ic50_nM"] <= a.strong_nM]
    weak_pool = [r for r in rows if r["ic50_nM"] >= a.weak_nM]

    print(f"{len(rows)} compounds available")
    print(f"  bind at <= {a.strong_nM:g} nM  : {len(strong_pool)}")
    print(f"  bind at >= {a.weak_nM:g} nM : {len(weak_pool)}")
    if len(strong_pool) < a.n or len(weak_pool) < a.n:
        raise SystemExit("not enough compounds in one of the groups")

    # Sort with the id as a tie-break so that everyone in the room gets the same
    # selection, whatever order the rows happened to arrive in.
    strong = sorted(strong_pool, key=lambda r: (r["ic50_nM"], r["chembl_id"]))[:a.n]

    used, weak = set(), []
    for s in strong:
        cands = sorted(
            (w for w in weak_pool if w["chembl_id"] not in used),
            key=lambda w: (abs(w["mw"] - s["mw"]) + 2 * abs(w["heavy"] - s["heavy"]),
                           w["chembl_id"]))
        if cands:
            weak.append(cands[0])
            used.add(cands[0]["chembl_id"])

    print(f"\n{'group':<8}{'n':>4}{'mean MW':>10}{'mean heavy':>12}{'mean logP':>11}")
    for name, grp in (("strong", strong), ("weak", weak)):
        print(f"{name:<8}{len(grp):>4}{statistics.mean(r['mw'] for r in grp):>10.1f}"
              f"{statistics.mean(r['heavy'] for r in grp):>12.1f}"
              f"{statistics.mean(r['logp'] for r in grp):>11.2f}")

    dmw = abs(statistics.mean(r["mw"] for r in strong)
              - statistics.mean(r["mw"] for r in weak))
    dhv = abs(statistics.mean(r["heavy"] for r in strong)
              - statistics.mean(r["heavy"] for r in weak))
    print(f"\ndifference between the groups: {dmw:.1f} Da and {dhv:.1f} heavy atoms")
    print("Size is now controlled. Any difference in score from here is chemistry.")

    rows_out = ([dict(label="strong", **r) for r in strong]
                + [dict(label="weak", **r) for r in weak])
    fields = ["label"] + [k for k in rows[0].keys()]
    with open("candidates.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows_out)

    with open("candidates.smi", "w") as fh:
        for r in rows_out:
            tag = "S" if r["label"] == "strong" else "W"
            fh.write(f"{r['smiles']}\t{tag}_{r['chembl_id']}\n")

    print(f"\nwrote candidates.csv and candidates.smi  ({len(rows_out)} compounds)")

    print(f"\n{'label':<8}{'ChEMBL id':<16}{'IC50 nM':>12}{'MW':>8}{'heavy':>7}")
    for r in rows_out:
        print(f"{r['label']:<8}{r['chembl_id']:<16}{r['ic50_nM']:>12.3f}"
              f"{r['mw']:>8.1f}{r['heavy']:>7}")

    lo = min(r["ic50_nM"] for r in strong)
    hi = max(r["ic50_nM"] for r in weak)
    print(f"""
  Your two groups span {lo:.2f} nM to {hi:,.0f} nM - about {len(str(int(hi / lo))) - 1} orders of
  magnitude of real, measured potency, with the sizes matched by hand.

  At stop 6 you will dock all {len(rows_out)} of these without knowing which is which, and
  then look up the answer. Write your prediction down now: out of the {a.n} best
  scores, how many do you expect to be genuinely potent compounds? Pure chance
  would give {a.n // 2}.""")


if __name__ == "__main__":
    main()
