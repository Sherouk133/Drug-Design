#!/usr/bin/env python3
"""Apply drug-likeness filters, and count what they throw away.

    python3 scripts/s3_filter_compounds.py compounds_curated.csv

Writes compounds_filtered.csv, and prints the cost of each filter in compounds
you can name - including the potent ones you just discarded.

Three filters, and what each is actually for:

  Lipinski's rule of five   MW<=500, logP<=5, HBD<=5, HBA<=10, allow one miss.
                            A rule about ORAL ABSORPTION, not about binding.
  Veber                     rotatable bonds <=10 and TPSA <=140 A^2.
                            Also about oral bioavailability.
  PAINS                     substructures that show up as hits in assay after
                            assay for reasons that have nothing to do with
                            binding. A warning, not a verdict.
"""
import argparse
import csv


def load(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for k in ("ic50_nM", "mw", "logp", "tpsa"):
            r[k] = float(r[k])
        for k in ("hbd", "hba", "rotb", "heavy", "lipinski_viol"):
            r[k] = int(r[k])
        for k in ("pains", "veber_ok"):
            r[k] = str(r[k]).lower() in ("true", "1", "yes")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("curated", nargs="?", default="compounds_curated.csv")
    ap.add_argument("--out", default="compounds_filtered.csv")
    ap.add_argument("--keep-pains", action="store_true",
                    help="flag PAINS compounds but do not remove them")
    a = ap.parse_args()

    rows = load(a.curated)
    print(f"{len(rows)} molecules in\n")

    fails_lipinski = [r for r in rows if r["lipinski_viol"] > 1]
    fails_veber = [r for r in rows if not r["veber_ok"]]
    hits_pains = [r for r in rows if r["pains"]]

    print("what each filter would remove, on its own:")
    print(f"  Lipinski (more than one violation) : {len(fails_lipinski):>5}"
          f"  ({100*len(fails_lipinski)/len(rows):4.1f}%)")
    print(f"  Veber                              : {len(fails_veber):>5}"
          f"  ({100*len(fails_veber)/len(rows):4.1f}%)")
    print(f"  PAINS substructure                 : {len(hits_pains):>5}"
          f"  ({100*len(hits_pains)/len(rows):4.1f}%)")

    def keep(r):
        if r["lipinski_viol"] > 1 or not r["veber_ok"]:
            return False
        if r["pains"] and not a.keep_pains:
            return False
        return True

    clean = [r for r in rows if keep(r)]
    dropped = [r for r in rows if not keep(r)]

    print(f"\nall three together: {len(clean)} kept, {len(dropped)} removed "
          f"({100*len(dropped)/len(rows):.0f}% of the set)")

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(clean)
    print(f"wrote {a.out}")

    # ---- the part that matters --------------------------------------------
    print("\n" + "=" * 72)
    print("NOW COUNT THE COST")
    print("=" * 72)
    print("Every molecule in this file was synthesised by somebody and measured")
    print("against our actual target. These are not random catalogue compounds.\n")

    potent_dropped = sorted([r for r in dropped if r["ic50_nM"] <= 10],
                            key=lambda r: r["ic50_nM"])
    print(f"compounds we just discarded that bind at 10 nM or better: "
          f"{len(potent_dropped)}\n")
    print(f"  {'ChEMBL id':<16}{'IC50 nM':>9}{'MW':>8}{'logP':>7}  thrown out because")
    for r in potent_dropped[:12]:
        why = []
        if r["pains"] and not a.keep_pains:
            why.append("PAINS")
        if r["lipinski_viol"] > 1:
            why.append(f"Lipinski x{r['lipinski_viol']}")
        if not r["veber_ok"]:
            why.append("Veber")
        print(f"  {r['chembl_id']:<16}{r['ic50_nM']:>9.3f}{r['mw']:>8.1f}{r['logp']:>7.2f}"
              f"  {', '.join(why)}")
    if len(potent_dropped) > 12:
        print(f"  ... and {len(potent_dropped) - 12} more")

    kept_potent = len([r for r in clean if r["ic50_nM"] <= 10])
    all_potent = len([r for r in rows if r["ic50_nM"] <= 10])
    if all_potent:
        print(f"\n  potent compounds (<=10 nM) in the set : {all_potent}")
        print(f"  still there after filtering            : {kept_potent}"
              f"  ({100*kept_potent/all_potent:.0f}%)")

    print("""
  That is the price of filtering, in compounds you can count. It does not mean
  the filters are wrong. It means a filter is a statement of what you are
  willing to lose, and you should know the size of the loss before you pay it.

  Before you move on, finish this sentence in writing:

      "I filtered on ______ because I am looking for ______,
       and I accept that this discards ______."

  If you cannot finish it, you do not yet know why you are filtering.""")


if __name__ == "__main__":
    main()
