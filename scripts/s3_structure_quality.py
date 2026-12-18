#!/usr/bin/env python3
"""Judge whether a PDB entry is good enough to dock against.

    python3 scripts/s3_structure_quality.py 5U2D

Pulls the numbers from the PDB's own API - method, resolution, R-work, R-free,
clashscore, Ramachandran and rotamer outliers - and prints a verdict against
the thresholds used in this workshop. Works for any entry, so use it on
whatever structure your own project needs.
"""
import sys

import requests

ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{}"


def verdict(value, good, usable, lower_is_better=True):
    """Return 'good', 'usable', 'poor' or 'unknown' for one number."""
    if value is None:
        return "unknown"
    if lower_is_better:
        return "good" if value <= good else ("usable" if value <= usable else "poor")
    return "good" if value >= good else ("usable" if value >= usable else "poor")


def main(pdb_id):
    pdb_id = pdb_id.upper()
    e = requests.get(ENTRY.format(pdb_id), timeout=60).json()
    if "rcsb_id" not in e:
        raise SystemExit(f"{pdb_id}: no such entry")

    methods = [x["method"] for x in e.get("exptl", [])]
    info = e.get("rcsb_entry_info", {})
    ref = (e.get("refine") or [{}])[0]
    geom = (e.get("pdbx_vrpt_summary_geometry") or [{}])[0]

    res_list = info.get("resolution_combined")
    res = res_list[0] if res_list else ref.get("ls_d_res_high")
    rwork = ref.get("ls_R_factor_R_work")
    rfree = ref.get("ls_R_factor_R_free")
    clash = geom.get("clashscore")
    rama = geom.get("percent_ramachandran_outliers")
    rota = geom.get("percent_rotamer_outliers")

    print("=" * 72)
    print(f"{pdb_id}: {e['struct']['title']}")
    print("=" * 72)
    print(f"  method                 : {', '.join(methods)}")
    print(f"  deposited              : {e['rcsb_accession_info'].get('initial_release_date','')[:10]}")
    print(f"  protein chains         : {info.get('deposited_polymer_entity_instance_count')}")
    print(f"  distinct ligands       : {info.get('nonpolymer_entity_count')}")
    print(f"  residues not modelled  : {info.get('deposited_unmodeled_polymer_monomer_count')}"
          f" of {info.get('deposited_polymer_monomer_count')}")

    print("\n  --- the four numbers that decide whether you can dock into it ---")
    rows = [
        ("resolution (A)", res, verdict(res, 2.0, 2.5),
         "<=2.0 good, <=2.5 usable, >3.0 side chains are guesswork"),
        ("R-free", rfree, verdict(rfree, 0.25, 0.30),
         "<=0.25 good, >0.30 the model does not explain the data"),
        ("R-free minus R-work", None if None in (rwork, rfree) else round(rfree - rwork, 3),
         verdict(None if None in (rwork, rfree) else rfree - rwork, 0.05, 0.07),
         "<=0.05 good, a large gap suggests over-fitting"),
        ("clashscore", clash, verdict(clash, 5, 15),
         "<=5 good, >15 atoms are overlapping where they should not"),
    ]
    print(f"  {'quantity':<22}{'value':>9}  {'verdict':<9}what to want")
    for name, val, verd, note in rows:
        shown = "n/a" if val is None else f"{val}"
        print(f"  {name:<22}{shown:>9}  {verd:<9}{note}")

    print("\n  --- geometry, i.e. is the model physically sensible ---")
    print(f"  Ramachandran outliers  : {rama if rama is not None else 'n/a'} %   "
          f"(want 0; above 0.5% is a warning)")
    print(f"  rotamer outliers       : {rota if rota is not None else 'n/a'} %   "
          f"(want below 2%)")
    print(f"  mean B-factor          : {ref.get('B_iso_mean', 'n/a')}   "
          f"(higher means less certain atom positions)")

    bad = [n for n, v, verd, _ in rows if verd == "poor"]
    unknown = [n for n, v, verd, _ in rows if verd == "unknown"]
    print("\n  --- verdict ---")
    if bad:
        print(f"  DO NOT dock into this without a reason: {', '.join(bad)} is poor.")
    else:
        print("  No number here disqualifies this entry.")
    if unknown:
        print(f"  Missing from the deposition: {', '.join(unknown)}.")
        print("  NOT FINDING A NUMBER IS NOT THE SAME AS THE NUMBER BEING FINE.")
        print(f"  Open https://www.rcsb.org/structure/{pdb_id} and read the validation slider.")
    print("\n  Still to check by eye, because no number covers them:")
    print("    - is there a ligand bound in the site you care about?")
    print("    - are the residues lining that site actually modelled?")
    print("    - is the construct the real protein, or a mutant or a fusion?")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "5U2D")
