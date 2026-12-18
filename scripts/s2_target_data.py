#!/usr/bin/env python3
"""How much is already known about a target? Ask ChEMBL before you start.

    python3 scripts/s2_target_data.py CHEMBL206

CHEMBL206 is estrogen receptor alpha. Prints how many activity measurements
exist, and which approved drugs act on this target.
"""
import sys

import requests

API = "https://www.ebi.ac.uk/chembl/api/data"


def count(endpoint, **params):
    p = {"limit": 1, "format": "json", **params}
    r = requests.get(f"{API}/{endpoint}", params=p, timeout=90)
    r.raise_for_status()
    return r.json()["page_meta"]["total_count"]


def main(target):
    print(f"target: {target}\n")

    info = requests.get(f"{API}/target/{target}.json", timeout=60).json()
    print("  name      :", info.get("pref_name"))
    print("  type      :", info.get("target_type"))
    print("  organism  :", info.get("organism"))
    for comp in info.get("target_components", []):
        print("  UniProt   :", comp.get("accession"))

    print("\n--- how much measured data exists ---")
    total = count("activity", target_chembl_id=target)
    print(f"  activity measurements of every kind : {total:>8,}")
    for stype in ("IC50", "Ki", "EC50", "Kd"):
        print(f"    of type {stype:<5}                       : "
              f"{count('activity', target_chembl_id=target, standard_type=stype):>8,}")

    print("\n--- approved drugs acting on this target ---")
    mech = requests.get(f"{API}/mechanism.json", timeout=90,
                        params={"target_chembl_id": target, "limit": 100}).json()
    rows = [m for m in mech["mechanisms"] if (m.get("max_phase") or 0) >= 4]
    print(f"  {len(rows)} of {mech['page_meta']['total_count']} recorded mechanisms "
          f"are approved drugs (max_phase 4)\n")
    print(f"  {'ChEMBL id':<16}{'action':<12}mechanism")
    seen = set()
    for m in rows:
        key = m["molecule_chembl_id"]
        if key in seen:
            continue
        seen.add(key)
        print(f"  {key:<16}{str(m.get('action_type')):<12}{m.get('mechanism_of_action')}")

    print("\n  Read this before you plan anything: a target with thousands of")
    print("  measurements and approved drugs already on it gives you data to test")
    print("  yourself against, and leaves you no easy discoveries to make.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "CHEMBL206")
