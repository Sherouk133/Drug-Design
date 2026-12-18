#!/usr/bin/env python3
"""Find every experimental structure of a protein and rank them for docking.

    python3 scripts/s3_find_structures.py P03372
    python3 scripts/s3_find_structures.py P03372 --min-length 200
    python3 scripts/s3_find_structures.py P03372 --min-length 200 --max-resolution 2.0

P03372 is the UniProt accession of human estrogen receptor alpha.

The search runs on polymer ENTITIES rather than on entries, so that the length
filter applies to your protein and not to whatever else was crystallised with
it. Run it once with the default and once with --min-length 200, and compare.
"""
import argparse

import requests

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
ENTITY = "https://data.rcsb.org/rest/v1/core/polymer_entity/{}/{}"
ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{}"

REFSEQ = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers"


def term(attribute, operator, value):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attribute, "operator": operator, "value": value}}


def search_entities(accession, max_res, min_len, rows):
    nodes = [
        term(f"{REFSEQ}.database_accession", "exact_match", accession),
        term(f"{REFSEQ}.database_name", "exact_match", "UniProt"),
        term("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
        term("rcsb_entry_info.resolution_combined", "less_or_equal", max_res),
        term("rcsb_entry_info.nonpolymer_entity_count", "greater", 0),
    ]
    if min_len:
        nodes.append(term("entity_poly.rcsb_sample_sequence_length", "greater", min_len))

    query = {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
        "return_type": "polymer_entity",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined",
                      "direction": "asc"}],
            "results_content_type": ["experimental"],
        },
    }
    r = requests.post(SEARCH, json=query, timeout=90)
    r.raise_for_status()
    data = r.json()
    return data["total_count"], [h["identifier"] for h in data["result_set"]]


def describe(entity_id):
    pdb_id, ent = entity_id.split("_")
    ent_data = requests.get(ENTITY.format(pdb_id, ent), timeout=60).json()
    entry = requests.get(ENTRY.format(pdb_id), timeout=60).json()

    info = entry.get("rcsb_entry_info", {})
    ref = (entry.get("refine") or [{}])[0]
    geom = (entry.get("pdbx_vrpt_summary_geometry") or [{}])[0]
    poly = ent_data.get("entity_poly", {})

    return {
        "id": pdb_id,
        "res": (info.get("resolution_combined") or [None])[0],
        "rfree": ref.get("ls_R_factor_R_free"),
        "clash": geom.get("clashscore"),
        "length": poly.get("rcsb_sample_sequence_length"),
        "copies": len((poly.get("pdbx_strand_id") or "").split(",")),
        "ligands": info.get("nonpolymer_entity_count"),
        "biggest_lig": info.get("nonpolymer_molecular_weight_maximum"),
        "title": entry["struct"]["title"][:44],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("accession", nargs="?", default="P03372")
    ap.add_argument("--max-resolution", type=float, default=2.5)
    ap.add_argument("--min-length", type=int, default=0,
                    help="shortest acceptable chain of YOUR protein, in residues")
    ap.add_argument("--show", type=int, default=12)
    a = ap.parse_args()

    total, ids = search_entities(a.accession, a.max_resolution, a.min_length, a.show)
    print(f"UniProt {a.accession}")
    print(f"  X-ray, resolution <= {a.max_resolution} A, at least one ligand"
          + (f", chain longer than {a.min_length} residues" if a.min_length else ""))
    print(f"  matches: {total}   showing the {len(ids)} at the best resolution\n")

    print(f"  {'PDB':<6}{'res':>6}{'Rfree':>7}{'clash':>7}{'length':>7}{'copies':>7}"
          f"{'ligands':>8}{'lig kDa':>8}  title")
    for entity_id in ids:
        try:
            d = describe(entity_id)
        except Exception as err:
            print(f"  {entity_id:<6} could not be read: {type(err).__name__}")
            continue
        print(f"  {d['id']:<6}{_f(d['res'], 2):>6}{_f(d['rfree'], 3):>7}{_f(d['clash'], 1):>7}"
              f"{_i(d['length']):>7}{_i(d['copies']):>7}{_i(d['ligands']):>8}"
              f"{_f(d['biggest_lig'], 2):>8}  {d['title']}")

    print("""
  How to read this table:
    res      lower is better; past 2.5 A side-chain positions get shaky
    Rfree    how well the model explains data it was not fitted to; want <= 0.25
    clash    atoms overlapping where they should not; want under 5
    length   HOW MUCH OF YOUR PROTEIN IS IN THIS ENTRY. A few hundred residues is
             a domain you can dock into. A few dozen is a short peptide of your
             protein crystallised with something else entirely - which is really
             another protein's structure that happens to mention yours
    copies   how many chains of it; more than one means you must choose one
    lig kDa  mass of the largest non-protein molecule. Roughly 0.2-0.6 kDa is a
             drug-like ligand. Below about 0.1 is an ion or a buffer component,
             which gives you nothing to validate a docking setup against

  Run this twice: once as it stands, then with --min-length 200. If the two
  tables differ, work out what the first one was really showing you before you
  choose a structure from it.

  And the rule worth more than the whole table: the best structure is not the
  one with the best resolution. It is the one that is good enough AND has a
  drug-like ligand bound in the site you care about, so that you can prove your
  docking reproduces a pose somebody has already measured.""")


def _f(v, n):
    return "n/a" if v is None else f"{v:.{n}f}"


def _i(v):
    return "n/a" if v is None else str(v)


if __name__ == "__main__":
    main()
