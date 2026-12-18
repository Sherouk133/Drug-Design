#!/usr/bin/env python3
"""Dock a whole directory of ligands against one receptor.

    python3 scripts/s6_dock_set.py --ligands candidates_pdbqt --out candidates_out
    python3 scripts/s6_dock_set.py --ligands candidates_pdbqt --out candidates_out \
        --vina ./vina --receptor rec.pdbqt --config rec.box.txt --exhaustiveness 8

This replaces the docking.py used in previous years. Two things changed with
AutoDock Vina 1.2:
  * --log was removed. The score now lives in a REMARK line inside the output
    PDBQT, which is why there is a separate script to collect the scores.
  * the box is passed as --config <file>, instead of six numeric arguments.

The output directory is emptied first. Leftover poses from an earlier run
would otherwise be mixed silently into your analysis.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor


def dock_one(args):
    vina, receptor, config, exhaustiveness, seed, cpu, lig, outdir = args
    name = os.path.basename(lig)[:-6]
    out = os.path.join(outdir, name + ".pdbqt")
    cmd = [vina, "--receptor", receptor, "--ligand", lig, "--config", config,
           "--exhaustiveness", str(exhaustiveness), "--seed", str(seed),
           "--cpu", str(cpu), "--out", out, "--verbosity", "0"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    return name, r.returncode, (r.stderr or "").strip().splitlines()[-1:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ligands", required=True, help="directory of .pdbqt ligand files")
    ap.add_argument("--out", required=True, help="directory for the docked poses")
    ap.add_argument("--vina", default="./vina")
    ap.add_argument("--receptor", default="rec.pdbqt")
    ap.add_argument("--config", default="rec.box.txt")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--jobs", type=int, default=2, help="ligands docked at once")
    ap.add_argument("--cpu", type=int, default=1, help="cores per ligand")
    a = ap.parse_args()

    for path in (a.vina, a.receptor, a.config):
        if not os.path.exists(path):
            sys.exit(f"missing: {path}")

    ligands = sorted(glob.glob(os.path.join(a.ligands, "*.pdbqt")))
    if not ligands:
        sys.exit(f"no .pdbqt files in {a.ligands}")

    shutil.rmtree(a.out, ignore_errors=True)
    os.makedirs(a.out, exist_ok=True)

    print(f"receptor      : {a.receptor}")
    print(f"box           : {a.config}")
    print(f"ligand files  : {len(ligands)}")
    print(f"exhaustiveness: {a.exhaustiveness}   seed: {a.seed}   "
          f"{a.jobs} at a time on {a.cpu} core(s) each\n")

    jobs = [(a.vina, a.receptor, a.config, a.exhaustiveness, a.seed, a.cpu, lig, a.out)
            for lig in ligands]
    started = time.time()
    failed = []
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        for i, (name, rc, err) in enumerate(pool.map(dock_one, jobs), 1):
            if rc != 0:
                failed.append((name, err))
            done = time.time() - started
            print(f"\r  {i}/{len(ligands)}  {done:5.0f}s elapsed   last: {name:<28}",
                  end="", flush=True)
    print(f"\n\ndone in {time.time() - started:.0f} s")

    written = glob.glob(os.path.join(a.out, "*.pdbqt"))
    print(f"poses written: {len(written)} files in {a.out}/")
    if failed:
        print(f"\n{len(failed)} ligands failed:")
        for name, err in failed[:10]:
            print(f"  {name}: {' '.join(err)}")
    print("\nNext: collect the scores with s6_collect_scores.py - Vina 1.2 no longer")
    print("writes a log file, so the scores have to be read out of the pose files.")


if __name__ == "__main__":
    main()
