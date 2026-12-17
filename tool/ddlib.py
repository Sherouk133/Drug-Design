#!/usr/bin/env python3
"""The machinery behind ./drugdesign.

Workshop participants never open this file. They run the commands from the
shell and read the output, which is where all the teaching is. Everything here
is organised so that each command prints three things in order: what it is
about to do, the result, and what to look at in the result.
"""

import argparse
import csv
import glob
import io
import json
import math
import os
import re
import shutil
import statistics as st
import subprocess
import sys
import time
import urllib.request
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, "work")
DATA = os.path.join(os.path.dirname(HERE), "data")
REPO = "https://raw.githubusercontent.com/Sherouk133/Drug-Design/main/data"
VINA = os.path.join(WORK, "vina")
VINA_URL = ("https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/"
            "v1.2.7/vina_1.2.7_linux_x86_64")

W = 78


# --------------------------------------------------------------------------
# Printing. Every command uses the same three-part shape, so that by the second
# command people already know where to look.
# --------------------------------------------------------------------------

def rule(ch="-"):
    print(ch * W)


def step(title, doing, because):
    print()
    rule("=")
    print(title.upper())
    rule("=")
    print(wrap("What this does: " + doing))
    print()
    print(wrap("Why it matters: " + because))
    rule()
    print()


def look(text):
    print()
    rule()
    print(wrap("What to look at: " + text))
    rule()


def term(word, meaning):
    body = wrap("%s - %s" % (word, meaning), W - 4).splitlines()
    print("  " + body[0])
    for line in body[1:]:
        print("    " + line)


def wrap(text, width=W):
    out, line = [], ""
    for word in text.split():
        if len(line) + len(word) + 1 > width:
            out.append(line)
            line = word
        else:
            line = (line + " " + word).strip()
    out.append(line)
    return "\n".join(out)


def die(msg, fix=None):
    print()
    print("STOPPED: " + msg)
    if fix:
        print()
        print(wrap("To fix it: " + fix))
    sys.exit(1)


# --------------------------------------------------------------------------
# Files and network
# --------------------------------------------------------------------------

def workdir():
    os.makedirs(WORK, exist_ok=True)
    return WORK


def wpath(*parts):
    return os.path.join(workdir(), *parts)


def fetch(url, timeout=60, tries=3):
    """Fetch a URL, retrying a little. Public servers drop requests when a
    whole room asks at once, and a second attempt almost always gets through."""
    last = None
    for n in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "*/*"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as err:          # noqa: BLE001 - any failure, we retry
            last = err
            if n + 1 < tries:
                time.sleep(2 * (n + 1))
    raise RuntimeError("%s did not answer after %d tries (%s)" % (url, tries, last))


def fetch_or_stored(url, name):
    """Live source first, then the copy kept with the course materials. No lab
    should fail because someone else's server is having a bad day."""
    local = os.path.join(DATA, name)
    try:
        return fetch(url)
    except Exception:                      # noqa: BLE001
        if os.path.exists(local):
            print("  (%s unreachable - using the stored copy)" % url.split("/")[2])
            return open(local, encoding="utf-8").read()
        print("  (%s unreachable - using the stored copy from the repository)"
              % url.split("/")[2])
        return fetch("%s/%s" % (REPO, name))


def stored(name):
    """Read one of the pre-computed data files, from disk or the repository."""
    local = os.path.join(DATA, name)
    if os.path.exists(local):
        return open(local, encoding="utf-8").read()
    return fetch("%s/%s" % (REPO, name))


def need(path, made_by):
    if not os.path.exists(path):
        die("%s is not there yet." % os.path.basename(path),
            "run  ./drugdesign %s  first." % made_by)
    return path


def run(cmd, quiet=False):
    """Run a command and show it, so people can see what the tool is doing."""
    if not quiet:
        print("$ " + " ".join(os.path.basename(c) if c == VINA else c for c in cmd))
    p = subprocess.run(cmd, capture_output=True, text=True, cwd=workdir())
    if not quiet:
        out = (p.stdout + p.stderr).strip()
        if out:
            print(out)
    return p


def install_vina(verbose=True):
    """Vina is one static binary. `pip install vina` compiles against Boost and
    fails on most machines, so we take the released binary and then check it
    really runs: a truncated download would otherwise fail much later, in the
    middle of a docking run, with a baffling message."""
    workdir()
    if os.path.exists(VINA):
        p = subprocess.run([VINA, "--version"], capture_output=True, text=True)
        if "1.2.7" in p.stdout:
            return p.stdout.strip().splitlines()[0]
    for _ in range(3):
        try:
            urllib.request.urlretrieve(VINA_URL, VINA)
            with open(VINA, "rb") as fh:
                magic = fh.read(4)
            if magic == b"\x7fELF" and os.path.getsize(VINA) > 1_000_000:
                os.chmod(VINA, 0o755)
                p = subprocess.run([VINA, "--version"], capture_output=True, text=True)
                if "1.2.7" in p.stdout:
                    return p.stdout.strip().splitlines()[0]
        except Exception:                  # noqa: BLE001
            pass
        time.sleep(3)
    die("AutoDock Vina did not install.",
        "check that the machine can reach github.com, then run "
        "./drugdesign setup again.")


def pdb_lines(text, kind, chain=None, resname=None):
    out = []
    for line in text.splitlines(True):
        if not line.startswith(kind):
            continue
        if chain and line[21] != chain:
            continue
        if resname and line[17:20].strip() != resname:
            continue
        out.append(line)
    return out


def coords(lines):
    import numpy as np
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])


def get_pdb(pdb_id):
    path = wpath("%s.pdb" % pdb_id.upper())
    if not os.path.exists(path):
        text = fetch_or_stored("https://files.rcsb.org/download/%s.pdb" % pdb_id.upper(),
                               "%s.pdb" % pdb_id.upper())
        open(path, "w", encoding="utf-8").write(text)
    return open(path, encoding="utf-8").read()



# --------------------------------------------------------------------------
# Installing what the labs need. Nobody should have to type a pip command.
# --------------------------------------------------------------------------

# scipy is not a declared dependency of Meeko, but mk_prepare_receptor.py
# imports it, so leaving it out breaks the very first preparation.
PACKAGES = ["meeko==0.8.*", "molscrub==0.3.*", "rdkit", "gemmi", "numpy",
            "scipy", "py3Dmol"]

TOOLS = [("mk_prepare_receptor.py", "turns a protein into the format Vina reads"),
         ("mk_prepare_ligand.py", "does the same for a small molecule"),
         ("mk_export.py", "reads docked poses back out"),
         ("scrub.py", "adds hydrogens at the right pH and builds a 3D shape")]

MODULES = [("rdkit", "chemistry toolkit"),
           ("gemmi", "needed by Meeko"),
           ("scipy", "also needed by Meeko"),
           ("numpy", "arithmetic"),
           ("py3Dmol", "the 3D views in the notebooks")]


def have_module(name):
    import importlib.util
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError):
        return False


def what_is_missing():
    import importlib
    importlib.invalidate_caches()
    missing = [t for t, _ in TOOLS if not shutil.which(t)]
    missing += [m for m, _ in MODULES if not have_module(m)]
    return missing


def pip_install(verbose=True):
    """Install the Python side of the toolchain into whichever interpreter is
    running this script, so it cannot land somewhere the script cannot see."""
    cmd = [sys.executable, "-m", "pip", "install", "--quiet", "--disable-pip-version-check"]
    p = subprocess.run(cmd + PACKAGES, capture_output=True, text=True)
    if p.returncode != 0 and "externally-managed-environment" in (p.stdout + p.stderr):
        # Some systems refuse to install into the system Python unless told
        # plainly that this is deliberate.
        if verbose:
            print("  (this Python guards its own packages; installing for this user only)")
        p = subprocess.run(cmd + ["--user", "--break-system-packages"] + PACKAGES,
                           capture_output=True, text=True)
    if p.returncode != 0 and verbose:
        tail = (p.stderr or p.stdout).strip().splitlines()[-4:]
        for line in tail:
            print("  " + line[:W - 2])
    # A --user install puts the commands somewhere that may not be on PATH yet.
    import site
    for base in {site.getuserbase(), sys.prefix}:
        bindir = os.path.join(base, "Scripts" if os.name == "nt" else "bin")
        if os.path.isdir(bindir) and bindir not in os.environ.get("PATH", "").split(os.pathsep):
            os.environ["PATH"] = bindir + os.pathsep + os.environ.get("PATH", "")
    return p.returncode == 0


def ensure_tools(verbose=False):
    """Make sure everything is present, installing it if it is not. Every
    command calls this, so any one of them works on a fresh machine."""
    if not what_is_missing():
        return True
    if verbose:
        print("Installing the chemistry toolkit. This takes about a minute,")
        print("and only happens once.")
        print()
    pip_install(verbose=verbose)
    still = what_is_missing()
    if still:
        die("could not install: " + ", ".join(still),
            "the machine may have no network, or no room left on disk. Try "
            "again, and if it keeps failing run this by hand and read what it "
            'says:  pip install "meeko==0.8.*" "molscrub==0.3.*" rdkit gemmi numpy')
    return True


# --------------------------------------------------------------------------
# setup
# --------------------------------------------------------------------------

def cmd_setup(args):
    step("Setup",
         "installs everything the labs need and then checks that it all works.",
         "it is better to find out now, in a minute, than in the middle of a "
         "docking run. You will not be asked to install anything again.")

    if what_is_missing():
        print("Installing the chemistry toolkit. About a minute, once only.")
        print()
        pip_install()

    print("AutoDock Vina")
    print("  " + install_vina())
    print()

    import importlib
    importlib.invalidate_caches()
    missing = []
    for tool, what in TOOLS:
        found = bool(shutil.which(tool))
        print("  %-26s %-4s %s" % (tool, "ok" if found else "----", what))
        if not found:
            missing.append(tool)
    print()
    for mod, what in MODULES:
        found = have_module(mod)
        print("  %-26s %-4s %s" % (mod, "ok" if found else "----", what))
        if not found:
            missing.append(mod)

    if missing:
        print()
        print("Trying the install once more for: " + ", ".join(missing))
        pip_install()
        missing = what_is_missing()
    if missing:
        die("these would not install: " + ", ".join(missing),
            "check that the machine has a network connection, then run "
            "./drugdesign setup again. If it keeps failing, run this and read "
            'what it says:  pip install "meeko==0.8.*" "molscrub==0.3.*" '
            "rdkit gemmi numpy")

    look("every line should say ok. Nothing else in the labs will ask you to "
         "install anything. If you are running this outside the notebook, run "
         "it from the tool/ folder of the course repository, so that the "
         "commands can find the data files beside them.")


# --------------------------------------------------------------------------
# target
# --------------------------------------------------------------------------

def verdict(value, good, fair, higher_is_better=False):
    if value is None:
        return "no value deposited"
    if higher_is_better:
        return "good" if value >= good else ("acceptable" if value >= fair else "poor")
    return "good" if value <= good else ("acceptable" if value <= fair else "poor")


def cmd_target(args):
    step("Checking the target structure",
         "reads the quality numbers that the people who solved this structure "
         "deposited with it, and says whether each one is good enough to dock "
         "against.",
         "a docking result can only be as good as the structure underneath it. "
         "Five minutes here saves you from a week of confident nonsense.")

    print("Some words you will meet in the output:")
    term("X-ray diffraction",
         "the usual way protein structures are measured. Crystals of the "
         "protein are hit with X-rays and the structure is worked back out "
         "from how they scatter.")
    term("resolution",
         "how much detail the measurement resolved, in angstroms (A, "
         "a ten-billionth of a metre). SMALLER IS BETTER.")
    term("R-work and R-free",
         "how well the model agrees with the measurement. 0 would be perfect. "
         "R-free is the honest one: it is measured on data deliberately held "
         "back while the model was being fitted.")
    term("clashscore",
         "how many pairs of atoms are pushed into each other, per thousand "
         "atoms. Lower is better.")
    term("Ramachandran outliers",
         "the percentage of amino acids bent into angles that real proteins "
         "do not adopt. Should be near zero.")
    print()

    e = json.loads(fetch_or_stored(
        "https://data.rcsb.org/rest/v1/core/entry/%s" % args.pdb.upper(),
        "%s_entry.json" % args.pdb.upper()))

    ref = (e.get("refine") or [{}])[0]
    geom = (e.get("pdbx_vrpt_summary_geometry") or [{}])[0]
    res = (e["rcsb_entry_info"].get("resolution_combined") or [None])[0]
    rwork = ref.get("ls_R_factor_R_work")
    rfree = ref.get("ls_R_factor_R_free")

    print(wrap("Entry %s: %s" % (args.pdb.upper(), e["struct"]["title"])))
    print()
    print("  %-22s %-18s %s" % ("measurement", "value", "verdict"))
    rule()
    method = ", ".join(x["method"] for x in e["exptl"]).title()
    print("  %-22s %-18s %s" % ("method", method,
                                "measured, not predicted"
                                if "Ray" in method or "Electron" in method
                                else "CHECK: not an experimental structure"))
    print("  %-22s %-18s %s" % ("resolution", "%.2f A" % res if res else "n/a",
                                verdict(res, 2.5, 3.0)))
    print("  %-22s %-18s %s" % ("R-work", "%.3f" % rwork if rwork else "n/a",
                                verdict(rwork, 0.22, 0.28)))
    print("  %-22s %-18s %s" % ("R-free", "%.3f" % rfree if rfree else "n/a",
                                verdict(rfree, 0.26, 0.32)))
    if rwork and rfree:
        gap = rfree - rwork
        print("  %-22s %-18s %s" % ("R-free minus R-work", "%.3f" % gap,
                                    verdict(gap, 0.05, 0.07)))
    held = ref.get("ls_percent_reflns_R_free")
    if held:
        print("  %-22s %-18s %s" % ("data held back", "%.2f %%" % held,
                                    "5 to 10 % is normal"))
    print("  %-22s %-18s %s" % ("clashscore", geom.get("clashscore"),
                                verdict(geom.get("clashscore"), 5, 15)))
    print("  %-22s %-18s %s" % ("Ramachandran outliers",
                                "%s %%" % geom.get("percent_ramachandran_outliers"),
                                verdict(geom.get("percent_ramachandran_outliers"), 0.2, 0.5)))
    print("  %-22s %-18s %s" % ("rotamer outliers",
                                "%s %%" % geom.get("percent_rotamer_outliers"),
                                verdict(geom.get("percent_rotamer_outliers"), 1.0, 3.0)))

    look("the gap between R-free and R-work. A small gap means the model was "
         "not over-fitted to its own data. Try this command on another entry "
         "and you will meet rows that say 'no value deposited' - that means "
         "the depositors did not provide the number, not that it was fine.")


# --------------------------------------------------------------------------
# contents
# --------------------------------------------------------------------------

def cmd_contents(args):
    step("What is actually in the file",
         "lists every protein chain and every non-protein molecule in the "
         "structure file, with the size of each chain.",
         "a structure file is not just the protein. It holds water, ions, "
         "pieces of buffer, often several copies of the protein, and sometimes "
         "a bound drug. You have to decide what to keep, and you cannot decide "
         "without looking.")

    text = get_pdb(args.pdb)
    term("chain", "one continuous protein molecule in the file, labelled with "
                  "a letter. Two chains with the same sequence means two "
                  "copies of the same protein.")
    term("hetero group", "anything in the file that is not protein: the ligand, "
                         "water (HOH), ions, buffer.")
    term("residue", "one amino acid in the chain.")
    print()

    seqs = defaultdict(list)
    for line in text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            seqs[line[21]].append(line[17:20].strip())
    het = Counter(l[17:20].strip() for l in text.splitlines() if l.startswith("HETATM"))

    print("Protein chains")
    for ch in sorted(seqs):
        print("  chain %s   %4d residues" % (ch, len(seqs[ch])))
    print()
    print("Everything else in the file")
    for name, count in het.most_common():
        label = {"HOH": "water molecules"}.get(name, "atoms")
        print("  %-6s %5d %s" % (name, count, label))

    look("whether there is more than one copy of the protein, and whether "
         "there is a bound ligand. A bound ligand is the single most useful "
         "thing a structure can have, because it tells you where the pocket "
         "is and gives you something to test your setup against.")


# --------------------------------------------------------------------------
# pocket
# --------------------------------------------------------------------------

def cmd_pocket(args):
    import numpy as np
    step("Finding the binding site",
         "splits out one protein chain and the bound ligand, lists every amino "
         "acid that touches the ligand, and works out the search box Vina "
         "will use.",
         "docking searches a box you define. Put the box in the wrong place "
         "and every number that follows is meaningless, however good the "
         "software is.")

    term("binding site, or pocket",
         "the dent in the protein surface where a drug sits.")
    term("search box",
         "the region of space Vina is allowed to search. Given as a centre "
         "and a size in angstroms.")
    term("padding",
         "how much room to leave around the ligand when sizing the box. Too "
         "tight and the molecule cannot turn around; too loose and the search "
         "wastes its time.")
    print()

    text = get_pdb(args.pdb)
    rec = pdb_lines(text, "ATOM", chain=args.chain)
    lig = pdb_lines(text, "HETATM", chain=args.chain, resname=args.ligand)
    if not rec:
        die("no protein found in chain %s." % args.chain,
            "run ./drugdesign contents --pdb %s to see which chains exist."
            % args.pdb)
    if not lig:
        die("ligand %s not found in chain %s." % (args.ligand, args.chain),
            "run ./drugdesign contents --pdb %s to see which hetero groups "
            "the file holds." % args.pdb)

    open(wpath("receptor_raw.pdb"), "w").writelines(rec)
    open(wpath("ligand_xtal.pdb"), "w").writelines(lig)
    print("Kept chain %s: %d protein atoms, written to work/receptor_raw.pdb"
          % (args.chain, len(rec)))
    print("Kept ligand %s: %d atoms, written to work/ligand_xtal.pdb"
          % (args.ligand, len(lig)))
    print("Water and the other chains were left out.")
    print()

    rec_xyz, lig_xyz = coords(rec), coords(lig)
    dist = np.linalg.norm(rec_xyz[:, None, :] - lig_xyz[None, :, :], axis=2).min(axis=1)
    pocket = sorted({(int(rec[i][22:26]), rec[i][17:20].strip())
                     for i in np.where(dist < args.cutoff)[0]})

    greasy = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO"}
    n_greasy = sum(1 for _, r in pocket if r in greasy)

    print("%d amino acids come within %.1f A of the ligand:"
          % (len(pocket), args.cutoff))
    print()
    line = "  "
    for num, name in pocket:
        piece = "%s%d " % (name.title(), num)
        if len(line) + len(piece) > W:
            print(line)
            line = "  "
        line += piece
    print(line)
    print()
    print("%d of those %d have water-repelling (greasy) side chains."
          % (n_greasy, len(pocket)))
    print(wrap("A pocket lined mostly with greasy amino acids holds its ligand "
               "by shape and by the way oil and water refuse to mix, not by "
               "hydrogen bonds. That tells you what kind of molecule will fit."))
    print()

    # The midpoint of the ligand's bounding box, which is how the preparation
    # tool sizes the box too, so the two commands agree.
    lig_centre = (lig_xyz.max(axis=0) + lig_xyz.min(axis=0)) / 2
    size = lig_xyz.max(axis=0) - lig_xyz.min(axis=0) + 2 * args.padding
    print("Search box, from the bound ligand:")
    print("  centre  %8.3f %8.3f %8.3f" % tuple(lig_centre))
    print("  size    %8.1f %8.1f %8.1f   (with %.0f A of padding)"
          % (size[0], size[1], size[2], args.padding))
    print()

    def centre_of(resnums):
        sel = [i for i, l in enumerate(rec) if int(l[22:26]) in resnums]
        return rec_xyz[sel].mean(axis=0)

    print(wrap("On your own target there will usually be no bound ligand to "
               "measure from, so here is the same box worked out from the "
               "amino acids alone - once from all of them, and once from a "
               "plausible hand-picked handful."))
    print()
    print("  %-26s %7s %7s %7s   %s" % ("box centre from", "x", "y", "z", "error"))
    rule()
    for label, resnums in [("all %d lining residues" % len(pocket),
                            [n for n, _ in pocket]),
                           ("a hand-picked 8", [346, 353, 387, 394, 404, 421, 425, 524])]:
        c = centre_of(resnums)
        print("  %-26s %7.2f %7.2f %7.2f   %.2f A out"
              % (label, c[0], c[1], c[2], float(np.linalg.norm(c - lig_centre))))
    print("  %-26s %7.2f %7.2f %7.2f   %s"
          % ("the ligand itself", lig_centre[0], lig_centre[1], lig_centre[2], "-"))
    print()
    print(wrap("Glycine has no side chain at all and cysteine is a borderline "
               "case, which is why they are not counted among the greasy ones "
               "above."))

    json.dump({"pdb": args.pdb.upper(), "chain": args.chain, "ligand": args.ligand,
               "pocket": [n for n, _ in pocket]}, open(wpath("state.json"), "w"))

    look("the error column. Using every amino acid you can justify gets you "
         "close. Picking a few by eye does not. Since you will have no ligand "
         "to check against on a real target, list every residue you can "
         "defend and pad the box generously: a centre that is 4 A out "
         "survives a 20 A box and does not survive a 12 A one.")


# --------------------------------------------------------------------------
# prepare
# --------------------------------------------------------------------------

def cmd_prepare(args):
    step("Preparing the protein for docking",
         "converts the protein into the file format Vina reads, and writes out "
         "the search box.",
         "Vina needs more than coordinates. It needs to know each atom's type "
         "and electrical charge, which the structure file does not carry. One "
         "command adds both.")

    term("PDBQT",
         "the format Vina reads: coordinates, plus an atom type and a partial "
         "charge for every atom.")
    term("alternate location",
         "where the measurement showed an amino acid sitting in two positions "
         "at once, both were recorded. Someone has to choose.")
    term("template matching",
         "the preparation tool checks each amino acid against a reference. "
         "A mismatch usually means atoms are missing, because that part of the "
         "protein was too floppy to be measured.")
    print()

    need(wpath("receptor_raw.pdb"), "pocket")
    need(wpath("ligand_xtal.pdb"), "pocket")

    cmd = ["mk_prepare_receptor.py", "--read_pdb", "receptor_raw.pdb", "-o", "rec",
           "-p", "-v", "--box_enveloping", "ligand_xtal.pdb",
           "--padding", str(args.padding)]
    if args.fix:
        cmd += ["--delete_bad_res", "--default_altloc", args.altloc]

    if not args.fix:
        print(wrap("Running it plainly first. EXPECT THIS TO FAIL - that is "
                   "the point of this step."))
        print()

    p = run(cmd, quiet=True)
    text = (p.stdout + p.stderr)
    open(wpath("prepare_log.txt"), "w").write(text)
    print("$ " + " ".join(cmd))
    if args.verbose:
        print(text.strip())
    elif p.returncode != 0:
        # The tool prints a long diagnostic for every residue it tried. The part
        # that matters is the summary at the end, so that is what we show.
        summary = p.stderr if "Error:" in p.stderr else text
        start = summary.find("Error:")
        if start >= 0:
            summary = summary[start:]
        cut = summary.find("No template matched")
        print((summary[:cut] if cut > 0 else summary).strip())
        print()
        print("(the full message is in work/prepare_log.txt)")
    else:
        for line in text.splitlines():
            if line.strip().startswith("Wrote"):
                print(line.rstrip())

    if p.returncode != 0 and not args.fix:
        print()
        rule()
        print(wrap("Read the message above. There are two separate complaints, "
                   "and neither is a bug:"))
        print()
        print(wrap("1. Some amino acids were recorded in two positions at "
                   "once. The tool will not pick one for you."))
        print(wrap("2. Some amino acids are missing atoms, so they did not "
                   "match the reference. Those parts of the protein were too "
                   "floppy to measure."))
        print()
        print(wrap("Both are normal in a real structure and both are your "
                   "decision, which is exactly why the tool refuses to guess. "
                   "Tools that quietly guess for you are how bad results get "
                   "made. Now tell it what you want:"))
        print()
        print("    ./drugdesign prepare --fix")
        print()
        print(wrap("--fix means: take the first of the two positions "
                   "everywhere, and drop the amino acids that are missing "
                   "atoms. Then check WHICH ones it dropped against your "
                   "pocket list. If one of them lines the pocket, the right "
                   "answer is to repair the structure, not to delete it."))
        rule()
        return

    if p.returncode != 0:
        gap = re.search(r"No module named '([^']+)'", text)
        if gap:
            die("a piece of the toolkit is missing: %s." % gap.group(1),
                "run  ./drugdesign setup  and then try this again.")
        die("the preparation failed for a reason beyond the usual two.",
            "read the message above. If it names residues, they are ones the "
            "tool could not handle; otherwise the message says what went wrong.")

    dropped = sorted(set(re.findall(r"[A-Z]:(\d+)", text)))
    box = open(wpath("rec.box.txt")).read()
    print()
    print("Wrote work/rec.pdbqt (the protein) and work/rec.box.txt (the box).")
    print()
    print("--- the box file Vina will read ---")
    print(box.strip())

    state = json.load(open(wpath("state.json"))) if os.path.exists(wpath("state.json")) else {}
    pocket = set(state.get("pocket", []))
    if dropped:
        print()
        print("Amino acids dropped because they were missing atoms: "
              + ", ".join(dropped))
        clash = sorted(int(d) for d in dropped if int(d) in pocket)
        if clash:
            print()
            print(wrap("WARNING: %s line the binding site. Do not carry on. "
                       "Repair the structure, or pick a different entry."
                       % ", ".join(str(c) for c in clash)))
        else:
            print(wrap("None of them line the binding site, so this is safe. "
                       "Checking that is not optional."))

    look("the box centre and size. Compare them with the numbers the previous "
         "command printed from the ligand. A long session in a graphical tool "
         "and this one command land in the same place, which tells you the "
         "padding you choose matters more than the route you take.")


# --------------------------------------------------------------------------
# redock
# --------------------------------------------------------------------------

LIGAND_SMILES = {
    "OBH": "c1cc(ccc1C2=C(C3C(CC2O3)S(=O)(=O)OC4C=CCC=C4)c5ccc(cc5)O)O",
}


def cmd_redock(args):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")

    step("Proving the setup works",
         "takes the drug that was already in the crystal, throws away its "
         "known position, and asks Vina to find it again from scratch. Then it "
         "measures how far off the answer is.",
         "this is the single most important step in the whole workshop. If the "
         "software cannot reproduce an answer you already know, nothing it "
         "tells you about an unknown compound is worth reading.")

    term("redocking", "docking a molecule whose real position you already know, "
                      "as a test of the setup.")
    term("RMSD", "root-mean-square deviation: the average distance between each "
                 "atom in the predicted position and the same atom in the "
                 "measured one, in angstroms. Below 2.0 A is the usual pass mark.")
    term("binding score", "Vina's estimate of how tightly the molecule binds, in "
                          "kilocalories per mole. More negative means tighter.")
    term("pose", "one candidate position and orientation of the molecule in the "
                 "pocket. Vina returns several, ranked.")
    print()

    need(wpath("rec.pdbqt"), "prepare --fix")
    need(wpath("rec.box.txt"), "prepare --fix")
    install_vina()

    state = json.load(open(wpath("state.json")))
    code = state.get("ligand", "OBH")
    smiles = args.smiles or LIGAND_SMILES.get(code)
    if not smiles:
        die("no reference structure known for ligand %s." % code,
            "pass it with --smiles '<SMILES string>'. You can copy it from the "
            "ligand's page on the PDB website.")

    print(wrap("First, rebuild the ligand properly. A structure file records "
               "where the atoms are but not which bonds are single or double, "
               "and it leaves out hydrogen atoms entirely. Both matter for "
               "docking, so we take the bonding from a reference description "
               "of the molecule and add the hydrogens back."))
    print()
    ref = Chem.MolFromPDBFile(wpath("ligand_xtal.pdb"), removeHs=False)
    mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smiles), ref)
    mol = Chem.AddHs(mol, addCoords=True)
    Chem.MolToMolFile(mol, wpath("ligand_xtal.sdf"))
    run(["mk_prepare_ligand.py", "-i", "ligand_xtal.sdf", "-o", "ligand_xtal.pdbqt"])
    print("  rotatable bonds in this molecule: %d"
          % rdMolDescriptors.CalcNumRotatableBonds(mol))
    print(wrap("  Each rotatable bond is one more thing the search has to get "
               "right, so a floppy molecule is a harder problem than a rigid one."))
    print()

    t0 = time.time()
    run([VINA, "--receptor", "rec.pdbqt", "--ligand", "ligand_xtal.pdbqt",
         "--config", "rec.box.txt", "--exhaustiveness", str(args.exhaustiveness),
         "--seed", str(args.seed), "--out", "redock.pdbqt"])
    print()
    print("Took %.0f seconds." % (time.time() - t0))

    run(["mk_export.py", "redock.pdbqt", "-s", "redock_poses.sdf"], quiet=True)
    xtal = Chem.MolFromMolFile(wpath("ligand_xtal.sdf"))
    poses = [m for m in Chem.SDMolSupplier(wpath("redock_poses.sdf")) if m]

    print()
    print(wrap("Vina listed nine candidate poses above but saved %d. By "
               "default it only writes out poses within 3 kcal/mol of the best "
               "one, on the grounds that the rest are not worth looking at."
               % len(poses)))
    print()
    print("  %-5s %10s %22s" % ("pose", "score", "RMSD from the real one"))
    rule()
    best_rms = None
    for i, m in enumerate(poses, 1):
        score = json.loads(m.GetProp("meeko"))["free_energy"]
        rms = rdMolAlign.CalcRMS(Chem.RemoveHs(m), Chem.RemoveHs(xtal))
        if i == 1:
            best_rms, best_score = rms, score
        print("  %-5d %10.2f %19.2f A" % (i, score, rms))

    print()
    if best_rms <= 2.0:
        print(wrap("PASS. The top-ranked pose is %.2f A from the measured "
                   "position, which is within the 2.0 A pass mark. The setup "
                   "reproduces a known answer, so it is reasonable to believe "
                   "what it says about compounds nobody has measured."
                   % best_rms))
    else:
        print(wrap("FAIL. The top-ranked pose is %.2f A from the measured "
                   "position. Something is wrong: the box, the protonation, a "
                   "missing cofactor, a water you should have kept. Fix it "
                   "before going on. There is no partial credit here - every "
                   "number produced after a failed check is worthless."
                   % best_rms))

    json.dump({**state, "redock_score": best_score, "redock_rmsd": best_rms},
              open(wpath("state.json"), "w"))

    look("pose 2 as well. It scores a little over 2 kcal/mol worse than pose 1 "
         "and sits in a completely different orientation. Hold on to how small "
         "that gap is: the whole range of scores in a real screen is only "
         "about 8 kcal/mol wide.")


# --------------------------------------------------------------------------
# library and filter
# --------------------------------------------------------------------------

def load_measurements(live=False, target="CHEMBL206"):
    if live:
        url = ("https://www.ebi.ac.uk/chembl/api/data/activity"
               "?target_chembl_id=%s&standard_type=IC50&standard_relation=%%3D"
               "&format=json&limit=200" % target)
        acts = json.loads(fetch(url, timeout=120))["activities"]
        return [(a["molecule_chembl_id"], a["canonical_smiles"], float(a["standard_value"]))
                for a in acts
                if a.get("canonical_smiles") and a.get("standard_value")
                and a.get("standard_units") == "nM"]
    return [(r["molecule_chembl_id"], r["smiles"], float(r["ic50_nM"]))
            for r in csv.DictReader(io.StringIO(stored("chembl_era_ic50_raw.csv")))]


def describe(rows):
    """One median potency per molecule, plus the properties the filters use."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
    RDLogger.DisableLog("rdApp.*")

    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog(params)

    bymol = defaultdict(list)
    for cid, smi, value in rows:
        bymol[cid].append((value, smi))

    out = []
    for cid, vals in bymol.items():
        m = Chem.MolFromSmiles(vals[0][1])
        if m is None:
            continue
        rec = dict(chembl_id=cid,
                   smiles=Chem.MolToSmiles(m),
                   ic50_nM=st.median([v for v, _ in vals]),
                   n_measurements=len(vals),
                   lo=min(v for v, _ in vals), hi=max(v for v, _ in vals),
                   mw=round(Descriptors.MolWt(m), 1),
                   logp=round(Crippen.MolLogP(m), 2),
                   hbd=rdMolDescriptors.CalcNumHBD(m),
                   hba=rdMolDescriptors.CalcNumHBA(m),
                   tpsa=round(rdMolDescriptors.CalcTPSA(m), 1),
                   rotb=rdMolDescriptors.CalcNumRotatableBonds(m),
                   heavy=m.GetNumHeavyAtoms(),
                   pains=bool(pains.HasMatch(m)))
        rec["lipinski_viol"] = sum([rec["mw"] > 500, rec["logp"] > 5,
                                    rec["hbd"] > 5, rec["hba"] > 10])
        rec["veber_ok"] = rec["rotb"] <= 10 and rec["tpsa"] <= 140
        out.append(rec)
    return out


def cmd_library(args):
    step("Where the compounds come from",
         "loads every measured potency recorded for this target and collapses "
         "it to one number per molecule.",
         "you cannot judge a docking score without something real to compare "
         "it against. These measurements are that something.")

    term("IC50", "the concentration of a compound needed to shut down half of "
                 "the target's activity. SMALLER MEANS MORE POTENT. "
                 "1 nM is strong; 10,000 nM is weak.")
    term("nM", "nanomolar, a unit of concentration.")
    term("ChEMBL", "a free public database of measured drug activities.")
    print()

    print("Where you can get compounds, and whether a script can fetch them:")
    print()
    print("  %-12s %-44s %s" % ("database", "good for", "scriptable?"))
    rule()
    for name, good, script in [
            ("ChEMBL", "measured activities: actives and inactives", "yes"),
            ("PubChem", "very broad; assay data; properties", "yes"),
            ("ZINC", "compounds you can buy, with 3D ready", "NO - see below"),
            ("BindingDB", "curated binding strengths", "yes"),
            ("DrugBank", "approved drugs (licence for bulk)", "partly")]:
        print("  %-12s %-44s %s" % (name, good, script))
    print()
    print(wrap("ZINC now sits behind a check that only a web browser can pass, "
               "so any instruction telling you to fetch from it with a command "
               "returns a challenge page instead of data. You can still search "
               "it by hand in a browser and download what you find, which is "
               "fine for assembling a library once. It does mean you cannot "
               "build a repeatable pipeline on it. That is a lesson in itself: "
               "a workflow that depends on somebody else's website staying "
               "open to scripts has a shelf life."))
    print()

    if args.live:
        print("Asking ChEMBL directly for one page of 200 records...")
        try:
            page = load_measurements(live=True, target=args.target)
            print("  ChEMBL answered with %d usable records." % len(page))
        except Exception as err:            # noqa: BLE001
            print("  ChEMBL did not answer: %s" % err)
            print(wrap("  That is the ordinary failure, and the reason the "
                       "full extract is kept with the course materials. A "
                       "whole room querying at once makes it likelier."))
        print()

    rows = load_measurements()
    mols = {cid for cid, _, _ in rows}
    print("Loaded %d measurements covering %d distinct molecules."
          % (len(rows), len(mols)))
    print(wrap("That is the complete set of IC50 values recorded for this "
               "target, pulled on 17 December 2026. Everyone works from the "
               "same copy, so everyone's numbers agree."))
    print()

    recs = describe(rows)
    with open(wpath("library.json"), "w") as fh:
        json.dump(recs, fh)

    repeated = [r for r in recs if r["n_measurements"] > 2]
    wide = [r for r in repeated if r["hi"] / max(r["lo"], 1e-9) > 100]
    print("Molecules measured more than twice      : %d" % len(repeated))
    print("  of those, highest/lowest differs 100x : %d" % len(wide))
    if wide:
        worst = max(wide, key=lambda r: r["hi"] / max(r["lo"], 1e-9))
        print("  widest case: %s ranges %.1f nM to %.1f nM"
              % (worst["chembl_id"], worst["lo"], worst["hi"]))
    print()
    print("Kept %d molecules, one median potency each." % len(recs))
    print(wrap("The median is blunt but honest. If a compound's measurements "
               "span two orders of magnitude, no single number represents it, "
               "and an average would hide that rather than show it."))

    look("the number of molecules whose measurements disagree by more than a "
         "hundredfold. The same compound, measured by different groups in "
         "different assays. Before you ask whether docking agrees with "
         "experiment, it is worth knowing how well experiment agrees with "
         "itself.")


def cmd_filter(args):
    step("Cutting the library down",
         "applies the standard filters one at a time and shows you what each "
         "one throws away, including the potent compounds it throws away.",
         "with a large library the filtering decides your result more than the "
         "docking does. Every filter is a bet. You should know what you are "
         "betting.")

    term("Lipinski's rule of five",
         "a guide to whether a compound is likely to be absorbed when "
         "swallowed: weight under 500, not too greasy, not too many "
         "hydrogen-bonding groups. It is a rule about ABSORPTION, not about "
         "binding.")
    term("Veber's rules",
         "a second absorption guide: not too floppy, not too much polar "
         "surface.")
    term("PAINS",
         "pan-assay interference compounds. Molecules that show up as active "
         "in all sorts of unrelated tests, usually because they interfere with "
         "the measurement rather than bind the target. A flag, not a verdict.")
    print()

    if not os.path.exists(wpath("library.json")):
        die("the library has not been loaded yet.", "run  ./drugdesign library  first.")
    recs = json.load(open(wpath("library.json")))
    n = len(recs)

    use = dict(lipinski=args.lipinski, veber=args.veber, pains=args.pains)
    if not any(use.values()):
        use = dict(lipinski=True, veber=True, pains=True)
        print("No filters named, so all three are applied. To try one at a "
              "time use --lipinski, --veber or --pains.")
        print()

    print("Starting set: %d molecules" % n)
    print()
    print("  %-34s %8s %10s" % ("filter", "removes", "left")) 
    rule()
    kept = recs
    if use["lipinski"]:
        out = [r for r in kept if r["lipinski_viol"] == 0]
        print("  %-34s %8d %10d" % ("Lipinski (no violations)", len(kept) - len(out), len(out)))
        kept = out
    if use["veber"]:
        out = [r for r in kept if r["veber_ok"]]
        print("  %-34s %8d %10d" % ("Veber", len(kept) - len(out), len(out)))
        kept = out
    if use["pains"]:
        out = [r for r in kept if not r["pains"]]
        print("  %-34s %8d %10d" % ("not flagged as PAINS", len(kept) - len(out), len(out)))
        kept = out
    print()
    print("Survivors: %d of %d (%.0f%%)" % (len(kept), n, 100.0 * len(kept) / n))
    print()

    keep_ids = {r["chembl_id"] for r in kept}
    thrown = [r for r in recs if r["chembl_id"] not in keep_ids]
    potent = sorted((r for r in thrown if r["ic50_nM"] <= 10), key=lambda r: r["ic50_nM"])

    print("Now the part nobody shows you.")
    print()
    print(wrap("Of the %d molecules thrown away, %d bind this target at 10 nM "
               "or better - that is genuinely potent."
               % (len(thrown), len(potent))))
    print()
    if potent:
        print("  %-14s %12s %8s   %s" % ("compound", "IC50", "weight", "thrown out by"))
        rule()
        for r in potent[:8]:
            why = []
            if use["pains"] and r["pains"]:
                why.append("PAINS")
            if use["lipinski"] and r["lipinski_viol"]:
                why.append("Lipinski x%d" % r["lipinski_viol"])
            if use["veber"] and not r["veber_ok"]:
                why.append("Veber")
            print("  %-14s %9.2f nM %8.1f   %s"
                  % (r["chembl_id"], r["ic50_nM"], r["mw"], ", ".join(why)))
        print()
        print(wrap("The most potent compound discarded binds at %.2f nM."
                   % potent[0]["ic50_nM"]))
    print()
    print(wrap("None of this makes the filters wrong. It makes them a "
               "statement about what you are willing to lose. Finish this "
               "sentence for your own project before you filter anything:"))
    print()
    print('    "I am filtering on ____ because I need ____,')
    print('     and I accept losing compounds that ____."')
    print()
    print(wrap("If you cannot finish it, you do not yet know why you are "
               "filtering."))

    json.dump(kept, open(wpath("filtered.json"), "w"))
    look("the number of potent compounds the filters removed. Lipinski is "
         "about whether a pill survives being swallowed. It says nothing about "
         "whether a molecule binds, and plenty of real drugs break it.")


# --------------------------------------------------------------------------
# benchmark
# --------------------------------------------------------------------------

def spearman(a, b):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        out = [0] * len(v)
        for i, j in enumerate(order):
            out[j] = i + 1
        return out
    xs, ys = ranks(a), ranks(b)
    n = len(a)
    return 1 - 6 * sum((p - q) ** 2 for p, q in zip(xs, ys)) / (n * (n * n - 1))


def choose_pairs(recs):
    """Twelve strongly binding compounds, and for each one the most similar
    weak binder by weight and atom count. The ChEMBL id breaks ties so that
    everyone's selection comes out the same whatever order the rows arrived in."""
    strong = [r for r in recs if r["ic50_nM"] <= 10]
    weak = [r for r in recs if r["ic50_nM"] >= 10000]
    sel_s = sorted(strong, key=lambda r: (r["ic50_nM"], r["chembl_id"]))[:12]
    used, sel_w = set(), []
    for s in sel_s:
        cands = sorted((w for w in weak if w["chembl_id"] not in used),
                       key=lambda w: (abs(w["mw"] - s["mw"])
                                      + 2 * abs(w["heavy"] - s["heavy"]),
                                      w["chembl_id"]))
        if cands:
            sel_w.append(cands[0])
            used.add(cands[0]["chembl_id"])
    return sel_s, sel_w, len(strong), len(weak)


def dock_set(smi_path, outdir, pdbqt_dir, label):
    install_vina()
    shutil.rmtree(wpath(pdbqt_dir), ignore_errors=True)
    shutil.rmtree(wpath(outdir), ignore_errors=True)
    os.makedirs(wpath(outdir), exist_ok=True)

    print(wrap("Turning the compounds into 3D molecules. This picks the "
               "electrical charge each one carries at the pH of blood, works "
               "out the alternative arrangements of its hydrogen atoms, and "
               "builds a 3D shape. Charge state at body pH moves docking "
               "results a long way, so this is not a formality."))
    print()
    run(["scrub.py", os.path.basename(smi_path), "-o", "%s_scrub.sdf" % label,
         "--ph", "7.4"])
    run(["mk_prepare_ligand.py", "-i", "%s_scrub.sdf" % label,
         "--multimol_outdir", pdbqt_dir])

    files = sorted(glob.glob(wpath(pdbqt_dir, "*.pdbqt")))
    print()
    print("Docking %d files. One takes a few seconds." % len(files))
    for i, f in enumerate(files, 1):
        name = os.path.basename(f)[:-6]
        subprocess.run([VINA, "--receptor", "rec.pdbqt", "--ligand", f,
                        "--config", "rec.box.txt", "--exhaustiveness", "8",
                        "--seed", "42", "--out", os.path.join(outdir, name + ".pdbqt"),
                        "--verbosity", "0"],
                       cwd=workdir(), capture_output=True, text=True)
        sys.stdout.write("\r  %d/%d  %-28s" % (i, len(files), name))
        sys.stdout.flush()
    print("\n  done")
    return files


def collect_scores(outdir, by_id):
    """Best score per molecule. The 3D builder writes one file per arrangement
    of a molecule's hydrogens, so without this step a molecule with three
    arrangements would be counted three times."""
    best = {}
    for f in glob.glob(wpath(outdir, "*.pdbqt")):
        m = re.match(r"([SW])_(CHEMBL\d+)", os.path.basename(f))
        if not m or m.group(2) not in by_id:
            continue
        cid = m.group(2)
        found = re.search(r"VINA RESULT:\s+(-?\d+\.\d+)", open(f).read())
        if not found:
            continue
        score = float(found.group(1))
        if cid not in best or score < best[cid]:
            best[cid] = score
    return best


def cmd_benchmark(args):
    step("How much is a docking score worth?",
         "takes twelve compounds known to bind this target very tightly and "
         "twelve known to bind it very weakly, matched so that they are the "
         "same size and weight, and compares what docking says about them.",
         "everything else in the workshop has been method. This is the "
         "measurement that tells you how much to trust the method.")

    term("ligand efficiency",
         "the binding score divided by the number of heavy atoms. It asks how "
         "much binding each atom is earning, which stops big molecules looking "
         "good just for being big.")
    term("Spearman correlation",
         "how well two rankings agree, from -1 to +1. Zero means the two "
         "orders have nothing to do with each other.")
    print()

    if args.rerun:
        if not os.path.exists(wpath("filtered.json")):
            die("no filtered library to select from.",
                "run  ./drugdesign library  then  ./drugdesign filter  first.")
        need(wpath("rec.pdbqt"), "prepare --fix")
        recs = json.load(open(wpath("filtered.json")))
        sel_s, sel_w, n_strong, n_weak = choose_pairs(recs)
        print("Available after filtering: %d strongly binding, %d weakly binding."
              % (n_strong, n_weak))
        print()
        print("  %-8s %4s %12s %16s" % ("group", "n", "mean weight", "mean heavy atoms"))
        rule()
        for name, grp in [("strong", sel_s), ("weak", sel_w)]:
            print("  %-8s %4d %12.1f %16.1f"
                  % (name, len(grp), st.mean([r["mw"] for r in grp]),
                     st.mean([r["heavy"] for r in grp])))
        print()
        print(wrap("The two groups are the same size and weight on average. "
                   "That is deliberate: if potent compounds simply were bigger, "
                   "docking could tell them apart for the wrong reason and we "
                   "would learn nothing."))
        print()

        with open(wpath("bench.smi"), "w") as fh:
            for r in sel_s:
                fh.write("%s S_%s\n" % (r["smiles"], r["chembl_id"]))
            for r in sel_w:
                fh.write("%s W_%s\n" % (r["smiles"], r["chembl_id"]))
        dock_set(wpath("bench.smi"), "bench_out", "bench_pdbqt", "bench")

        by_id = {r["chembl_id"]: r for r in sel_s + sel_w}
        strong_ids = {r["chembl_id"] for r in sel_s}
        best = collect_scores("bench_out", by_id)
        res = [dict(label="strong" if cid in strong_ids else "weak",
                    chembl_id=cid, ic50_nM=by_id[cid]["ic50_nM"], score=score,
                    heavy=by_id[cid]["heavy"], mw=by_id[cid]["mw"],
                    LE=round(-score / by_id[cid]["heavy"], 3))
               for cid, score in best.items()]
        if len(res) < 20:
            die("too few compounds docked successfully to draw a conclusion.",
                "look at the messages above; usually one of the tools is missing.")
        source = "your own run, just now"
    else:
        res = [dict(label=r["label"], chembl_id=r["chembl_id"],
                    ic50_nM=float(r["ic50_nM"]), score=float(r["score"]),
                    heavy=int(r["heavy"]), mw=float(r["mw"]), LE=float(r["LE"]))
               for r in csv.DictReader(io.StringIO(stored("bench_results.csv")))]
        source = "the stored run (add --rerun to dock them yourself)"

    res.sort(key=lambda r: r["score"])
    strong = [r["score"] for r in res if r["label"] == "strong"]
    weak = [r["score"] for r in res if r["label"] == "weak"]

    print()
    print("Source of these numbers: %s" % source)
    print()
    print("  %-34s %4s %7s %6s %18s" % ("group", "n", "mean", "spread", "range"))
    rule()
    print("  %-34s %4d %7.2f %6.2f   %6.2f to %6.2f"
          % ("potent (binds at 10 nM or better)", len(strong), st.mean(strong),
             st.pstdev(strong), min(strong), max(strong)))
    print("  %-34s %4d %7.2f %6.2f   %6.2f to %6.2f"
          % ("weak (binds at 10,000 nM or worse)", len(weak), st.mean(weak),
             st.pstdev(weak), min(weak), max(weak)))
    print()
    print("Difference between the two means: %.2f kcal/mol"
          % (st.mean(weak) - st.mean(strong)))
    print(wrap("Vina's search has a random element, and so does the step that "
               "builds each molecule's 3D shape, so this gap moves from run to "
               "run. Repeated runs of this exact selection give between about "
               "1.0 and 1.4 kcal/mol. The real potencies differ by a factor of "
               "roughly fifty thousand."))
    print()
    print("Everything, ranked by score the way a screen would rank it:")
    print()
    print("  %4s  %-7s %-14s %14s %8s %7s"
          % ("rank", "truth", "compound", "measured IC50", "score", "LE"))
    rule()
    for i, r in enumerate(res, 1):
        flag = ""
        if r["label"] == "weak" and i <= len(res) // 3:
            flag = "   <- a 'hit' that is not one"
        print("  %4d  %-7s %-14s %11.1f nM %8.2f %7.3f%s"
              % (i, r["label"], r["chembl_id"], r["ic50_nM"], r["score"],
                 r["LE"], flag))

    half = len(res) // 2
    top = res[:half]
    n_strong_top = sum(1 for r in top if r["label"] == "strong")
    first_weak = next(i for i, r in enumerate(res, 1) if r["label"] == "weak")
    outranked = sum(1 for r in res[first_weak:] if r["label"] == "strong")
    rho = spearman([math.log10(r["ic50_nM"]) for r in res], [r["score"] for r in res])

    print()
    print("  potent compounds in the top %d by score : %d of %d  (shuffling gives %d)"
          % (half, n_strong_top, half, half // 2))
    print("  best-scoring WEAK compound ranks       : #%d" % first_weak)
    print("    and it outranks this many potent ones: %d of %d"
          % (outranked, len(strong)))
    print("  agreement between score and real potency: %.2f  (1.00 would be perfect)"
          % rho)

    look("the rank of the best weak compound. In a real screen you would have "
         "no truth column, you would take the top few, and you would order "
         "them. This is not an argument against docking. It is the reason the "
         "judgement you exercised before Vina ran is where the value is.")


# --------------------------------------------------------------------------
# screen and report
# --------------------------------------------------------------------------

def cmd_screen(args):
    import numpy as np
    step("Screening a library",
         "docks a library of compounds against the target and ranks them, "
         "which is what a virtual screen actually is.",
         "this is the step everyone imagines when they hear 'computational "
         "drug design'. It is also the easiest step, and by now you know how "
         "much of the work happened before it.")

    term("virtual screen",
         "docking many compounds and ranking them, to decide which few are "
         "worth testing in a laboratory.")
    term("hit rate",
         "the fraction of the compounds you picked that turn out to do "
         "anything. In real screens it is well under one in a hundred.")
    print()

    rows = [dict(name=r["name"], zinc_id=r["zinc_id"], score=float(r["score"]),
                 heavy=int(r["heavy_atoms"]), torsdof=int(r["torsdof"]),
                 LE=float(r["ligand_efficiency"]))
            for r in csv.DictReader(io.StringIO(stored("zinc89_vina_results.csv")))]

    scores = [r["score"] for r in rows]
    heavy = [r["heavy"] for r in rows]
    state = json.load(open(wpath("state.json"))) if os.path.exists(wpath("state.json")) else {}
    reference = state.get("redock_score", -11.64)

    print("Library: %d purchasable compounds, docked against this target." % len(rows))
    print()
    print("  best score            %8.2f kcal/mol" % min(scores))
    print("  worst score           %8.2f kcal/mol" % max(scores))
    print("  average               %8.2f kcal/mol" % st.mean(scores))
    print("  size range            %4d to %d heavy atoms (average %.1f)"
          % (min(heavy), max(heavy), st.mean(heavy)))
    print("  size against score    r = %+.2f" % np.corrcoef(heavy, scores)[0, 1])
    print(wrap("  A correlation near zero means size is not driving these "
               "scores - but only because this library happens to be uniform "
               "in size. Dock a library spanning 15 to 60 heavy atoms and that "
               "number goes to about -0.6, and your 'hits' are simply your "
               "biggest molecules."))
    print()
    print("  the drug already in the crystal scored %.2f" % reference)
    print("  compounds in this library beating it   : %d"
          % sum(1 for s in scores if s < reference))
    print("  compounds scoring better than -9.0     : %d  (%.0f%% of the library)"
          % (sum(1 for s in scores if s < -9.0),
             100.0 * sum(1 for s in scores if s < -9.0) / len(rows)))
    print()

    def table(title, ordered):
        print(title)
        print()
        print("  %-14s %-18s %8s %7s %5s %7s"
              % ("compound", "database id", "score", "heavy", "rot", "LE"))
        rule()
        for r in ordered[:10]:
            print("  %-14s %-18s %8.2f %7d %5d %7.3f"
                  % (r["name"], r["zinc_id"], r["score"], r["heavy"],
                     r["torsdof"], r["LE"]))
        print()

    table("Top 10 by score:", sorted(rows, key=lambda r: r["score"]))
    table("Top 10 by ligand efficiency (binding earned per atom):",
          sorted(rows, key=lambda r: -r["LE"]))

    look("the two tables are not the same, and that is the point. Ranking by "
         "raw score favours whichever molecules are biggest. Ranking by "
         "efficiency asks a fairer question. A one-in-seven rate of compounds "
         "beating -9.0 should bother you: real screens return well under one "
         "in a hundred, and most of those fail on retesting. The honest "
         "reading is not that we found 15 hits, it is that -9.0 does not mean "
         "what we wanted it to mean.")


def cmd_report(args):
    step("What to write down",
         "prints the five lines that have to accompany any docking result, "
         "filled in from the work you have just done.",
         "without them a reader cannot judge your work, and a reviewer will "
         "ask for them.")

    state = json.load(open(wpath("state.json"))) if os.path.exists(wpath("state.json")) else {}
    box = ""
    if os.path.exists(wpath("rec.box.txt")):
        box = " ".join(open(wpath("rec.box.txt")).read().split())

    print("1. Structure used")
    print("     %s, chain %s%s" % (state.get("pdb", "?"), state.get("chain", "?"),
                                   ", ligand %s" % state["ligand"] if state.get("ligand") else ""))
    print("     with its resolution and R-free, and why that entry and not another")
    print()
    print("2. Search box")
    if box:
        for line in wrap(box, W - 5).splitlines():
            print("     " + line)
    else:
        print("     run ./drugdesign prepare --fix")
    print("     and how you arrived at it")
    print()
    print("3. Validation")
    if state.get("redock_rmsd") is not None:
        print("     redocked the bound ligand: %.2f kcal/mol, %.2f A from the "
              "measured position" % (state["redock_score"], state["redock_rmsd"]))
    else:
        print("     run ./drugdesign redock")
    print()
    print("4. Software and settings")
    print("     AutoDock Vina 1.2.7, Meeko 0.8 for preparation, exhaustiveness 8, seed 42")
    print()
    print("5. What you are claiming, and what you are not")
    for line in wrap("A score is a ranking, not a measured binding strength. "
                     "Say how many compounds you ranked, how many you would "
                     "take forward, and that the ranking needs testing in a "
                     "laboratory before it means anything.", W - 5).splitlines():
        print("     " + line)

    look("line 5. Most of the trouble in this field comes from a ranking being "
         "reported as though it were a measurement.")


# --------------------------------------------------------------------------
# The command line
# --------------------------------------------------------------------------

ORDER = [
    ("setup", "install and check the tools", "./drugdesign setup"),
    ("target", "is this structure good enough to dock against?",
     "./drugdesign target --pdb 5U2D"),
    ("contents", "what is actually in the structure file",
     "./drugdesign contents --pdb 5U2D"),
    ("pocket", "find the binding site and the search box",
     "./drugdesign pocket --pdb 5U2D --chain A --ligand OBH"),
    ("prepare", "convert the protein into the format Vina reads",
     "./drugdesign prepare --fix"),
    ("redock", "prove the setup reproduces a known answer",
     "./drugdesign redock"),
    ("library", "load the measured potencies for this target",
     "./drugdesign library"),
    ("filter", "cut the library down, and see what that costs",
     "./drugdesign filter"),
    ("benchmark", "how much is a docking score worth?",
     "./drugdesign benchmark"),
    ("screen", "dock a library and rank it", "./drugdesign screen"),
    ("report", "the five lines to write down", "./drugdesign report"),
]


def cmd_help(args):
    if args.topic:
        parser = build_parser()
        for action in parser._subparsers._actions:        # noqa: SLF001
            if hasattr(action, "choices") and args.topic in (action.choices or {}):
                action.choices[args.topic].print_help()
                return
        die("there is no command called '%s'." % args.topic,
            "run ./drugdesign with no arguments to see the list.")
    print()
    print(wrap("drugdesign - the workshop's one command. Run the steps in the "
               "order below. Each one prints what it is doing, the result, and "
               "what to look at in the result."))
    print()
    for i, (name, what, example) in enumerate(ORDER, 1):
        print("  %2d. %-11s %s" % (i, name, what))
    print()
    print("For the options of one command:   ./drugdesign help pocket")
    print("Everything is written to:         work/")
    print()


def build_parser():
    p = argparse.ArgumentParser(prog="./drugdesign", add_help=False)
    sub = p.add_subparsers(dest="command")

    s = sub.add_parser("help", help="explain a command")
    s.add_argument("topic", nargs="?")
    s.set_defaults(func=cmd_help)

    s = sub.add_parser("setup", help="install and check the tools")
    s.set_defaults(func=cmd_setup)

    s = sub.add_parser("target", help="judge a structure's quality")
    s.add_argument("--pdb", default="5U2D", help="four-character PDB entry code")
    s.set_defaults(func=cmd_target)

    s = sub.add_parser("contents", help="list the chains and hetero groups")
    s.add_argument("--pdb", default="5U2D")
    s.set_defaults(func=cmd_contents)

    s = sub.add_parser("pocket", help="find the binding site and the box")
    s.add_argument("--pdb", default="5U2D")
    s.add_argument("--chain", default="A", help="which protein chain to keep")
    s.add_argument("--ligand", default="OBH", help="three-letter code of the bound ligand")
    s.add_argument("--cutoff", type=float, default=4.5,
                   help="how close an amino acid must come to count as lining "
                        "the pocket, in angstroms (default 4.5)")
    s.add_argument("--padding", type=float, default=5.0,
                   help="room to leave around the ligand when sizing the box "
                        "(default 5 A)")
    s.set_defaults(func=cmd_pocket)

    s = sub.add_parser("prepare", help="convert the protein for Vina")
    s.add_argument("--fix", action="store_true",
                   help="accept the first of any two recorded positions, and "
                        "drop amino acids that are missing atoms")
    s.add_argument("--altloc", default="A",
                   help="which recorded position to take when there are two "
                        "(default A)")
    s.add_argument("--padding", type=float, default=5.0)
    s.add_argument("--verbose", action="store_true",
                   help="show the preparation tool's full output")
    s.set_defaults(func=cmd_prepare)

    s = sub.add_parser("redock", help="validate the setup")
    s.add_argument("--exhaustiveness", type=int, default=8,
                   help="how hard Vina searches (default 8). Higher is slower "
                        "and a little more reliable.")
    s.add_argument("--seed", type=int, default=42,
                   help="fixes the random element so the run repeats")
    s.add_argument("--smiles", default=None,
                   help="the ligand's structure, if the tool does not know it")
    s.set_defaults(func=cmd_redock)

    s = sub.add_parser("library", help="load measured potencies")
    s.add_argument("--target", default="CHEMBL206", help="ChEMBL target id")
    s.add_argument("--live", action="store_true",
                   help="also query ChEMBL directly, to see the API work")
    s.set_defaults(func=cmd_library)

    s = sub.add_parser("filter", help="cut the library down")
    s.add_argument("--lipinski", action="store_true")
    s.add_argument("--veber", action="store_true")
    s.add_argument("--pains", action="store_true")
    s.set_defaults(func=cmd_filter)

    s = sub.add_parser("benchmark", help="test docking against real potencies")
    s.add_argument("--rerun", action="store_true",
                   help="dock the 24 compounds yourself (about 5 minutes) "
                        "instead of reading the stored run")
    s.set_defaults(func=cmd_benchmark)

    s = sub.add_parser("screen", help="dock a library and rank it")
    s.set_defaults(func=cmd_screen)

    s = sub.add_parser("report", help="the five lines to write down")
    s.set_defaults(func=cmd_report)
    return p


# Commands that cannot run without the chemistry toolkit. Each one installs it
# if it is not there, so a participant who starts in the middle still works.
NEEDS_TOOLS = {"pocket", "prepare", "redock", "library", "filter", "benchmark",
               "screen"}


def main(argv):
    parser = build_parser()
    if not argv:
        cmd_help(argparse.Namespace(topic=None))
        return 0
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        cmd_help(argparse.Namespace(topic=None))
        return 0
    if args.command in NEEDS_TOOLS:
        ensure_tools(verbose=True)
    args.func(args)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
