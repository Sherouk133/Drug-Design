# ---------------------------------------------------------------------------
# Stop 4 - PyMOL
# Structural Biology & Bioinformatics in Drug Design, Nile University
#
# Run it from a terminal:      pymol pymol/stop4_pymol.pml
# Or from inside PyMOL:        @pymol/stop4_pymol.pml
#
# Every command below is also printed in the handout, one at a time, so you can
# type them yourself instead of running the file. Typing them is the point: the
# commands here are the whole language, more or less.
#
# It writes two figures: stop4_overview.png and stop4_pocket.png
# ---------------------------------------------------------------------------

reinitialize

# --- 1. Load the structure -------------------------------------------------
# "fetch" downloads straight from the PDB. Use "load 5U2D.pdb" instead if you
# already have the file from stop 1.
fetch 5U2D, async=0

bg_color white
set ray_opaque_background, 0
hide everything


# --- 2. Look before you assume ---------------------------------------------
# Print what is in the file. This is the same census stop 1 made, seen here.
print "chains:", cmd.get_chains("5U2D")
print "hetero groups:", sorted(set(a.resn for a in cmd.get_model("not polymer").atom))


# --- 3. Secondary structure, by colour -------------------------------------
# dss assigns secondary structure from the geometry; then colour on it.
show cartoon, polymer
dss
color grey80, polymer
color firebrick, ss H
color gold, ss S
orient polymer

# Representations. Try each, then come back to cartoon.
#   show lines, polymer
#   show sticks, polymer
#   show surface, polymer
#   show spheres, resn OBH


# --- 4. Name the parts -----------------------------------------------------
# Selections are the part of PyMOL worth learning. They combine with
# and / or / not, and "byres (X within N of Y)" is how you find a pocket.
select lbd,     polymer and chain A
select partner, polymer and chain B
select peptide, polymer and chain C+D
select ligand,  resn OBH and chain A
select waters,  resn HOH
select mut,     lbd and resi 537

print "LBD atoms     :", cmd.count_atoms("lbd")
print "peptide atoms :", cmd.count_atoms("peptide")
print "ligand atoms  :", cmd.count_atoms("ligand")
print "water atoms   :", cmd.count_atoms("waters")


# --- 5. The pocket ---------------------------------------------------------
# Every residue with any atom within 4.5 A of the ligand. This is the same set
# the stop 4 script computes with numpy - here you can see it.
select pocket, byres (lbd within 4.5 of ligand)

hide everything
show cartoon, lbd
color grey90, lbd
show sticks, pocket and not (name C+N+O)
color cyan, pocket and elem C
show sticks, ligand
color magenta, ligand and elem C
util.cnc("ligand")

print "pocket residues:"
iterate pocket and name CA, print("   %s%s" % (resi, resn))

orient ligand
zoom ligand, 4


# --- 6. Polar contacts -----------------------------------------------------
# Hydrogen bonds between ligand and protein. There are very few: this pocket
# binds by shape and hydrophobic contact, which is what the 80% hydrophobic
# residue list predicted.
distance hbonds, ligand, lbd, mode=2
color black, hbonds
set dash_width, 3
print "polar contacts: count the dashed lines. There should be only a couple."


# --- 7. Where the resistance mutation sits ---------------------------------
# Residue 537 is a serine here; it is a tyrosine in the normal receptor.
# It is NOT in the pocket. It sits at the end of the last helix, on the surface
# where coactivator proteins dock - which is why chains C and D are in this
# crystal at all.
show spheres, mut
color orange, mut
set sphere_scale, 0.4, mut
show cartoon, peptide
color limon, peptide

python
from pymol import cmd
import numpy as np

def closest(sel_a, sel_b):
    a = np.array(cmd.get_coords(sel_a))
    b = np.array(cmd.get_coords(sel_b))
    return np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min()

print("")
print("  residue 537 to the nearest ligand atom : %.2f A" % closest("mut", "ligand"))
print("  residue 537 to the chain C peptide     : %.2f A" % closest("mut", "peptide and chain C"))
print("")
print("  The resistance mutation is closer to the coactivator peptide than to")
print("  the drug. It changes what the receptor DOES, not what the drug TOUCHES")
print("  - and a docking score cannot see it at all.")
print("")
python end


# --- 8. Save figures -------------------------------------------------------
# ray=1 renders properly instead of grabbing the viewport. Use it for anything
# that goes into a report.
orient lbd
png stop4_overview.png, width=1600, height=1200, dpi=300, ray=1

hide labels
orient ligand
zoom ligand, 3
png stop4_pocket.png, width=1600, height=1200, dpi=300, ray=1

print "---- wrote stop4_overview.png and stop4_pocket.png ----"


# --- 9. Over to you --------------------------------------------------------
# One line each. Run them and see what changes.
#
#   1. The shape the ligand has to fit:
#        hide sticks, pocket
#        show surface, lbd
#        set transparency, 0.4
#
#   2. Does the second copy of the protein agree with the first?
#        align lbd, partner
#
#   3. After stop 6, load your docked pose beside the crystal ligand:
#        load redock_poses.sdf, docked
#        show sticks, docked
#        color yellow, docked and elem C
