# ---------------------------------------------------------------------------
# PyMOL demo script - Structural Bioinformatics and Drug Discovery
# Nile University
#
# Run it with:      pymol workshop.pml
# Or inside PyMOL:  @workshop.pml
#
# It walks through the same structure the Colab labs use, so what you see here
# and what you see in the notebooks are the same molecule.
# ---------------------------------------------------------------------------

reinitialize

# --- 1. Fetch the structure -------------------------------------------------
# PyMOL downloads straight from the PDB. By default it fetches mmCIF, which is
# the current PDB format - "type=pdb" asks for the older format instead.
fetch 5U2D, async=0

set ray_opaque_background, 0
bg_color white
hide everything


# --- 2. What is actually in this file ---------------------------------------
# Four protein chains, a ligand, and a few hundred waters. Print it, do not
# assume it.
print "---- contents ----"
print "chains:", cmd.get_chains("5U2D")
print "hetero groups:", sorted(set(a.resn for a in cmd.get_model("not polymer").atom))


# --- 3. Colour by secondary structure ---------------------------------------
# The ligand-binding domain is almost all helix. dss assigns secondary
# structure from the geometry, then we colour on it.
show cartoon, polymer
dss
color grey80, polymer
color firebrick, ss H
color gold,     ss S
orient polymer


# --- 4. Separate the three things in the file -------------------------------
# chains A and B: the ligand-binding domain (a dimer)
# chains C and D: short coactivator peptides added for crystallisation
# OBH:            the bound ligand
select lbd,     polymer and chain A
select partner, polymer and chain B
select peptide, polymer and chain C+D
select ligand,  resn OBH and chain A
select waters,  resn HOH

print "LBD atoms     :", cmd.count_atoms("lbd")
print "peptide atoms :", cmd.count_atoms("peptide")
print "ligand atoms  :", cmd.count_atoms("ligand")
print "water atoms   :", cmd.count_atoms("waters")

color skyblue, partner
color limon,   peptide


# --- 5. The pocket ----------------------------------------------------------
# Everything within 4.5 A of the ligand. This is the same selection the Colab
# lab computes with numpy - here you can see it.
select pocket, byres (lbd within 4.5 of ligand)

hide everything
show cartoon, lbd
color grey80, lbd
show sticks, pocket and not (name C+N+O)
color cyan, pocket and elem C
show sticks, ligand
color magenta, ligand and elem C
util.cnc("ligand")

print "pocket residues:"
iterate pocket and name CA, print("   %s%s" % (resi, resn))

orient ligand
zoom ligand, 4


# --- 6. Polar contacts ------------------------------------------------------
# Hydrogen bonds between the ligand and the protein. There are very few: this
# pocket binds by shape and hydrophobic contact, not by hydrogen bonding, which
# is exactly what the residue list in Lab A predicted.
distance hbonds, ligand, lbd, mode=2
color black, hbonds
set dash_width, 3
print "polar contacts: look for the dashed lines - there should only be a couple"


# --- 7. Where the resistance mutation sits ----------------------------------
# Residue 537 is a serine here - it is a tyrosine in the normal receptor.
# Notice it is NOT in the pocket. It sits at the end of the last helix, on the
# surface where coactivator proteins dock - which is why chains C and D are in
# this crystal at all. The numbers below make the point better than the picture.
select mut, lbd and resi 537
show spheres, mut
color orange, mut
set sphere_scale, 0.4, mut
show cartoon, peptide

python
from pymol import cmd
import numpy as np

def closest(sel_a, sel_b):
    a, b = np.array(cmd.get_coords(sel_a)), np.array(cmd.get_coords(sel_b))
    return np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min()

print("")
print("  mutation 537 to nearest ligand atom   : %.2f A" % closest("mut", "ligand"))
print("  mutation 537 to the chain C peptide   : %.2f A" % closest("mut", "peptide and chain C"))
print("")
print("  So the resistance mutation is closer to the coactivator peptide than")
print("  it is to the drug. It changes what the receptor does, not what the")
print("  drug touches - and a docking score cannot see it at all.")
print("")
python end


# --- 8. Save a figure -------------------------------------------------------
# ray=1 renders properly rather than grabbing the viewport, which is what you
# want for a report. dpi matters for print.
set ray_trace_mode, 0

# Figure 1 - the whole domain, so you can see that the orange mutation sits by
# the green coactivator peptide and nowhere near the magenta ligand.
orient lbd
png 1_overview.png, width=1600, height=1200, dpi=300, ray=1

# Figure 2 - the pocket close up. Hide the labels first, they clutter a figure.
hide labels
orient ligand
zoom ligand, 3
png 2_pocket.png, width=1600, height=1200, dpi=300, ray=1

print "---- done: wrote 1_overview.png and 2_pocket.png ----"


# --- 9. Over to you ---------------------------------------------------------
# Try these, one line each, and see what changes:
#
#   1. Show the second copy of the protein - does its ligand sit the same way?
#        show cartoon, partner
#        align lbd, partner
#
#   2. Show the pocket as a surface instead of sticks, to see the shape the
#      ligand has to fit:
#        hide sticks, pocket
#        show surface, lbd
#        set transparency, 0.4
#
#   3. Load your best docked pose from Lab B next to the crystal ligand, and
#      see whether the two agree:
#        load redock_poses.sdf, docked
#        show sticks, docked
