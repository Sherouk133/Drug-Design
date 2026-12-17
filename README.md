# Structure-based drug design — workshop

Teaching materials for the Structural Bioinformatics and Drug Discovery workshop at Nile
University. Rebuilt for the current toolchain in December 2026.

Three hours. Participants choose a target, judge whether its structure is usable, define a
binding site, filter a compound library, dock it, and measure for themselves how much a
docking score is worth.

## What is here

| Path | What it is |
| --- | --- |
| `tool/drugdesign` | The whole workshop as one command-line tool. Eleven steps, each one explaining itself. |
| `notebooks/01_target_and_binding_site.ipynb` | Colab. Runs steps 1–4 and shows the structure in 3D. |
| `notebooks/02_filter_and_dock.ipynb` | Colab. Runs steps 5–11 and shows the docked pose. |
| `pymol/workshop.pml` | Local PyMOL demo. Fetches 5U2D, shows the pocket and the resistance mutation, writes two figures. |
| `data/` | Everything pre-computed, so no lab depends on a slow or unavailable server. |

Participants write no code. Every step is a shell command with its options as arguments,
and each one prints what it is doing, the result, and what to look at in the result:

```
./drugdesign                                      # the eleven steps, in order
./drugdesign help pocket                          # one command's options
./drugdesign pocket --pdb 5U2D --chain A --ligand OBH
```

| Step | Command | What it answers |
| --- | --- | --- |
| 1 | `setup` | are the tools in place? |
| 2 | `target --pdb 5U2D` | is this structure good enough to dock against? |
| 3 | `contents --pdb 5U2D` | what is actually in the file? |
| 4 | `pocket --pdb 5U2D --chain A --ligand OBH` | where would a drug bind, and what box? |
| 5 | `prepare --fix` | convert the protein into the format Vina reads |
| 6 | `redock` | does the setup reproduce a known answer? |
| 7 | `library` | what has been measured against this target? |
| 8 | `filter` | which compounds are worth docking, and what does filtering cost? |
| 9 | `benchmark` | how much is a docking score worth? |
| 10 | `screen` | dock a library and rank it |
| 11 | `report` | the five lines to write down |

A command that needs something you have not done yet says so and names the command to run
first, so the sequence cannot be got wrong. Everything it writes goes in `tool/work/`.

The ZINC library and the ChEMBL extract are both committed here. ZINC now sits behind a
browser check and cannot be fetched from a script, and ChEMBL's API is slow enough to time
out, so neither is on the critical path during the session.

Both notebooks open straight in Colab and install what they need in about 90 seconds. The
only thing anyone installs beforehand is PyMOL, and that is just for the one demo.

## The target

**5U2D** — estrogen receptor alpha ligand-binding domain, Y537S mutant, with the oxabicyclic
heptene sulfonate OBHS bound. 1.86 Å, R-free 0.215, clashscore 2.4.

It earns its place on four counts. The structure is clean. There is a bound ligand to
validate the setup against. The resistance mutation that makes the target clinically
interesting sits *outside* the drug pocket, which is a useful surprise. And ChEMBL holds
thousands of measured potencies for it, so docking can be checked against something real.

## What was verified, and how

Every number in the slides, the handout and the notebook prose was produced by running the
code in this repository, not quoted from memory.

| Check | Result |
| --- | --- |
| Cross-check against an independent preparation route | −11.64 kcal/mol, against −11.5 from MGLTools + Vina 1.1.2 |
| Redocking validation | 0.24 Å RMSD from the crystal pose |
| Box agreement between Meeko and an MGLTools session | Centre within 1.5 Å, sizes within 2 Å |
| Full ZINC screen (89 compounds) | `data/zinc89_vina_results.csv` |
| Potency benchmark (24 compounds) | `data/bench_results.csv` |
| Every command in `tool/drugdesign` | Run end to end from an empty working folder |
| Both notebooks | Every cell executed end to end |
| PyMOL script | Runs headless, renders both figures |

## The data files

| File | Rows | What it is |
| --- | --- | --- |
| `chembl_era_ic50_raw.csv` | 3,990 | Every `=` IC50 measurement for CHEMBL206, as pulled from ChEMBL. The notebook's fallback when the API is slow. |
| `chembl_era_curated.csv` | 2,753 | One median IC50 per molecule, with RDKit properties and Lipinski / Veber / PAINS flags. |
| `bench_selection.csv` | 24 | The property-matched potent and weak sets. |
| `bench_results.csv` | 24 | Their Vina scores, best isomer per molecule. |
| `zinc89_vina_results.csv` | 89 | The course's ZINC library, docked. |
| `zinc89_ligands_pdbqt.zip` | 89 | The ligand PDBQTs themselves, with their ZINC IDs. |
| `rec.pdbqt`, `rec.box.txt` | — | The prepared receptor and its box. |
| `lig_xtal.sdf`, `lig_xtal.pdbqt`, `redock_poses.sdf` | — | The co-crystal ligand and its redocked poses. |

## The toolchain

| Tool | Version | Replaces |
| --- | --- | --- |
| AutoDock Vina | 1.2.7 | 1.1.2 — `--log` was removed, `--config` takes the box |
| Meeko | 0.8.0 | MGLTools, for both receptor and ligand preparation |
| Scrubber (`molscrub`) | 0.3.2 | `babel -h`, and it considers pH |
| RDKit | 2026.09 | — |
| PyMOL | 3.2 (`pip install pymol-open-source`) | Building from a tarball |
| py3Dmol | 3.0 | Viewing structures outside the notebook |

## The result the workshop is built around

Twelve compounds that bind the target at 0.1–0.7 nM, against twelve that bind at 12–36 µM —
matched for molecular weight and heavy-atom count so that size cannot do the work.

```
STRONG  (IC50 <= 10 nM)   n=12   mean -7.9   range -10.5 to -4.3
WEAK    (IC50 >= 10 uM)   n=12   mean -6.9   range  -9.7 to -2.6

difference in means: 1.0 kcal/mol
strong compounds in the top 12 by score: 7 / 12   (shuffling gives 6)
best-scoring WEAK compound ranks #3 and outranks 10 of the 12 potent compounds
Spearman correlation between log(IC50) and Vina score: 0.15
```

Five orders of magnitude of real potency, squeezed into about 1 kcal/mol of score. And this
is the favourable case: a validated setup that redocks to 0.24 Å, a well-behaved target, and
sizes matched by hand so that nothing else could explain the result.

None of which is an argument against docking. It is the evidence behind the one claim
participants are asked to take away. A docking score is a cheap filter that is right more
often than chance, and everything valuable in the workflow happens before Vina runs.

## Reproducing the data files

```bash
python -m venv venv && source venv/bin/activate
pip install meeko molscrub rdkit gemmi requests numpy
wget -O vina https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64
chmod +x vina
```

Take Vina as the prebuilt binary above rather than `pip install vina`, which has to compile
against Boost and generally fails. `gemmi` is not optional — Meeko imports it.

Then, from `tool/`:

```bash
./drugdesign setup
./drugdesign pocket --pdb 5U2D --chain A --ligand OBH
./drugdesign prepare --fix
./drugdesign redock
./drugdesign library && ./drugdesign filter
./drugdesign benchmark --rerun
```

On four cores the 24-compound benchmark takes about five minutes and the full 89-compound
screen about twelve. Vina's search and the 3D-shape builder both have a random element, so
a fresh benchmark run gives a gap of between about 1.0 and 1.4 kcal/mol rather than exactly
the stored figure. That spread is worth showing participants: it is the same size as the
effect being measured.

## Running the workshop

Suggested shape for three hours:

| Time | Topic | Format |
| --- | --- | --- |
| 0:00 | The shell, briefly | Demo, inside the notebook |
| 0:15 | The PDB — choosing a target | Notebook A, hands-on |
| 0:45 | Finding the binding site | Notebook A, hands-on |
| 1:05 | PyMOL | Demo |
| 1:20 | Homology models and AlphaFold | Demo |
| 1:35 | ZINC and ligand filtering | Notebook B, hands-on |
| 2:05 | AutoDock Vina | Notebook B, hands-on |

Four of the seven blocks are hands-on, and they cover the three topics where the reasoning
is hard and easy to get wrong. The other three are demos: they read well from the front of
the room, and there is not much to get wrong in them.
