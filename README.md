# Structural Biology & Bioinformatics in Drug Design — Workshop 2026

Teaching materials for the structural bioinformatics and drug design workshop,
Nile University, ITCS School, Biomedical Informatics.

Three hours, six stop points, one continuous worked case. Each stop point pairs its theory
with the hands-on work for the same topic, and is self-contained, so a different instructor
can deliver each one.

## What is here

| Path | What it is |
|---|---|
| `handout.md` | The participant handout: theory and every command, in order, for all six stop points |
| `workbook.md` | The participant workbook: decisions, interpretation exercises, checkpoints and the final candidate selection report |
| `instructor/instructor_notes.md` | Instructor notes: timing, delivery, checkpoint answers, common difficulties, and every verified reference value. One self-contained section per stop point |
| `slides/workshop_2026.pptx` | The deck, in six marked sections, with speaker notes |
| `scripts/` | The Python used at each stop point. Invoked by the commands in the handout; participants are not asked to read it |
| `pymol/stop4_pymol.pml` | The stop 4 PyMOL sequence, the same commands the handout prints one at a time |
| `data/` | Every result pre-computed, so no part of the day depends on a slow or unavailable server |

## The six stop points

| # | Stop point | Scripts | Time |
|---|---|---|---|
| 1 | Proteins and protein structure | `s1_fetch_structure.py`, `s1_structure_levels.py`, `s1_split_receptor.py` | 20 min |
| 2 | Drug design, and where computing fits | `s2_target_data.py`, `s2_ligand_profile.py` | 15 min |
| 3 | Protein and ligand databases | `s3_structure_quality.py`, `s3_find_structures.py`, `s3_get_compounds.py`, `s3_filter_compounds.py`, `s3_select_candidates.py` | 45 min |
| 4 | PyMOL | `s4_pocket_residues.py`, `pymol/stop4_pymol.pml` | 25 min |
| 5 | Homology modelling and predicted structures | `s5_alphafold_check.py` | 20 min |
| 6 | Molecular docking | `s6_prepare_xtal_ligand.py`, `s6_redock_rmsd.py`, `s6_dock_set.py`, `s6_collect_scores.py`, `s6_analyse_results.py`, `s6_screen_report.py` | 55 min |

Plus a ten-minute break after stop 3.

## The case

**PDB 5U2D** — the ligand-binding domain of estrogen receptor alpha (ERα), carrying the
**Y537S** resistance mutation, with the compound **OBHS** bound. 1.86 Å, R-free 0.215,
clashscore 2.4.

It was chosen because it gives a teaching workshop everything it needs: a clean structure, a
bound ligand to validate docking against, a clinically important resistance mutation that
sits *outside* the drug pocket, and thousands of measured potencies in ChEMBL to test the
method against.

## Setup

```bash
git clone https://github.com/Sherouk133/Drug-Design.git
cd Drug-Design
```

```bash
python3 -m venv venv && source venv/bin/activate
pip install rdkit requests numpy scipy meeko molscrub gemmi pymol-open-source py3Dmol
wget -O vina https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64
chmod +x vina && ./vina --version
```

Clone first — every command is run from inside the cloned folder and calls a script from
`scripts/`, so nothing works before the folder exists. `scipy` is in that list because Meeko
0.9 needs it and does not declare it; without it the receptor preparation at stop 6 fails.
Meeko 0.8 and 0.9 both work and give identical results.

The handout's setup section carries the same commands with explanations. On Google Colab,
prefix each shell command with `!`.

## Toolchain

| Tool | Version | Replaces |
|---|---|---|
| AutoDock Vina | 1.2.7 | 1.1.2 — `--log` removed, the box comes from `--config` |
| Meeko | 0.8 or 0.9 | MGLTools, for both receptor and ligand preparation. Verified on both; 0.9 additionally needs `scipy` |
| Scrubber (`molscrub`) | 0.3.2 | `babel -h`, and it considers pH |
| RDKit | 2026.09 | — |
| PyMOL | 3.x via `pip install pymol-open-source` | Building from a tarball |

### Changes that will catch out anyone following older notes

- **MGLTools no longer installs.** It is Python 2. Meeko does the same job in one command and
  derives the grid box from the bound ligand, which removes the hand-entered coordinates that
  used to be the most error-prone step in the course.
- **`pip install vina` usually fails.** It compiles against Boost. Use the static binary from
  the GitHub releases page.
- **ZINC15 cannot be scripted.** `zinc.docking.org` and `zinc15.docking.org` sit behind a
  browser check, so the old `wget` instructions return a captcha page. Use ZINC22 at
  `cartblanche22.docking.org` by hand, and ChEMBL or PubChem for anything reproducible.
- **ChEMBL is slow.** A page of 1,000 activities takes 30–60 seconds and sometimes times out.
  The compound script falls back to `data/chembl_era_ic50_raw.csv` automatically.
- **Meeko refuses to guess.** It stops on alternate locations and on residues with missing
  atoms. This is deliberate, and stop 6 treats the error as a teaching moment rather than
  hiding it behind flags.

## Verification

Every number in the handout, the workbook, the slides and the instructor notes was produced by
running the scripts in this folder on the current toolchain, not quoted from memory.

| Check | Result |
|---|---|
| Redocking the co-crystal ligand | −11.64 kcal/mol, 0.24 Å RMSD from the crystal pose |
| Box derived by Meeko vs. the previous MGLTools box | centre within 1.5 Å, sizes within 2 Å |
| ChEMBL pull and curation | 3,990 measurements → 2,753 molecules |
| Filtering | 724 of 2,753 removed; 246 potent compounds among them |
| 24-compound benchmark, docked | 7 of 12 potent in the top 12; Spearman +0.13 |
| 89-compound screen | `data/zinc89_vina_results.csv`; 17% score better than −9 |
| AlphaFold model vs. crystal | 1.16 Å backbone RMSD over the domain |
| Slide deck | validates clean; every slide rendered and checked |

## Data files

| File | What it is |
|---|---|
| `chembl_era_ic50_raw.csv` | 3,990 `=` IC50 measurements for CHEMBL206, as pulled from ChEMBL |
| `compounds_curated.csv` | 2,753 molecules, one median IC50 each, with RDKit properties and Lipinski / Veber / PAINS flags |
| `compounds_filtered.csv` | 2,029 molecules surviving the three filters |
| `candidates.csv` | The 24 size-matched potent and weak compounds |
| `candidates_scores.csv` | Their Vina scores, best isomer per molecule |
| `candidates_results.csv` | Scores joined to measured potency, ranked |
| `zinc89_vina_results.csv` | The course's 89-compound library, docked |
| `zinc89_ligands_pdbqt.zip` | Those ligands' PDBQTs |
| `zinc_ids.tsv` | The ZINC IDs behind that library |
| `5U2D.pdb`, `5U2D_entry.json` | The crystal structure and its RCSB metadata, so stop 1 works without a download |
| `rec.pdbqt`, `rec.box.txt` | The prepared receptor and its box |
| `ligand_xtal.sdf`, `redock_poses.sdf` | The co-crystal ligand and its redocked poses |

## The claim the workshop is built around

Twelve compounds binding at 0.01–0.10 nM, against twelve binding at 12–61 µM, matched by hand
for molecular weight and heavy-atom count so that size cannot do the work:

```
STRONG  (IC50 <= 10 nM)   n=12   mean -6.61   range -8.51 to -4.55
WEAK    (IC50 >= 10 uM)   n=12   mean -5.97   range -8.77 to -2.76

difference in means: 0.64 kcal/mol
potent compounds in the top 12 by score: 7 / 12   (chance gives 6)
the best-scoring compound in the set is a 12.6 uM binder, ranked #1
Spearman correlation between log(IC50) and Vina score: +0.13
```

Seven orders of magnitude of real potency, compressed into about 0.6 kcal/mol of score — with
a validated setup that redocks to 0.24 Å, on a well-behaved target, with sizes matched by hand.

This is not an argument against docking. It is the evidence behind the one claim the workshop
asks participants to carry away: a docking score is a cheap filter that is right more often
than chance, and the value of the workflow lies in the judgement exercised before Vina runs.
