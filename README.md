# Structure-based drug design — half-day workshop

Teaching materials for the structural bioinformatics and drug discovery workshop at Nile
University. Rebuilt for the current toolchain in December 2026.

Three hours. Participants choose a target, judge whether its structure is usable, define a
binding site, filter a compound library, dock it, and measure for themselves how much a
docking score is worth.

## What is here

| Path | What it is |
| --- | --- |
| `notebooks/01_target_and_binding_site.ipynb` | Colab. The PDB, structure quality, pocket detection, defining a box, models vs. structures. |
| `notebooks/02_filter_and_dock.ipynb` | Colab. Receptor prep, redocking validation, ChEMBL, filtering, the benchmark, the screen. |
| `pymol/workshop.pml` | Local PyMOL demo. Fetches 5U2D, shows the pocket and the resistance mutation, writes two figures. |
| `data/` | Everything pre-computed, so no lab depends on a slow or unavailable server. |

Both notebooks open directly in Colab and install everything they need in about 90 seconds.
Nothing has to be installed beforehand except PyMOL, and only for the one demo.

## The target

**5U2D** — estrogen receptor alpha ligand-binding domain, Y537S mutant, with the oxabicyclic
heptene sulfonate OBHS bound. 1.86 Å, R-free 0.215, clashscore 2.4.

It was chosen because it is good on every axis that matters for teaching: a clean structure,
a bound ligand to validate against, a clinically important resistance mutation that sits
*outside* the drug pocket, and thousands of measured potencies in ChEMBL to check docking
against.

## What was verified, and how

Every number in the slides, the handout and the notebook prose was produced by running the
code in this repository, not quoted from memory.

| Check | Result |
| --- | --- |
| Reproduce last year's docking result on the new stack | −11.64 kcal/mol, against −11.5 from MGLTools + Vina 1.1.2 |
| Redocking validation | 0.24 Å RMSD from the crystal pose |
| Box agreement with last year's MGLTools session | Centre within 1.5 Å, sizes within 2 Å |
| Full ZINC screen (89 compounds) | `data/zinc89_vina_results.csv` |
| Potency benchmark (24 compounds) | `data/bench_results.csv` |
| Both notebooks | Every code cell executed end to end |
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

### Things that changed and will catch you out

- **MGLTools no longer installs.** It is Python 2. Meeko does the same job in one command and
  derives the grid box from a bound ligand, which removes the hand-entered coordinates that
  used to be the most error-prone step in the course.
- **`pip install vina` usually fails.** It compiles against Boost. Use the static binary from
  the GitHub releases page, which is what the notebook does.
- **ZINC cannot be scripted any more.** `zinc.docking.org` and `zinc15.docking.org` both sit
  behind a browser check, so the old `wget` instructions return a captcha page. Use the site
  by hand to assemble a library once, and ChEMBL or PubChem for anything reproducible.
- **ChEMBL is slow.** A page of 1,000 activities takes 30–60 seconds and sometimes times out.
  Notebook B falls back to `data/chembl_era_ic50_raw.csv` automatically.
- **Meeko refuses to guess.** It stops on alternate locations and on residues with missing
  atoms. This is deliberate and the notebook treats the error as a teaching moment rather than
  hiding it behind flags.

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

Five orders of magnitude of real potency, compressed into about 1 kcal/mol of score — with a
validated setup that redocks to 0.24 Å, on a well-behaved target, with sizes matched by hand.

This is not an argument against docking. It is the evidence behind the one claim the workshop
asks participants to carry away: a docking score is a cheap filter that is right more often
than chance, and the value of the workflow lies in the judgement exercised before Vina runs.

## Reproducing the data files

```bash
python -m venv venv && source venv/bin/activate
pip install meeko molscrub rdkit gemmi requests numpy
wget -O vina https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64
chmod +x vina
```

Then run the cells of `notebooks/02_filter_and_dock.ipynb` in order. On four cores the full
89-compound screen takes about 12 minutes and the 24-compound benchmark about 5.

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

Two of the seven blocks are hands-on, and they are the two where the reasoning is hard and
easy to get wrong. The rest are demos, because they are the parts that read well and are
difficult to get wrong.
