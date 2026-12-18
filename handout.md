# Structural Biology & Bioinformatics in Drug Design
## Workshop handout — 2026 edition

Nile University · ITCS School · Biomedical Informatics

---

## How this workshop is organised

Three hours, six stop points. Each stop point covers one topic and is delivered by a
different instructor. Each one begins with the theory for that topic and goes straight into
the technical work for the same topic, so you never meet an idea more than a few minutes
before you use it.

| # | Stop point | Theory | Technical | Total |
|---|---|---|---|---|
| 1 | Proteins and protein structure | 10 min | 10 min | 20 min |
| 2 | Drug design: what it is and where computing fits | 9 min | 6 min | 15 min |
| 3 | Protein and ligand databases | 15 min | 30 min | 45 min |
| — | *Break* | | | 10 min |
| 4 | PyMOL | 8 min | 17 min | 25 min |
| 5 | Homology modelling and predicted structures | 8 min | 12 min | 20 min |
| 6 | Molecular docking | 15 min | 40 min | 55 min |

### One case, all day

Every stop point works on the same target and the same compounds. Nothing here is a toy
example, and each stop point hands the next one something concrete.

> **The problem.** Around 70% of breast cancers grow because **estrogen receptor alpha
> (ERα)** tells them to. Drugs such as tamoxifen and fulvestrant block it. In some patients
> the tumour stops responding, and sequencing often shows a single change in the receptor:
> tyrosine 537 has become a serine — **Y537S**. We are going to understand that receptor
> well enough to look for molecules that bind it, and to say honestly how much our
> computational opinion is worth.

| Stop point | Hands on to the next one |
|---|---|
| 1 | `5U2D.pdb`, and the decision that chain A is the protein |
| 2 | The bound ligand's identity and property profile |
| 3 | A verdict on the structure, and `candidates.smi` — the compounds to dock |
| 4 | `pocket_residues.txt` — the residues lining the site |
| 5 | A decision: dock into the experimental structure, not the predicted model |
| 6 | Docking scores, and a candidate selection report |

### What you need

A terminal and Python 3.9 or newer. Everything else is installed by one command in the
setup section below. If you are working on Google Colab instead of your own machine, put an
exclamation mark in front of every shell command (`!python3 scripts/...`) and the commands
are otherwise identical.

Three files accompany this handout:

- **the workbook** — where you write your answers, decisions and final report
- **the `scripts/` folder** — the Python used at each stop point, invoked by the commands
  printed here. You are not expected to read the Python; run it and read its output.
- **the `data/` folder** — pre-computed copies of every result, so that no part of the day
  depends on a slow or unavailable server

---

## Setup — run this once, before stop 1

### Step 1 — get the materials

**Do this first.** Every command in this handout is run from inside the materials folder and
calls a script from its `scripts/` folder, so nothing works until the folder exists.

```bash
git clone https://github.com/Sherouk133/Drug-Design.git
cd Drug-Design
```

Check that you are in the right place before going on:

```bash
ls
```

You should see `data`, `handout.md`, `instructor`, `pymol`, `scripts`, `slides` and
`workbook.md`. If `ls` shows something else, you are in the wrong folder — `cd Drug-Design`
again from wherever you ran `git clone`.

Every later command in this handout assumes you are in this folder and that the environment
from step 2 is active. If a command fails with `can't open file '.../scripts/...'`, you are
in the wrong folder: run `pwd` and `cd` back.

> If `git` is not installed, download the ZIP from the repository page instead ("Code" →
> "Download ZIP"), unzip it, and `cd` into the unzipped folder. The folder will be called
> `Drug-Design-main`.

### Step 2 — install the toolchain

From inside the materials folder:

```bash
python3 -m venv venv
source venv/bin/activate
pip install --upgrade pip
pip install rdkit requests numpy scipy meeko molscrub gemmi pymol-open-source py3Dmol
```

The `source venv/bin/activate` line has to be re-run in every new terminal window. You can
tell it worked because the prompt gains a `(venv)` prefix.

> **Do not leave out `scipy`.** Meeko 0.9 needs it to find bonds between residues, but does
> not declare it as a dependency, so pip will not install it on its own. Without it, the
> receptor preparation at stop 6 stops with `ModuleNotFoundError: No module named 'scipy'`.

### Step 3 — download AutoDock Vina

Still from inside the materials folder:

```bash
wget -O vina https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64
chmod +x vina
./vina --version
```

That last command must print `AutoDock Vina v1.2.7`. The download URL redirects to
`forlilab/AutoDock-Vina` on its own — that is the project's new home, and `wget` follows it.

### Step 4 — check everything is there

```bash
python3 -c "import rdkit, meeko; print('rdkit', rdkit.__version__, '| meeko', meeko.__version__)"
mk_prepare_receptor.py --help | head -n 3
scrub.py --help | head -n 3
```

The first line should report RDKit 2026.x and Meeko 0.8 or 0.9 — either version works, and
both give the identical grid box and the identical redocking score. The other two commands
only need to print their usage text; if either says `command not found`, the environment is
not active.

> **Why the binary and not `pip install vina`.** The pip package compiles against the Boost
> C++ libraries and fails on many machines. The binary from the official releases page is
> the same program and always works.

### What changed since the previous edition of this workshop

| Then | Now | Why |
|---|---|---|
| MGLTools for receptor prep and the grid box | **Meeko** (`mk_prepare_receptor.py`) | MGLTools is Python 2 and no longer installs. Meeko does the same job in one command and derives the box from the bound ligand |
| AutoDock Vina 1.1.2, box as six numbers, `--log` | **Vina 1.2.7**, `--config <file>`, no log file | `--log` was removed; the score is now inside the output PDBQT |
| `babel -h` to add hydrogens | **Scrubber** (`scrub.py --ph 7.4`) | Charge state at physiological pH changes docking results; `babel -h` ignored pH entirely |
| `wget` from ZINC15 | ZINC15 cannot be scripted; use **ChEMBL** or **PubChem** | `zinc.docking.org` now sits behind a browser check, so scripted downloads return a captcha page. For purchasable 3D libraries use ZINC22 at `cartblanche22.docking.org` by hand |
| SWISS-MODEL alone | SWISS-MODEL **and AlphaFold DB** | A predicted structure now exists for essentially every protein in UniProt |

### A short note on the shell

Six commands cover everything today.

| Command | What it does |
|---|---|
| `pwd` | print working directory — *where am I?* |
| `ls` | list what is here (`ls -lh` with sizes) |
| `cd` | change directory (`cd ..` goes up one) |
| `head`, `cat` | print the first lines of a file, or all of it |
| `grep` | find the lines of a file that contain something |
| `wget` | download a file |

Two warnings. `rm` has no recycle bin — a deleted file is gone. And in a notebook, `!cd`
does not persist between cells; use `%cd`.

---

# Stop 1 — Proteins and protein structure

**20 minutes · 10 theory, 10 technical**

## Theory

### What a protein is

A protein is a chain of **amino acid residues** joined by peptide bonds. There are 20 of
them, and the order they come in determines everything else. Proteins are the working parts
of the cell: enzymes, receptors, transporters, antibodies, structure.

**Structure determines function**, and this is not a slogan. A drug works by physically
fitting into a specific place on a specific protein. If you do not know the shape of that
place, you cannot design anything to fit it.

### The four levels

| Level | What it is | Held together by | Why a drug designer cares |
|---|---|---|---|
| **Primary** | The sequence of amino acids | Peptide bonds (covalent) | What you search databases with, and what a predicted model is built from |
| **Secondary** | Local folded shapes: **α-helix**, **β-sheet**, loops | Hydrogen bonds between *backbone* atoms | Pockets are walled by helices or sheets; loops are where structures are least reliable |
| **Tertiary** | The full 3D fold of one chain | Interactions between *side chains* | **This is where the pocket is.** It is what you dock into |
| **Quaternary** | Several chains assembled together | The same interactions, between chains | Tells you whether you picked the right chain, and whether the real site is at an interface |

- **Primary.** Change one residue and you can change everything. Sickle-cell anaemia is one
  glutamate replaced by a valine in haemoglobin. Today's case is exactly this kind of change:
  one tyrosine replaced by one serine, and a drug stops working.
- **Secondary.** In an **α-helix** the C=O of one residue hydrogen bonds to the N–H of the
  residue four positions further along. In a **β-sheet** separate stretches of chain line up
  side by side, parallel or antiparallel, hydrogen bonded across the backbone, with side
  chains projecting above and below. Both are backbone-only patterns.
- **Tertiary.** Side chains now do the work: hydrophobic residues bury themselves away from
  water, charged ones pair up, cysteines can form disulfide bridges. The result is a fold
  with a greasy interior, and small cavities in that interior are where small molecules bind.
- **Quaternary.** Many proteins only work as assemblies. ERα works as a **dimer**.

### How structures are determined

| Method | Typical use | What to watch |
|---|---|---|
| **X-ray crystallography** | Most PDB entries; best for small-molecule complexes | Resolution; the protein has to crystallise |
| **Cryo-EM** | Large complexes, membrane proteins | Local resolution varies across the map |
| **NMR** | Small proteins, dynamics | Gives an ensemble, not one structure |
| **Prediction (AlphaFold)** | Anything with no structure | Confidence varies per region — stop 5 |

### How a structure is drawn

Four representations, each answering a different question:

- **Cartoon** — helices as coils, strands as arrows, loops as lines. *What is the fold?*
- **Lines** — thin lines per residue, cheap to render. *Everything at once.*
- **Sticks** — every bond as a rod. *What is this residue touching?*
- **Surface** — the outer shape. *What is the shape of the hole my drug must fit?*

### What makes protein structure hard

Prediction from sequence; **flexibility**, because a protein is not a statue; large
assemblies; and the fact that a crystal structure is **one snapshot of one state**. Hold on
to that last point: everything computed today rests on a single frozen picture of a molecule
that in reality is moving.

## Technical steps

### 1.1 Download the structure

```bash
python3 scripts/s1_fetch_structure.py 5U2D
```

This writes `5U2D.pdb` and prints the title, the experimental method, and a census of the
record types in the file. Look at the census: `SEQRES` is the primary structure, `HELIX` and
`SHEET` the secondary, `ATOM` the coordinates, and `HETATM` everything that is not protein.

Look at the raw file yourself before trusting any program with it:

```bash
head -n 5 5U2D.pdb
grep -c ATOM 5U2D.pdb
grep HETATM 5U2D.pdb | head -n 3
```

### 1.2 Read the four levels off the file

```bash
python3 scripts/s1_structure_levels.py 5U2D.pdb
```

Read the output section by section. You are looking for four things:

1. **Primary** — four chains. Two of about 250 residues, two of 13. Note that difference.
2. **Secondary** — roughly 79% helix and under 4% strand. This domain is a bundle of about
   twelve helices with a cavity in the middle, so the walls of our pocket will be helices.
3. **Tertiary** — chain A has 246 of its 257 residues modelled, numbered 305–553. Gaps in
   the numbering are residues the experiment could not see.
4. **Quaternary** — the hetero groups are `OBH` (our ligand) and `HOH` (water), and `OBH` is
   present in chains A and B only.

The last block prints residue 537 in each chain. It is **SER**, where the normal receptor
has **TYR**: the Y537S resistance mutation.

### 1.3 Decide what your protein is, and keep only that

Four protein chains, for a receptor that works as a dimer:

- **A and B** — the two copies of the ligand-binding domain. This is the real quaternary
  structure.
- **C and D** — thirteen residues each, numbered in the 680s. These are not part of the
  receptor: they are short **coactivator peptides** added by the crystallographers because
  the receptor only holds its active shape when something is docked on its surface.

So the file contains three different things, and the protein is one of them. Keep one copy of
the ligand-binding domain and nothing else:

```bash
python3 scripts/s1_split_receptor.py 5U2D.pdb --chain A --ligand OBH
```

This writes `receptor_raw.pdb` (1,971 atoms) and `ligand_xtal.pdb` (31 atoms), and prints
what it discarded. Copy that list into the workbook — it is the first entry of your methods.

| Thrown away | Why |
|---|---|
| Chain B | A second copy of the same thing. Docking into the gap between A and B produces a beautiful, meaningless result |
| Chains C and D | Not the protein. A pocket beside a crystallisation peptide is an artefact of the experiment |
| 347 water atoms | The standard first assumption — see the warning below |

The script also warns that five residues in chain A have **alternate locations**: the
experiment saw two positions for the side chain. Note them; stop 6 will stop and ask about
them.

> **About the water.** We deleted every water molecule, which is the standard starting
> assumption and is sometimes wrong. Some pockets contain a structural water that bridges the
> ligand to the protein; delete it and the answer changes. The ERα pocket is greasy and
> water-poor, so dropping them is defensible here. The habit to build is not "always delete
> water" — it is **say out loud what you removed and why**, every time.

### Checkpoint 1 → workbook

---

# Stop 2 — Drug design: what it is, and where computing fits

**15 minutes · 9 theory, 6 technical**

## Theory

### Where structure sits in bioinformatics

Bioinformatics began as the management and analysis of sequence data. It now means the
databases, algorithms and statistics used to make sense of biological data of every kind:
sequence mapping, primer design, predicting gene products, phylogenetics, **predicting
protein structure**, **molecular modelling**, modelling cells and tissues, and **discovering
and designing drugs**. The last three are ours.

**Structural bioinformatics** is the part that works with coordinates rather than letters: it
asks how molecules interact in space. A drug binding its target is an interaction in space.

### What drug design is

> **Drug design**, or *rational* drug design, is the search for new medicines based on
> knowledge of a **biological target**. The drug is usually a small organic molecule that
> switches the function of a biomolecule — most often a protein — on or off, to the patient's
> benefit. It is designed to be **complementary in shape and charge** to the site it binds.

Three words in that definition do real work:

- **Target.** You are not designing a drug for a disease, but for a specific protein, and the
  whole project rests on the claim that this protein matters in that disease. Choosing it is
  a biological judgement, not a computational one.
- **Complementary.** Shape *and* charge: a greasy group in a greasy pocket, a donor opposite
  an acceptor, a negative charge beside a positive one. Complementarity is the entire
  physical basis of what is computed today.
- **Benefit.** Binding is necessary and nowhere near sufficient. A compound also has to get
  into the body, reach the target, stay long enough, avoid other proteins, and not poison
  anyone.

### How a campaign actually runs

| Phase | What happens | Roughly how long |
|---|---|---|
| **Target identification** | Pick the protein: genetics, biology, disease data | 1–2 years |
| **Target validation** | Show that switching it really changes the disease | 1–2 years |
| **Hit identification** | Find molecules that bind — HTS, fragments, **virtual screening** | 1 year |
| **Hit to lead** | Confirm the hits are real, kill the artefacts | 1 year |
| **Lead optimisation** | Make them potent, selective, absorbable, non-toxic | 2–3 years |
| **Preclinical and clinical** | Animals, then phase I–III | 6–9 years |

Roughly 10–15 years and over a billion dollars per approved drug, and about **90% of
compounds entering clinical trials fail**.

**Today's work lives in one box: hit identification.** The task is to take a library of
compounds and get the plausible ones to the top of the list, so experiments are spent on 50
compounds instead of 5,000. That is genuinely useful, and it is *all* it is. Most of the harm
done with docking comes from claiming more.

### Computer-aided drug design

CADD splits in two by one question: **do you have a structure of the target?**

**A. Structure-based drug design (SBDD)** — you know the shape of the site, so you can reason
about what fits it. Its classic steps are the backbone of this workshop:

1. Determine the protein structure — *stops 1 and 3*
2. Or build a model where there is none — *stop 5*
3. Identify the binding pocket — *stop 4*
4. Choose a scoring function — *stop 6*
5. Dock ligands into the pocket — *stop 6*
6. Screen a library — *stop 6*
7. Visualise and interpret the interactions — *stops 4 and 6*

**B. Ligand-based drug design (LBDD)** — with no 3D structure you reason from molecules known
to work, on the principle that similar molecules behave similarly:

- **Similarity searching** — find catalogue compounds resembling a known active
- **Pharmacophore modelling** — abstract the actives into a pattern of features (a donor here,
  a ring 5 Å away, a hydrophobe there) and search for anything matching it
- **QSAR and machine learning** — fit a model from structure to measured activity. As good as
  the data behind it, and no better

Real projects run on both rails. Today is SBDD because the structure is excellent — but the
compounds screened at stop 3 come with **measured activities**, which is LBDD's raw material.

### Docking, in one paragraph, before stop 6

Docking takes a rigid receptor and a flexible small molecule, searches the ligand's possible
positions and conformations inside a defined box, and scores each one with a fast approximate
function. Out comes a pose and a number in kcal/mol. Stop 6 measures what that number is
worth rather than assuming it.

## Technical steps

### 2.1 Find out what is already known about the target

```bash
python3 scripts/s2_target_data.py CHEMBL206
```

CHEMBL206 is ERα. **This call takes one to two minutes** — ChEMBL is slow. Expect roughly
26,000 recorded activity measurements, of which about 7,700 are IC50 values, and 17 approved
drugs acting on the target.

Two consequences shape the rest of the day:

1. **We can test ourselves.** At stop 6 we dock compounds whose real potency is known and see
   whether docking could have told them apart. Almost no project gets that luxury.
2. **No new drug will be found this afternoon.** Thousands of chemists have been here. The
   goal is the method, honestly applied.

### 2.2 Profile the compound that is already in the pocket

The most informative molecule in any project is the one already bound to the structure.

```bash
python3 scripts/s2_ligand_profile.py OBH
```

This looks `OBH` up in the PDB's chemical component dictionary, prints its chemical name,
formula and SMILES, writes `ligand_reference.smi` and `ligand_reference.png`, and compares it
with the natural hormone and three marketed ERα drugs.

Open the picture and look at the molecule:

```bash
xdg-open ligand_reference.png     # or just open the file from your file manager
```

Two phenol rings with hydroxyls at opposite ends, a rigid bicyclic core holding them apart,
and a sulfonate ester on the side. Those two hydroxyls at that spacing are the signature of an
ERα ligand — estradiol, the natural hormone, has exactly that arrangement, and the pocket has
a hydrogen-bonding partner waiting at each end. That is complementarity, readable off the
picture.

### 2.3 Read the property table, and the Lipinski verdict

The script prints MW, logP, hydrogen-bond donors and acceptors, TPSA, rotatable bonds, heavy
atoms and ring count, then applies **Lipinski's rule of five**: MW ≤ 500, logP ≤ 5, donors
≤ 5, acceptors ≤ 10, with one violation allowed.

Expect something close to this:

| Compound | MW | logP | Lipinski |
|---|---|---|---|
| OBH (bound in the structure) | 438.5 | 3.78 | passes |
| estradiol (hormone) | 272.4 | 3.61 | passes |
| tamoxifen (oral) | 371.5 | 6.00 | passes with one violation |
| raloxifene (oral) | 473.6 | 6.08 | passes with one violation |
| fulvestrant (injected) | 606.8 | 8.68 | **FAILS** |

**Fulvestrant fails badly — and fulvestrant is an approved drug, given to patients, for this
exact target.** It fails because it is not a tablet: it is injected into muscle, so oral
absorption was never the point.

> A filter is a statement about **what you are looking for**, not a verdict on whether a
> molecule is any good. Lipinski describes oral absorption; applied to an injectable it is
> simply the wrong question. Before filtering anything, finish the sentence: *"I am filtering
> on this because I want ___."* Stop 3 leans on this heavily.

### Checkpoint 2 → workbook

---

# Stop 3 — Protein and ligand databases

**45 minutes · 15 theory, 30 technical**

## Theory

### Macromolecule databases

| Database | What it holds | Use it for |
|---|---|---|
| **PDB** (`rcsb.org`) | Every experimentally determined structure | The structure you dock into |
| **UniProt** (`uniprot.org`) | Sequences, function, variants, cross-references | Finding your protein's accession, and every structure of it |
| **SCOP / CATH** | Structural and evolutionary classification of folds | Finding relatives of a fold |
| **AlphaFold DB** | Predicted structures for essentially all of UniProt | When there is no experimental structure — stop 5 |

#### How an X-ray structure is made, and the numbers that come out of it

The protein is crystallised, X-rays are fired through the crystal, and the diffraction pattern
is recorded. The researcher builds an atomic model and calculates the diffraction pattern that
model would produce, then compares it with the observed one.

| Number | What it measures | What to want |
|---|---|---|
| **Resolution** | The level of detail in the diffraction data: how close two points can be and still be counted as two | ≤ 2.0 Å comfortable; 2.0–2.5 Å usable; 2.5–3.0 Å side chains uncertain; > 3.0 Å do not trust side-chain positions |
| **R-value** | How well the simulated pattern matches the observed one. A random set of atoms gives 0.63; a perfect model gives 0 | typically about 0.20 |
| **R-free** | The same comparison against ~10% of the data deliberately held out of refinement, so it cannot be over-fitted | typically about 0.26; ≤ 0.25 is good, > 0.30 is a problem |
| **R-free − R-work** | The gap between the two | ≤ 0.05; a wide gap suggests over-fitting |
| **Clashscore** | Atoms overlapping where they physically cannot | ≤ 5 |
| **Ramachandran outliers** | Backbone angles that are not physically sensible | 0%; above 0.5% is a warning |

**R-free is the one to trust**, because it is the only one the model was not fitted to.

#### Choosing a structure, as opposed to taking the first one

The PDB has over 450 X-ray entries that mention ERα. They are not interchangeable. What you
actually need is:

1. good enough numbers — resolution, R-free, clashscore;
2. **the right part of the protein**, at usable length, not a fragment;
3. **a drug-like ligand bound in the site you care about**, so you can prove your docking
   reproduces a pose somebody measured;
4. a construct you can defend — wild type or a mutant you meant to choose.

The highest resolution entry almost never satisfies all four.

### Small-molecule databases

| Database | What it is good for | Can you script it? |
|---|---|---|
| **ChEMBL** | Measured activities against your target — actives **and** inactives | Yes, open REST API |
| **PubChem** | Very broad; bioassay data; property lookups | Yes, open PUG-REST API |
| **ZINC22** | Commercially available compounds, ready-made 3D | Partly: `cartblanche22.docking.org` in a browser. The old ZINC15 scripted downloads now return a captcha page |
| **BindingDB** | Curated binding affinities | Yes |
| **DrugBank** | Approved drugs and their targets | Licence needed for bulk use |
| **COCONUT, LOTUS** | Natural products | Yes |

ChEMBL is the one that matters today, because it gives measured potencies. A set of compounds
whose activity you already know is the only way to find out whether your docking is telling
you anything.

### Curation: one number per molecule

The same compound is measured many times, in different assays, by different groups. Before
anything else you must decide what one number per molecule means. We take the **median**:
blunt, but it does not hide the spread. Where a compound's own measurements span two orders
of magnitude, no single number is honest, and you should know how often that happens.

### The three filters, and what each one is actually for

| Filter | Rule | What it is about |
|---|---|---|
| **Lipinski's rule of five** | MW ≤ 500, logP ≤ 5, HBD ≤ 5, HBA ≤ 10; one violation allowed | **Oral absorption**, not binding. A compound that fails can bind beautifully; it may just not survive being swallowed |
| **Veber** | rotatable bonds ≤ 10, TPSA ≤ 140 Å² | Also oral bioavailability. The rotatable-bond term doubles as a flag for floppy molecules that dock badly |
| **PAINS** | Substructures that come up as hits in assay after assay | Frequent false positives — reactivity, aggregation, interference. A **warning**, not a verdict |

A filter is a statement of what you are willing to lose. Know the size of the loss before you
pay it — you will measure it in a moment.

## Technical steps

### 3.1 Judge the structure you already have

```bash
python3 scripts/s3_structure_quality.py 5U2D
```

Expect: X-ray diffraction, 1.86 Å, R-free 0.215, R-free − R-work 0.046, clashscore 2.4, 0%
Ramachandran outliers, 0.45% rotamer outliers. Every number is in the "good" band, so nothing
here disqualifies the entry.

Try it on something else, to see what a worse entry looks like:

```bash
python3 scripts/s3_structure_quality.py 1ERE
python3 scripts/s3_structure_quality.py 3ERT
```

> **Not finding a number is not the same as the number being fine.** When a field comes back
> `n/a`, the deposition does not carry it. Open the entry page and read the validation report
> slider graphic: `https://www.rcsb.org/structure/5U2D`.

### 3.2 Choose a structure from the database, rather than accepting one

Run this twice, and compare the two tables before reading on.

```bash
python3 scripts/s3_find_structures.py P03372 --show 10
```

```bash
python3 scripts/s3_find_structures.py P03372 --show 10 --min-length 200
```

P03372 is ERα's UniProt accession. The first command asks for X-ray entries at ≤ 2.5 Å that
contain at least one ligand, sorted by resolution. It returns entries at 1.10–1.25 Å — and
every one of them is a **14-3-3 protein** crystallised with a *thirteen-residue peptide* of
ERα. They are beautiful structures of somebody else's protein.

The second command adds one condition: the chain of *your* protein must be longer than 200
residues. Now you get real ligand-binding domain structures at 1.33–1.55 Å.

That is the lesson of this stop point. A database search returns what you asked for, not what
you meant. Our 5U2D is 1.86 Å — worse than a dozen entries in either table — and it is still
the right choice, because it has a drug-like ligand bound in the pocket we care about and it
carries the mutation we are studying.

### 3.3 Pull the measured activities

```bash
python3 scripts/s3_get_compounds.py --target CHEMBL206 --type IC50 --pages 4
```

**This is the slow step: one to four minutes.** ChEMBL serves a page of 1,000 records in
30–60 seconds and sometimes times out. If it fails, the script falls back to the course copy
automatically and the day continues. To skip the download entirely:

```bash
python3 scripts/s3_get_compounds.py --cache data/chembl_era_ic50_raw.csv
```

It writes `compounds_raw.csv` (about 3,990 measurements) and `compounds_curated.csv` (about
2,753 molecules, one row each, with properties and flags). Read the curation report: of the
216 molecules measured more than twice, **42 have measurements spanning more than 100-fold**,
and the worst case ranges from 0.6 nM to 31,710 nM. For those compounds, no single number is
honest.

The potency range across the whole set is about nine orders of magnitude.

### 3.4 Filter, and count the cost

```bash
python3 scripts/s3_filter_compounds.py compounds_curated.csv
```

Expect roughly: Lipinski removes 456 compounds (16.6%), Veber 242 (8.8%), PAINS 309 (11.2%);
all three together keep 2,029 of 2,753 molecules and remove 724 (26%).

Then read the second half of the output, which is the point:

- **246 of the compounds just discarded bind at 10 nM or better.** Every molecule in the file
  was synthesised by somebody and measured against this exact target.
- Of the 647 compounds in the set that bind at ≤ 10 nM, **62% survive filtering** — so nearly
  four in ten potent compounds were thrown away.

The filters are not wrong. They simply cannot distinguish "would not work as an oral drug"
from "perfectly good binder that happens to be large or greasy". Before you move on, finish
this sentence in the workbook:

> *"I filtered on ______ because I am looking for ______, and I accept that this discards
> ______."*

If you cannot finish it, you do not yet know why you are filtering.

### 3.5 Choose the compounds to dock — as an experiment, not a list

```bash
python3 scripts/s3_select_candidates.py compounds_filtered.csv
```

This picks the 12 most potent compounds, and for each one finds a **weak** compound of almost
the same size. Docking is biased towards large molecules; matching on size by hand is the only
way to find out whether a score is seeing anything else. Expect the two groups to end up within
about 2 Da and 1 heavy atom of each other.

It writes `candidates.csv` and `candidates.smi` — 24 compounds spanning about seven orders of
magnitude of measured potency, with size controlled.

**Write your prediction in the workbook now, before stop 6:** of the 12 best scores, how many
do you expect to be genuinely potent compounds? Chance gives 6.

### Checkpoint 3 → workbook

---

# Stop 4 — PyMOL

**25 minutes · 8 theory, 17 technical**

## Theory

### What PyMOL is for

py3Dmol and the viewer on the PDB website are for glancing at a structure. **PyMOL** is what
you use for real work and for the figures in a report: it selects, it measures, it renders at
print quality, and it is scriptable, so a figure you made once can be remade exactly.

### The language

Almost everything is one of five kinds of command.

| Kind | Examples |
|---|---|
| **Load** | `fetch 5U2D` · `load 5U2D.pdb` |
| **Show and hide** | `hide everything` · `show cartoon, polymer` · `show sticks, ligand` |
| **Select** | `select pocket, byres (polymer within 4.5 of ligand)` |
| **Colour** | `color grey80, polymer` · `color magenta, ligand and elem C` |
| **Measure, aim, render** | `distance hbonds, a, b, mode=2` · `orient ligand` · `png fig.png, dpi=300, ray=1` |

**Selections are the part worth learning.** They combine with `and`, `or` and `not`, and
`byres (A within X of B)` is how you find a pocket:

| Selection | Means |
|---|---|
| `polymer` | protein and nucleic acid, not water or ligands |
| `chain A` | one chain |
| `resn OBH` | every residue with that three-letter code |
| `resi 537` | residue number 537 |
| `elem C` | every carbon |
| `byres (lbd within 4.5 of ligand)` | whole residues having any atom within 4.5 Å of the ligand |

### Representations, and what each is for

**Cartoon** for the fold. **Sticks** for the residues touching a ligand. **Surface** for the
shape a compound has to fit. **Spheres** to make one atom or residue impossible to miss.
**Lines** when you want everything at once and cheaply.

### Why a pocket's chemistry matters before you dock anything

A pocket lined mostly by Leu, Ile, Val, Ala, Phe, Met and Trp binds by **shape and hydrophobic
contact**. Expect few hydrogen bonds, expect greasy compounds to score well, and expect
polar compounds to be penalised. Knowing this in advance tells you what a sensible pose looks
like — which is how you catch a good score with a nonsense pose behind it.

## Technical steps

### 4.1 List the residues that line the pocket

```bash
python3 scripts/s4_pocket_residues.py receptor_raw.pdb ligand_xtal.pdb
```

Expect **25 residues within 4.5 Å of the ligand**, of which **20 (80%) are hydrophobic**, and
this line:

```
is residue 537 in the pocket? NO - it does not touch the ligand at all
```

The script writes `pocket_residues.txt`, a PyMOL selection string you will use in a moment.

It also compares three ways of placing a docking box:

| Method | Centre is off the true centre by |
|---|---|
| A — around the bound ligand | 0.00 Å (it *is* the reference) |
| B — the average of all 25 lining residues | about 0.7 Å |
| C — the average of 8 residues from one side | about 5.4 Å |

Methods B and C are the *same method*. The only difference is whether the residues surround
the site evenly. On a target with no bound ligand you will have nothing to check against, so
the discipline is: list every residue you can justify, not the handful named in the first
paper you read.

### 4.2 Open PyMOL and build the picture, one command at a time

Start PyMOL:

```bash
pymol
```

Then type these at the PyMOL prompt. Do not paste them all at once — the point is to see what
each one changes.

```
reinitialize
fetch 5U2D, async=0
bg_color white
hide everything
```

Find out what is in the file, from inside PyMOL:

```
print "chains:", cmd.get_chains("5U2D")
print "hetero:", sorted(set(a.resn for a in cmd.get_model("not polymer").atom))
```

Colour by secondary structure, and confirm stop 1's finding that this is a helix bundle:

```
show cartoon, polymer
dss
color grey80, polymer
color firebrick, ss H
color gold, ss S
orient polymer
```

Try the other representations, then come back to cartoon:

```
show surface, polymer
hide surface, polymer
show lines, polymer
hide lines, polymer
```

### 4.3 Name the parts

```
select lbd,     polymer and chain A
select partner, polymer and chain B
select peptide, polymer and chain C+D
select ligand,  resn OBH and chain A
select waters,  resn HOH
select mut,     lbd and resi 537
```

```
print "LBD atoms     :", cmd.count_atoms("lbd")
print "peptide atoms :", cmd.count_atoms("peptide")
print "ligand atoms  :", cmd.count_atoms("ligand")
print "water atoms   :", cmd.count_atoms("waters")
```

### 4.4 The pocket

```
select pocket, byres (lbd within 4.5 of ligand)
hide everything
show cartoon, lbd
color grey90, lbd
show sticks, pocket and not (name C+N+O)
color cyan, pocket and elem C
show sticks, ligand
color magenta, ligand and elem C
util.cnc("ligand")
orient ligand
zoom ligand, 4
```

Print the residues, and compare the list with the one the script produced:

```
iterate pocket and name CA, print("   %s%s" % (resi, resn))
```

### 4.5 The hydrogen bonds

```
distance hbonds, ligand, lbd, mode=2
color black, hbonds
set dash_width, 3
```

Count the dashed lines. There are only a couple — exactly what an 80% hydrophobic pocket
predicts. This compound is held by shape, not by hydrogen bonding.

### 4.6 Where the resistance mutation actually sits

```
show spheres, mut
color orange, mut
set sphere_scale, 0.4, mut
show cartoon, peptide
color limon, peptide
orient lbd
```

Now measure it, rather than judging by eye:

```
distance d1, mut, ligand, mode=4
distance d2, mut, peptide and chain C, mode=4
```

Expect about **7.0 Å** from residue 537 to the nearest ligand atom, and about **6.6 Å** to the
coactivator peptide. So the mutation is **nearer the coactivator peptide than the drug**, and
7 Å puts it well outside the 4.5 Å contact shell — it is not one of the 25 pocket-lining
residues at all. The residue that makes a patient's tumour stop responding to an ERα drug does
not touch the drug. It sits at the end of the last helix of the bundle, on the surface where
coactivator proteins dock — which is why chains C and D are in this crystal in the first
place.

Write down the consequence for stop 6: **a docking score cannot see any of this.** The number
Vina produces is about one pocket and one ligand, and says nothing about what the protein then
does.

### 4.7 Save figures properly

```
orient lbd
png stop4_overview.png, width=1600, height=1200, dpi=300, ray=1
hide labels
orient ligand
zoom ligand, 3
png stop4_pocket.png, width=1600, height=1200, dpi=300, ray=1
```

`ray=1` renders the image rather than grabbing the viewport. Use it for anything that goes
into a report.

### 4.8 If you prefer to run the whole sequence at once

Every command above is in a script, with comments:

```bash
pymol pymol/stop4_pymol.pml
```

It also prints the two distances and writes both figures. Three one-line experiments are
listed at the end of the file; try them.

### Checkpoint 4 → workbook

---

# Stop 5 — Homology modelling and predicted structures

**20 minutes · 8 theory, 12 technical**

## Theory

### Why model at all

Far more genes are known than structures solved. Membrane proteins, ion channels and
transporters are large and hard to crystallise. If your target has no experimental structure,
a model is the only structural information you will get.

### Route 1 — homology (comparative) modelling

**Homology modelling** builds a structure for your sequence using homologous sequences whose
structures are known. The steps are: find templates, align your sequence to one, copy the
backbone where they align, build the loops and side chains where they do not, then refine and
assess.

**SWISS-MODEL** (`swissmodel.expasy.org`) does all of it from a sequence or a UniProt
accession. It remains the right tool when you want a model in a **particular state**, bound to
a particular partner, or built on a template you chose yourself.

Read these numbers before using any model it gives you:

| Number | Range | What it means | What to want |
|---|---|---|---|
| **GMQE** | 0–1 | Expected quality, from the template and the alignment | higher; below ~0.5 is weak |
| **QSQE** | 0–1 | Confidence in the oligomeric arrangement | > 0.7 to rely on it |
| **QMEAN Z-score** | ~ −6 to 2 | How the model compares with real structures of the same size | > −4; near 0 is excellent |
| **Local quality** | 0–1 per residue | Which *parts* are unreliable | regions below 0.6 are not usable |
| **Ramachandran** | % favoured | Are the backbone angles physically sensible | > 90% favoured |
| **Identity to template** | % | The best single predictor of model accuracy | > 30% for a usable fold; > 50% for a usable pocket |

### Route 2 — AlphaFold

**AlphaFold DB** (`alphafold.ebi.ac.uk`) holds a predicted structure for essentially every
protein in UniProt, already computed. For most targets this is now your first look. Two
numbers:

- **pLDDT** (0–100, per atom, stored in the **B-factor column** of the file): local confidence.
  Above 90 is as good as a crystal structure in that region; 70–90 is a reliable backbone with
  uncertain side chains; 50–70 is doubtful; **below 50 means the region is probably disordered
  and the coordinates there mean nothing.**
- **PAE** (Predicted Aligned Error, the blue-and-green plot, in Å): confidence about the
  *relative position of two domains*. High pLDDT in each of two domains with a bad PAE between
  them means both domains are right and their arrangement is not.

### The question this stop point exists to answer

Predicted structures are now good enough that the real question is no longer "is it accurate?"
but **"is it the right kind of object for what I am about to do?"** You will answer that with
measurements rather than opinion.

## Technical steps

### 5.1 Fetch the predicted structure and read its confidence

```bash
python3 scripts/s5_alphafold_check.py P03372 --domain 306-547
```

This downloads the AlphaFold model for ERα, writes `alphafold_P03372.pdb`, and reports pLDDT
in bands across the whole chain and then for the domain you named.

Expect roughly this:

| | mean pLDDT |
|---|---|
| Whole chain (595 residues) | 66.4 — and **46% of residues are below 50** |
| Ligand-binding domain, 306–547 | **92.1** |
| Everything else | 48.9 |

ERα has a long, genuinely disordered N-terminal region, and the prediction says so. A global
average of 66 describes neither half of this protein.

> This is the most common mistake made with AlphaFold models: taking the whole file as one
> object, quoting a global confidence, and docking into a region the prediction itself
> disowns. **Always read pLDDT where your pocket is, not across the whole chain.**

### 5.2 Compare the prediction with the experiment

We are in the unusual position of having both. Use the pocket residues from stop 4:

```bash
python3 scripts/s5_alphafold_check.py P03372 \
    --crystal 5U2D.pdb --chain A --domain 306-547 \
    --pocket "$(cat pocket_residues.txt)"
```

The script superposes the model on chain A over the domain and reports the backbone RMSD, the
worst single residue, and the deviation over the pocket-lining residues specifically. Expect
about **1.16 Å** backbone RMSD over 239 residues, pocket residues at **mean pLDDT 95.8** and
**mean deviation 0.56 Å** — but with one pocket residue **5.7 Å** out of place. Note that last
number: the average is excellent and one side chain's backbone is still in the wrong place.

### 5.3 Decide — and write the decision down

Answer in the workbook **before** reading the script's closing note:

1. Given the agreement you just measured, would you dock into the AlphaFold model instead of
   the crystal structure?
2. What could you *not* do with the predicted model that stop 6 is about to do with 5U2D?

The decisive point is not accuracy. An AlphaFold model comes with **no ligand**, which means:

- no box you can justify without guessing;
- no way to validate your setup by redocking a known pose;
- a pocket in its empty shape, which has not moved to accommodate any compound.

So the rule is: **use a predicted model** to see the fold, locate a site, plan mutations, or
judge whether a target is worth pursuing. **Prefer an experimental structure with a bound
ligand** to dock into, and state in your methods which you used. If you must dock into a
prediction, check pLDDT in the pocket, say that you did, and treat the ranking as weaker than
it already is.

### Checkpoint 5 → workbook

---

# Stop 6 — Molecular docking

**55 minutes · 15 theory, 40 technical**

## Theory

### What docking does

Docking takes a **rigid receptor** and a **flexible ligand**, searches the ligand's possible
positions, orientations and conformations inside a defined box, and scores each one. Out comes
a ranked list of poses, each with a number in kcal/mol.

Two halves, and they fail differently:

- **The search.** Can it find the right pose at all? Controlled by `--exhaustiveness`. A
  failed search gives a bad pose with a bad score, which is at least honest.
- **The scoring function.** Given the right pose, does it give it the best number? A failed
  scoring function gives a *wrong pose a good number*, which is not honest at all, and is the
  error that costs projects money.

### What a Vina score is

A weighted sum of a handful of simple geometric terms — steric contact, hydrophobic contact,
hydrogen bonding, and a penalty for rotatable bonds — with the weights fitted to a training
set of crystal structures with known affinities. That is the whole model.

**What it leaves out** is everything difficult:

- **Desolvation.** Ligand and pocket are both covered in water before binding. Stripping that
  water off costs energy, and it is barely modelled.
- **Entropy.** The ligand loses freedom of movement when it binds. A rotatable-bond penalty
  stands in for this, and that is all.
- **Protein flexibility.** The receptor is a rigid snapshot. Real pockets breathe and side
  chains move to accommodate what binds.
- **One structure.** We use a snapshot taken with OBHS bound. A different ligand would have
  found a slightly different pocket.
- **Anything outside the box.** Recall stop 4: the Y537S mutation is not in contact with the
  ligand. The score cannot see it.

### What you need before you can dock

| Input | Where it comes from | Today |
|---|---|---|
| **Receptor** in `.pdbqt` | A PDB entry, or a model | `rec.pdbqt`, from chain A of 5U2D |
| **Ligands** in `.pdbqt` | A database, or the co-crystal ligand | `candidates.smi` from stop 3, plus OBHS |
| **A box** (centre and size) | The bound ligand, or the pocket residues | derived automatically from `ligand_xtal.pdb` |

`.pdbqt` is a PDB file plus atom types and partial charges, which is what Vina needs and a
plain PDB file does not carry.

### Validation: the single most important idea in this workshop

Before trusting a docking result, **reproduce an answer you already know**. Take the ligand
that was in the crystal, let Vina search the box freely, and see whether it puts it back where
the crystallographers found it. This is **redocking**, and the measure is **RMSD**: the average
distance between each atom's docked position and its crystal position.

- **RMSD below 2 Å** — the setup reproduces a known answer; you may believe it.
- **RMSD above 2 Å** — something is wrong: the box, the protonation, the chain, a missing
  cofactor. Nothing downstream means anything until you find out what.

A docking result reported without a redocking control is a number with no evidence behind it.

### What changed from the previous toolchain

| Step | Then | Now |
|---|---|---|
| Receptor prep and box | MGLTools GUI, coordinates typed by hand | `mk_prepare_receptor.py --box_enveloping` |
| Hydrogens and charges | `babel -h` | `scrub.py --ph 7.4`, then `mk_prepare_ligand.py` |
| Running Vina | six box arguments, `--log` | `--config rec.box.txt`, no log |
| Reading scores | parse the log file | read the `REMARK VINA RESULT` line of the output PDBQT |

## Technical steps

### 6.1 Prepare the receptor — and read the error

Run this. **It is supposed to fail.**

```bash
mk_prepare_receptor.py --read_pdb receptor_raw.pdb -o rec -p -v \
    --box_enveloping ligand_xtal.pdb --padding 5
```

Two separate complaints:

1. **Residues with alternate location** — `A:317, A:373, A:381, A:501, A:512`. For these five
   the crystallographers modelled two positions for the side chain, because the density showed
   both. These are the residues stop 1 warned you about.
2. **Template matching failed** — `A:397, A:467, A:470, A:472, A:529, A:532`. These residues
   have atoms missing, usually a side chain whose end was too disordered to see.

Both are normal for a real structure, and both are **your decision**, which is exactly why the
tool refuses to guess. Now tell it what you have decided:

```bash
mk_prepare_receptor.py --read_pdb receptor_raw.pdb -o rec -p -v \
    --box_enveloping ligand_xtal.pdb --padding 5 \
    --delete_bad_res --default_altloc A
```

- `--default_altloc A` takes the first alternate position everywhere.
- `--delete_bad_res` removes the six incomplete residues.

Check what you got:

```bash
cat rec.box.txt
ls -lh rec.pdbqt rec.box.pdb
```

Expect a box centred near **(−4.48, 19.77, 4.68)**, about **23.7 × 17.4 × 16.4 Å**. Compare
that with the previous edition of this workshop, where the same box was obtained from a
half-hour MGLTools GUI session: centre (−4.736, 19.322, 3.135), size 24 × 16 × 18. The two
agree to about 1.5 Å in the centre and a couple of Å in each dimension.

Note also what `--delete_bad_res` quietly deleted, and check whether any of it is near the
pocket:

```bash
grep -E "39[0-9]|46[0-9]|47[0-2]|52[89]|53[0-2]" pocket_residues.txt
```

### 6.2 Rebuild the crystal ligand, so it can be redocked

A ligand taken out of a PDB file has coordinates but no bond orders and no hydrogens — a PDB
file does not record them.

```bash
python3 scripts/s6_prepare_xtal_ligand.py ligand_xtal.pdb OBH
mk_prepare_ligand.py -i ligand_xtal.sdf -o ligand_xtal.pdbqt
```

Expect 31 heavy atoms and 7 rotatable bonds.

### 6.3 Redock: prove the setup works

```bash
./vina --receptor rec.pdbqt --ligand ligand_xtal.pdbqt --config rec.box.txt \
       --exhaustiveness 8 --seed 42 --out redock.pdbqt
```

About ten seconds. The top line of the table should read about **−11.64 kcal/mol**.

Convert the poses to SDF and measure how far each is from the crystal position:

```bash
mk_export.py redock.pdbqt -s redock_poses.sdf
python3 scripts/s6_redock_rmsd.py redock_poses.sdf ligand_xtal.sdf
```

Expect:

| Pose | Score | RMSD to crystal |
|---|---|---|
| 1 | −11.64 | **0.24 Å** |
| 2 | −9.07 | 6.09 Å |
| 3 | −8.85 | 7.08 Å |

**0.24 Å means Vina put essentially every atom back where the crystal has it.** The setup is
sound. Write that number down — it goes in your report, and no docking result should be
reported without it.

Then look at pose 2: a completely different binding mode, 6 Å away, scoring −9.07. The same
program, on the same molecule, separates right from wrong by about 2.5 kcal/mol. Remember that
when you start comparing compounds.

Look at the pose as well as the number:

```bash
pymol receptor_raw.pdb redock_poses.sdf ligand_xtal.sdf
```

```
show cartoon, receptor_raw
color grey80, receptor_raw
show sticks, redock_poses or ligand_xtal
color green, ligand_xtal and elem C
color magenta, redock_poses and elem C
orient ligand_xtal
zoom ligand_xtal, 4
```

Green is the crystal, magenta your docked pose. They should be on top of each other.

### 6.4 Prepare the 24 candidate compounds

`scrub.py` chooses protonation states at pH 7.4, enumerates tautomers, and embeds a 3D
conformer. This replaces `babel -h`, and it matters: charge state at physiological pH changes
docking results, and `babel -h` ignored pH entirely.

```bash
scrub.py candidates.smi -o candidates_scrub.sdf --ph 7.4
mk_prepare_ligand.py -i candidates_scrub.sdf --multimol_outdir candidates_pdbqt
ls candidates_pdbqt | wc -l
```

**More files come out than molecules went in** — about 27 from 24. Scrubber found more than one
sensible form for some compounds, and wrote each as `..._i0`, `..._i1` and so on. Do not
suppress this: which tautomer a molecule adopts changes where its donors and acceptors are,
which changes how it docks. The convention is to dock every form and keep the best score per
molecule, which is what the collection script does — and note that this quietly biases scores
downward, because the best of three tries beats one try.

### 6.5 Dock the set

```bash
python3 scripts/s6_dock_set.py --ligands candidates_pdbqt --out candidates_out \
    --jobs 4 --cpu 1 --exhaustiveness 8 --seed 42
```

This replaces `docking.py` from the previous edition. On four cores it takes about **nine
minutes**. Read §6.7 while it runs — it is the part that matters, and you can read it before
you have your numbers.

If you are short of time, or a run fails, the verified results are in
`data/candidates_scores.csv` and you can continue from there.

### 6.6 Collect the scores

Vina 1.2 has no log file, so the scores are read out of the pose files. This replaces
`log_extraction.py`:

```bash
python3 scripts/s6_collect_scores.py candidates_out --out scores.csv
head -n 10 scores.csv
```

### 6.7 Reading a docking result honestly

**Three habits, before you look at your own numbers.**

1. **Never report a Vina score as an affinity.** Not in nM, not as a Kd, not "predicted binding
   affinity of −9.2 kcal/mol". Say "Vina score", give the units, and call it a score.
2. **Always look at the pose, not just the number.** A good score with a polar group buried in
   a greasy pocket, or a sulfonate pointed at a glutamate, means the scoring function was
   fooled.
3. **Always quote your controls.** Report your redocking RMSD and the score of a known binder
   beside your hits. A reader cannot judge −9.2 without knowing what the positive control
   scored.

**Ligand efficiency** — score divided by heavy-atom count — is how you stop a screen from
simply returning its largest molecules. A small efficient hit has room to be grown into a drug;
a large inefficient one does not.

### 6.8 The experiment: can docking tell a good binder from a bad one?

```bash
python3 scripts/s6_analyse_results.py scores.csv candidates.csv --control -11.64
```

Twelve compounds that bind at 0.01–0.10 nM, against twelve that bind at 12–61 µM, matched for
size by hand. A verified run gives:

```
STRONG binders  n=12   mean  -6.61   sd 1.31   range  -8.51 to  -4.55
WEAK binders    n=12   mean  -5.97   sd 1.55   range  -8.77 to  -2.76

difference between the means: 0.64 kcal/mol
genuinely potent compounds in the top 12 by score : 7 / 12   (chance gives 6)
the best-scoring WEAK compound ranks #1, and outranks 12 potent ones
Spearman correlation, log(IC50) against score     : +0.13
```

Read that carefully.

- Docking **does** see a difference, and it points the right way: the potent group averages
  0.64 kcal/mol better.
- But the two ranges **overlap almost completely**, and the gap between the means is far
  smaller than the spread within either group.
- The **best-scoring compound in the whole set binds at 12.6 µM** and outranks all twelve
  sub-nanomolar compounds.
- Seven of the top twelve are genuinely potent, against six by chance.
- The correlation with measured potency is **+0.13** — effectively no ability to rank.

Seven orders of magnitude of real potency, compressed into **0.64 kcal/mol** of mean score. And
this is on easy mode: a 1.86 Å structure, a setup validated to 0.24 Å, a pocket with a ligand
already in it, and compound sizes matched by hand. On your own project you will have none of
those advantages.

This is **not** an argument against docking. It is the evidence behind the one claim this
workshop asks you to carry away:

> A docking score is a cheap filter that is right more often than chance, and that is all it
> is. The value of this entire workflow sits in the judgement you exercised **before** Vina ran
> — which structure, which chain, which box, which compounds — and in your willingness to check
> your setup against a known answer before believing anything it tells you.

### 6.9 A screen at a realistic size

The course's library of 89 purchasable compounds has been docked with exactly the setup you
just validated. Look at the shape of a screen without spending fifteen minutes running one:

```bash
python3 scripts/s6_screen_report.py data/zinc89_vina_results.csv --control -11.64
```

Three things to notice, and the third is a trap.

- **Nothing beats the co-crystal ligand.** OBHS was optimised against this receptor by
  medicinal chemists. A catalogue set beating it would be suspicious, not exciting.
- **Size is barely driving these scores** (r ≈ +0.1) — but only because this library happens
  to be size-uniform, at 22 to 30 heavy atoms. Dock a library spanning 15 to 60 heavy atoms and
  you will see r near −0.6, and your "hits" will simply be your biggest molecules. That is why
  stop 3 matched on size by hand.
- **About 17% of the library scores better than −9 kcal/mol**, which is the kind of number that
  gets written up as a hit. Fifteen percent would be a 1-in-7 hit rate. Real high-throughput
  screens return hit rates well under 1%, and most of those fail on retesting. The honest
  reading is not "we found 15 hits" — it is "**−9 does not mean what we wanted it to mean**".

### 6.10 Look at your hits before you believe them

Pick your best-scoring compound and put it in the pocket:

```bash
mk_export.py candidates_out/<your_best_compound>.pdbqt -s best_pose.sdf
pymol receptor_raw.pdb best_pose.sdf ligand_xtal.sdf
```

```
show cartoon, receptor_raw
color grey90, receptor_raw
show sticks, best_pose
color yellow, best_pose and elem C
show sticks, ligand_xtal
color green, ligand_xtal and elem C
distance hb, best_pose, receptor_raw, mode=2
orient ligand_xtal
zoom ligand_xtal, 4
```

Check, by eye:

- Does it sit **in** the pocket, or half out, resting on the surface?
- Is anything charged or strongly polar buried against greasy residues with no partner?
- Does it make the hydrogen bonds the stop 4 residue list would predict?
- Is the geometry physically sensible — no impossible angles, no self-overlap?

**If you cannot see a reason for the score, do not trust the score.**

### 6.11 What to write down for any docking result

Five lines, minimum. A reader cannot assess your work without them, and a reviewer will ask.

1. **Structure** — PDB ID, chain, resolution, R-free; what you deleted (waters, altlocs,
   residues) and why.
2. **Box** — centre, size, and how you chose it.
3. **Control** — redocking RMSD, and the score of a known binder.
4. **Settings** — Vina version, exhaustiveness, number of runs, seed.
5. **The claim, stated honestly** — "Vina score", with units, described as a ranking and not as
   an affinity.

### Checkpoint 6 and the candidate selection report → workbook

---

## Where to go next

| If you want to | Use |
|---|---|
| Screen a large purchasable library | ZINC22 (`cartblanche22.docking.org`) for compounds; Vina with higher `--exhaustiveness` |
| Analyse interactions properly instead of by eye | PLIP (`plip-tool.biotec.tu-dresden.de`) or ProLIF |
| Account for protein flexibility | Dock into several structures of the same protein (ensemble docking) |
| Test whether a pose is stable | Molecular dynamics — GROMACS or OpenMM |
| Estimate binding energy more carefully | MM-GBSA / MM-PBSA rescoring of your docked poses |
| Predict ADMET properties | SwissADME, pkCSM, ADMETlab |
| Build a QSAR model from the activity data | The `compounds_curated.csv` you made at stop 3 is already a usable dataset |

## Reference: every command of the day, in order

```bash
# setup
git clone https://github.com/Sherouk133/Drug-Design.git && cd Drug-Design
python3 -m venv venv && source venv/bin/activate
pip install --upgrade pip
pip install rdkit requests numpy scipy meeko molscrub gemmi pymol-open-source py3Dmol
wget -O vina https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64
chmod +x vina && ./vina --version

# stop 1
python3 scripts/s1_fetch_structure.py 5U2D
python3 scripts/s1_structure_levels.py 5U2D.pdb
python3 scripts/s1_split_receptor.py 5U2D.pdb --chain A --ligand OBH

# stop 2
python3 scripts/s2_target_data.py CHEMBL206
python3 scripts/s2_ligand_profile.py OBH

# stop 3
python3 scripts/s3_structure_quality.py 5U2D
python3 scripts/s3_find_structures.py P03372 --show 10
python3 scripts/s3_find_structures.py P03372 --show 10 --min-length 200
python3 scripts/s3_get_compounds.py --target CHEMBL206 --type IC50 --pages 4
python3 scripts/s3_filter_compounds.py compounds_curated.csv
python3 scripts/s3_select_candidates.py compounds_filtered.csv

# stop 4
python3 scripts/s4_pocket_residues.py receptor_raw.pdb ligand_xtal.pdb
pymol pymol/stop4_pymol.pml

# stop 5
python3 scripts/s5_alphafold_check.py P03372 --domain 306-547
python3 scripts/s5_alphafold_check.py P03372 --crystal 5U2D.pdb --chain A \
    --domain 306-547 --pocket "$(cat pocket_residues.txt)"

# stop 6
mk_prepare_receptor.py --read_pdb receptor_raw.pdb -o rec -p -v \
    --box_enveloping ligand_xtal.pdb --padding 5
mk_prepare_receptor.py --read_pdb receptor_raw.pdb -o rec -p -v \
    --box_enveloping ligand_xtal.pdb --padding 5 --delete_bad_res --default_altloc A
cat rec.box.txt
python3 scripts/s6_prepare_xtal_ligand.py ligand_xtal.pdb OBH
mk_prepare_ligand.py -i ligand_xtal.sdf -o ligand_xtal.pdbqt
./vina --receptor rec.pdbqt --ligand ligand_xtal.pdbqt --config rec.box.txt \
       --exhaustiveness 8 --seed 42 --out redock.pdbqt
mk_export.py redock.pdbqt -s redock_poses.sdf
python3 scripts/s6_redock_rmsd.py redock_poses.sdf ligand_xtal.sdf
scrub.py candidates.smi -o candidates_scrub.sdf --ph 7.4
mk_prepare_ligand.py -i candidates_scrub.sdf --multimol_outdir candidates_pdbqt
python3 scripts/s6_dock_set.py --ligands candidates_pdbqt --out candidates_out \
    --jobs 4 --cpu 1 --exhaustiveness 8 --seed 42
python3 scripts/s6_collect_scores.py candidates_out --out scores.csv
python3 scripts/s6_analyse_results.py scores.csv candidates.csv --control -11.64
python3 scripts/s6_screen_report.py data/zinc89_vina_results.csv --control -11.64
```
