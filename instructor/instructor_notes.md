# Instructor notes

**Structural Biology & Bioinformatics in Drug Design — Workshop 2026**
Nile University · ITCS School · Biomedical Informatics

---

## Scope of these notes

The workshop is delivered as six stop points, each presented by a different instructor. Each
section below is self-contained: an instructor presenting one stop point needs only the
general notes immediately following, plus their own section.

## General notes

### Running order and timing

| # | Stop point | Theory | Technical | Total | Cumulative |
|---|---|---|---|---|---|
| 1 | Proteins and protein structure | 10 | 10 | 20 | 0:20 |
| 2 | Drug design and where computing fits | 9 | 6 | 15 | 0:35 |
| 3 | Protein and ligand databases | 15 | 30 | 45 | 1:20 |
| — | Break | | | 10 | 1:30 |
| 4 | PyMOL | 8 | 17 | 25 | 1:55 |
| 5 | Homology modelling and predicted structures | 8 | 12 | 20 | 2:15 |
| 6 | Molecular docking | 15 | 40 | 55 | 3:10 |

The schedule has ten minutes of slack in three hours. Stop 3 and stop 6 are where it will be
spent. Protect stop 6 §6.8 — the benchmark analysis — above everything else on the schedule; it
is the conclusion the whole day builds toward, and cutting it leaves participants with a
workflow and no judgement.

### The continuous case

All six stop points use PDB entry **5U2D** (ERα ligand-binding domain, Y537S, with OBHS bound)
and one compound set derived from ChEMBL target CHEMBL206. Each stop point produces files the
next one consumes:

| Produced at | Files | Consumed at |
|---|---|---|
| 1 | `5U2D.pdb`, `receptor_raw.pdb`, `ligand_xtal.pdb` | 4, 5, 6 |
| 2 | `ligand_reference.smi` | reference only |
| 3 | `compounds_curated.csv`, `compounds_filtered.csv`, `candidates.csv`, `candidates.smi` | 6 |
| 4 | `pocket_residues.txt` | 5, 6 |
| 6 | `scores.csv`, `results_table.csv` | final report |

**Every one of these files also exists, pre-computed and verified, in `data/`.** A participant
who falls behind, or whose download fails, can carry on from the course copy at any point. Say
so at the start of each stop point; it removes the anxiety that makes people stop listening.

### Before the session

1. Confirm the setup block of the handout runs on the room's machines, especially
   `./vina --version` and `mk_prepare_receptor.py --help`.
   Walk it in the handout's order: **clone first**, then the environment inside the cloned
   folder, then Vina. Doing the installs before the clone is the most common way to lose the
   first ten minutes — the environment comes up perfectly and then the first script of stop 1
   cannot be found.
2. Confirm outbound access to `files.rcsb.org`, `data.rcsb.org`, `search.rcsb.org`,
   `www.ebi.ac.uk`, `alphafold.ebi.ac.uk` and `github.com`.
3. Have `data/` on a USB drive or local share as well as online.
4. If the room's network is slow, tell participants at the outset to run stop 3's download with
   `--cache data/chembl_era_ic50_raw.csv`.

### Deliberate failures

Two commands in this workshop are **supposed to fail**, and both are teaching moments. Warn
participants immediately beforehand, or they will think they have broken something:

- **Stop 3**, the structure search without `--min-length` returns beautiful 1.1 Å structures of
  the wrong protein.
- **Stop 6**, the first `mk_prepare_receptor.py` call stops with an error about alternate
  locations and unmatched residues.

### The claim the day is built on

> A docking score is a cheap filter that is right more often than chance, and that is all it
> is. The value of the workflow sits in the judgement exercised before Vina ran.

Participants should be able to state this, with evidence from their own run, by the end. If
they leave able to run Vina but believing a score is an affinity, the workshop has failed.

### Verified reference values

Every number below was produced by running the materials end to end on the current toolchain
(Vina 1.2.7, Meeko 0.8.0, Scrubber 0.3.2, RDKit 2026.09). Participants' numbers should match
these to within rounding; Vina is stochastic, so docking scores can move by a few hundredths.

| Quantity | Value |
|---|---|
| Chains in 5U2D | A, B (246/239 residues), C, D (12/11 residues) |
| Chain A atoms kept | 1,971 |
| Ligand atoms (OBH, chain A) | 31 |
| Water atoms discarded | 347 |
| Chain A helix content | 78.9% |
| Resolution / R-free / clashscore | 1.86 Å / 0.215 / 2.4 |
| Pocket residues within 4.5 Å | 25, of which 20 hydrophobic (80%) |
| Residue 537 in the pocket | no |
| Residue 537 to nearest ligand atom | 7.0 Å (contact shell is 4.5 Å) |
| Residue 537 to the chain C peptide | 6.6 Å |
| Box centre | (−4.483, 19.765, 4.684) |
| Box size | 23.74 × 17.35 × 16.39 Å |
| Redocked top pose | −11.64 kcal/mol, RMSD 0.24 Å |
| Second pose | −9.07 kcal/mol, RMSD 6.09 Å |
| ChEMBL measurements / molecules | 3,990 / 2,753 |
| Filters remove | 724 of 2,753 (26%) |
| Potent compounds lost to filtering | 246 at ≤ 10 nM; 62% of potent compounds survive |
| Benchmark, strong group | n=12, mean −6.61, range −8.51 to −4.55 |
| Benchmark, weak group | n=12, mean −5.97, range −8.77 to −2.76 |
| Potent compounds in top 12 | 7 (chance gives 6) |
| Spearman, log(IC50) vs score | +0.13 |
| ZINC library of 89, hit rate better than −9 | 17% |
| AlphaFold P03372, mean pLDDT whole chain | 66.4 (46% of residues below 50) |
| AlphaFold, ligand-binding domain 306–547 | mean pLDDT 92.1 |
| AlphaFold vs crystal, backbone RMSD over the domain | 1.16 Å (worst residue 6.6 Å) |
| AlphaFold vs crystal, 25 pocket residues | mean 0.56 Å, worst 5.7 Å; mean pLDDT 95.8 |

---

# Stop 1 — Proteins and protein structure

**20 minutes · 10 theory, 10 technical · scripts `s1_*`**

## What this stop point is for

Not to teach protein structure from scratch — most participants have met it. The job is to
convert four textbook levels into one operational question: **which part of this file is the
protein I intend to drug?** Everything downstream is wrong if this is answered wrongly, and it
is answered wrongly often.

## Delivery

Spend the theory time on the right-hand column of the four-levels table — why a drug designer
cares — rather than on the definitions. The two points to land are:

- tertiary structure is where the pocket is, and
- quaternary structure is why you may be looking at the wrong chain.

Mention the single-residue change in haemoglobin, then say that today's case is the same kind
of change: one tyrosine to one serine, and a drug stops working. That connects the theory to
the case in one sentence.

## Running the technical part

Let participants run `s1_structure_levels.py` and read the output themselves for two minutes
before you talk over it. Then walk the four blocks in order, asking the room rather than
telling:

- *Four chains. Two are 257 residues, two are 13. What are the short ones?*
- *Residues C and D are numbered in the 680s, not the 300s. What does that tell you?*

The answer — coactivator peptides added to hold the receptor in its active shape — is worth
drawing out rather than announcing. Participants who work it out from the residue numbering
remember it.

## Checkpoint answers

1. **Chain A kept.** B is the second copy of the ligand-binding domain (ERα is a dimer); C and
   D are 13-residue coactivator peptides added for crystallisation, not part of the receptor.
2. Any defensible answer. The best is **water**: a structural water bridging ligand to protein
   changes the result. How to find out — look for conserved waters in other structures of the
   same protein, check whether any water is within hydrogen-bonding distance of both ligand and
   protein, or dock with and without and compare. Chain B is also acceptable if the answer
   notes that the dimer interface could matter for a different question.
3. Residue 537 is at the C-terminal end of the helix bundle, at the start of helix 12, which
   closes over the pocket when a hormone binds and forms part of the coactivator binding
   surface. Chains C and D are present because the mutant adopts the active conformation and
   the peptide stabilises it — which is itself evidence for how Y537S causes resistance.
4. Because the file contains three different molecules and several copies of them. Docking
   before splitting means you may dock into a dimer interface, a crystallisation artefact, or a
   gap beside a peptide — and get a plausible score for something that does not exist in a
   patient.

## Common difficulties

- **Chain letters vs. entity numbers.** Participants conflate them. Keep to chain letters.
- **"Why not keep both A and B, it's a dimer?"** A good question. Answer: the pocket is wholly
  within one monomer; docking into a dimer doubles the search space and admits poses at the
  interface. Ensemble or dimer docking is a later technique, not a default.
- **Mac and Windows line endings** when participants open the PDB in an editor. Use `head`.

---

# Stop 2 — Drug design: what it is, and where computing fits

**15 minutes · 9 theory, 6 technical · scripts `s2_*`**

## What this stop point is for

Calibration. Participants arrive expecting docking to predict binding. The purpose of this
fifteen minutes is to place docking inside a fifteen-year pipeline, in one box, before anybody
has run anything — so that stop 6's result lands as a confirmation rather than a
disappointment.

## Delivery

The campaign table is the centre of the theory. Do not read it out. Put it up, give the two
numbers — 10 to 15 years, around 90% clinical failure — and then say which single box today
occupies. Everything else in the table is context for that one sentence.

On SBDD versus LBDD, the point worth making is that the split is about **what you have**, not
about which is better, and that real projects use both. Note that the compounds used at stop 3
carry measured activities, which is LBDD's raw material, even though the day is SBDD.

## Running the technical part

`s2_target_data.py` takes one to two minutes — ChEMBL is slow. Start it, then present the
ligand profile while it runs.

The pedagogical payload is the Lipinski table. Let participants find for themselves that
**fulvestrant fails and is an approved drug**. Ask how it is administered before telling them;
somebody usually knows it is an intramuscular injection. The conclusion — a filter states what
you are looking for, not whether a molecule is good — is the premise stop 3 is built on, so do
not let the room move on without it.

## Checkpoint answers

1. **Helps:** compounds with measured potency let us test whether docking can distinguish
   binders from non-binders, which is almost never possible. **Harder:** the target is heavily
   worked, so no genuinely novel hit will come out of an afternoon; also the data are
   heterogeneous, from many assays and groups, and need curation.
2. Anything from outside the pocket: oral absorption, metabolic stability, half-life,
   selectivity against related receptors, toxicity, formulation, the protein's downstream
   behaviour (as with Y537S), resistance, cost of synthesis. Two is enough; the point is that
   the score sees none of them.
3. Hit identification. The strongest entitled claim is roughly: *"these compounds are more
   likely than average to be worth testing experimentally."*

## Common difficulties

- Participants read logP ≤ 5 as a hard rule. Stress "one violation allowed", and that the rule
  is statistical, drawn from marketed oral drugs.
- Someone will ask why OBHS is not itself a drug. Good question: it is a research compound used
  to probe the receptor's conformational response, not a clinical candidate. Binding well is
  the beginning, not the end.

---

# Stop 3 — Protein and ligand databases

**45 minutes · 15 theory, 30 technical · scripts `s3_*`**

## What this stop point is for

The longest stop point and the one that carries most of the day's judgement. Two skills:
choosing a structure from a database, and choosing compounds from a database. Both are the
decisions that determine whether stop 6's numbers mean anything.

## Delivery

For the theory, the quality-number table is the backbone. Explain R-free properly — 10% of the
reflections held out of refinement, so it is the only figure the model was not fitted to — and
that **R-free is the number to trust**. Then make the point that nothing in the table tells you
whether a structure is right for *your* question.

Keep the database table short; participants will read it in the handout. The thing worth
saying aloud is that ZINC can no longer be scripted, because the previous edition of this
workshop told them to `wget` from ZINC15 and that now returns a captcha page.

## Running the technical part — the search exercise

This is the set piece of the stop point. Have everyone run the search **without**
`--min-length` first, and ask what they are looking at before you reveal it. The top entries
are 1.10–1.25 Å structures of **14-3-3 proteins** crystallised with a thirteen-residue ERα
peptide. They are superb structures of somebody else's protein.

Then add `--min-length 200`, which restricts the length condition to the entity that matches
the accession, and the real ligand-binding domain structures appear at 1.33–1.55 Å.

Land the conclusion explicitly: **a database search returns what you asked for, not what you
meant.** And our chosen entry is 1.86 Å, worse than a dozen alternatives, and still correct —
because it has a drug-like ligand in the pocket of interest and carries the mutation under
study.

## Running the technical part — compounds

Three things to flag as they run:

1. **The download is slow.** One to four minutes, and it sometimes times out. The script falls
   back to `data/` automatically. Tell them before they panic.
2. **The curation report.** 42 molecules have measurements spanning over 100-fold, the worst
   from 0.6 nM to 31,710 nM. Ask what a median means for that compound. The answer is: nothing
   useful, and that is why the spread is reported.
3. **The cost of filtering.** 246 discarded compounds bind at ≤ 10 nM. Nearly four in ten potent
   compounds are lost. Do not let participants conclude the filters are wrong; the conclusion
   is that a filter is a statement of what you will accept losing.

Collect the completed filtering sentence from two or three participants aloud. It is the best
diagnostic of whether the stop point has worked.

Finish with the prediction: *of the 12 best scores, how many will be genuinely potent?* Have
everyone write a number in the workbook. Returning to that number at stop 6 is what makes the
result stick.

## Checkpoint answers

1. **R-free**, because it is computed against reflections excluded from refinement and so
   cannot be inflated by over-fitting. Accept resolution with a good justification, provided
   the answer recognises resolution says nothing about whether the model fits the data.
2. Any two of: which part of the protein is in it, and how long is that chain; is there a
   ligand bound in the site of interest, and is it drug-like; is the construct wild type or a
   mutant; are the pocket residues actually modelled; R-free and clashscore, not only
   resolution.
3. (a) ChEMBL, or BindingDB. (b) ZINC22. ChEMBL and PubChem are scriptable through open REST
   APIs; ZINC now requires the browser interface.

## Common difficulties

- `--min-length` applies to the polymer **entity** matching the accession, not to the entry.
  Participants who try to reproduce the filter by eye on the website will be confused; point
  them at the entity page.
- Some will want to dock all 2,029 filtered compounds. Note that 2,029 compounds at about 20
  seconds each is over eleven hours on four cores, and that the 24-compound controlled
  comparison answers a question the big screen cannot.
- PAINS filtering generates argument. It should: PAINS is a warning flag drawn from specific
  assay technologies, and discarding on it alone loses real binders, as their own output shows.

---

# Stop 4 — PyMOL

**25 minutes · 8 theory, 17 technical · script `s4_pocket_residues.py`, `pymol/stop4_pymol.pml`**

## What this stop point is for

Two things. The obvious one is competence with PyMOL — selections, representations, measuring,
and a publication-quality figure. The real one is **characterising a pocket before docking into
it**, so that a participant can tell a sensible pose from a flattering one at stop 6.

## Delivery

Keep the theory to the five kinds of command and the selection syntax. Selections are the part
that generalises; everything else can be looked up. `byres (A within X of B)` is the single most
useful construct in the language and deserves a minute of its own.

## Running the technical part

Have participants **type the commands one at a time** rather than running the `.pml` file. The
script exists for people who fall behind and for repeating the figures later; typing is what
teaches the language. Announce the script at the end, not the beginning.

Three results to draw out:

1. **The pocket is 80% hydrophobic.** Ask what that predicts about which compounds will score
   well. The answer — greasy ones — is the first warning about stop 6, and the specific false
   positive to expect.
2. **Very few hydrogen bonds.** Have them count the dashed lines, having predicted the number
   from the residue list first.
3. **The box comparison.** Methods B and C are the same method; the only difference is whether
   the residues surround the site evenly. C lands over 5 Å off centre. Make sure the room sees
   that the error comes from the choice of residues, not from the method.

Then the measurement that justifies the whole case: residue 537 is **7.0 Å from the nearest
ligand atom and 6.6 Å from the coactivator peptide** — nearer the peptide than the drug, and in
contact with neither, since the pocket's contact shell is 4.5 Å. Let participants measure it
rather than assert it. The point to make is not that the gap is dramatic but that it is
decisive: 537 is simply not a pocket residue.

## Checkpoint answers

1. `select pocket, byres (polymer within 5 of lig)` — accept any form that uses `byres`,
   `within` and a sensible protein selection. Without `byres` the answer selects atoms rather
   than whole residues, which is a reasonable thing to discuss.
2. The scoring function has likely been fooled: a buried charge with no counter-charge or
   hydrogen-bond partner is energetically very expensive, and Vina's desolvation treatment is
   crude. What to do next: inspect the pose, check the protonation state assigned at pH 7.4,
   look at whether a water was deleted that would have bridged that group, and deprioritise
   the compound regardless of score.
3. `ray=1` ray-traces the image at the requested resolution instead of copying screen pixels,
   so the figure does not depend on window size and is usable in print.

## Common difficulties

- Headless or remote sessions have no PyMOL window. `pymol -cq script.pml` runs without a GUI
  and still writes PNGs.
- `dss` must be run before colouring by `ss`; participants who colour first see no change.
- Colouring `ligand` rather than `ligand and elem C` recolours the oxygens too and the figure
  becomes unreadable. `util.cnc` restores element colouring.

---

# Stop 5 — Homology modelling and predicted structures

**20 minutes · 8 theory, 12 technical · script `s5_alphafold_check.py`**

## What this stop point is for

To replace "is AlphaFold accurate?" with the question that actually decides a project: **is a
predicted structure the right kind of object for what I am about to do?** The answer here turns
out to be no, for a reason that has nothing to do with accuracy.

## Delivery

Cover SWISS-MODEL's metrics as a table — participants need to recognise GMQE, QSQE, QMEAN and
local quality when they meet them — but do not dwell. Spend the time on pLDDT and PAE, and on
the fact that **pLDDT is per residue** and lives in the B-factor column.

Say plainly what has changed since this workshop was first written: a predicted structure now
exists for essentially every protein in UniProt, so homology modelling has moved from "the only
option" to "the option when you need a specific state or template".

## Running the technical part

The first command shows mean pLDDT 92.1 over the ligand-binding domain against 48.9 across the
rest, with 46% of the whole chain below 50 — ERα genuinely has a long disordered N-terminal
region, and the prediction says so. The global mean of 66.4 describes neither half. The lesson
is that an average hides this, and that pLDDT must be read **where the pocket is**.

The second command superposes the model on the crystal structure: 1.16 Å backbone RMSD over the
domain, and 0.56 Å mean deviation over the pocket residues. The agreement is good, which sets
the decision up properly — participants must argue *against* using the model despite it. If
anyone wants a counter-argument from the numbers themselves, point at the worst pocket residue,
5.7 Å out of place behind an excellent mean.

Insist that the decision in workbook 5.2 is written **before** the script's closing note is
read. The reasoning is the assessment here, not the conclusion.

## The decisive argument

A predicted model comes with **no ligand**, therefore:

- no box that can be justified without guessing;
- no redocking control, so no way to show the setup works;
- an apo pocket that has not moved to accommodate any compound.

Accuracy is not the issue. The missing control is.

## Checkpoint answers

1. **QSQE**, the Quaternary Structure Quality Estimate, above 0.7 to be relied on.
2. Do not dock into it. A good global mean with a poorly predicted pocket is the worst case,
   because the overall number invites false confidence. Options: find an experimental structure
   of a homologue, build a model on a template that has the pocket resolved, or treat the target
   as not yet ready for structure-based work.
3. **Good for:** seeing the fold, locating a putative site, designing mutations, judging whether
   a target is tractable, providing a template for homology modelling. **Not good for:**
   validated docking, anything needing side-chain precision in a pocket, or disordered regions.

## Common difficulties

- Participants expect AlphaFold files to contain ligands, ions or waters. They contain none.
- pLDDT in the B-factor column is counter-intuitive, because high is good there and high is bad
  in a crystal structure's B-factor. Say it twice.
- The script needs outbound access to `alphafold.ebi.ac.uk`. If the room's network blocks it,
  run the comparison from a pre-downloaded model and note it on the slide.

---

# Stop 6 — Molecular docking

**55 minutes · 15 theory, 40 technical · scripts `s6_*`**

## What this stop point is for

To run a validated docking workflow end to end, and then to measure honestly what its output is
worth. The second half is the one that matters. A participant who leaves able to run Vina but
believing a score is an affinity has not learned the thing this workshop exists to teach.

## Delivery

Three things in the theory, in this order:

1. **Search versus scoring**, and that they fail differently. A failed search gives a bad pose
   with a bad score, which is honest. A failed scoring function gives a wrong pose a good score,
   which is not.
2. **What the score is** — a weighted sum of a few geometric terms, fitted to crystal structures
   — and what it leaves out: desolvation, entropy, protein flexibility, anything outside the box.
3. **Validation by redocking.** Present this as the central idea of the workshop, not as a
   technical step.

Note the toolchain changes explicitly: MGLTools is gone, `--log` is gone, the box comes from a
config file, and `babel -h` has been replaced by pH-aware protonation. Participants who have
seen the previous edition's materials, or older tutorials online, will otherwise be confused.

## Running the technical part

**Warn them that the first `mk_prepare_receptor.py` call fails.** Then read the error together.
The two complaints — five residues with alternate locations, six with missing atoms — are
exactly the decisions a human should make, which is why the tool refuses to guess. This is
worth three minutes.

The box reproduces the previous edition's hand-built MGLTools box to about 1.5 Å in the centre.
Worth saying: the GUI session that took half an hour is now one command, and the padding you
choose matters more than the method.

**The redocking result is the moment of the day.** −11.64 kcal/mol, RMSD 0.24 Å. Ask what it
would mean if the RMSD were 4 Å. Then point at pose 2: a different binding mode 6 Å away,
scoring −9.07. The same program, on the same molecule, separates right from wrong by about
2.5 kcal/mol — so a 0.5 kcal/mol gap between two compounds is noise.

The 24-compound screen takes about nine minutes on four cores. **Start it, then teach §6.7
while it runs.** The pre-computed results in `data/candidates_scores.csv` cover anyone whose run
fails.

## The analysis — do not cut this

Have participants recall their stop 3 prediction before the analysis runs. Then:

| Result | Value |
|---|---|
| Strong group mean | −6.61 |
| Weak group mean | −5.97 |
| Difference | 0.64 kcal/mol |
| Potent compounds in the top 12 | 7, against 6 by chance |
| Rank of the best-scoring weak compound | **1**, a 12.6 µM binder, outranking all 12 potent compounds |
| Spearman correlation | +0.13 |

Seven orders of magnitude of measured potency compressed into 0.64 kcal/mol — on a clean
structure, with a setup validated to 0.24 Å, with sizes matched by hand. Say explicitly that
this is easy mode and a real project has none of those advantages.

Then guard against the wrong conclusion, which is "docking is useless". It is not: 7 of 12
beats 6 of 12, and a cheap filter that beats chance across thousands of compounds is
economically valuable. The right conclusion is the one in the handout, and workbook questions
6.2.1 and 6.2.2 exist to separate it from the wrong one. **Those two questions have different
answers, and drawing that distinction out of the room is the single most valuable five minutes
of the day.**

## Checkpoint answers

1. It fails because five residues have alternate locations and six have missing atoms, and the
   tool will not silently choose for you. Good, because both are decisions with scientific
   consequences; a tool that guesses hides them, and the participant would never learn their
   structure had them.
2. In order: (a) the box — is it on the right site, is it big enough; (b) the receptor — right
   chain, deleted residues near the pocket, altlocs; (c) the ligand — bond orders, protonation
   at pH 7.4, tautomer, formal charge; then exhaustiveness, and finally whether a structural
   water or cofactor was removed. Accept any sensible ordering that starts with the box.
3. Something equivalent to: "a fast, approximate number that ranks poses, useful as a cheap
   filter and not a measurement of binding strength." Reject any answer using "affinity" or
   quoting a predicted Kd.

## Marking the final report

The candidate selection report is the deliverable. Assess it on reasoning, not on which
compounds were chosen.

| What to look for | Weight |
|---|---|
| Sections 1–4 complete enough for somebody else to repeat the work | high |
| Redocking RMSD stated, and treated as a precondition rather than a detail | high |
| At least one compound chosen for a reason other than its score — ligand efficiency, the pose, chemical series, synthetic accessibility | high |
| A named compound rejected *despite* a good score, with a reason | high |
| Section 7's claim consistent with the benchmark result | high |
| "Affinity" not used for a Vina score anywhere | medium |
| Section 8's next steps sensible and ordered | medium |
| Compounds chosen happen to be potent | **none** |

The strongest reports say something close to: *the ranking is weakly enriched, so these three
compounds are worth testing, and here is why I do not trust the order they came in.*

## Common difficulties

- `python3 scripts/...` reports `can't open file`. The participant is not inside the materials
  folder, or never cloned it. Have them run `pwd` and `ls`; `ls` must show `scripts` and `data`.
- `ModuleNotFoundError: No module named 'scipy'` from `mk_prepare_receptor.py`. Meeko 0.9 needs
  SciPy and does not declare it as a dependency, so pip leaves it out. `pip install scipy` fixes
  it; it is in the setup block for this reason. Meeko 0.8 does not need it. Both versions give
  the identical grid box and the identical −11.64 redocking score, so either is fine in the room.
- `pip install vina` fails on most machines; the static binary is in the setup block for this
  reason. Participants who find the pip package online will get stuck.
- More PDBQT files appear than molecules submitted. This is Scrubber enumerating tautomers and
  protonation states, and the collection script keeps the best score per molecule. Note aloud
  that taking the best of several forms biases scores downward.
- Re-running after changing the selection, without clearing the output directory, silently
  mixes old poses into the analysis. `s6_dock_set.py` clears the directory itself; a
  participant doing it by hand may not.
- Someone will ask why exhaustiveness is 8 rather than 32. Answer: 8 is adequate for a pocket
  this size and keeps the screen inside the session; raise it for production work and say what
  you used.
