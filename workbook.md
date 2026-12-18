# Structural Biology & Bioinformatics in Drug Design
## Participant workbook — 2026 edition

Nile University · ITCS School · Biomedical Informatics

---

**Name:** ______________________________   **Date:** ______________

### How to use this workbook

Work through it alongside the handout. The handout carries the theory and every command; this
workbook is where the thinking is recorded.

Before stop 1, make sure the handout's setup is done in this order: **clone the materials
first**, then create the environment inside the cloned folder, then download Vina. Every
command of the day is run from inside that folder.

Three kinds of entry:

- **Decisions** — what you chose and why. Every decision you record here is one line of the
  methods section of a real paper.
- **Interpretation** — what a result means, and what it does not mean. These are the questions
  with no single right answer, and the ones the instructor will ask about.
- **Checkpoints** — a short set of questions at the end of each stop point. Do not move on
  until you can answer them.

The final section is a **candidate selection report**, completed at the end of the day from
your own results.

> One rule for the whole day: **a number you cannot justify is not a result.** If you write
> down a score, a distance or a verdict, you should be able to say immediately where it came
> from and what it depends on.

---

# Stop 1 — Proteins and protein structure

### Record as you go

| Item | Your value |
|---|---|
| PDB ID worked on | |
| Experimental method | |
| Number of protein chains in the file | |
| Length of each chain (residues) | |
| Hetero groups present | |
| Percentage of chain A that is helix | |
| Residue 537 in this structure | |
| Residues in chain A with alternate locations | |

### Decision 1.1 — which chain is the protein?

Chain kept: ______    Why:

```


```

What the other chains are, and why each was discarded:

| Chain | What it is | Why discarded |
|---|---|---|
| | | |
| | | |
| | | |

### Decision 1.2 — what else did you delete?

| Deleted | How much | Justification |
|---|---|---|
| water | | |
| | | |

### Checkpoint 1

**1.** Which chain did you keep, and what were the other three?

```


```

**2.** Name one thing you deleted from this file that you could imagine needing back, and say
how you would find out whether you need it.

```


```

**3.** Residue 537 is a serine here instead of a tyrosine. Based on the secondary structure you
measured, where in the fold does residue 537 sit — and why might the crystallographers have
needed chains C and D to obtain this structure at all?

```



```

**4.** In one sentence: why is it a problem to dock a compound into this file *before* doing
what you just did?

```


```

---

# Stop 2 — Drug design: what it is, and where computing fits

### Record as you go

| Item | Your value |
|---|---|
| Activity measurements recorded for this target | |
| Of which IC50 | |
| Approved drugs acting on the target | |
| Bound ligand: three-letter code | |
| Its formula and molecular weight | |
| Its logP | |
| Its rotatable bonds | |
| Lipinski verdict | |

### Interpretation 2.1 — reading the bound ligand

Looking at the structure of the bound ligand, name **two** chemical features you would want
to keep in any compound screened against this pocket, and say why each matters:

| Feature | Why it matters |
|---|---|
| | |
| | |

### Interpretation 2.2 — the drug that fails the filter

Which reference compound fails Lipinski? ______________________

How is it given to patients? ______________________

What does that tell you about using Lipinski as a screening filter at stop 3?

```


```

### Checkpoint 2

**1.** Our target has tens of thousands of measured activities. Give one concrete way that
helps today, and one way it makes the job harder.

```


```

**2.** Using the campaign table in the handout, name two things that decide whether a compound
becomes a medicine that **no docking score can see**.

```


```

**3.** In one sentence, which box of the pipeline does today's work sit in, and what is the
strongest claim you are entitled to make from it?

```


```

---

# Stop 3 — Protein and ligand databases

### Record as you go — structure quality

| Quantity | Value | Verdict (good / usable / poor) |
|---|---|---|
| Resolution (Å) | | |
| R-work | | |
| R-free | | |
| R-free − R-work | | |
| Clashscore | | |
| Ramachandran outliers (%) | | |
| Rotamer outliers (%) | | |

Overall verdict, in one sentence:

```

```

### Interpretation 3.1 — the two search tables

Run the structure search twice, with and without `--min-length 200`.

| | Without the length filter | With `--min-length 200` |
|---|---|---|
| Best resolution returned | | |
| Length of the matching chain | | |
| What the protein in those entries actually is | | |

What was the first table really showing you?

```


```

Our structure is 1.86 Å — worse than a dozen entries in either table. Give three reasons it is
still the right choice:

1.
2.
3.

### Record as you go — compounds

| Item | Your value |
|---|---|
| Measurements downloaded | |
| Distinct molecules | |
| Molecules measured more than twice | |
| Of those, spanning more than 100-fold | |
| Widest-spread compound, and its range | |
| Potency range of the whole set | |

### Interpretation 3.2 — one number per molecule

A compound in your set has measurements spanning more than two orders of magnitude. The
pipeline gave it a single median value. What is lost by doing that, and what would you do
instead if that compound were a hit you cared about?

```



```

### Record as you go — filtering

| Filter | Compounds removed | % of set |
|---|---|---|
| Lipinski (> 1 violation) | | |
| Veber | | |
| PAINS | | |
| All three together | | |

| | Count |
|---|---|
| Compounds removed that bind at ≤ 10 nM | |
| Potent compounds (≤ 10 nM) in the whole set | |
| Potent compounds surviving the filters | |

### Decision 3.3 — the filtering sentence

Complete it. This is the single most important sentence in this stop point.

> "I filtered on ______________________________________________

> because I am looking for ______________________________________

> and I accept that this discards __________________________________."

### Record as you go — your compound selection

| Group | n | mean MW | mean heavy atoms | mean logP | potency range |
|---|---|---|---|---|---|
| strong | | | | | |
| weak | | | | | |

Difference between the groups: ________ Da and ________ heavy atoms

Why does matching on size matter before docking anything?

```


```

### Prediction 3.4 — write this before stop 6

Of the 12 best docking scores, how many do you expect to be genuinely potent compounds?

**My prediction: ______ out of 12.**  (Chance alone would give 6.)

Why that number:

```


```

### Checkpoint 3

**1.** Name the one number you would trust most when judging a crystal structure, and say why.

```


```

**2.** A colleague sends you a PDB ID and says "it is 1.1 Å, so it is the best structure for
our target". Give two questions you would ask before agreeing.

```


```

**3.** Which compound database would you use to get (a) compounds with measured activity
against your target, (b) purchasable compounds in 3D? Which of the two can be scripted?

```


```

---

# Stop 4 — PyMOL

### Record as you go

| Item | Your value |
|---|---|
| Residues within 4.5 Å of the ligand | |
| Of those, hydrophobic | % |
| Is residue 537 among them? | |
| Number of polar contacts you counted in PyMOL | |
| Distance from residue 537 to the nearest ligand atom | Å |
| Distance from residue 537 to the coactivator peptide | Å |

Box centre by each method:

| Method | Centre (x, y, z) | Off the true centre by |
|---|---|---|
| A — around the bound ligand | | 0.00 Å |
| B — all lining residues | | |
| C — residues from one side | | |

### Interpretation 4.1 — a greasy pocket

The pocket is about 80% hydrophobic and makes very few hydrogen bonds. What does that predict
about which *kinds* of compound will score well at stop 6 — and what kind of false positive
should you therefore expect?

```



```

### Interpretation 4.2 — the mutation that does not touch the drug

The resistance mutation is closer to the coactivator peptide than to the drug. In two
sentences, how do you think it causes resistance?

```



```

What is the consequence for the docking you are about to do?

```


```

### Decision 4.3 — the box

Which method would you use on a target with no bound ligand, and what would you have to do to
use it safely?

```


```

### Checkpoint 4

**1.** Write the PyMOL selection that picks every residue with an atom within 5 Å of a ligand
called `lig`.

```

```

**2.** You have a compound with an excellent score whose pose puts a charged group in the
middle of this pocket. What do you conclude, and what do you do next?

```


```

**3.** Why is `ray=1` worth the wait when saving a figure?

```

```

---

# Stop 5 — Homology modelling and predicted structures

### Record as you go

| Item | Your value |
|---|---|
| UniProt accession | |
| Model version and date | |
| Residues in the model | |
| Mean pLDDT across the whole chain | |
| % of residues with pLDDT > 90 | |
| % with pLDDT < 50 | |
| Mean pLDDT, ligand-binding domain | |
| Mean pLDDT, N-terminal region | |
| Backbone RMSD to the crystal structure | Å |
| Mean deviation over pocket residues | Å |

### Interpretation 5.1 — the two halves of one protein

The same file contains a region predicted with very high confidence and a region predicted with
very low confidence. What is the low-confidence region, biologically — and what would have
happened if you had quoted a single global confidence number for the whole model?

```



```

### Decision 5.2 — write this before reading the script's closing note

Would you dock into the AlphaFold model instead of the crystal structure? Circle one:

**YES / NO**, because:

```



```

What could you *not* do with the predicted model that stop 6 does with the crystal structure?

```


```

### Checkpoint 5

**1.** Which SWISS-MODEL number tells you about the *oligomeric* arrangement, and what value
would you want?

```

```

**2.** A model has mean pLDDT 84 and your pocket residues are all between 45 and 60. What do
you do?

```


```

**3.** Give one job a predicted structure is genuinely good for, and one it is not.

```


```

---

# Stop 6 — Molecular docking

### Record as you go — receptor preparation

| Item | Your value |
|---|---|
| Residues with alternate locations, and what you chose | |
| Residues deleted by `--delete_bad_res` | |
| Any of them in the pocket list? | |
| Box centre (x, y, z) | |
| Box size (x, y, z) | |

### Record as you go — validation

| Pose | Score (kcal/mol) | RMSD to crystal (Å) |
|---|---|---|
| 1 | | |
| 2 | | |
| 3 | | |

**Does the setup pass?**  YES / NO — the threshold is 2 Å.

### Interpretation 6.1 — the second pose

Pose 2 is a completely different binding mode several ångström away. How far is it from pose 1
in *score*? What does that tell you about how much a score difference between two different
compounds is worth?

```



```

### Record as you go — your screen

| Item | Your value |
|---|---|
| Molecules docked | |
| Extra isomers produced by Scrubber | |
| Best score | |
| Worst score | |
| Mean score | |
| Control (redocked co-crystal ligand) | |

| Group | n | mean score | sd | range |
|---|---|---|---|---|
| strong | | | | |
| weak | | | | |

| Item | Your value |
|---|---|
| Difference between the means | kcal/mol |
| Genuinely potent compounds in the top 12 | / 12 |
| Rank of the best-scoring weak compound | |
| How many potent compounds it outranks | |
| Spearman correlation with log(IC50) | |

**Your prediction from stop 3 was ______ out of 12. The result was ______ out of 12.**

### Interpretation 6.2 — the three questions

**1.** If you screened 5,000 compounds and took the top 50 by score, would that be a sensible
thing to do? Why?

```



```

**2.** If you docked two compounds, got −9.4 and −8.9, and told your supervisor the first one
binds better — what exactly would be wrong with that claim?

```



```

**3.** What would you need to add to this study before you would believe a *ranking* of your
hits?

```



```

> Questions 1 and 2 have different answers. Understanding why is most of what this workshop is
> for.

### Interpretation 6.3 — the pose behind the number

Take your best-scoring compound and look at it in the pocket.

| Question | Your answer |
|---|---|
| Does it sit inside the pocket, or on the surface? | |
| Any buried polar or charged group with no partner? | |
| Which hydrogen bonds does it make? | |
| Is the geometry physically sensible? | |

Do you believe this score? Why?

```


```

### Checkpoint 6

**1.** Why does the receptor preparation step fail the first time, and why is that a good
thing?

```


```

**2.** Your redocking gives an RMSD of 4.5 Å. List three things you would check, in the order
you would check them.

```


```

**3.** Write the one sentence you would use to describe a Vina score to someone who has not
done this workshop.

```


```

---

# Final report — candidate selection

Complete this from **your own results**. It is the deliverable of the day, and it is written
the way a real report is written: the claim last, after the evidence that constrains it.

## 1. Target and structure

| | |
|---|---|
| Target protein and why it matters | |
| UniProt accession | |
| PDB entry used | |
| Method and resolution | |
| R-free | |
| Chain kept | |
| What was deleted, and why | |
| Alternate locations: which was chosen | |
| Residues deleted in preparation | |

Why this entry rather than a higher-resolution one:

```


```

## 2. Binding site

| | |
|---|---|
| How the site was identified | |
| Number of lining residues | |
| Hydrophobic fraction | |
| Box centre | |
| Box size | |
| How the box was chosen | |

## 3. Validation of the method

| | |
|---|---|
| Control ligand | |
| Redocking RMSD | Å |
| Control score | kcal/mol |
| Vina version | |
| Exhaustiveness and seed | |
| Does the setup pass? | |

**No result below this line means anything unless the row above says it passes.**

## 4. Compound set

| | |
|---|---|
| Source database | |
| Activity type and relation | |
| Measurements retrieved | |
| Molecules after curation | |
| How repeated measurements were combined | |
| Filters applied | |
| Compounds removed by filtering | |
| Potent compounds lost to filtering | |
| Final number docked | |

## 5. Results

Top five compounds by score:

| Rank | Compound | Score | Heavy atoms | Ligand efficiency | Measured IC50 (if known) |
|---|---|---|---|---|---|
| 1 | | | | | |
| 2 | | | | | |
| 3 | | | | | |
| 4 | | | | | |
| 5 | | | | | |

Performance of the ranking against measured potency:

| | |
|---|---|
| Potent compounds in the top 12 | / 12 |
| Expected by chance | 6 / 12 |
| Spearman correlation | |
| Best-scoring weak compound: rank and IC50 | |

## 6. The compounds you would take forward

Choose **three** compounds you would order for experimental testing. At least one choice must
be justified by something other than the score.

| Compound | Score | LE | Why this one |
|---|---|---|---|
| | | | |
| | | | |
| | | | |

Which compound would you **not** order despite a good score, and why?

```


```

## 7. The claim, stated honestly

Write the conclusion of this study in no more than three sentences. It must be a claim your
own numbers support — and the numbers in section 5 constrain it tightly.

```




```

## 8. What would have to be true for you to believe more

Name the next three experiments or calculations, in order, that would make your ranking more
trustworthy.

1.
2.
3.

---

### Self-check before you hand this in

- [ ] Every number in section 5 can be traced to a file I produced
- [ ] My redocking RMSD is stated, and it passes
- [ ] I have not used the word "affinity" for a Vina score anywhere
- [ ] My conclusion in section 7 would survive someone pointing out that the
      best-scoring compound in the benchmark was a micromolar binder
- [ ] Someone else could repeat this work from sections 1–4 alone
