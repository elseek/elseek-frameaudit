# Structure-input predictors whose licence does not restrict the user

`predictor_survey.md` asked which published B-cell epitope predictors can be
run here at all. It found that the two the IEDB Analysis Resource serves for
structure input are both restricted for a commercial author: DiscoTope-3.0
under a non-commercial licence, ElliPro's standalone free for non-profit and
academic use with industry use at a fee. `rescore_design.md` therefore stands
conditional on a licence it does not hold.

This survey asks a different question, and widens the field to answer it. Not
"which epitope predictors exist", but: **which methods that take protein
coordinates and return a continuous per-residue score may be used by anyone,
with code and weights in hand.** Interface prediction is included, because a
protein-protein interface predictor reads the same input, returns the same
shape of output, and is scored against the same kind of label; the epitope
label set is a special case of a binding-site label set, and a method does not
have to have been trained on antibodies to be asked whether its score changes
when the coordinates do.

Nothing here has been installed or run. What was read is the repository
contents, at a named commit.

## The five conditions

1. A **continuous per-residue score**. A binary call cannot produce an ROC
   curve, so a method that only emits a class is out even if everything else
   fits.
2. **Coordinates as input.** A sequence-only method cannot see the coordinate
   change this work is about, and a method that builds its own structure from
   a sequence is reading a sequence.
3. **A licence that does not restrict who may use it, or for what.** MIT,
   Apache 2.0, BSD and the GNU licences qualify; the Creative Commons
   non-commercial variants do not, and are listed separately rather than
   silently dropped.
4. **Code and weights both obtainable.** Weights in the repository, or from a
   host this environment reaches.
5. **Installable and runnable in bulk.** A web form that takes one structure
   at a time is marked as an excluded candidate, not as an option.

## How a licence was read

Every licence below was read from the repository's own licence file, at the
commit named in the table, with `git` against `github.com` — not from a badge,
a README claim, a paper's availability statement or a package index. Each
quotation is the file's own text. Where a tree holds no licence file, that is
recorded as a fact about that tree at that commit, because an absent licence
is not a permissive one: with no grant, the default is that no permission is
given.

The reading is of the licence text and nothing more. Whether a particular use
by a particular organisation satisfies a particular clause is a question for
that organisation's counsel, and this document does not answer it.

## Open: no restriction on who may use the software

| Method | Repository, commit | Licence file | Per-residue score | Coordinate input | Weights | Bulk |
|---|---|---|---|---|---|---|
| ScanNet | `jertubiana/ScanNet`, `a61623c` | `LICENSE`, Apache 2.0 | yes, a CSV of per-residue probabilities | yes, `.pdb` or `.cif` path, a PDB id, or a UniProt id | in the repository, `models/` | one query per call, loopable; `--noMSA` removes the database step |
| GraphPPIS | `biomed-AI/GraphPPIS`, `6016ae5` | `LICENSE`, MIT | yes, a `Prob` column to four places beside a binary call | yes, `-f file.pdb -c chain`, or a PDB id | in the repository, `Model/` | stated by its README as its design |
| EquiPPIS | `Bhattacharya-Lab/EquiPPIS`, `15fdccc` | `LICENSE`, GPL-3.0 | yes, one float per residue, one per line | through a preprocessing step from a `.pdb` | in the repository, `Trained_model/` | native, an input directory with a target list |
| MaSIF | `LPDI-EPFL/masif`, `2a37051` | `LICENSE`, Apache 2.0 | **per surface vertex, not per residue** | yes | in the repository, as checkpoints | pipeline over a list |
| BIPSPI+ | `rsanchezgarc/BIPSPI`, `1d9801a` | `LICENSE`, Apache 2.0 | yes, but **partner-specific**: two inputs | yes, two structures, or one and a sequence | not in the tree | through its own pipeline |
| pipgcn | `fouticus/pipgcn`, `fd5f12c` | `LICENSE`, MIT | **residue pairs**, not residues | through the published feature pickles | **not in the tree** | an experiment runner |
| DeepInteract | `BioinfoMachineLearning/DeepInteract`, `c78d205` | `LICENSE`, GPL-3.0 | **a pairwise contact map** | yes, two chains | **not in the tree** | a pipeline |

The operative wording, quoted from the files themselves.

**MIT**, read from `biomed-AI/GraphPPIS` at `6016ae5`, file `LICENSE`, and
identical in `fouticus/pipgcn` at `fd5f12c` but for the copyright line:

> MIT License
>
> Copyright (c) 2023 Biomed-AI@NSCC-GZ
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:

**Apache 2.0**, read from `jertubiana/ScanNet` at `a61623c`, file `LICENSE`,
and the same text in `LPDI-EPFL/masif` at `2a37051` and
`rsanchezgarc/BIPSPI` at `1d9801a`:

> 2. Grant of Copyright License. Subject to the terms and conditions of
>    this License, each Contributor hereby grants to You a perpetual,
>    worldwide, non-exclusive, no-charge, royalty-free, irrevocable
>    copyright license to reproduce, prepare Derivative Works of,
>    publicly display, publicly perform, sublicense, and distribute the
>    Work and such Derivative Works in Source or Object form.

Apache 2.0 also grants patent rights in its section 3, which the MIT text does
not mention either way.

**GPL-3.0**, read from `Bhattacharya-Lab/EquiPPIS` at `15fdccc`, file
`LICENSE`, and the same text in `BioinfoMachineLearning/DeepInteract` at
`c78d205`:

> 2. Basic Permissions.
>
> All rights granted under this License are granted for the term of
> copyright on the Program, and are irrevocable provided the stated
> conditions are met.  This License explicitly affirms your unlimited
> permission to run the unmodified Program.  The output from running a
> covered work is covered by this License only if the output, given its
> content, constitutes a covered work.

The sentence that matters for this work is the third: permission to run the
unmodified program is unlimited, and the licence's conditions attach to
conveying the program or a work based on it. A measurement that runs the
program unmodified and publishes numbers is not the same act as distributing
software, so the GNU licences do not restrict the user the way a
non-commercial clause does. That is what the text says; what it means for a
given organisation is for its counsel.

## Non-commercial: usable only if the use is not commercial

Marked separately, as asked, because these fail condition 3 for a commercial
author however well they fit the other four.

| Method | Repository, commit | Licence file | Otherwise |
|---|---|---|---|
| DiscoTope-3.0 | `Magnushhoie/discotope3_web`, `35d9f2e` | `LICENSE`, CC BY-NC 4.0 | fits every other condition: structure input, per-residue CSV, weights in the repository |
| PeSTo | `LBM-EPFL/PeSTo`, `ba651aa` | `LICENSE`, CC BY-NC-SA 4.0 | fits every other condition: structure input, per-residue interface probability, weights in `model/save/` |
| dMaSIF | `FreyrS/dMaSIF`, `0dcc26c` | `LICENSE.md`, CC BY-NC-ND 4.0 | no weights in the tree, and the ND term bars derivative works as well |

The first lines of each file, as they stand:

> `# Attribution-NonCommercial 4.0 International` — `Magnushhoie/discotope3_web`, `35d9f2e`, `LICENSE`

> `Attribution-NonCommercial-ShareAlike 4.0 International` — `LBM-EPFL/PeSTo`, `ba651aa`, `LICENSE`

> `Attribution-NonCommercial-NoDerivatives 4.0 International` — `FreyrS/dMaSIF`, `0dcc26c`, `LICENSE.md`

And the clause those three turn on, quoted from the PeSTo file, where it is
item k of the definitions, and present in the same words in the other two:

> NonCommercial means not primarily intended for or directed towards
> commercial advantage or monetary compensation.

PeSTo is the loss here. It takes coordinates, returns a per-residue
interaction probability for several classes of partner, ships its weights in
the repository, and would have been the strongest interface-side candidate
after ScanNet.

## No licence established

| Method | Repository, commit | What the tree holds |
|---|---|---|
| SEMA 2.0 | `AIRI-Institute/SEMAi`, `a153165` | no licence file anywhere in the tree |
| CBTOPE2 | `raghavagps/cbtope2`, `5a60685` | no licence file anywhere in the tree |

`predictor_survey.md` already records what the first of those claims in its
README and why that claim does not establish a grant. Neither can be treated
as licensed on the strength of a README, so both are out on condition 3, not
on a judgement about the method.

## Excluded candidates

| Method | Why it is out |
|---|---|
| GPSite (`biomed-AI/GPSite`, `58cfa4e`, `LICENSE`, MIT) | **Condition 2.** MIT, weights in `model/`, per-residue scores for seven classes of binding site including protein — but `script/predict.py` takes `-i/--fasta` and builds its own coordinates with ESMFold, so the input is a sequence. Its language-model weights also come from hosts this environment is denied |
| ElliPro, SEPPA 3.0, epitope3D, CBTOPE, MsgaBpred | web service only, or standalone behind a denied host or a fee, as `predictor_survey.md` records host by host |
| BepiPred-3.0, SeRenDIP-CE, and the five IEDB propensity scales | **Condition 2**: sequence input |
| pipgcn, DeepInteract | open licences, but no weights in the tree and the published artefacts sit on a `zenodo.org` deposit this environment is denied; both also predict pairs rather than residues, and DeepInteract needs an HH-suite database of 17 GB at the smallest |
| BIPSPI+ | open licence, but partner-specific by construction: it needs both partners, and the antibody-free reading of this work's comparison has no partner to give it |
| MaSIF | open licence, but its score is per surface vertex; turning that into a per-residue score is a convention of ours and would make the number ours rather than the method's |

## What the open candidates would cost to run

**ScanNet** is the one that fits all five conditions without a conversion step.
Its `requirements.txt` pins `python 3.6.12`, `tensorflow==1.14.0`,
`keras==2.2.5`, `numba==0.52.0`, none of which installs on a current
interpreter, so it needs either an old interpreter beside the current one or
the Docker image its README names. Against that: three trained tasks ship in
the repository, as five-fold ensembles with and without evolutionary input —
`ScanNet_PPI` for protein-protein binding sites, `ScanNet_PAI` for
protein-antibody binding sites, `ScanNet_PIDPI` for disordered partners — and
the `--noMSA` variants remove the HH-blits and sequence-database step that
would otherwise make a bulk run impossible here. Its output is a per-residue
CSV and a copy of the structure with the probability written into the B-factor
field. Its chains are processed independently by default, which is the
convention this work's feature study already uses.

**GraphPPIS** is next, and cheapest. Its fast model needs only DSSP, using
BLOSUM62 in place of the position-specific matrix and the hidden Markov
profile that its slow model wants from UniRef90 and Uniclust30; both models
are in the repository; its README states that it "is designed for
high-throughput predictions, and does not have the limitation of one query
protein per run". Its score is a probability to four places, and a binary call
beside it at a fixed threshold, which is reported by the tool and not chosen
by us.

**EquiPPIS** is open and ships weights, but its preprocessing wants a
position-specific scoring matrix per target, which needs a database this
environment would have to be given. It is the fallback, not the first choice.

## What this changes

Two methods, ScanNet and GraphPPIS, satisfy every condition this survey was
asked to apply, and a third, EquiPPIS, satisfies them if a sequence database
is available. All three are interface predictors; one of them, ScanNet, also
ships a model trained on protein-antibody interfaces, which makes it the only
method found here that is both licence-clear and trained on the task
`rescore_design.md` is about.

That design names ElliPro and DiscoTope-3.0 as its two subjects and makes
their licences a stated condition of the measurement. Nothing in it is
rewritten on the strength of this survey alone. Its own rule for adding a
method applies: a third method may be added once, before any of its figures
are seen, by editing that document and recording the edit. Whether ScanNet
replaces a subject, joins them, or stands as the method that can actually be
run where the other two cannot, is the next decision, and it is a decision
about the design and not about this survey.
