# Re-scoring published predictors on the same coordinate change

Kwangkook Lee

This document fixes the design before the measurement is made. Every choice
below was settled from what is already committed — the bound-against-free
pairing in `../analysis/feat/freetable.txt`, the method split in
`../analysis/feat/freetable_xray.txt`, and the input surveys in
`predictor_survey.md`, `open_predictor_survey.md`,
`predictor_features.md` and `feature_provenance.md` —
and none of it may be changed once the numbers are in. It is committed first
for that reason. No predictor has been installed or run at the time of
writing, and nothing below was chosen with a result in view.

It has since been amended once, and once only, under the rule it set itself
below: the subjects were changed while no predictor had been installed and no
number from any predictor had been seen. What changed and why is recorded in
`CHANGELOG.md` as an edit to a pre-specified design. The provision that
allowed that edit is spent, and nothing in this document may be edited again.

## What is being asked

The feature study found that one quantity read from a bound complex measures
the consequence of binding rather than its cause: holding the antigens, the
residues and the labels fixed and changing only the coordinates, the
incremental AUC of the displacement parameter over accessibility fell from
+0.0997 to +0.0031, and on the antigens where both readings are solved by
diffraction from +0.1384 to +0.0002. A reader may grant all of that and still
answer that it is a fact about a quantity we chose to score, not about the
methods people actually run. This measurement answers that objection or fails
to: take published tools as they ship, give them the two coordinate sets of
the same antigens with the same labels, and report the difference between the
two readings.

The quantity of interest is the **difference between readings**, not the
level. A predictor's absolute AUC on this label set is not comparable to the
incremental figures above and no such comparison is made.

## Methods in scope

**ScanNet, GraphPPIS and EquiPPIS, and no others at the outset.** Three
methods, each of which takes coordinates, returns a per-residue continuous
score, ships its own trained weights, and carries a licence that does not
restrict who may run it: ScanNet under Apache 2.0, GraphPPIS under MIT,
EquiPPIS under GPL-3.0. `open_predictor_survey.md` records the licence text
of each, read from the repository's own file at a named commit rather than
from a badge or a README claim.

**Why these, and not the two this document first named.** Its first version
named ElliPro and DiscoTope-3.0, on the ground that they are what the IEDB
Analysis Resource serves for structure input and therefore what a reader who
takes a structure to the obvious place today can run. That ground still
holds, and it is not what changed. What changed is that neither can be run
here as things stand. DiscoTope-3.0 is distributed under CC BY-NC 4.0, which
excludes commercial use, and ElliPro's standalone is free for non-profit and
academic use with industry use at a fee through the IEDB; the author of this
work is commercial, so each needs a licence before it is run for this
measurement, and ElliPro's standalone and the resource's own API host are
both behind a policy denial in this environment besides. A design whose
subjects cannot be run yields no measurement, and a design that waits on
correspondence yields none either. The three methods above can be installed
and run by anyone, which also means a reader can repeat this measurement
without asking anyone for anything, and the question is unchanged: does the
coordinate change move a published method's score, or only ours.

### The two conditional subjects

ElliPro and DiscoTope-3.0 are not abandoned. They are conditional, under a
rule written now so that the timing cannot be arranged afterwards.

> If permission to run either method for this measurement arrives **before
> any bound-against-free number for any method has been read**, that method
> joins the primary subjects on the same footing as the three, and the test
> family grows to include it. If it arrives afterwards it does not join: the
> method is run as a separate post-hoc analysis, reported in its own table,
> labelled post-hoc wherever it appears, excluded from the family and from
> the Holm correction, and the order in which the two things happened is
> stated.

Permission here means a licence or written consent from the rights holder
covering this use by this author, not an opinion of ours about whether a
clause applies. "Before any number has been read" is a statement about the
whole measurement and not about that method's own figures: once the first
primary difference is visible the window is shut for both. Either method, if
it joins, is subject to the reproduction check below on the same terms as the
three.

### Which ScanNet model, and the settings fixed now

`models/` ships three families of weights and the prediction script maps each
to a mode:

| Mode | Models loaded | What it was trained to predict |
|---|---|---|
| `interface`, the script's default | `ScanNet_PPI` | protein-protein binding sites |
| `epitope` | `ScanNet_PAI_0` to `ScanNet_PAI_4` | protein-antibody binding sites |
| `idp` | `ScanNet_PIDPI_0` to `ScanNet_PIDPI_4` | disordered-protein binding sites |

`predict_bindingsites.py:39-57`, at the commit `open_predictor_survey.md`
names, is where that mapping is written, and it settles the question this
amendment was asked to settle: **the 389 antigens are antibody-antigen, so
the model is `ScanNet_PAI`, reached with `--mode epitope`.** The script's own
default is `interface`; the flag has to be given, and running the default
here would score a different quantity, which would be a mistake of ours
rather than a property of the method.

Three further settings are fixed here and not after.

- **The five-fold ensemble, aggregated, not a single fold.** The five
  `ScanNet_PAI` files are the cross-validation fold models, and the script
  averages their outputs because its `aggregate_models` is true by default.
  Running the ensemble is running the tool as it ships, which is this
  measurement's rule for every subject. No single-fold reading is primary,
  and no fold is chosen for an antigen on the basis of anything about that
  antigen.
- **`--noMSA`, not the alignment variant.** The alignment variant needs
  HH-blits and a local sequence database, and neither the database nor a
  reachable host that serves one is available in this environment, so the
  choice is made on what can be run rather than on what scores better. The
  script's own help calls the variant "less accurate, faster". That bears on
  the level and not on the difference, which is the quantity being measured,
  and the level is reported as it comes out.
- **Single chains, and the file we hand it.** `--assembly` stays off, which
  is the script's default and is the isolated-chain convention below, and
  `--pdb` is given so the tool reads the coordinate file it is handed instead
  of fetching a biological assembly. The input is the antigen chain with the
  antibody removed, and nothing else may be.

`ScanNet_PPI` is not run, although running it beside `ScanNet_PAI` would make
ScanNet comparable to the two interface methods on the label point below. It
is declined because it would add a subject to a family fixed at three, and
because the comparison it would buy is a comparison between methods rather
than the quantity being measured.

### Which GraphPPIS model

The repository ships two sets of weights: the full model, which reads a PSSM,
an HMM profile and DSSP, and a simplified model which replaces the two
profiles with BLOSUM62 and reads DSSP alone. Its README states that "the
program uses the fast model in default" and that "if you use the fast version
of GraphPPIS, only DSSP is needed".

**The simplified model is what runs on the 389**, because the full model
needs PSI-BLAST against UniRef90 and HH-blits against Uniclust30 and neither
database can be built in this environment. The choice is the tool's own
default, it is made on what can be run, and it is fixed here. The full model
is run once, on the method's own shipped test sets, where the profiles ship
precomputed: that is part of the reproduction check below and it is the only
place the full model appears. Nothing from it enters the primary table, and
the simplified model is described as its authors describe it rather than as a
reduction of ours.

### EquiPPIS, and the rule that may drop it

EquiPPIS ships its weights and its licence is GPL-3.0, but a coordinate file
is not its input: `EquiPPIS.py` reads a directory of precomputed node
features and distance maps, and the preprocessing that builds them needs two
things this environment does not hold. `Preprocessing/input_details` names
both: a PSSM from BLAST+ against UniRef90, and an ESM-2 embedding from the
`facebookresearch/esm` release. The sequence database is served over FTP and
this environment reaches outward only through an HTTPS proxy; the hosts that
serve the embedding weights answer it with a policy denial.

> If that preprocessing cannot be installed and run on the 389 antigens,
> EquiPPIS is dropped from the measurement. The judgement is made on
> installability alone; it is made and recorded **before** any
> bound-against-free number for any method is read; and it may not be made,
> revisited or reversed after one is. The reason for dropping it is stated as
> the preprocessing step that failed and the database or host that was
> missing, never as a property of the method.

If it is dropped the family is the methods that remain, under the family rule
below, and the drop is reported in the same table as the methods that ran.
Its reproduction check is a separate matter and is possible either way,
because the repository ships a preprocessed test set; the check tests the
weights and the installation, not the ability to featurise new antigens.

### The labels these methods were trained against, and ours

`ScanNet_PAI` was trained on protein-antibody interfaces. GraphPPIS and
EquiPPIS were trained on protein-protein interfaces. Our labels are antibody
contacts. **The labels are not changed to match any method, and no method's
own label definition is adopted for its own arm.**

The mismatch is a limitation and it is written here rather than left for
review to find. Two of the three subjects are being asked for a quantity they
were not trained to produce, and their absolute AUC against antibody contacts
is to be read as nothing more than that. This measurement is not a ranking of
methods and no sentence of it may be written so as to read like one: what it
measures is one method's difference between two coordinate sets of the same
antigen, with the antigens, the residues and the labels held still, and that
difference is defined whether the method suits the label or not.

One consequence cuts against the measurement, and it is stated with the rest
rather than kept back. A method that scores near chance on this label set has
little room to fall, so a null result for an interface method is weaker
evidence than a null result for an antibody method. That is why `ScanNet_PAI`
is named first among the three and read first, and why the absolute AUC of
each arm is reported beside every difference, so that a reader can see how
much room there was to lose.

### Still excluded, with the reasons unchanged

- **The five propensity scales** of the IEDB resource. They read a sequence,
  so their score is identical on both readings by construction and the
  difference is zero without any measurement. The scales are already scored
  as features in their own right.
- **Sequence-only predictors**, BepiPred-3.0 among them, for the same reason.
  One of them would make a sound positive control — a method that reads no
  coordinates must return a difference of exactly zero, which would test the
  pipeline rather than the method — and it is named here as an option so that
  nobody mistakes it for a subject if it is ever added.
- **Methods whose host or weights this environment cannot reach**, and
  methods whose licence establishes no grant, as `predictor_survey.md` and
  `open_predictor_survey.md` list them.
- **Our own implementation of a step of any method.** It is not a substitute
  for the method, and no figure from it is ever reported as a figure from the
  tool.

**No further subject is added.** The provision for adding a third method that
the first version of this document carried is spent: this amendment is the one
edit it allowed, and it is recorded in `CHANGELOG.md` as an edit to a
pre-specified design. The subject list can still change by two routes and no
others, both of them written above and both of them acting before any number
is read: the conditional rule, which can admit at most the two conditional
methods, and the installability rule, which can remove EquiPPIS. The
reproduction check below can also remove a method, on the same terms.

## Reproduction before use

All three subjects are new installations here, and an installation that is
subtly wrong produces a number that looks like a result. So each method is
first made to reproduce a figure its own authors report, and a method that
does not reproduce it is not used.

What makes that checkable is that all three ship what the check needs, labels
included. ScanNet ships the labelled dataset of its antibody model, with
per-residue labels for each of the five cross-validation folds and a table
assigning every chain to a fold. According to PubMed,
doi:10.1038/s41592-022-01490-7, that table holds 3,756 chain rows drawn from
2,033 distinct entries. GraphPPIS ships its four datasets as labelled
sequence files, each sequence followed by a per-residue label line, together
with precomputed profiles and distance maps covering 741 chains, which is
exactly the union of those four datasets, and its README offers all of it
"for those interested in reproducing our paper"
(doi:10.1093/bioinformatics/btab643). EquiPPIS ships its preprocessing
directory already populated for sixty targets, and those sixty are, chain for
chain, the same sixty as GraphPPIS's smaller test set, so their labels ship
too (doi:10.1371/journal.pcbi.1011435).

**What is compared.** For each method, the figure its paper reports for the
model and the split being run, against the same figure computed here from the
shipped weights, the shipped split and the shipped labels. Which figure that
is, is read from the paper at the time of the check and is deliberately not
transcribed into this document now: none of the three abstracts carries an
absolute figure for a named split — GraphPPIS's reports an improvement over
other methods rather than a value, and the other two report none — so writing
a number here would mean writing one from memory into a pre-specified design,
which is the one thing a pre-specified design must not contain. Where the
authors' own evaluation code is obtainable it is used in preference to ours,
since a reproduction is best measured the way its authors measured it; for
GraphPPIS the README points that code at a separate repository, and whether
it is reachable and under what licence is for the installation survey.

**The tolerance, fixed now.**

> A reproduction passes if the figure computed here falls within ±0.01 of the
> published figure for a ranking measure (AUC, AUROC), and within ±0.02 for a
> measure that depends on a decision threshold (AUPRC, MCC, F1, precision,
> recall). The wider band on the second kind is because a threshold measure
> also depends on where the threshold sits and on how ties are broken, which
> differ between implementations, while a ranking measure does not. Both
> bands are absolute, not relative, and they are not widened for any method.

Three outcomes, each with its consequence settled here.

1. **The check passes.** The method is used and it is in the test family.
2. **The check runs and misses the tolerance.** The method is **not used**.
   Both figures, published and computed, are reported with the difference
   between them, and the miss is reported whether or not it is understood.
   No band is widened, no other split is tried in search of a pass, and no
   figure from that method appears anywhere else in this work.
3. **The paper reports no figure for any variant that can be run here.** The
   method is run but reported apart: its own table, outside the primary
   table, outside the test family and outside the Holm correction, with the
   absence of the check stated in the same place as its figures and in the
   limitations.

Each of those decisions is made and written down before any
bound-against-free number for any method is read, and none of them may be
made, revisited or reversed afterwards. The reproduction figures are
committed as an output beside the measurement, so that a reader can see which
subjects earned their place and on what.

**This section is an addition.** The first version of this document contained
no reproduction check at all. The omission is recorded as an omission rather
than presented as the strengthening of something that was already there,
because the difference matters to anyone reading the two versions against
each other.

## Input

**The 389 antigens of the committed bound-against-free pairing, unchanged.**
Nothing is collected for this measurement. The pair list is the one
`../analysis/feat/freetable.py` reads: 526 candidate rows, 440 usable, 389
comparable both ways, each one antigen with a bound entry and chain and an
antibody-free reference entry and chain. For those 389 the bound side has 384
distinct entries and the free side 389, and the two sets do not intersect.

**The residue set is the one `freetable.py` builds**, and it is built from
both readings at once: a residue enters only if accessibility and the
displacement parameter are finite in the bound reading *and* in the free one.
That rule is kept even though no subject reads the displacement parameter as
an input, and the reason is the only one that matters here — it makes the
residue set identical to the set the published comparison ran on, so a
difference between this measurement and that one cannot be a difference of
residues. The alternative, every residue the predictor returns a score for,
is specified below as a sensitivity analysis and is not the primary.

**The surface mask is each structure's own**, as `freetable.py` has it:

> The mask is that coordinate set's own exposure, not the other's: asking
> what the feature does on the accessible surface of a structure means the
> surface of that structure. Residues either side fails to value are dropped
> from both, so the two columns run on identical residues.

Concretely, accessibility at or above 0.10 computed on the structure being
scored, and an antigen enters only if at least 5 labelled and at least 20
unlabelled residues survive inside the mask **on both sides**. Those are
`freetable.py`'s own constants, called from it rather than restated in new
code.

**The antibody is removed from the bound coordinates** before any tool
sees them, which is what the feature study does and the only thing that makes
the bound reading a possible input rather than an impossible one. Each tool
is given the antigen chain alone, in the same isolated-chain convention the
feature study uses.

## Labels

**Unchanged, and not negotiable in this measurement.** The `completed` label
of the feature study: a surface residue that loses at least 5% of its
accessibility on antibody binding and has a heavy atom within 4.5 A of an
antibody heavy atom, taken as the union over every entry of that antigen. The
labels come from one place for both readings, so they cannot move when the
coordinates do.

Every subject was trained against some other definition, and none of those
definitions is adopted here. Two of the three primary subjects were trained
on protein-protein interfaces rather than antibody contacts at all, which is
the larger mismatch and is set out under the subjects above. Of the
conditional pair, DiscoTope-3.0's training labels were defined as an antigen
residue with at least one heavy atom within 4 A of an antibody heavy atom
(According to PubMed, doi:10.3389/fimmu.2024.1322712), a closer definition
than ours but not the same one.

None of it is reconciled, and the reason is the same in each case. Changing
our labels to match a predictor would make the comparison to the published
feature figures invalid, and changing them per predictor would make the
subjects incomparable with each other. Every mismatch is recorded as a
limitation and enters the discussion, not the pipeline.

## Scores, and their direction

| Method | The score read | Precision as written | Direction |
|---|---|---|---|
| ScanNet, `ScanNet_PAI`, ensemble, `--noMSA` | the binding-site probability column of the per-residue CSV | three decimal places | +1 |
| GraphPPIS, simplified model | the probability column of the per-residue result file | four decimal places | +1 |
| EquiPPIS | the one value per line of the per-target output file | as written, unrounded | +1 |

Each is the quantity the tool writes for a residue, taken as written and not
transformed. Each direction is fixed now, from the method's own claim that a
higher value means more binding-site-like, and all three names are to be
added to `episieve.featscore.DIRECTION` with +1 **before** the first score is
read, so that the sign sits in code rather than arriving by default. A method
that scores below 0.5 is reported below 0.5 and not reversed.

Two things that ship beside those columns are **not** read. The binary column
each tool writes next to its score, and the threshold it applies to produce
it — 0.24 for GraphPPIS's simplified model and 0.18 for its full one — are a
decision rule rather than a score, and a thresholded prediction cannot carry
an ROC curve. The displacement-parameter field that ScanNet overwrites in its
annotated coordinate output holds the same probability as the CSV at lower
precision, and the CSV is read instead; writing scores into that field is a
viewer convenience of the tool's and is not a second reading.

Two conventions of the conditional pair stay recorded, so that nothing has to
be decided in the moment if either joins.

**ElliPro's clustering output would be secondary.** The tool's third step
groups residues into discontinuous patches and scores each patch by the mean
protrusion index of its residues (doi:10.1186/1471-2105-9-514), so the patch
output is not a per-residue continuous score and cannot carry an ROC curve
without a convention of ours for the residues in no patch. The per-residue
index would therefore be primary, and the patch-level reading would be
reported beside it under a stated convention rather than folded in. One
consequence is worth naming before it is observed: the per-residue index is
the quantity `feature_survey.md` already scores as `ellipsoid_pi` through our
own implementation, so running the tool would double as a check of that
implementation against it. If the two disagreed materially, that would be a
finding about our code and would be reported as one.

**DiscoTope-3.0's calibrated score would be secondary.** The calibration
divides by a standard deviation predicted from the antigen's length and the
mean score of its own surface residues (According to PubMed,
doi:10.3389/fimmu.2024.1322712), and the surface it reads is the surface of
whichever structure it was given. A normalisation that is itself a function of
the coordinates would mix the thing being measured into the scale. The raw
per-residue score would be primary and the calibrated score reported beside
it. One column of that tool's feature tensor could not enter the difference at
all: for a solved structure the model-confidence column is set to the
constant 100, as `predictor_features.md` quotes from the distributed code, so
it carries the same value on both readings.

## Primary measure

**AUC of the predictor's score against the label, inside the mask, computed
once per antigen on each reading.** The estimate is the per-antigen difference
bound minus free, averaged over antigens. The unit of analysis is the antigen,
not the residue: pooling residues would let the largest antigens set the
result, which is the same rule the feature study and the benchmark design
already follow.

Nothing is reimplemented. The AUC is `episieve.featscore.score_feature` with
`stratified=True` and no control, which applies the mask and the direction and
returns the per-antigen AUC with its positive and negative counts;
`episieve.featscore.summarise` aggregates it. There is no incremental fit over
accessibility here, because the subject is a whole published method rather
than one feature competing with exposure, and a method that uses accessibility
internally cannot be asked to beat it as an added term.

**Variance: `episieve.featscore.cluster_mean`, clustered on the antigen.**
Called, not rewritten. Each antigen contributes one difference, so the cluster
is the antigen; the estimator is the same sandwich reducing to the sample
variance of the cluster means that every interval in this work uses, with the
same small-sample factor and the same normal quantile.

## Test

**Sign test over antigens, exact, two-sided, ties excluded.** The function is
`sign_test` in `../analysis/db5/score.py`, imported rather than reimplemented,
so this measurement and the benchmark measurement are tested by one piece of
code.

**The family for the Holm correction is the methods actually run, and its
composition is settled before any bound-against-free number is read.** The
pre-specified list is three. It can grow to at most five, and only through
the conditional rule above. It can shrink, and only through the two rules
above that act before any number is seen: a method that misses its
reproduction tolerance, and EquiPPIS if its preprocessing cannot be
installed. Once the first difference is read the family is closed. It is not
widened afterwards to dilute a p-value and not narrowed afterwards to rescue
one, and the count it was corrected over is stated beside every p-value, so
that a reader can see the family rather than infer it.

**No stratified or subset test.** No test by stratum, by difficulty, by
experimental method or by any post-hoc subset. Where a subset is reported
below it carries an estimate, an interval and a count, and no p-value. The
effect size is reported first, and the test after it, never instead of it.

## What will be concluded, written before the numbers

Four outcomes are possible and each already has its reading, written for the
subjects as they now stand rather than for a convenient number of them.

1. **Every method drops, and the intervals exclude zero.** Then the result is
   general: the circularity is a property of scoring on bound coordinates and
   not of the quantity we chose, and the published method figures that rest
   on bound complexes are read in that light.
2. **No method drops.** Then the result is that these published methods are
   robust to the coordinate change on this label set, and the feature result
   stands as a statement about the displacement parameter and about that
   quantity alone. This is reported as the headline it would be, not as a
   failed experiment, and the feature figures are not restated to soften it.
3. **Some drop and others do not.** Then the split is the finding, and the
   first thing asked of it is whether it follows the training target — the
   antibody-trained model on one side, the two interface-trained methods on
   the other — because that is the one structured difference among the
   subjects and it is already named above. Whatever the split follows is
   offered as a reading and not as a demonstration: three methods cannot
   separate a mechanism, and with the label mismatch running alongside the
   training target they cannot separate those two explanations from each
   other either.
4. **An interval covers zero.** Then no claim is made in either direction and
   the width of the interval is reported, so a reader can see what the
   measurement could and could not have detected. For an interface-trained
   method this is read together with its absolute AUC, because a method with
   little discrimination to lose cannot be shown to have lost any.

**A small or absent drop is reported as measured.** If the difference is near
zero, or negative, the estimate and its interval are published as they come
out, in the same table and with the same prominence a large drop would have
had. No predictor is re-run with other settings, other input conventions,
another model variant or another score column in search of a drop; no subset
is selected after the numbers are seen; no outcome is moved to a
supplementary position because of its sign. If the measurement contradicts
the feature result, the contradiction is stated in the same place the feature
result is stated.

## Training-set membership

Membership is handled per method, and the change of subjects changes what can
be done about it rather than only who is measured. The two methods this
document first named put the question out of reach: one has no training set
at all, and the other's training list is not obtainable. All three of the
methods now named ship the chains they were trained on.

**So the check is made, and it is pre-specified here.** For each subject, the
entry and chain of each of the 389 antigens is looked up in that method's own
shipped dataset, on both sides of the pair, and the number that match is
reported beside that method's figures. The lookup is by entry and chain, which
is exact and needs no tool; overlap by sequence identity is a different and
weaker question and is treated at the end of this section.

- **ScanNet** ships the table that assigns every chain of its
  antibody-antigen dataset to one of five cross-validation folds, and the
  per-fold label files beside it. Because the model run here is the ensemble
  of all five fold models, a chain in any one fold was in the training data
  of four of the five, so membership is read against the union of the folds
  and not against a single one. Its protein-protein dataset table ships too,
  with its own training, validation and test splits, and is read as well,
  since the two datasets overlap in antigens even though only one of them
  trained the model being run.
- **GraphPPIS** ships its training set and its three test sets as labelled
  sequence files, so membership is read against the training set and against
  each test set separately. The two profile-free inputs of the simplified
  model do not change what it was trained on.
- **EquiPPIS** ships the preprocessed inputs for one test set and names its
  benchmark in its paper. Membership is read against what the repository
  actually ships; if the training set itself is not among it, that is stated
  as a gap, and the gap is not described as an absence of overlap.

**What the counts are for, decided now.** They are reported, and they drive
one pre-specified sensitivity analysis: the measurement repeated on the
antigens matching no training chain of the method in question, with the full
and the reduced figures both reported and the number excluded stated. They do
not drive the primary, and no antigen is dropped from the primary for
membership.

**Why the measurement survives membership either way.** Both readings are of
the same antigen with the same labels and the same residues, so membership
raises or lowers the level of both arms together and cannot by itself produce
a difference between them. Leakage inflates an absolute AUC; it does not
manufacture a bound-minus-free drop. This is the reason the primary quantity
is the difference and not the level, and it is the argument the paper makes
rather than a claim of a clean benchmark.

**What an entry-level check cannot answer.** A chain matching no training
entry may still be a close relative of one. Answering that needs the training
sequences, which do ship, and a clustering tool, which this environment does
not hold, so the identity question is named as unanswered rather than
estimated, and no entry-level count is ever described as establishing that a
method has not seen a homologue of one of our antigens.

### The conditional pair

**ElliPro cannot leak, and this is published rather than assumed.** Its own
paper states that the method "is based on the geometrical properties of
protein structure and does not require training"
(doi:10.1186/1471-2105-9-514); its two parameters are a score threshold and a
clustering distance, chosen on a benchmark of 39 epitopes in 39 structures and
shipped as defaults. There is nothing to exclude. Whether any of our 389
antigens is among those 39 is checked and reported, because a tuned default is
not a trained model but is not nothing either.

**DiscoTope-3.0's training set is identified in the paper and is not
obtainable here.** According to PubMed, doi:10.3389/fimmu.2024.1322712, its
training and validation data are the BepiPred-3.0 set of 582 antibody-antigen
complexes covering 1466 antigen chains, filtered with MMseqs2 to remove
anything above 20% identity to the BepiPred-3.0 test set, leaving 1406 chains,
then clustered at 50% identity and split into 1125 training chains and 281
validation chains. What is published is that description and the 24-chain
external test set, which the tool's own repository ships. The list of the
1125 chains is in neither that repository nor BepiPred-3.0's; both point to
`services.healthtech.dtu.dk` for datasets, and that host answers this
environment with a policy denial. The paper's own statement is that "the
original contributions presented in the study are included in the article" and
that further inquiries go to the corresponding author.

So the criterion is written now, in the predictor's own terms, and applied if
and when the list is in hand:

> An antigen of the 389 is excluded from the DiscoTope-3.0 arm if its chain
> sequence shares more than 20% identity with any chain of that predictor's
> training set, measured with MMseqs2 under the settings its own paper used.
> That is the threshold the method itself used to separate its external test
> set from its training data, so it is its authors' standard and not ours.

The criterion is adopted with the limitation `predictor_survey.md` already
records about it. A 20% identity floor is far below the 70% threshold the
transfer step of this work uses, so an antigen that clears it can still be a
close relative of something the predictor was trained on; the two thresholds
answer different questions. Clearing the criterion therefore means the
antigen is not in the training set by its authors' own standard, and it does
not mean the predictor has not seen a homologue. That distinction is written
into whatever is reported, not left for a reader to notice.

Until the list is reachable, two things are done instead of the entry-level
check the three primary subjects allow, and both are reported whatever they
show.

1. **Membership is assumed present, not absent.** Our 389 antigens come from
   solved antibody-antigen complexes curated in the same public sources the
   BepiPred-3.0 set was drawn from, so an unknown fraction of them is in that
   training data by construction. The assumption is stated in the paper, and
   the paired-design argument above is what the measurement rests on instead
   of a clean split.
2. **The published test set is checked for overlap.** Of the 24 external test
   chains that tool's repository distributes, none has an entry in common with
   either side of the 389 pairs, so that set offers no leakage-free subset of
   our antigens to fall back on.

If the list later becomes reachable, the exclusion above is applied, the
measurement is repeated on the reduced set, and **both** the full and the
reduced figures are reported, with the number excluded.

## Sensitivity analyses, specified now

1. **Both readings solved by diffraction**, the 276 antigens already committed
   in `../analysis/feat/freetable_xray.txt`. Reused as that file defines them;
   not re-derived.
2. **Every residue the predictor scores**, dropping the requirement that the
   displacement parameter be finite on both readings, to show what the shared
   residue set costs.
3. **The reference state**, apo against homo-oligomer, as the committed
   pairing already splits it, with estimates and intervals and no test.
4. **The membership-excluded subset of each method**, as the training-set
   section specifies: the antigens matching no training chain of that method,
   with the number excluded reported beside each estimate.
5. **ScanNet's five fold models read singly**, reported only as a spread
   around the ensemble, to show how much of any difference is the averaging.
   No single fold is ever primary and no test is run on one.
6. **GraphPPIS's full model on the shipped test sets**, which is the one place
   it appears, reported beside the simplified model's figures there so that a
   reader can see what the profile-free input costs on a set where both can
   be run.
7. **The patch-level and calibrated readings** of the conditional pair, as
   declared above, if either joins.
8. **The one chain carrying two accessions, dropped as a pair.** Added after
   the leakage audit in `../analysis/db5/fold_check.txt`, not at
   pre-registration, for the same reason given in the benchmark's design: the
   condition was not checked until the figures existed.

   `6ibl` chain A is the representative entry of two of the accessions in this
   set (`../analysis/feat/population_units.txt`), so two units are read off
   one set of coordinates. Hold either out and the other stays in the pool
   carrying identical feature values on identical residues, with labels of its
   own. That is the only such pair in the set; the audit found no accession
   appearing twice and no other chain shared.

   The sensitivity drops those two units and nothing else, and it is applied
   to the committed per-antigen increments as well as to anything measured on
   this set later. **The set is not reduced:** 389 remains the set and the
   primary estimate remains on it, because one named pair read twice is a
   named pair, not a reason to rebuild a population after the fact. The
   reduced figure is reported beside the full one, with the count dropped,
   whichever way it comes out.

## Reporting

One table: method by (bound AUC, free AUC, difference, 95% CI, sign test, n
antigens), one row per method that passed its reproduction check, with the
methods reported apart listed below it under their own heading. The
per-antigen values to `../analysis/feat/`, as a committed table, because the
coordinate caches do not survive the container and the figures have to be
recomputable without them. The reproduction figures as a committed table of
their own: method, the model and split checked, the published figure, the
figure computed here, the difference and the verdict. The sensitivity
analyses as their own tables, each with its count. Every figure that reaches
prose is to be carried by a committed output, which `../analysis/claims.py`
enforces.

Effect size first, and beside it the same external yardstick the rest of this
work uses, the 0.05 of AUC that Rahman et al. 2016
(doi:10.1074/jbc.M116.729020) measured between the best-discriminating
algorithm and the next best. No threshold of our own is used.

## What is not permitted in this measurement

No parameter of any tool is tuned, and every tool runs at the shipped
defaults this document has fixed. No mode, model variant or weight file is
exchanged for another after a number has been seen: the mode, the ensemble,
the alignment setting and the profile setting are all fixed above, and a
change to any of them is a new measurement under a new design and is reported
as one. No score column is exchanged for a tool's binary column. No label is
changed, added or dropped. No antigen is dropped for its result. No method is
added to or removed from the family after the first difference is read. No
negative result is dropped, and no interval is narrowed by changing the unit
of analysis from the antigen to the residue. Our own implementation of a step
of a method is never reported as that method. No unpublished manuscript is
cited.

## Addition: what the gate before the measurement established

**This section is an addition.** Nothing above it is altered. It was written
after three checks that had to pass before any figure of ours was read, and
before any figure of ours was read. Everything it fixes, it fixes now.

### The second comparison, and where it does not go

The docking benchmark's main arm is added as a second comparison of the same
kind: the same method, the same measure, a different collection of proteins in
two coordinate states. It is a replication, not a member of the family. It is
reported in its own table, it does not enter the Holm correction, and its
result neither confirms nor overturns the primary one by arithmetic. If the
two disagree, both are reported and the disagreement is the finding.

### Overlap with what the method was fitted on

The count is on the record before any result: by identifier only, no
sequence-identity threshold, so it is a floor and not an estimate. Where
overlap exists the primary analysis stays on the full set and an
overlap-removed analysis is reported beside it as a sensitivity. Neither
replaces the other, and the full-set result is not dropped in favour of the
cleaner one.

One thing about that overlap is fixed here because it is directional. In the
benchmark arm the overlap falls on the bound side and not at all on the
unbound side. The measure there is a difference within each case, so a
one-sided overlap does not cancel the way an evenly spread one would: it
enters the difference with a sign. For that arm the overlap-removed analysis
is therefore reported as a matter of course, and the side the overlap sits on
is stated with it.

### No threshold-dependent figure on our antigens

The primary measure stays the ranking measure. No threshold-dependent figure
is reported for our antigens: not accuracy, precision, recall, F1 or the
correlation coefficient. The constant the method's prediction script carries
is not used either. The reason is now measured rather than assumed: features
built here from coordinates drive the model to a ranking figure inside the
band fixed in advance, while the features themselves disagree chain by chain
with the distributed ones in exposure, backbone angle and secondary-structure
letter. A ranking measure absorbs that; a figure read off one cut does not.

If an area under a precision-recall curve is reported at all, it is computed
the way the method's authors compute theirs, as a trapezoid over the curve
rather than as an average precision, and it is labelled as that estimator
wherever it appears. The two are not interchangeable and a figure of ours is
not set beside one of theirs computed the other way.

### Two published results known before our analysis

Recorded now so that neither can be presented later as something this work
discovered.

The method's authors report their own figures for the same proteins in two
coordinate states: on the bound subset of their first held-out set, and on the
unbound structures of those same proteins. Their bound-side figures are a
correlation coefficient of 0.328 and an area of 0.395; their unbound-side
figures are 0.280 and 0.323. The gap is theirs, it was in print before this
work began, and this work's contribution is not the existence of such a gap.

Their held-out set is split from their fitted set by chain and not by entry:
for most of that set, a chain of the same crystal is in the file the model was
fitted on. Two chains of one crystal are normally unrelated in sequence, so
this does not break the rule the split was made on, but the two chains of a
complex are the two faces of one interface. This is recorded for one purpose
only, to settle whether an absolute figure of theirs is the right yardstick
for an absolute figure of ours. It is a reason to keep the primary measurement
a difference within one antigen, which is what this document already makes it.

### What the featurisation check did and did not cover

The equivalence of our featurisation was established on the method's own
held-out set, from coordinates, against the features it distributes, inside
the ranking band already fixed. It covers the distance program, the
secondary-structure program and its parsing, the padding rule and the
substitution-matrix encoding. It does not cover cutting a chain out of a
deposited entry: the coordinates available to it offline were already reduced
to one chain. That limitation is reported wherever the featurisation is
described, and it is not narrowed by restating it more favourably.

The structure archive the method's own script fetches from is refused by this
environment's network policy. The refusal is recorded as a refusal. No mirror,
proxy or alternative host was sought for it.

### A disclosed departure from the order of work

This document's own rule is that no figure of ours is read until the checks
before the measurement are committed. One line of a figure was read early and
the fact is recorded here rather than left out.

While locating which columns of our per-antigen table hold identifiers, the
first two lines of that file were printed. The second of those lines is a data
row, and it carries two measured ranking figures for one antigen. They were
seen. They were used for nothing: no threshold, no band, no set membership, no
ordering and no wording anywhere in this work rests on them, and they are not
reproduced in any file. Reading them did not advance the measurement by
anything, and it is reported because a reader cannot tell from the result
whether it happened.

What followed it is also on the record. From that point the table was read by
selecting identifier columns only, never a column holding a measured figure.
That this is a property of the counting code and not of the care taken on the
day is fixed by a test: the overlap counter is given a table whose measured
columns contain text that is not a number, and it must still produce the same
counts. A counter that needed those columns would fail that test.

The departure is not retrospectively permitted. It is a departure, it is
disclosed, and the rule above it stands unchanged for the rest of this work.

### One observation that stays in this document

The chain-level structure of the method's own split - that for most of its
first held-out set a chain of the same crystal is in the file the model was
fitted on - belongs here and goes no further. It is recorded because it
settles whether an absolute figure of theirs is the right yardstick for an
absolute figure of ours, which is a question this design has to answer. It is
not a result of this work, it is not this work's subject, and it is not to be
carried into a manuscript: a paper about the cost of substituting one
coordinate set for another does not get to make an aside about somebody
else's data split. Whoever writes that manuscript should take this section as
an instruction not to use it.

## Addition: a third coordinate frame, predicted

**This section is an addition.** Nothing above it is altered. It fixes what a
third reading of the same antigens measures and what will be concluded from
it, before any model is fetched and before any figure of this frame is seen.
It is committed first for that reason, as the design of the two frames before
it was.

It is hosted here because this document is the one that fixes the set, the
unit and the mask this reading inherits: the 389 antigens of the committed
bound-against-free pairing, the antigen as the unit of analysis, and each
structure's own surface. The quantity itself is the feature study's, and it
is reused rather than redefined.

### The quantity is the one the other two frames are already reported on

Out-of-sample incremental AUC of `rsa + feature` over `rsa` alone, one value
per antigen, as `../analysis/feat/increment2.py` computes it: its own
held-out fit, its own constants, its eleven `EXTRAS` over its `BASE`. No
index is added and no measure is redefined. The predicted reading enters the
same per-antigen record as a third set of feature columns on the same residue
positions, so the estimator that reads it is the one that already read the
other two, called and not rewritten.

### The two comparisons, both paired inside the antigen

**predicted against bound**, and **predicted against free**. Each is the
per-antigen difference of two gains, averaged over antigens. Both are
primary. Neither is a check on the other, and if they disagree both are
reported and the disagreement is the finding.

The residue set of a comparison is the set shared by its own two frames,
built the way the Input section above builds the existing one: a residue
enters only if accessibility and the feature are finite in both of the two
readings being compared, with each structure's own surface as the mask. An
antigen enters a comparison only if at least 5 labelled and at least 20
unlabelled residues survive on both of its sides, which are
`freetable.py`'s own `MIN_POSITIVE` and `MIN_NEGATIVE`, called from it rather
than restated here. Where the three frames are tabled side by side, that
table is built on the residues shared by all three and is labelled as such,
because three columns read on three different residue sets would otherwise be
read as comparable when they are not.

### The interval and the test are the ones this design already fixes

**Variance: `episieve.featscore.cluster_mean`, clustered on the antigen.**
One antigen contributes one difference, so the cluster is the antigen, and the
estimator is the same sandwich with the same small-sample factor and the same
normal quantile that every interval in this work uses.

**Test: the sign test over antigens, exact, two-sided, ties excluded**, which
is `sign_test` in `../analysis/db5/score.py`, imported and not reimplemented,
with the Holm correction across the features of one comparison and the family
count stated beside every p value. The effect size comes first and the test
after it, never instead of it.

**The absolute AUC of each frame is reported beside every difference**, for
all three frames, so that a difference is never read without knowing where
either reading stood.

### The population, and how an antigen is keyed to a model

The 389 antigens of the committed pairing, restricted to those that have an
entry in the AlphaFold database and that pass the shared-residue criterion
above. The key is each antigen's own UniProt accession, which the committed
pairing already carries for every row, so no antigen is identified afresh for
this frame and no new mapping step enters the measurement.

Every antigen that leaves the set is listed with the reason it left: no
accession, no entry served for that accession, the host refusing the request,
the model failing a floor of `../episieve/predicted.py`, or too few residues
surviving the mask. The counts are reported, obtained against not obtained,
and an antigen is never dropped silently and never dropped for its result.

### What the B-factor column of a predicted model holds

This is the declaration that matters most, and it is made before any number
of this frame exists.

According to PubMed, the database's own publication states both facts. On
where the confidence is written: "AlphaFold DB stores these values in the
B-factor fields of the mmCIF and PDB files available for download and uses
confidence bands based on these values to colour-code the residues of the
models in the 3D structure viewer on the structure pages." On what the values
are: pLDDT, "the model's predicted per-residue scores on the lDDT-Calpha
metric", a confidence estimate on a rising scale.

- Varadi et al., Nucleic Acids Res 50(D1):D439-D444 (2022),
  doi:10.1093/nar/gkab1061, PMID 34791371, PMC8728224.

So `bfactor_z` read in this frame is **not** the displacement parameter the
feature study measures. It is the within-chain z score of a model confidence
estimate, carried in the column a crystallographic B factor occupies in a
deposited entry. The two quantities share a column name and nothing else: one
is refined against diffraction data and the other is a neural network's
estimate of its own local accuracy. Wherever a figure of this frame is
reported for that feature it is named as the z score of pLDDT, and the name
`bfactor_z` appears only as the column the code reads.

The same is true of the raw column: `bfactor` in this frame is pLDDT, and no
figure of it is set beside a figure of a deposited entry's B factor as though
the two were one series.

### Direction is not changed, and what that makes this test

`episieve.featscore.DIRECTION` is +1 for `bfactor_z`, from the mobility claim
of the source paper: the more mobile residue is the more epitope-like one.
That constant is not changed for this frame, not before the numbers and not
after them. Read with it, a positive gain for this feature in the predicted
frame says that the residues the model is **more** confident about are the
more epitope-like ones.

That is the opposite of what the mobility account would predict here, and the
reason is in the same publication: the lower confidence bands "appear to
correlate well with backbone flexibility and intrinsic disorder". If pLDDT
stands in for mobility with its sign reversed, the mobility account predicts a
negative gain under the fixed direction. Both outcomes are therefore
interpretable in advance, which is the point of fixing the constant now: a
sign that comes out against the account is not to be rescued by reversing the
direction afterwards, and a feature that scores below the chance line is
reported below it.

### The ten controls are the test of the geometry, fixed now

The other ten features are shape and exposure descriptors, and in this frame
they carry the weight of the whole reading. The argument is fixed here, before
the numbers:

1. If the ten behave in the predicted frame about as they behave in the free
   frame, with the intervals overlapping, the predicted geometry is usable for
   this measurement. Then whatever the B column does in this frame is a
   property of that column and not of the coordinates it came with.
2. If the ten do not, the geometry is not usable for this measurement, and
   nothing about the B column is concluded from this frame. The ten are then
   the result, and what they measure is how far a predicted surface is from a
   crystallographic one on the quantities this work reads.

No numeric agreement threshold is set for that reading, because this design
does not invent tolerances: each control's predicted-frame figure is reported
beside its committed free-frame figure with both intervals, and the comparison
is made on the intervals.

### Exclusion by model confidence, at the database's published bands

A threshold on model confidence is not chosen here. The bands are the
database's own, quoted from the publication cited above: "Residues with pLDDT
>= 90 have very high model confidence, while residues with 90 > pLDDT >= 70
are classified as confident. Residues with 70 > pLDDT >= 50 have low
confidence, and residues with pLDDT < 50 correspond to very low confidence."

- **Whole-model exclusion.** An antigen whose model does not reach the
  confident band on the mean is excluded, which is `MIN_GLOBAL_PLDDT` in
  `../episieve/predicted.py`, already set at that band edge, together with
  that module's `MIN_IDENTITY` and `MIN_MODELLED` floors as it already applies
  them. Each exclusion is listed with its figure.
- **No per-residue gate in the primary.** The per-residue floor that module
  applies elsewhere is **not** applied here, and the reason is specific: it
  would remove the low-confidence residues, which by the correlation quoted
  above are the mobile and disordered ones, so it would thin exactly the part
  of the surface this measurement is about, and it would leave the two frames
  of a comparison on different residues.
- **As a sensitivity, specified now**, the two comparisons are repeated on the
  residues in the confident band or better in the predicted frame, at the same
  published edge, and reported beside the primary. It does not replace the
  primary and the primary is not dropped in favour of it.

**pLDDT is reported, not only used.** The mean pLDDT of each model and the
distribution of its residues across the four published bands are reported with
the figures, for the set that enters and for the antigens excluded, so that a
reader can see the confidence the frame was read at rather than infer it.

### What this frame carries that the other two do not

The database serves one chain per entry, so the predicted frame is a monomer.
Every surface an assembly would bury reads as exposed in it. The committed
pairing's own readings are not monomers by construction, and the transfer
calibration in `BENCHMARK.md` already measures how far apart two readings of
one protein in different assembly states fall. This is a limit of the frame
and not a finding of it; it is stated with every table of this frame and it is
one reason the ten controls carry the argument above rather than a single
descriptor.

A predicted model also has no experimental method and no resolution, so the
strata this document and the benchmark design read by method or by resolution
do not exist for it. No stratified figure of this frame is reported by either.

### What will be concluded, written before the numbers

- **The subject has no gain in the predicted frame, and the ten controls
  behave as in the free frame.** The geometry is usable and a model confidence
  estimate carries no epitope signal on these antigens. The bound-frame gain
  then stands where the committed work puts it, as a property of the bound
  reading of a crystallographic column.
- **The subject has a gain in the predicted frame.** That is reported exactly
  as it comes out, and it says that pLDDT carries epitope signal. It is not
  reported as a recovery of the bound-frame figure, because it is a different
  quantity under the same column name; it is reported as its own result, with
  its sign, and read against the published correlation between the low bands
  and flexibility and disorder.
- **The ten controls disagree with the free frame.** The frame is not usable
  for the subject, and that is said plainly rather than worked around.
- **The two comparisons disagree with each other.** Both are reported with
  their intervals and the disagreement is the finding.

No outcome of this frame revises the committed bound-against-free estimate,
which stands as published. This frame adds a third reading; it does not
replace a measurement already made, and nothing above this addition is
changed by what it returns.

### What is not permitted in this reading

No direction constant is reversed after a figure is seen. No antigen is
dropped for its result, and every antigen that leaves the set leaves for a
reason listed in advance. No threshold on model confidence is set by us; the
only ones used are the database's published band edges and the floors already
fixed in the code. No threshold-dependent figure is reported. No new index and
no new tolerance is introduced. No figure of the predicted frame is set beside
a figure of a deposited frame without the name of the quantity each column
holds in that frame. If the host that serves the models refuses the request,
the refusal is recorded as a refusal and no mirror, proxy or alternative host
is sought, and the measurement is reported on the models obtained, with the
count that were not.
