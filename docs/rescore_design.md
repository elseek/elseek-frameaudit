# Re-scoring two published predictors on the same coordinate change

Kwangkook Lee

This document fixes the design before the measurement is made. Every choice
below was settled from what is already committed — the bound-against-free
pairing in `../analysis/feat/freetable.txt`, the method split in
`../analysis/feat/freetable_xray.txt`, and the input surveys in
`predictor_survey.md`, `predictor_features.md` and `feature_provenance.md` —
and none of it may be changed once the numbers are in. It is committed first
for that reason. No predictor has been installed or run at the time of
writing, and nothing below was chosen with a result in view.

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

**ElliPro and DiscoTope-3.0, and no others.** They are the two methods the
IEDB Analysis Resource serves for structure input, as `feature_provenance.md`
records from the resource's own documentation, so between them they are what
a reader who takes a structure to the obvious place today can run. One is
geometric and untrained, the other is a trained model on inverse-folding
representations, which is the widest contrast two methods can give on the
question being asked.

Excluded, with the reason stated now rather than after the fact:

- **The five propensity scales** of the same resource. They read a sequence,
  so their score is identical on both readings by construction and the
  difference is zero without any measurement. The scales are already scored
  as features in their own right.
- **Sequence-only predictors**, BepiPred-3.0 among them, for the same reason.
  One of them would make a sound positive control — a method that reads no
  coordinates must return a difference of exactly zero, which would test the
  pipeline rather than the method — and it is named here as an option so that
  nobody mistakes it for a third subject if it is ever added.
- **Methods whose host or weights this environment cannot reach**, as
  `predictor_survey.md` lists them.

**A third method may be added only once**, after the installation survey, and
only if it can be run here on both readings. If one is added, this document
is edited to name it before any number from it is seen, and the edit is
recorded in `CHANGELOG.md` as an edit to a pre-specified design, with what
was added and when in the order of work it happened. No method is added after
its figures are known.

**This measurement is conditional on two things that this document does not
settle: whether each tool can be run here, and whether it may be.**
`predictor_survey.md` already records where that stands. DiscoTope-3.0 is the
one surveyed method it finds installs and runs in this environment, with its
weights in its own repository; its remaining dependency is the inverse-folding
encoder, and whether that is fetchable is for the installation survey to
settle and not for this document. ElliPro's standalone sits behind a denied
host, and the resource's own API host is denied too, so running it needs a
host opened or the licence route below.

The licences bear on both, and on this affiliation in particular, so they are
stated here rather than discovered later: DiscoTope-3.0 is CC BY-NC 4.0, which
excludes commercial use, and ElliPro's standalone is free for non-profit and
academic use with industry use at a fee through the IEDB. A commercial author
needs a licence for each before either is run for this measurement. If a tool
cannot be run, or may not be, the measurement is not made for it and that is
reported as a limitation rather than worked around. Our own implementation of
a step of either method is **not** a substitute for the method, and no figure
from it is ever reported as a figure from the tool.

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
That rule is kept even though neither predictor reads the displacement
parameter, and the reason is the only one that matters here — it makes the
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

**The antibody is removed from the bound coordinates** before either tool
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

DiscoTope-3.0's training labels were defined differently — an antigen residue
with at least one heavy atom within 4 A of an antibody heavy atom (According
to PubMed, doi:10.3389/fimmu.2024.1322712) — and that difference is **not**
reconciled. Changing our labels to match a predictor would make the
comparison to the published feature figures invalid, and changing them per
predictor would make the two predictors incomparable. The mismatch is
recorded as a limitation and enters the discussion, not the pipeline.

## Scores, and their direction

| Method | The score read | Direction |
|---|---|---|
| ElliPro | the per-residue protrusion index the tool reports | +1 |
| DiscoTope-3.0 | the per-residue score the tool writes, uncalibrated | +1 |

Both directions are fixed now, from each method's own claim that a higher
score means more epitope-like, and both names are to be added to
`episieve.featscore.DIRECTION` with +1 **before** the first score is read, so
that the sign sits in code rather than arriving by default. A method that
scores below 0.5 is reported below 0.5 and not reversed.

Two readings of these choices need stating, because each has a defensible
alternative that is being declined in advance.

**ElliPro's clustering output is secondary.** The tool's third step groups
residues into discontinuous patches and scores each patch by the mean
protrusion index of its residues (doi:10.1186/1471-2105-9-514), so the patch
output is not a per-residue continuous score and cannot carry an ROC curve
without a convention of ours for the residues in no patch. The per-residue
index is therefore primary, and the patch-level reading is reported beside it
under a stated convention rather than folded in. One consequence is worth
naming before it is observed: the per-residue index is the quantity
`feature_survey.md` already scores as `ellipsoid_pi` through our own
implementation, so this measurement doubles as a check of our implementation
against the tool. If the two disagree materially, that is a finding about our
code and it is reported as one.

**DiscoTope-3.0's calibrated score is secondary.** The calibration divides by
a standard deviation predicted from the antigen's length and the mean score
of its own surface residues (According to PubMed,
doi:10.3389/fimmu.2024.1322712), and the surface it reads is the surface of
whichever structure it was given. A normalisation that is itself a function of
the coordinates would mix the thing being measured into the scale. The raw
per-residue score is primary; the calibrated score is reported beside it.

One column of that tool's feature tensor cannot enter the difference at all:
for a solved structure the model-confidence column is set to the constant 100,
as `predictor_features.md` quotes from the distributed code, so it carries the
same value on both readings.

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
code. The family for the Holm correction is **the predictors tested** — two,
or three if one is added under the rule above — and it is fixed here so that
it cannot be widened or narrowed once the p-values are visible.

**No stratified or subset test.** No test by stratum, by difficulty, by
experimental method or by any post-hoc subset. Where a subset is reported
below it carries an estimate, an interval and a count, and no p-value. The
effect size is reported first, and the test after it, never instead of it.

## What will be concluded, written before the numbers

Four outcomes are possible and each already has its reading.

1. **Both methods drop, and the intervals exclude zero.** Then the result is
   general: the circularity is a property of scoring on bound coordinates and
   not of the quantity we chose, and the published method figures that rest
   on bound complexes are read in that light.
2. **Neither drops.** Then the result is that the published methods are
   robust to the coordinate change on this label set, and the feature result
   stands as a statement about the displacement parameter and about that
   quantity alone. This is reported as the headline it would be, not as a
   failed experiment, and the feature figures are not restated to soften it.
3. **One drops and the other does not.** Then the difference between the two
   methods is the finding, and the most likely reading — a geometric method
   reading a shape that binding changes little, against a trained model that
   has seen bound complexes — is offered as a reading and not as a
   demonstration, because two methods cannot separate a mechanism.
4. **An interval covers zero.** Then no claim is made in either direction and
   the width of the interval is reported, so a reader can see what the
   measurement could and could not have detected.

**A small or absent drop is reported as measured.** If the difference is near
zero, or negative, the estimate and its interval are published as they come
out, in the same table and with the same prominence a large drop would have
had. No predictor is re-run with other settings, other input conventions or
another score column in search of a drop; no subset is selected after the
numbers are seen; no outcome is moved to a supplementary position because of
its sign. If the measurement contradicts the feature result, the contradiction
is stated in the same place the feature result is stated.

## Training-set membership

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

Until the list is reachable, three things are done instead, and all three are
reported whatever they show.

1. **Membership is assumed present, not absent.** Our 389 antigens come from
   solved antibody-antigen complexes curated in the same public sources the
   BepiPred-3.0 set was drawn from, so an unknown fraction of them is in that
   training data by construction. The assumption is stated in the paper.
2. **The paired design is why the measurement survives it.** Both readings
   are of the same antigen with the same labels and the same residues, so
   membership raises or lowers the level of both arms together and cannot by
   itself produce a difference between them. Leakage inflates an absolute
   AUC; it does not manufacture a bound-minus-free drop. This is the reason
   the primary quantity is the difference and not the level, and it is the
   argument the paper makes rather than a claim of a clean benchmark.
3. **The published test set is checked for overlap.** Of the 24 external test
   chains that tool's repository distributes, none has an entry in common with
   either side of the 389 pairs, so that set offers no leakage-free subset of
   our antigens to fall back on. Overlap by sequence identity rather than by
   entry is a different question and is not answerable from here, because it
   needs the training sequences and a clustering tool this environment does
   not hold; it is named as unanswered rather than estimated.

If the list later becomes reachable, the exclusion above is applied, the
measurement is repeated on the reduced set, and **both** the full and the
reduced figures are reported, with the count excluded.

## Sensitivity analyses, specified now

1. **Both readings solved by diffraction**, the 276 antigens already committed
   in `../analysis/feat/freetable_xray.txt`. Reused as that file defines them;
   not re-derived.
2. **Every residue the predictor scores**, dropping the requirement that the
   displacement parameter be finite on both readings, to show what the shared
   residue set costs.
3. **The reference state**, apo against homo-oligomer, as the committed
   pairing already splits it, with estimates and intervals and no test.
4. **The patch-level and calibrated readings**, as declared above.

## Reporting

One table: method by (bound AUC, free AUC, difference, 95% CI, sign test, n
antigens). The per-antigen values to `../analysis/feat/`, as a committed table,
because the coordinate caches do not survive the container and the figures
have to be recomputable without them. The sensitivity analyses as their own
tables, each with its count. Every figure that reaches prose is to be carried
by a committed output, which `../analysis/claims.py` enforces.

Effect size first, and beside it the same external yardstick the rest of this
work uses, the 0.05 of AUC that Rahman et al. 2016
(doi:10.1074/jbc.M116.729020) measured between the best-discriminating
algorithm and the next best. No threshold of our own is used.

## What is not permitted in this measurement

No parameter of either tool is tuned, and both run at their shipped defaults.
No label is changed, added or dropped. No antigen is dropped for its result.
No score column is swapped after the fact. No negative result is dropped, and
no interval is narrowed by changing the unit of analysis from the antigen to
the residue. Our own implementation of a step of a method is never reported as
that method. No unpublished manuscript is cited.
