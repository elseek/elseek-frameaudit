# Scoring features rather than methods

## Why

Blythe and Flower (doi:10.1110/ps.041059505) assessed 484 amino acid
propensity scales against 50 proteins mapped for polyclonal responses, over
more than a million combinations of scale and plotting parameter, and found
that the best combination performed "only marginally better than random".
They scored the material, not the methods built from it, and the conclusion
has outlived every tool that was current when they wrote.

That design is available to us again, on a footing they did not have. Their
labels came from polyclonal mapping of linear peptides; ours come from
antibody-antigen coordinates, so a residue is positive because an antibody
was observed touching it. Their question was whether a sequence profile
locates an epitope; ours is whether a structural quantity separates epitope
residues from the rest of the accessible surface, once the labels are
complete and position is controlled for.

Three practical consequences. A feature carries no licence: a propensity
table and a solvent-accessibility definition are published numbers, so
nothing here waits on permission. A feature has no weights to recover, so
there is no reimplementation to validate against a reported figure. And a
feature can be measured on substituted coordinates, which a trained
predictor cannot be, because its training distribution moves with the
substitution.

The methods remain in the work as a secondary analysis. Re-scoring ElliPro
and DiscoTope 2.0 answers "how well does the published method do on
corrected labels"; scoring features answers "which of the materials those
methods are built from carries the signal". The second question survives the
first being blocked.

## The features

Every feature below is drawn from a published structure-based B-cell epitope
predictor or from the paper that introduced the quantity to antigenicity.
Nothing is included because it seemed plausible.

| Feature | What we compute | Introduced to antigenicity by | Carried by which predictor | Definition we follow | In our code |
|---|---|---|---|---|---|
| Relative solvent accessibility (RSA) | Shrake-Rupley SASA over heavy atoms, probe 1.40 A, 100 points, divided by the residue's maximum accessibility | Novotny et al., large-probe accessibility (doi:10.1073/pnas.83.2.226) | DiscoTope 2.0, surface measure `RSA = SA/Max(SA)` (doi:10.1371/journal.pcbi.1002829); DiscoTope-3.0, Table 1, "calculated by Shrake-Rupley" (doi:10.3389/fimmu.2024.1322712); BepiPred-3.0 (doi:10.1002/pro.4497) | Lee and Richards (doi:10.1016/0022-2836(71)90324-x); Shrake and Rupley (doi:10.1016/0022-2836(73)90011-9); maxima from Tien et al. (doi:10.1371/journal.pone.0080635) | yes, `structure.StructureTrack.rsa` |
| Ellipsoid protrusion index (PI) | Approximate the chain as an ellipsoid; PI is the smallest ellipsoid percentile that leaves the residue outside, in tenths; residue centre of mass, not C-alpha | Thornton et al. (doi:10.1002/j.1460-2075.1986.tb04226.x) | ElliPro, its entire scoring basis (doi:10.1186/1471-2105-9-514) | ellipsoid from Taylor, Thornton and Turnell (doi:10.1016/0263-7855(83)80001-0); centre-of-mass modification stated in ElliPro's Methods | yes, `structure.ellipsoid_protrusion` |
| CX protrusion index | Ratio of external to internal volume in a sphere around the residue | Pintar, Carugo and Pongor (doi:10.1093/bioinformatics/18.7.980) | not used by any predictor in our survey | Pintar et al., as above | yes, `structure.StructureTrack.protrusion` |
| Half-sphere exposure (HSE) | Neighbour counts in the half-sphere around C-alpha containing the side chain (UHS) and the opposite half (DHS), reported separately and as DiscoTope 2.0's combination `-0.5*UHS - 0.25*DHS` | Hamelryck (doi:10.1002/prot.20379) | BEpro/PEPITO (doi:10.1093/bioinformatics/btn199); DiscoTope 2.0, Table S2 (doi:10.1371/journal.pcbi.1002829) | Hamelryck, as above; radius k as a swept parameter, fixed at 13 A, the midpoint of the per-fold optimum DiscoTope 2.0's Table S3 reports for the upper half-sphere count alone (k = 12-14 A; for the combination itself that table reports k = 16-18 A) | yes, `structure.half_sphere_exposure`, combination `structure.discotope2_hse` |
| Amino acid propensity | Per-residue value from a published 20-value scale, windowed or unwindowed | Blythe and Flower's subject matter (doi:10.1110/ps.041059505) | see the scale list below | see the scale list below | yes, `episieve.scales` |
| B-factor | Mean isotropic displacement parameter over the residue's heavy atoms, standardised within the chain | Westhof et al., segmental mobility against antigenic determinant location (doi:10.1038/311123a0) | none, see below | the deposited `_atom_site.B_iso_or_equiv` | yes, `structure.compute_tracks` |
| Conservation | Shannon entropy of the aligned column normalised by `log2(min(20, depth))`, and the Wu-Kabat variability coefficient | - | EPSVR, one of its six attributes, "conservation score" (doi:10.1186/1471-2105-11-381) | `episieve.conservation` | yes |

### Two different quantities are both called the protrusion index

ElliPro's protrusion index and the CX protrusion index share a name and
measure different things. ElliPro fits one ellipsoid to the whole chain and
asks at which percentile a residue falls outside it, so the value is global
and shape-derived. CX takes a sphere around the residue and compares the
volume occupied by protein to the volume that is not, so the value is local
and density-derived. Our existing `protrusion` track is CX. Both are scored,
separately and under their own names, and the correlation between them is
reported, because a reader who sees "protrusion index" in a table has no way
of knowing which was meant.

On hen lysozyme in 1a2y the two rank residues almost identically, rho = 0.94,
and each correlates with DiscoTope 2.0's half-sphere combination at rho =
0.92. If that holds across the benchmark then the three surface features are
close to one measurement under three names, which would be the more useful
result than any one of their AUCs. One antigen does not establish it, so the
correlation matrix over all antigens is reported beside the AUC table.

### Which propensity scales, and why

Three tiers, each with a stated reason.

The five scales the pipeline already carries, because they fill the five
scale slots the IEDB serves and are what a reader will expect to see
compared. Four of them are the tables the IEDB ships, checked value for
value against the resource's own documentation. The fifth is not: where the
IEDB serves Karplus and Schulz, this pipeline carries Vihinen's table, and
`episieve/scales.py:70-77` records that substitution and why the numbers
were kept while the citation was corrected.

| Scale | Reference | DOI |
|---|---|---|
| Parker hydrophilicity | Parker, Guo and Hodges 1986 | 10.1021/bi00367a013 |
| Emini accessibility (window mean) | Emini et al. 1985 | 10.1128/jvi.55.3.836-839.1985 |
| Vihinen flexibility | Vihinen, Torkkila and Riikonen 1994 (AAindex VINM940101) | 10.1002/prot.340190207 |
| Kolaskar-Tongaonkar antigenicity | Kolaskar and Tongaonkar 1990 | 10.1016/0014-5793(90)80535-q |
| Chou-Fasman beta-turn propensity | Chou and Fasman 1978, Adv Enzymol 47:45-148 (the twenty values of AAindex CHOP780203, under the assignment `episieve/scales.py:95-105` records) | 10.1002/9780470122921.ch2 |

Three of these need a note. The flexibility table in `episieve/scales.py`
was labelled Karplus and Schulz until it was checked against the source; it
is not theirs, and the module records the correction. The column named
Emini accessibility (window mean) is the window's arithmetic mean of Emini's
per-residue values and not the published quantity, which is their product
divided by the mean to the window's power; the multiplicative form is what
`episieve/bcell.py` computes for the sequence pipeline, where it is
standardised on the log because it is multiplicative, and across the chains
of the feature tables the two forms rank residues at a median Spearman rho
of 0.9740, lowest 0.7985, with 19 of 778 chains below 0.9
(`analysis/feat/emini_forms.txt`). The Chou and Fasman values were compared
residue by residue with the table the IEDB serves for its beta-turn method
and all twenty agree, so what had to be corrected above was the AAindex
entry number and not the numbers.

The epitope-derived log-odds propensity of DiscoTope 1.0
(doi:10.1110/ps.062405906), because it is the only one of these scales
derived from epitopes rather than from physicochemistry, and because it is
the propensity term that DiscoTope 2.0 inherits, which puts it in the same
lineage as the method we are separately re-deriving.

AAindex1 as a whole (doi:10.1093/nar/gkm998), as the wide sweep. Blythe and
Flower's 484 scales establish that the negative result has to be general to
be worth stating: a claim about five scales is a claim about five scales.
Whether their 484 is exactly an AAindex1 release is stated in their Methods,
which is not open access from this environment, so the two collections are
reported as related rather than identical and the AAindex release used is
recorded.

### B-factor is the one feature no predictor carries

Westhof et al. reported in 1984 that segmental mobility correlates with the
location of antigenic determinants (doi:10.1038/311123a0), and the claim is
still cited in the introductions of structure-based predictors, ElliPro's
among them. No predictor in our survey uses the crystallographic B-factor as
a feature. DiscoTope-3.0's Table 1 carries the AlphaFold pLDDT in a
comparable slot, but pLDDT is a model-confidence score rather than a
measurement of mobility, and it exists only for predicted structures. SEMA 1.0's
feature set is ESM-1v and ESM-IF1 embeddings (doi:10.3389/fimmu.2022.960985)
and contains neither; SEMA 2.0 replaces both, as `predictor_survey.md`
records.

So B-factor enters the list as a published antigenicity claim that the field
cites and has not put into a model. That makes it the most informative
feature to score and the one that needs the most care. It is the only feature
here that can produce a confident result for the wrong reason, so the
controls below are part of the design rather than a robustness appendix, and
the feature is not reported at all unless all of them are in place.

**Electron microscopy entries are excluded, not stratified.** The B-factor
field of an EM entry is not a crystallographic temperature factor; depending
on the refinement it may hold a per-atom ADP, a map sharpening factor, or
zero. Stratifying would put a quantity with a different meaning in the same
column. 1,682 of the 7,269 entries are EM, and the number excluded is
reported with the result. The other six features keep the EM entries and are
stratified by method as already planned, so the exclusion is specific to
this feature.

**Values are standardised within the chain.** Raw B depends on resolution,
on the refinement program, on whether TLS or anisotropic refinement was used,
and on the overall scale the depositor chose. Only the ranking of residues
within one chain is comparable across entries, so the feature is the
within-chain z-score and the raw value is not scored.

**Resolution is reported as a covariate.** A low-resolution structure has
flatter, more restrained B-factors, and epitope residues are not uniformly
distributed over resolution classes. If the discrimination tracks resolution,
what has been measured is data quality and not mobility. The per-antigen AUC
is therefore reported against resolution, and the result is stated as
conditional on that relationship being flat.

**The complex itself is a confound, and it is the one that would invalidate
the measurement.** An antibody bound to its epitope restrains exactly those
residues, so their displacement parameters fall. Reading B from the complex
measures the consequence of binding and then reports it as a property that
predicts binding. On hen lysozyme in 1a2y the mean B-factor of the D1.3
epitope is 14.7 against 28.7 for the rest of the chain, so the feature
discriminates strongly and in the direction opposite to Westhof's claim.
That is the confound, not a finding. B-factor is therefore scored on an
unbound structure of the same antigen where one exists, and the antigens with
no apo structure are reported as not measurable for this feature rather than
scored from the complex. The same reading from the complex is kept alongside,
labelled as the confounded measurement, because the size of the gap between
the two is itself worth reporting.

**The Methods will say that crystallographic B is not mobility.** A single
displacement parameter absorbs genuine thermal motion, static disorder over
the molecules of the crystal, and model error, and refinement protocol
choices redistribute all three. Westhof's claim is about segmental mobility;
B is a proxy for it, and a lossy one. The comparison with DiscoTope-3.0 is
recorded in the same place: that method puts pLDDT in the slot where a
mobility feature would go, and pLDDT is a model's confidence in its own
prediction, not a measurement of anything about the protein. Neither
quantity is mobility, and they are not the same substitute for it.

## The design

The 2x2 applies to each feature unchanged:

|  | no stratification | position stratification |
|---|---|---|
| curated labels only | A | B |
| completed labels | C | D |

Labels. `curated_only` is the epitope set as the curation marks it;
`completed` is that set corrected by reading the coordinates, which is the
pipeline's own claim. Both published and coordinate-derived epitope
definitions are already computed per antigen chain: surface residue losing
at least 5% RSA on antibody binding, and heavy atom within 4.5 A.

Stratification. Without it, every residue of the antigen is a candidate and
a feature that merely identifies the surface will score well. With it, the
comparison is within the accessible surface only (RSA at or above 0.10), so
a feature has to separate epitope from non-epitope surface, which is the
question a user of a predictor actually has.

Unit of analysis. Each feature is scored per antigen, then averaged over
antigens, with the per-antigen spread reported. Pooling residues across
antigens would let a few large antigens set the result, and it would hide
the between-antigen variance that is the honest measure of how much a
feature can be relied on for an antigen nobody has scored before.

Statistic. Per-residue ROC-AUC with the per-antigen mean and its confidence
interval, and AUC-PR alongside it because the positive class is a small
fraction of the surface. Direction is fixed in advance from the source
paper's claim, so a feature that scores below 0.5 is reported as scoring
below 0.5 rather than reversed.

Reporting rule. Every feature is reported in all four cells, including
features that fail. A feature that carries no signal is a result, and the
only reason Blythe and Flower's paper is still useful is that they published
the cells that came out near 0.5.

### The scope of the claim

What is measured here is a closed and nameable set: the hand-designed
structural and sequence quantities that ElliPro, DiscoTope 2.0, BEpro and the
propensity literature compute from coordinates by a stated formula. A result
that these quantities are not separable from exposure is a claim about them
and about the methods built on them. It is not a claim that structure carries
no information beyond exposure, and it must not be written as one.

The distinction matters because the two generations of method are built from
different material. ElliPro scores an ellipsoid percentile; DiscoTope 2.0
scores a half-sphere count and an accessibility; those are formulas, and this
design can take them apart. BepiPred-3.0 and DiscoTope-3.0 score a learned
representation, an ESM-2 or ESM-IF1 embedding, which is not a quantity with a
formula but the state of a trained network. Whether such a representation
carries structural information that exposure does not is a different question,
asked of different material, and nothing measured here answers it.

So the claim is stated at the width of the measurement: the hand-designed
structural quantities these methods use behave as one measurement, and that
measurement is accessibility. The learned representations are untested here
and are recorded as such in the limitations.

### What counts as one antigen

One antigen is one UniProt accession, not one chain of one entry. SARS-CoV-2
spike carries several hundred antibody-bound chains in this set; counting
each of them as an antigen would make the averages a statement about how
often a protein has been crystallised rather than about the feature.

Merging an antigen's entries needs a residue frame they share, and sequence
identity does not supply one: a majority of this set's spike chains belong to
constructs that differ from each other, since every variant and every
stabilising substitution is a different entity sequence. The frame used is
the depositor's own UniProt cross-reference, read out of the coordinate file
(`structure.sifts_entity_map`), which survives internal deletions and
substitutions where a constant offset would not. An entry with no
cross-reference cannot join a merged label set, and is counted as such
rather than aligned by guesswork.

Features come from one representative entry per antigen: the entry showing
the most of the antigen, with resolution breaking the tie. Coverage comes
first because a feature cannot be scored at a position that is not modelled.
The representative's identity, method and resolution are reported with every
antigen, so a reader can see what the features were read from.

The curated and completed label sets then differ in exactly one way. The
curated set is the representative entry's own footprint, which is what a
benchmark assembled from single entries sees. The completed set is the union
over every entry of that antigen. Nothing else about the comparison changes
between the two, which is what makes the difference between them readable as
the cost of the single-entry habit.

**Three totals, and which one the figure is.** The same table gives a
different total at each level the rows can be read at, and a figure quoted
without naming its level is not checkable. Counted in
`analysis/feat/population_units.txt`: 389 distinct accessions, 388 distinct
chains of entries, 384 distinct entries. The row count equals the accession
count, because no accession appears twice, so a count of antigens is a count
of distinct proteins and the unit above is the unit the figure is in. The
other two are lower because five entries carry two accessions each. Four of
those five carry them on different chains, which is just how a complex is
deposited and leaves the two sets of coordinates separate. The fifth carries
both on one chain, a construct with a fusion partner, so those two rows are
read off the same coordinates and are not separate observations of a structure
in the way the rest are. That pair is named there rather than dropped: no
antigen is removed for a property of how it was deposited once the figures
exist.

### Which chains are in the coordinate model

The antibody is always removed before a feature is read; that is the whole
point of the exercise. The antigen's own copies are a separate question, and
the answer is not the same for every antigen. The footprint reader computes
the free accessible area of the antigen chain in isolation, so a subunit of a
trimer is measured as a monomer; `featurise.chain_features` takes the chains
to keep as an argument and the driver passes the same-sequence chains of the
antigen's declared assembly, so the particle measured is the one the
depositor declared.

**Correction.** That sentence describes what the driver is meant to pass, and
for most antigens it is what the driver does pass. The dictionary of sequences
it compares against holds only the entry's passing antigen chains, so a copy
of the antigen that sits in the declared assembly without being a passing
antigen chain itself is never offered to the featuriser, and for those
antigens the particle measured is smaller than the one the depositor declared.
Over the 440 antigens whose committed keep set is held in this container the
two rules differ for 12 of them, accessibility moves for 11 and for 757
residues, and every one of those residues is more exposed in the committed
column than in the recomputation. The count and the affected antigens are in
`../analysis/feat/keep_rule.txt`, the correction is keyed to each place it
touches in `../analysis/corrections.txt`, and the displacement parameter this
section's measurement is about does not depend on which chains are in the
model and is unmoved by the difference.

This is not a detail that affects a handful of entries. Close to half of the
passing antigen chains in this set sit in a declared assembly that holds
another copy of their own entity, which is what a set dominated by viral
glycoproteins looks like. What follows was measured rather than asserted, by
recomputing both label definitions and the exposure of the same chain with and
without its own copies.

The measurement separates into three findings, and they do not all point the
same way.

**The surface mask moves, and the movement is real burial.** Measured over
120 chains, chosen because their declared assembly holds
another copy of their own entity, 18.6% of the residues that are surface on
the isolated chain are not surface on the particle: 72.5% of residues against
59.0%. That population is the one where the question arises, so this figure
is the size of the effect where it exists and not the size of it in the scored
set; the scored set's own figure is below. That is
not an artefact of where the 0.10 threshold sits. Of the residues that cross
out, only 6.5% land within one hundredth of the cut, while 65.5% fall below
half of it, 31.2% below 0.02 and 10.9% below 0.005, which is buried; they lose
a median of 0.242 RSA and a mean of 0.279, not a sliver. Nor is it an artefact
of the particular cut: moving it from 0.05 to 0.25 moves the share from 12.5%
to 29.5% and never makes it small. The loss scales with the number of copies,
as it must: 6.2% for a dimer, 6.8% for a trimer, 23.0% at three to five
copies, 40.3% at twelve or more. Read at 88 chains and again at 120 the figures
agree to within a percentage point, so the sample is adequate to them.

**The epitope labels barely move.** The same comparison over 60 chains loses
3.4% of the residues the published definition calls epitope (28 of 826), and
42 of the 60 chains lose none at all; over the 120-chain set the labelled
residues that cross out are 2.6% of those on the isolated surface. The few
that do cross are genuinely borderline: their accessibility on the particle
has a median of 0.072 against a cut of 0.10, with 14.6% within one hundredth
of it. Epitope residues are the most exposed residues on the chain, so they
sit furthest from the threshold.

Those two together say where the decision bites. It is consequential for the
**stratification**, whose denominator it rebuilds, and nearly inconsequential
for the labels. Every stratified figure in the 2x2 therefore depends on this
choice and every unstratified one hardly does, which is worth stating in the
results rather than leaving a reader to infer it.

### How much the mask choice moves the answer

The four masks were built because the choice had to be made and could not be
made from the literature. What it costs was then open, and no argument
settles it: a 2% change in a denominator can move an AUC by nothing or by a
great deal depending on which residues change, and the residues that change
here are the buried ones, which is the end of the scale the statistic is most
sensitive at. So the stratified cell was recomputed under each mask.

Two populations have to be separated, because the representative entries are
much less oligomeric than the chains. Of 1,122 scored antigens, 882 have no
second copy of their own entity in their representative's declared assembly
at all, so for 78.6% of them the particle mask and the isolated mask are the
same set of residues and they can only dilute the comparison. The figure
quoted above, close to half, is per antigen chain, over a footprint
population dominated by viral glycoproteins; per antigen it is 21.4%, and
203 antigens (18.1%) actually lose surface. This is the same counting-unit
effect recorded below, and it is why the comparison is run twice.

| | denominator changed | largest AUC move | largest conditional-AUC move | largest partial-rho move |
|---|---|---|---|---|
| particle vs isolated, all 1,122 antigens | 2.02% (4,217 of 209,159) | 0.0069 | 0.0016 | 0.0018 |
| particle vs isolated, the 203 it changes | 9.17% (4,217 of 46,011) | 0.0364 | 0.0084 | 0.0095 |
| union-over-entries vs isolated, all 1,122 | 4.62% (9,668 of 209,159) | 0.0075 | 0.0017 | 0.0022 |
| union-over-entries vs isolated, the 724 it changes | 7.04% (9,668 of 137,278) | 0.0113 | 0.0025 | 0.0032 |

Across all four masks on the full set the stratified AUC of the leading
features spans 0.570 to 0.585, a range of 0.015.

Where the choice bites hardest the level does move: on the 203 antigens the
particle mask changes, RSA falls from 0.626 to 0.590 and CX from 0.637 to
0.602. That is a real dependence and an absolute AUC quoted from this design
should be quoted with its mask. But every feature moves by the same amount
and in the same direction, so the ranking is unchanged, and the two
statistics the redundancy conclusion rests on barely move at all: the
conditional AUC within RSA deciles shifts by at most 0.0084 and the partial
rank correlation given RSA by at most 0.0095, on a subset built to maximise
the disturbance. The conclusion that the geometric terms add nothing to
exposure is therefore not a consequence of the mask, and that is a measured
statement rather than an assumed one.

**The coordinate definition does not move at all, and that is the point of
including it.** A heavy atom within 4.5 A of an antibody atom reads no
accessible area, so adding chains the calculation never looks at cannot change
it. Measured anyway over 60 chains: 957 contact residues before, 957 after,
none differing. This is a check on the implementation, not a discovery; a
non-zero difference would have been a bug. Its value is as an invariant
baseline against which the published definition's movement is read.

## Cost of substituting the coordinates

A structural feature is only usable where a structure exists. For each
feature we measure the rank correlation between the value computed on the
antigen's own solved coordinates and the value computed on substituted
coordinates, in the two tiers the pipeline already supports: a homologue
structure, and a predicted structure.

RSA is measured: rho 0.738 on homologue coordinates, 0.704 on predicted.
The same measurement is to be made for the ellipsoid protrusion index, the
CX protrusion index, half-sphere exposure and B-factor. Propensity is
sequence-derived and does not move with the coordinates, so its entry is
exact by construction and is recorded as such rather than left blank.
Conservation depends on the homologue alignment, not the structure, and the
same applies.

B-factor is expected to be the weakest of these and the measurement should
say so with a number: a homologue's displacement parameters come from a
different crystal at a different temperature, and a predicted structure has
no displacement parameters at all, only pLDDT in the same field. If the
correlation is near zero, that is the finding.

Put beside the discrimination result, this gives one table that answers two
questions at once: which feature carries the signal, and how much of that
feature survives when the coordinates are not the antigen's own. A feature
that scores well and transfers badly is a different recommendation from one
that scores moderately and transfers well, and neither is visible from a
single predictor benchmark.

## What each feature adds to accessibility

Every feature is reported in all four cells. The full tables, with standard
deviations, AUC-PR and every denominator, are in `../analysis/feat/cells.txt`;
the AUC alone is set out here, because that is the figure the published claims
are stated in and the figure this design moves.

| Feature | A curated, all | B curated, surface | C completed, all | D completed, surface |
|---|---|---|---|---|
| rsa | 0.671 | 0.579 | 0.671 | 0.577 |
| cx | 0.666 | 0.578 | 0.668 | 0.578 |
| hse_discotope2 | 0.662 | 0.577 | 0.664 | 0.577 |
| hse_up | 0.654 | 0.569 | 0.655 | 0.569 |
| ellipsoid_pi | 0.633 | 0.561 | 0.638 | 0.565 |
| emini | 0.561 | 0.533 | 0.565 | 0.537 |
| parker | 0.557 | 0.526 | 0.562 | 0.531 |
| flexibility | 0.557 | 0.524 | 0.562 | 0.529 |
| hse_down | 0.544 | 0.526 | 0.546 | 0.527 |
| chou_fasman_turn | 0.543 | 0.520 | 0.546 | 0.522 |
| kolaskar_tongaonkar | 0.439 | 0.464 | 0.436 | 0.461 |
| bfactor_z | 0.382 | 0.324 | 0.415 | 0.354 |
| antigens scored | 1,023 | 1,022 | 1,058 | 1,055 |
| residues | 285,473 | 193,710 | 296,000 | 200,468 |
| labelled residues | 19,266 | 17,442 | 31,803 | 28,229 |
| labelled share | 6.75% | 9.00% | 10.74% | 14.08% |

Both axes move something and they move different things.

**Stratification costs about 0.09 of AUC, and the published figures are
unstratified.** Accessibility goes from 0.671 to 0.579 between A and B and
from 0.671 to 0.577 between C and D, and every feature above chance falls by
a comparable amount. The order barely changes: all four cells agree on which
quantities lead, which is why the conclusion drawn here is about the level
and not about the ranking. The exception runs the other way. Kolaskar and
Tongaonkar's scale rises, 0.439 to 0.464 and 0.436 to 0.461, because it
scores below chance to begin with and the stratum removes the buried interior
where it is most wrong.

**Completing the labels costs nothing in AUC and shows only where the class
balance is.** Reading the epitope set from the coordinates rather than from
the curation moves no feature's AUC by more than 0.005, accessibility by
0.000 exactly. The displacement
parameter is the only one that moves at all, by 0.033 and 0.030, and it
remains far below chance in both cells. What label completion does move is
AUC-PR: accessibility goes from 0.171 to 0.228 without the stratum and from
0.175 to 0.231 within it, a third better, because the positive class is no
longer a twentieth of the set. So the two axes are not two versions of one
adjustment, and a study that applied only one of them would have been read as
though it had applied the other.

### The three controlled statistics, and an external scale for them

Cell D carries both controls and is where the claim is settled. The
conditional AUC is computed inside deciles of RSA and averaged over them, so
a quantity that merely tracks exposure has its exposure held still. The
partial Spearman is the feature against the label with RSA partialled out.
The incremental AUC is out of fold: `rsa + feature` is fitted with the scored
antigen held out, so a gain cannot come from fitting the antigen it is read
on. Direction is the constant fixed in advance from each source paper.

| Feature | conditional AUC | partial rho | incremental AUC over RSA | 95% CI | of the published gap | antigens improved | sign test p, Holm |
|---|---|---|---|---|---|---|---|
| bfactor_z, **bound** coordinates | 0.320 | -0.225 | **+0.1087** | [+0.0986, +0.1187] | 217% | 76.9% | 6.78e-71 * |
| bfactor_z, **antibody-free** coordinates | 0.524 | +0.022 | **+0.0031** | not paired | 6.2% | 52.7% | 0.31 |
| ellipsoid_pi | 0.527 | +0.022 | +0.0055 | [+0.0019, +0.0091] | 11.0% | 52.0% | 0.92 |
| hse_discotope2 | 0.532 | +0.028 | +0.0037 | [+0.0006, +0.0067] | 7.3% | 52.1% | 0.92 |
| kolaskar_tongaonkar | 0.469 | -0.033 | +0.0033 | [-0.0007, +0.0072] | 6.6% | 50.8% | 1.00 |
| emini | 0.527 | +0.029 | +0.0018 | [-0.0019, +0.0055] | 3.6% | 51.0% | 1.00 |
| hse_down | 0.514 | +0.013 | +0.0017 | [+0.0005, +0.0028] | 3.4% | 53.6% | 0.077 |
| cx | 0.528 | +0.024 | +0.0009 | [+0.0005, +0.0013] | 1.9% | 53.8% | 1.86e-03 * |
| hse_up | 0.523 | +0.019 | -0.0010 | [-0.0033, +0.0013] | -2.0% | 48.2% | 1.00 |
| parker | 0.519 | +0.019 | -0.0021 | [-0.0062, +0.0020] | -4.1% | 47.5% | 0.92 |
| chou_fasman_turn | 0.513 | +0.013 | -0.0027 | [-0.0063, +0.0010] | -5.3% | 49.7% | 1.00 |
| flexibility | 0.516 | +0.016 | -0.0030 | [-0.0069, +0.0008] | -6.1% | 47.3% | 0.77 |

`*` marks a sign test that survives the Holm correction across the eleven
features at alpha 0.05. Holm rather than Bonferroni because it is uniformly
more powerful and assumes nothing about independence, which these features
plainly do not satisfy. The test itself is exact and two-sided over antigens,
on the per-antigen gains, with ties set aside: an antigen whose gain is
exactly zero is evidence for neither direction.

The displacement parameter appears twice on purpose. Read from the complex it
is the largest effect in the table by two orders of magnitude; read from an
antibody-free structure of the same protein, on the same labels, it falls in
with the rest. A reader who takes this table out of the document must not be
able to come away believing the B-factor is useful, so the row that would
licence that reading does not stand alone. The free row is measured on the
389 antigens that can be scored both ways and carries no interval of this
kind, because it comes from the paired design reported below; its own
confidence statement is there, as is the sign test, 205 of 389 at p 0.31.

Effect size first, test second, and the size is judged on a published scale
rather than on one of ours. An earlier draft called 0.01 of AUC the line,
which settles the question by assuming it. The external scale is this: Rahman et al. 2016
(doi:10.1074/jbc.M116.729020) found disorder tendency "discriminated best of
all algorithms tested (AUC = 0.75 for IUPred-L), highly significantly better
than Bepipred (AUC = 0.70), the next-best algorithm". A gap of 0.05 of AUC is
therefore what one method beating another looked like in the literature these
quantities come from, and the table reports each gain as a percentage of it.
CX's gain is 1.9% of that gap. The largest among the eleven, the ellipsoid
index, is 11.0%. The only quantity that reaches half the gap is the
displacement parameter read from the complex, which is the artefact.

**Correction.** That scale is withdrawn, and the paragraph above stays as it
was written. The bibliographic record of the source is confirmed, but the
sentence the two values are quoted from could not be checked at its source
from this environment: the reachable part of the record carries no area under
the curve for any algorithm, and the open repository that holds the article
serves no full text for it. A number used as a standard of a field has to be
verifiable at its source, so it is read as one nowhere in this work any
longer. The percentages in the table stay, because each is a committed gain
divided by that number and the division is what was published; the gains, the
intervals and the tests are untouched. What the sizes are read against instead
is internal, and `../analysis/corrections.txt` prints it and keys the
withdrawal to every committed place the number stands.

A second external scale was sought and not obtained. Cia, G., Pucci, F. &
Rooman, M. (2023) Critical review of conformational B-cell epitope prediction
methods, *Brief. Bioinform.* **24**(1), bbac567, doi:10.1093/bib/bbac567,
benchmark nine conformational predictors against each other, which would give
a second published figure for the distance between methods. The bibliographic
record is confirmed in PubMed. The full text is not: the article has no PubMed
Central deposit and the publisher's host is refused from this environment, so
its numbers are not quoted. One yardstick that can be checked is worth more
than a second one reconstructed from memory.

**Correction.** Neither of the two could be checked in the end. The sentence
this one's figures are quoted from is not in the reachable part of its record
either, so the yardstick that was kept because it could be checked is
withdrawn on the same ground as the one that was not quoted.

### Where the interval and the sign test disagree, and why

Two features have an interval on the mean that excludes zero and a sign test
that does not survive correction: the ellipsoid index, +0.0055 with the
interval +0.0019 to +0.0091 and Holm 0.92, and the DiscoTope 2.0 half-sphere
count, +0.0037 with +0.0006 to +0.0067 and Holm 0.92. Both are reported
rather than resolved in favour of whichever reads better, because the two
statistics answer different questions. The interval asks whether the average
antigen's gain is nonzero; the sign test asks whether most antigens gain at
all. They come apart when a few antigens carry the whole mean, and that is
what has happened here.

| Feature | mean | median antigen | top decile mean | the other nine | top decile share |
|---|---|---|---|---|---|
| bfactor_z, bound | +0.1087 | +0.1408 | +0.3322 | +0.0839 | 30.5% |
| ellipsoid_pi | +0.0055 | +0.0032 | +0.1167 | -0.0069 | 214.1% |
| hse_discotope2 | +0.0037 | +0.0026 | +0.0939 | -0.0064 | 257.1% |
| kolaskar_tongaonkar | +0.0033 | +0.0014 | +0.1157 | -0.0093 | 355.0% |
| emini | +0.0018 | +0.0015 | +0.1060 | -0.0098 | 587.3% |
| hse_down | +0.0017 | +0.0021 | +0.0361 | -0.0022 | 216.0% |
| cx | +0.0009 | +0.0008 | +0.0128 | -0.0004 | 137.5% |
| hse_up | -0.0010 | -0.0013 | +0.0691 | -0.0088 | - |
| parker | -0.0021 | -0.0040 | +0.1122 | -0.0148 | - |
| chou_fasman_turn | -0.0027 | -0.0001 | +0.0997 | -0.0141 | - |
| flexibility | -0.0030 | -0.0058 | +0.1050 | -0.0151 | - |

The share is the total gain of the best tenth of antigens as a percentage of
the total gain of all of them, and it is left out where the feature loses
ground overall, because a share of a negative total comes out negative and
reads as the opposite of what it is.

Read the ellipsoid index's row. The best tenth of antigens gain +0.1167
each, a real and useful amount; the remaining nine tenths lose 0.0069 each,
so the top tenth accounts for 214% of a total the rest is pulling down. The
same pattern holds for every small-gain feature in the table, at 257% for the
DiscoTope 2.0 count and 587% for Emini's scale. These are not features that
add a little to every antigen. They are features that add a lot to a tenth of
antigens and take a little from the rest, and nothing in the mean says which
tenth in advance.

CX is the exception, in the other direction, and that is why its sign test
survives. Its gain is the smallest in the table, 1.9% of the published gap,
but it is spread: the median antigen gains +0.0008 and the top decile holds
only 137.5% of the total. By contrast the bound displacement parameter, the
one artefact in the set, is the only feature whose top decile holds less than
the whole, 30.5%, which is what a signal that is actually present in most
antigens looks like. A small effect that holds for most antigens and a large
one that holds for a tenth are different findings, and only the first would
transfer to an antigen nobody has scored.

*From* `analysis/feat/cells.py` and `analysis/feat/increment2.py`, tested by
`analysis/feat/signtest.py` and `analysis/feat/concentrate.py`, tabulated in
`analysis/feat/cells.txt`, `analysis/feat/signtest.txt` and
`analysis/feat/concentrate.txt`. The per-antigen gains the last two are
computed from are kept in `analysis/feat/increment_gains.tsv`.

### The half-sphere radius: what the published value would have changed

The half-sphere feature as computed is not the feature as published, and the
gap is in one parameter. DiscoTope 2.0's Table S3 reports a per-fold optimum
of k = 12-14 A for the upper count alone and k = 16-18 A for the combination
its Table S2 defines, which is the quantity `hse_discotope2` implements. This
package uses 13 A, the midpoint of the wrong row. A reviewer is entitled to
ask whether the conclusion rests on that mistake, and the answer has to be a
measurement rather than an argument.

The measurement rebuilds the feature at 13, 16 and 18 A on the same antigens,
the same frozen positions, the same labels and the same stratum, with one
exact control: the accessibility column recomputed from the refetched
coordinates has to equal the frozen one residue by residue. It does, at
237,689 of 237,690 positions, the one exception a position the entry no longer
maps. So the radius is the only thing that moved. That control is necessary
and it is not the answer; it establishes what the comparison is, not what it
says.

| `hse_discotope2`, bound reading | mean increment over accessibility | 95% CI | sign test |
|---|---|---|---|
| 13 A, as the package computes it | +0.0031 | [-0.0020, +0.0081] | 221+/192-, p 0.17 |
| 16 A | -0.0016 | [-0.0079, +0.0048] | 192+/223-, p 0.14 |
| 18 A, the published radius | -0.0037 | [-0.0110, +0.0036] | 186+/228-, p 0.044 |

| The drop, bound minus free, per antigen | mean | 95% CI | sign test |
|---|---|---|---|
| 13 A | -0.0047 | [-0.0098, +0.0004] | 183+/223-, p 0.053 |
| 16 A | -0.0080 | [-0.0145, -0.0015] | 171+/235-, p 0.0017 |
| 18 A | -0.0081 | [-0.0153, -0.0009] | 168+/237-, p 0.00071 |

Read down the first table and the published radius does not rescue the
feature from the bound reading; it costs it more. At 13 A the increment is
positive and its interval covers zero. At 16 A it is negative. At 18 A it is
more negative still, and the sign test reaches 0.05 while the interval on the
mean does not -- the disagreement the section above explains, and here it
cuts against the feature rather than for it.

Read down the second and the comparison the argument rests on is unmoved in
sign and strengthened in size: the drop holds its direction at every radius,
grows from -0.0047 to -0.0081, and its p-value falls by two orders of
magnitude. **So 13 A is the radius least favourable to the finding.**
Reporting the main analysis there is conservative, not convenient, which is
why it is left at 13 A with this table beside it rather than rebuilt at 18 A.

Four hundred and forty antigens enter this, not the 1,122 the features were
built for, and the reduction is availability rather than selection. The
comparison needs two readings of one residue, so an antigen enters only if a
structure of it without an antibody exists and the two structures share
positions: 526 of 1,122 have such a reference, and 440 of those share enough
of it. Both conditions are about what the PDB holds, neither was evaluated
against any feature's performance, and the walk that found the references ran
before any radius was computed, taking the first antibody-free entry within
fifty candidates by a fixed ranking. The 86 antigens with a reference but too
little overlap are itemised in *What the bound state was worth, measured*
below. Each row falls further, to 415 and 406, where a reading has fewer than
five labelled or twenty unlabelled residues in the stratum for its own AUC to
be a measurement; that threshold is a property of the labels, is applied
identically at every radius, and so leaves the three rows of a reading on one
set of antigens and comparable with each other.

*From* `analysis/feat/hse_radius.py`, tabulated in
`analysis/feat/hse_radius.txt`, with the same sensitivity on Docking
Benchmark 5.5 in `analysis/db5/hse_radius.txt`.

## Changing only the coordinates changes the answer thirty-two fold

This result is about the design of the field's benchmarks and not about any
one feature, so it is stated on its own rather than left inside the B-factor
section that produced it.

Hold everything fixed but the coordinates. The same 389 antigens, the same
residues, the same labels read from the same antibody complexes, the same
direction constants, the same out-of-fold procedure, the same surface gate
applied to each structure's own exposure. Score the features once on the
complex and once on an antibody-free structure of the same protein. The
incremental AUC of the displacement parameter over accessibility falls from
+0.0997 to +0.0031, a factor of thirty-two, and the share of antigens it
holds for falls from 75.1% to 52.7%, which is chance. Nothing about the
labels, the statistic or the antigen set differs between those two numbers.
The coordinates differ.

The direction of what remains is what identifies it as an artefact rather
than a measurement.

| Reference used | antigens | bound gain | free gain |
|---|---|---|---|
| every comparable antigen | 389 | +0.0997 | +0.0031 |
| apo reference | 234 | +0.1217 | +0.0005 |
| homo-oligomeric reference | 155 | +0.0622 | +0.0068 |
| reference solved by diffraction | 309 | +0.1221 | +0.0010 |
| both sides solved by diffraction | 276 | +0.1384 | +0.0002 |

A real signal survives a cleaner comparison best. This one does the opposite.
The apparent bound gain is largest, +0.1384, where both structures come from
diffraction and the temperature factor means the same thing on both sides,
and smallest, +0.0622, where the reference is a homo-oligomer that may itself
be partly ordered by its own subunit contacts. The cleaner the reference, the
larger the thing that vanishes when you use it. A quantity whose apparent
value grows with the quality of the comparison it fails is measuring the
consequence of binding, not its cause.

### The field named the mechanism in 2016 without measuring it

Rahman et al. (doi:10.1074/jbc.M116.729020), in the same paper that supplies
the yardstick used above, set out the mechanism in words: "disordered
segments crystallized together with binding antibodies are usually classified
as ordered structure in the antigen-antibody complex, despite their lack of
ordered structure in the unbound state. Thus, datasets generated by
crystallography may inherently under-represent B-cell epitopes with high
disorder tendency." The surrounding passage lists the same bias in the
Protein Data Bank at large: it is "biased toward proteins of common interest
that are easy to produce and crystallize", "disordered protein regions are
removed from expressed proteins", and "crystal packing is thought to enforce
certain disordered regions to become ordered, resulting in incorrect
characterization of disordered protein residues."

Their concern was that the label set under-represents disordered epitopes.
The measurement above is the other half of the same mechanism: the same
ordering that hides disordered epitopes from the label set also writes the
interface into the feature, because the antibody that ordered the loop is
still in the file the feature was read from. That is why this is recorded
here rather than treated as a new idea. The mechanism was stated a decade
ago; what was missing was a number for it, measured on one set of residues
with the coordinates as the only thing that changed.

**Correction.** The quotations in this section are from the same source as the
withdrawn yardstick and were not checked at their source either. They are
statements in words, no figure of this work rests on them, and the measurement
this section is about is argued from the measurement itself. They are listed
beside the withdrawal in `../analysis/corrections.txt` so that the two uses of
one source are not treated differently.

**Source unverified: not carried into the manuscript.** What these quotations
support is one statement and not a figure: that the mechanism had been named
in words before this work measured it, which is why the measurement is
reported as a number for something already said rather than as a new idea.
Since the sentences cannot be checked at their source from here, they stay in
this document and go no further. Nothing written from these documents quotes
them, and the statement about what had already been said is to be made from a
source that can be checked, or not made at all.

Two sources already in these documents can be checked, and between them they
carry most of what the unchecked quotations were used for. Westhof et al.
(doi:10.1038/311123a0, PMID 6206398), the paper the displacement parameter
itself rests on, gives the premise and the adaptive mechanism in the abstract
its record serves: continuous antigenic determinants "correspond to those
surface regions in the protein structure, as determined by X-ray
crystallography, which possess a run of high-temperature factors along the
polypeptide backbone, that is, a high segmental mobility", and "the mobility
of an antigenic determinant may make it easier to adjust to a pre-existing
antibody site not fashioned to fit the exact geometry of a protein". Ren et
al. (doi:10.1186/1471-2105-16-S18-S12, PMC4682424), recorded in the next
section, gives the bound-state half in its own words: bound structures "may
contain unfair binding information such as bound-state B-factors and
protrusion index which could exaggerate the epitope prediction performance".

What neither of them carries is the disorder claim, that a set built from
crystallography under-represents epitopes with a high disorder tendency. No
checked source in these documents carries it, no measurement here rests on
it, and it is not asserted from this work.

### What three other reports measured, and on what unit

Three published reports touch the mechanism named just above. None of them
is the measurement this document reports, and in each case the reason is
the unit, so the unit is what this record is of.

Ren et al. (doi:10.1186/1471-2105-16-S18-S12, PMID 26681157, PMC4682424)
name the quantity in nearly the words used here: "These bound structures
may contain unfair binding information such as bound-state B-factors and
protrusion index which could exaggerate the epitope prediction
performance", and, of feature analysis in particular, "Traditional feature
analysis has usually been conducted on bound-state structure data sets
which introduced bias to the investigation of structural features such as
RSA, ASA, PI and B-factor". The bias is named and not measured. Their
figures are from one frame only: "All the results were assessed on a
newly-established data set of antigen structures not bound by antibodies,
instead of on antibody-bound antigen structures" (PMC4682424). So no
bound-state figure stands beside the unbound ones for a difference to be
taken between.

The descriptor itself is in their feature set, read from PDB files, and it
ranks inside the top twenty of that set by their own rank-sum test
(PMC4682424). They standardise it within the antigen for the reason this
work also acts on: "Normalized B-factor on each antigen was used here,
because B-factor may be influenced by the experimental conditions, such as
resolution" (PMC4682424). What their unbound set is not is an antigen
paired with its own free form. A candidate enters it by similarity to the
bound set rather than by identity to one entry of it. The rule is "if it
has more than 70% sequence similarity to any antigen in bound state
(i.e., the 598 bound structures)" (PMC4682424). One unbound structure can
carry the epitopes of several complexes, and their mapping step places
308 epitopes onto 92 structures (PMC4682424). Performance is by
complex-based 10-fold cross-validation and is scored by recall, precision,
F-score and MCC; no AUC of any kind appears in the article (PMC4682424).

Zhang et al. (doi:10.1186/1471-2105-12-341, PMID 21846404, PMC3228550) do
set a bound result beside an unbound one, across two different sets of
structures. The bound set is "the dataset published by Rubinstein", which
"consists of 66 non-redundant Ag-Ab structures"; the unbound set is
Liang's, from which "a total of 48 complexes and their unbound structures
were retained" (PMC3228550). The displacement parameter is not among their
descriptors, and their list of them is exhaustive: each residue of a patch
"can be represented as a feature vector of 7 dimensions (1 for relative
accessible surface area, evolutionary conservation, the adjacent residue
distance, and amino acid composition, respectively, 3 for secondary
structure)" (PMC3228550). Their own pair of figures runs opposite to the
inflation named above, in their Table 3, which gives a mean AUC of
0.633 bound against 0.654 unbound (PMC3228550), the unbound figure the
higher of the two. Since the two sets hold different structures, that
difference is a difference between sets as much as between frames, which
is why it is neither a confirmation of the measurement above nor a
counter-example to it.

Wu et al. (arXiv 2606.23830) is recorded as supplied and was not checked at
its source. The host serving the preprint does not resolve from this
container; the refusal is recorded as a refusal, and no other host, mirror
or proxy was tried. As supplied, it evaluates on the bound, unbound and
predicted frames of Docking Benchmark 5.5 (arXiv 2606.23830), accounts for
what is lost by conformational change, and reports no figure in the
predicted frame. The falls and the discrimination are as supplied too:
6.7% overall and 15.6% on flexible antigens (arXiv 2606.23830), and
AUC-ROC 0.886 on rigid against 0.793 on flexible (arXiv 2606.23830). Its
unit is a fitted method's performance across frames, stratified by how far
the antigen moves. The band table for this descriptor over the benchmark's
own displacement thresholds is a separate measurement and is in
`../analysis/db5/irmsd_confound.txt`.

**None of the three measures one descriptor's frame dependence on antigens
paired with themselves.** Ren et al. read the descriptor in one frame only,
Zhang et al. read two frames but neither this descriptor nor one set of
antigens, and Wu et al. read a fitted method rather than a descriptor.

### Why this is not a B-factor problem

The displacement parameter is where the effect is large enough to see at a
glance, and that is the only sense in which it is special. The rank
correlation between the bound and the free reading of the same residues,
tabulated in the next section, says how much of each quantity the bound state
costs, and no structural quantity escapes: 0.84 for accessibility, 0.88 for
CX, 0.72 for the ellipsoid index, against 0.98 for the five sequence scales,
which read no coordinates and serve as the internal control. The displacement
parameter's 0.45 is the extreme of a range, not a category of its own.

So a method evaluated on bound coordinates is evaluated on a set in which
part of the answer has been written into the input, for every feature it uses
and not only for the one where the effect is obvious. That claim is made here
for antibody-antigen interfaces, on this antigen set. Whether it holds for
protein-protein interfaces at large is a separate measurement on a separate
benchmark, whose data source and distribution terms are recorded in
`limits.md`.

## The bound state is a confound for every feature, not only for B-factor

This section is the measurement the section above draws on: what each
feature, and not only the displacement parameter, is worth when the antibody
is taken out of the file it was read from.

The field knows the problem is there. Carroll et al.
(doi:10.3390/biom14080983) evaluated on 29 unbound antigen structures for
exactly this reason. What has not been measured is how much each feature is
inflated by the bound state, and that is what follows.

Each feature is computed twice for every antigen that allows it: once on the
complex, once on an antibody-free structure of the same protein, with the
labels and the residue set held fixed. Two questions are answered separately,
because they are different questions: whether the feature still means the
same thing, which is a correlation, and whether it still discriminates, which
is an AUC.

### What the bound state was worth, measured

Of 816 antigen accessions with candidates to search, 564 (69.1%) have an
antibody-free structure within fifty candidates, 348 of them apo and 216
homo-oligomeric. Of the 1,122 antigens the features were built for, 526 have
such a reference and 440 share enough positions with it to compare, 272
against an apo reference and 168 against a homo-oligomer, over 118,845
shared residues, a median of 214 per antigen. The remaining 86 are reported
rather than dropped: 72 share no position with their reference, 8 have a
reference that maps no residue of the antigen, and 6 share fewer than thirty.

First, whether each feature means the same thing without the antibody. The
rank correlation is between the two readings of the same residues.

| Feature | antigens | mean rho | median rho | mean shift | shift / sd |
|---|---|---|---|---|---|
| parker | 440 | 0.984 | 0.991 | -0.0017 | -0.001 |
| emini | 440 | 0.984 | 0.991 | +0.0001 | +0.001 |
| kolaskar_tongaonkar | 440 | 0.982 | 0.991 | +0.0000 | +0.000 |
| chou_fasman_turn | 440 | 0.981 | 0.989 | -0.0003 | -0.002 |
| flexibility | 440 | 0.977 | 0.989 | -0.0000 | -0.001 |
| cx | 440 | 0.880 | 0.924 | -0.1689 | -0.279 |
| hse_discotope2 | 433 | 0.877 | 0.919 | +0.2105 | +0.063 |
| hse_up | 433 | 0.861 | 0.902 | -0.3211 | -0.046 |
| rsa | 440 | 0.840 | 0.889 | +0.0041 | +0.018 |
| hse_down | 433 | 0.822 | 0.869 | -0.1997 | -0.037 |
| ellipsoid_pi | 440 | 0.723 | 0.805 | -0.0030 | -0.005 |
| bfactor_z | 414 | 0.454 | 0.514 | -0.0060 | -0.012 |

The five sequence scales are the control, and they behave as one: they do not
read coordinates, so their two readings should agree, and they do, at rho
0.98 with a shift of a thousandth of a standard deviation. They are not
exactly one because the window is taken over modelled residues and the two
structures model different gaps, which is the size of that effect. Every
structural quantity sits well below them, and the displacement parameter sits
far below everything, at rho 0.454: it is the one feature in the list that
genuinely does not survive removing the antibody.

Second, what the bound coordinates appeared to add. Both label sets are
scored from both coordinate sets, so the labels are held fixed and only the
coordinates change. The sign test is over antigens, two-sided and exact.

| Feature | AUC bound | AUC free | difference | bound wins | p |
|---|---|---|---|---|---|
| rsa | 0.678 | 0.664 | +0.0138 | 248/423 | 0.00045 |
| cx | 0.674 | 0.667 | +0.0067 | 219/423 | 0.50 |
| hse_discotope2 | 0.670 | 0.666 | +0.0043 | 209/416 | 0.96 |
| hse_up | 0.660 | 0.653 | +0.0066 | 212/416 | 0.73 |
| ellipsoid_pi | 0.639 | 0.632 | +0.0067 | 200/423 | 0.28 |
| emini | 0.559 | 0.559 | +0.0005 | 202/423 | 0.45 |
| flexibility | 0.550 | 0.550 | -0.0006 | 202/423 | 0.42 |
| chou_fasman_turn | 0.549 | 0.549 | +0.0002 | 206/423 | 0.24 |
| hse_down | 0.549 | 0.560 | -0.0112 | 181/416 | 0.011 |
| parker | 0.548 | 0.548 | -0.0005 | 208/423 | 0.15 |
| kolaskar_tongaonkar | 0.442 | 0.442 | +0.0009 | 195/423 | 1.00 |
| bfactor_z | 0.437 | 0.608 | **-0.1713** | 81/397 | 1.1e-33 |

Completed labels; the curated labels give the same picture with the same
signs, RSA +0.0188 (p 1.5e-05) and the displacement parameter -0.2118
(p 4.7e-34).

Three results, and the third was not the expected one.

**For the geometric terms the bound state is worth almost nothing.** CX,
both half-sphere counts and the ellipsoid index move by 0.004 to 0.007 of
AUC and no sign test reaches significance. Accessibility is the exception
and it is a small one: +0.0138 of AUC, significant at p 0.00045 over 423
antigens, which is a real bound-state advantage and a twentieth the size of
the one the displacement parameter showed. A published figure read from
complexes is therefore not materially inflated for these features, which is
worth saying because it was not known and could have gone the other way.

**The displacement parameter inverts.** Read from the complex it scores
0.437, below chance and against Westhof's direction; read from an
antibody-free structure of the same protein, on the same labels, it scores
0.608, above chance and in Westhof's direction. The gap is 0.17 of AUC with
the free reading better in 316 of 397 antigens at p 1.1e-33. So the +0.1456
incremental AUC that `rsa + bfactor_z` showed on X-ray complexes was
circularity and is withdrawn as a result: the antibody orders the interface,
which makes the bound B-factor a strong marker of the interface and therefore
of the answer. The lysozyme illustration in the design section, 14.7 against
28.7, turns out to describe the whole set.

**Westhof's claim separates epitope from surface, and it still does not
beat exposure.** At 0.608 against RSA's 0.664, measured on antibody-free
coordinates over 397 antigens, segmental mobility separates epitope residues
from the rest of the chain. But that figure is unstratified, and the whole
point of this design is that an unstratified figure is mostly a statement
about exposure, so it settles nothing until the same three controls the other
features were held to have been applied to it.

### The displacement parameter under the same controls as everything else

Computed on one antigen set and one set of residues, with only the
coordinates differing. Of the 526 antigens with a free reference, 440 share
at least thirty positions with it and 389 carry enough labelled and unlabelled
residues inside both masks to be scored both ways, over 70,521 bound and
70,493 free residues in the mask and 11,891 and 11,635 labelled ones. The
mask is each coordinate set's own exposure, because the accessible surface of
a structure is the surface of that structure.

| Statistic | bound | free | difference |
|---|---|---|---|
| AUC, stratified | 0.3616 | 0.5444 | +0.1828 |
| conditional AUC within RSA deciles | 0.3321 | 0.5236 | +0.1916 |
| partial Spearman given RSA | -0.2189 | +0.0223 | +0.2412 |
| incremental AUC over RSA | +0.0997 | +0.0031 | -0.0966 |
| antigens the gain holds for | 292/389 (75.1%) | 205/389 (52.7%) | |

The bound column here is the matched one. The figures published above over
all 1,054 scorable antigens, 0.320, -0.225 and +0.1087, agree with it to
within a hundredth, so the difference between the columns is the coordinates
and not the population.

Split by what the reference is, and by whether the displacement parameter is
a temperature factor on both sides:

| Subset | antigens | conditional AUC | partial rho | incremental | holds for |
|---|---|---|---|---|---|
| every comparable antigen | 389 | 0.5236 | +0.0223 | +0.0031 | 52.7% |
| apo reference | 234 | 0.5172 | +0.0183 | +0.0005 | 53.4% |
| homo-oligomeric reference | 155 | 0.5333 | +0.0282 | +0.0068 | 49.7% |
| reference solved by diffraction | 309 | 0.5215 | +0.0187 | +0.0010 | 52.1% |
| both sides diffraction | 276 | 0.5171 | +0.0150 | +0.0002 | 53.3% |

The matching bound figures, and the argument that their ordering is the
signature of an artefact, are in "Changing only the coordinates changes the
answer thirty-two fold" above.

**So the result is uniform across the whole set.** On antibody-free
coordinates the displacement parameter behaves like every other
hand-designed quantity here: conditional AUC 0.5236, partial rank
correlation 0.0223, out-of-sample gain over RSA +0.0031 holding for 52.7% of
antigens. Those are the figures CX returns (0.528, 0.024, +0.0009, 53.8%),
and the DiscoTope 2.0 combination, and the ellipsoid index. An earlier draft
of this section called mobility the one quantity in the survey that is not a
restatement of exposure, on the strength of the unstratified 0.608. The
controlled statistics do not support that and it is withdrawn. Removing the
antibody does not turn the feature into an independent signal; it removes a
spurious one and leaves the feature where the others are.

The twelve quantities therefore give one answer and not eleven plus an
exception: measured out of sample, on labels completed from every entry of
the antigen, with position controlled for and the coordinates free of the
antibody, none of them adds materially to accessibility.

*From* `analysis/feat/boundfree.py`, `analysis/feat/bftable.py`,
`analysis/feat/freestrat.py` and `analysis/feat/freetable.py`, tabulated in
`analysis/feat/bftable.txt` and `analysis/feat/freetable.txt`. The
shared-position values both tables are derived from are kept in
`analysis/feat/freestrat.jsonl.gz` and the per-antigen result in
`analysis/feat/freetable_per_antigen.tsv`, because the 9 GB of reference
coordinates they were read from is a cache and not a deposit.

### What counts as antibody-free

An unbound structure is not the same thing as an isolated chain. A respiratory
glycoprotein has no monomeric form: RSV F, influenza haemagglutinin and
neuraminidase and the SARS-CoV-2 spike are trimers and a tetramer, and
measuring their surface on one chain would expose the subunit interface as
though it faced solvent. The monomer is not a freer state, it is a state that
does not exist. Discarding those antigens for being oligomeric would have lost
most of the respiratory set.

So a candidate entry is classified per chain into four states
(`complexes.partner_state`):

| state | what is in contact | usable as a reference |
| --- | --- | --- |
| `antibody` | an immunoglobulin chain | no: this is another complex |
| `hetero` | a protein partner of a different sequence | no, and declared: a receptor or a heterologous subunit restrains a surface much as an antibody does |
| `homo_oligomer` | only chains of the same sequence, inside one declared assembly | yes: this is the native state |
| `apo` | no protein chain | yes |

`apo` and `homo_oligomer` are both used and are reported separately, because
which one a given antigen was measured on belongs in the methods.

A contact that no declared assembly holds together is a contact between
crystallographic copies and classifies nothing, so a packing artefact cannot
disqualify a sound reference. Sequence identity is judged on the entity
sequence rather than the entity identifier, because an oligomer of identical
subunits is sometimes deposited as two entities.

### How far to search, and why that number

The depth is measured, not chosen. Over 50 randomly drawn accessions the
candidates were walked in coverage order and the rank of the first usable
reference recorded, so what any cap would have yielded is a lookup rather than
a second search.

| cap | antigens resolved | chains | downloads per antigen |
| --- | --- | --- | --- |
| 1 | 32.0% | 29.2% | 1.0 |
| 2 | 40.0% | 32.3% | 1.6 |
| 3 | 42.0% | 34.1% | 2.0 |
| 5 | 52.0% | 41.1% | 2.7 |
| 10 | 54.0% | 41.5% | 4.0 |
| 15 | 60.0% | 51.4% | 4.8 |
| 20 | 66.0% | 75.2% | 5.5 |
| 30 | 68.0% | 76.0% | 6.1 |
| 50 | 70.0% | 76.5% | 7.0 |

On the pilot of 50 randomly drawn accessions that set the ceiling, the first
reference appears at a median rank of 2, a mean of 5.8 and a maximum of 31,
and 9 of the 35 references that exist, 25.7%, lie beyond rank 5. A cap of 5
would therefore discard a quarter of what is there. The ceiling is set at 50
and `complexes.CANDIDATE_CEILING` records it with that measurement. The full
walk reported below is a different and larger sample, so its rank figures are
not these; both are given, and neither is quoted as the other.

The antigen column is the one the ceiling follows, because the antigen is the
unit the scores are averaged over. The chain column is reported beside it and
is less reliable: it turns on a few heavily solved proteins, and the 20-to-30
step gains 108 chains from 3 antigens.

Raising the ceiling above 50 would not help. Of the 15 antigens that found
nothing, 13 had every candidate they have examined, so no unbound structure of
those proteins is deposited at all; only 2 reached the ceiling with candidates
left. The limit there is the archive, not the search.

An antibody-free structure is rare, which is why the search has to go deep at
all. Of the 4,389 candidates the walk examined, 2,914 were bound to a protein
partner of a different sequence, 873 to an antibody, 38 were unmapped, and 564
were usable: 348 apo and 216 a homo-oligomer of the antigen alone. As shares
of that denominator, 66.4%, 19.9%, 0.9% and 12.8%. From
`../analysis/full/walk_resume.txt`.

An earlier draft of this paragraph gave those shares as 66.7%, 21.3% and
10.0% usable, split 8.0% apo and 2.0% homo-oligomer. Four of the five were
wrong and the homo-oligomer share was wrong by a factor of two and a half.
They were written without the denominator beside them, and a share with no
denominator is a number no reader and no check can test: the audit matched
each of them against some committed output, every match an arithmetic
accident in a corpus of that size, and the figures went uncorrected for as
long as the check was looking at the shares instead of at the counts.

### Three different limits, reported separately

An antigen can fail to get a reference for three unrelated reasons, and a
single "not measurable" figure would hide which.

| limit | what it means |
| --- | --- |
| no UniProt accession | the chain carries no database reference, so there is nothing to search on. Designed and synthetic antigens sit here |
| no PDBe mapping | the accession is real but no entry maps to it beyond the complexes already in hand |
| no reference within the ceiling | entries exist and none of those examined was `apo` or `homo_oligomer` |

The first is a property of the deposition, the second of the structural record,
the third of our search. They are counted apart.

Measured over this benchmark, in antigen units, since the antigen is the unit
the scores are averaged over:

| stage | antigens | of all |
| --- | --- | --- |
| antigens with at least one passing chain | 1,148 | 100.0% |
| with at least one X-ray chain, which the B-factor controls require | 878 | 76.5% |
| of those, with a PDBe structure list to search | 748 | 65.2% |
| of those, with an antibody-free reference (82.5% of the walked sample) | about 617 | 53.8% |

So the B-factor is scorable on roughly half the antigens every other feature is
scorable on, and the reason is split three ways rather than quoted as one
number: 130 antigens, 14.8% of the X-ray antigens, have no structure list, and
17.5% of those that do found no reference. Separately, 474 passing antigen
chains carry no UniProt accession at all; they belong to no antigen in this
sense and are not in the denominator above, which is why that figure is given
as a count of chains and not as a share of antigens.

The same quantity read in chain units came out higher, because the antigens
with the most solved chains are the ones with references. The figure is not
recorded here: it came from the same arm as the completeness tables above,
which cannot be rebuilt. It would not have been used either way, being
coverage of something the averages are not taken over.

## The evaluation procedure, as a package

Four controls, each answering a specific way of being wrong. Each is listed
with what it prevents and with the measured cost of leaving it out, because a
control whose cost nobody measured is advice rather than method. The costs are
not hypothetical: each is a figure from this document, taken from the same
antigen set with only that control removed.

| Control | What it prevents | Measured cost of omitting it |
|---|---|---|
| Position stratification: compare only within the accessible surface, and within deciles of RSA | A quantity that merely locates the surface being credited with locating the epitope | Accessibility reads 0.671 unstratified against 0.577 within the stratum, so every unstratified figure in this literature carries about 0.09 of AUC that is exposure |
| Antigen-unit averaging: score each antigen, then average over antigens | A handful of large or heavily studied antigens setting the result for all of them | At most 0.0148 of AUC across the eleven features, 0.0357 for the displacement parameter. Small, and only because the representative rule already removed the concentration: the effective number of antigens is 744.9 of 1,055 and the five largest hold 2.2% of the masked residues, where at footprint level five antigens hold 33.8% |
| Assembly correction: a contact counts only inside a declared biological assembly | Contacts between crystallographic copies entering the label set as epitope | 17.04% of X-ray contacts are falsely labelled without it, and the error scales with the number of copies in the file: 0.00%, 22.15%, 33.24% and 37.49% at 1, 2, 3 and 4 or more declared assemblies, against 0.00% for every reconstruction |
| Bound/free control: read the feature from a structure that has no antibody in it | A quantity that records the consequence of binding being credited with predicting it | The displacement parameter's incremental AUC over accessibility falls from +0.0997 to +0.0031, a factor of thirty-two, and its unstratified AUC moves from 0.437 to 0.608, from the wrong side of chance to the right one |

The order matters. The assembly correction operates on the labels and has to
precede everything; the bound/free control operates on the features; the two
statistical controls operate on the comparison. Omitting any one of them
produces a figure that looks like the others and is not comparable to them,
which is the practical reason this list exists: not one of the four is novel
on its own, and the published figures these features come from apply, between
them, none.

## Where the unit of counting changed the conclusion

Four times in this work a figure moved, or reversed, when the unit it was
counted in changed, and in each case the first version had already been
written down. They are collected here because the pattern is the same each
time and because a reader checking any one of our numbers needs to know that
the unit is part of the number. Two of them change how much weight each
object carries, one changes what counts as one object at all, and one changes
which population a measured effect is a measurement of.

**Pooling reverses the sign of the refusal-rate trend.** Pooled over the whole
set, the share of antigen-antibody contacts refused for crossing an assembly
boundary falls at 9.42 percentage points per decade over depositions from 2008
onwards (entry-clustered 95% CI -11.21 to -7.63), and the obvious reading is
that depositions are getting cleaner. Within diffraction, over the same window,
the slope is +0.22 points per decade (CI -2.87 to +3.30); within
reconstructions it is exactly zero, because a deposition holding one particle
has nothing to refuse. The two intervals are disjoint in every window tested.
The decline is not a dilution of a real trend; it is a trend of the opposite
sign, and it is produced entirely by the diffraction share of contact pairs
falling from 100% to 29.9%. That is an identity rather than an explanation: the
pooled rate is the diffraction share times the diffraction rate, exactly, since
the other stratum's rate is exactly zero. An earlier draft of this paragraph
called the diffraction rate flat on the strength of two cells of a table, 17.00%
against 17.27%; over the full span back to the 1990s it rises, +2.77 points per
decade (CI +0.75 to +4.79). The defensible statement is that in no window does
it fall. *From* `analysis/full/trendtest.py`, tabulated in
`../data/footprints/limits.md` under "The pooled refusal rate measures the
method mix, not the defect".

**Which unit a completeness figure is counted in changed its answer, and the
measurement is withdrawn.** It came from `analysis/full/units.py`, whose input
no committed script can build and whose output was never committed, so the
figures are not recorded in this document or in
`../data/footprints/limits.md`. What the measurement had been used for was to
withdraw an earlier conclusion -- that resolution and completeness cannot be
held against reconstructions -- and that conclusion stays withdrawn: it was
read off the footprint unit alone, which is not the unit this design averages
over, and nothing has been measured since that would reinstate it.

**One protein is one or two antigens depending on which cross-reference names
it.** Two records name the UniProt entry on a chain: the depositor's
`_struct_ref_seq`, fixed at deposition, and PDBe's SIFTS mapping, curated and
re-run. They disagree for 242 of 1,148 antigens here, all of them depositions
naming a TrEMBL accession that has since been superseded, and 78 of the 231
substitutions point at an accession the set already holds under its own name.
Under the depositor's naming, CFTR is two antigens, `Q20BJ8` and `P13569`,
28 chains between them, each averaged once; under SIFTS it is one antigen
averaged once. This is not a weighting artefact but a miscount: a per-antigen
average over a list that contains one protein twice is not a per-antigen
average. The identity is therefore taken from the cross-reference that also
carries the residue frame (`structure.resolved_accessions`), so that the thing
being counted and the numbering its residues are merged in are the same thing,
and the substitutions are returned alongside the mapping rather than applied
silently. *From* `structure.resolved_accessions` and `analysis/feat/build_features.py`.

**How often the oligomer question arises depends on whether chains or antigens
are counted.** Close to half of the passing antigen chains in this set sit in
a declared assembly holding another copy of their own entity, which is what
made the surface-mask question worth four separate masks. Per antigen, over
the representative entries the features are actually read from, it is 21.4%:
882 of 1,122 have no second copy at all, and 203 lose any surface to one. The
chain figure is not wrong, but it describes a footprint population dominated
by viral glycoproteins, and the figure that governs how much the mask choice
can move a per-antigen average is the other one. Quoting the chain figure
beside a per-antigen AUC would overstate the exposure of that AUC to the
choice by a factor of about two and a half, which is why the mask comparison
above is reported both over all antigens and over the subset the choice
changes. *From* `analysis/feat/maskcell.py`.

The rule this leaves is stated once rather than per figure: the antigen is the
unit of every average, every coverage figure and every power statement in this
design, because the antigen is what the averages are taken over. Chain-level
and footprint-level figures appear only where the quantity is a property of a
chain or of a footprint, and they are labelled as such. Where a finding holds
at every unit, as the internal-break comparison does, that is reported too,
since a finding that survives the change of unit and one that does not are
different kinds of finding.

## Coverage has to be reported per feature

The features do not all apply to the same residues, and a mean taken over
different denominators is not a comparison.

RSA, both protrusion indices, half-sphere exposure and propensity are
defined for every modelled residue of every antigen chain. B-factor is
defined where the entry provides displacement parameters, and is
interpretable only for the X-ray subset. Conservation is defined only where
a homologue alignment exists; most antigens in a 7,269-entry benchmark are
not viral surface proteins with curated strain sets, so this feature's
coverage will be far below the others and its mean is not comparable to
theirs without saying so.

Each feature's table row therefore carries the number of antigens and the
number of residues it was computed on.

## Deliberately excluded

Secondary structure, side-chain energy, surface planarity and contact number
are the remaining four of EPSVR's six attributes
(doi:10.1186/1471-2105-11-381). They are not excluded on merit; they are
held back because each needs an implementation decision that the source
paper does not fully specify, and the list above is already the material
that ElliPro, DiscoTope 2.0, BEpro, DiscoTope-3.0 and BepiPred-3.0 are built
from. They are candidates for extension, not omissions.

Learned representations (ESM-2, ESM-IF1) are not features in this sense.
They are the output of a trained model, so scoring them would reintroduce
exactly the dependency on someone else's weights that this design avoids.
Their exclusion is a design decision with a cost, and the cost is stated
below rather than left in this section, because a reader deciding what the
survey covers should not have to read the exclusions to find out what it
does not.

## Limitations

**The learned representations are untested.** BepiPred-3.0 and
DiscoTope-3.0, the two most recent methods in the survey, do not score a
hand-designed quantity; they score an ESM-2 or ESM-IF1 embedding. Those
embeddings were not measured here, for the reason given under deliberately
excluded, and no result in this document bears on them. In particular, the
finding that the geometric terms add nothing to accessibility out of sample
cannot be extended to them: an embedding is not a protrusion index with more
parameters, and whether it encodes something about the epitope surface that
RSA does not remains open. Measuring it would need the weights, and with the
weights the comparison stops being a comparison of materials and becomes one
of trained models, which is the question the secondary analysis asks instead.

**The predictors themselves are measured only in the secondary analysis.**
Scoring the materials answers which of them carries signal. It does not say
how well any published tool performs, because a tool is a fitted combination
with thresholds and post-processing, and a feature is not.

**One conformation per antigen.** Features come from one representative
entry, so a residue cryptic in that entry is scored as cryptic. This is the
same limitation the methods have and is not introduced by the design, but it
bounds what any figure here can mean for an antigen that moves.

**The free-coordinate comparison covers a third of the set.** Every feature
is read from coordinates refined with the antibody in place, and the
antibody-free comparison that corrects for it reaches 389 of 1,122 antigens,
the ones with a reference structure that shares enough positions. For most
features the bound-state effect is small and measured; for the displacement
parameter it is not small, and no figure for that feature is reported from
complexes alone. The 733 antigens with no usable reference are scored from
complexes for the other eleven features, where the measured inflation is
0.004 to 0.014 of AUC, and are not scored for the displacement parameter at
all.

**Resolution was checked as a confounder; the refinement statistic was
not.** The displacement parameter is read from two different experiments,
and displacement parameters are not comparable between experiments without
standardisation, resolution being one of the things that affects them
(doi:10.1007/s00726-018-2574-y, doi:10.1107/S2059798321011736). The
within-chain z score removes any difference in the overall scale of B
between the two entries; it does not remove a difference in within-chain
contrast. `../analysis/feat/resolution_confound.txt` reports the paired
resolution of both sides, over the 382 of the 389 pairs that have one on
each side, with microscopy and solution work counted apart from
diffraction because a resolution figure does not mean the same quantity
across methods. Two things that check could not cover, and they bound what
it establishes. The free R factor is in an entry's header and in no
committed table here, so refinement quality is checked by resolution
alone, which the first of those papers names as only one of the factors
involved. And the benchmark's entries have no committed resolution, so the
same comparison was not made for them at all: what the report establishes
is about the antigen set.
