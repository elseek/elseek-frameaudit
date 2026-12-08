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
| Ellipsoid protrusion index (PI) | Approximate the chain as an ellipsoid; PI is the smallest ellipsoid percentile that leaves the residue outside, in tenths; residue centre of mass, not C-alpha | Thornton et al. (doi:10.1002/j.1460-2075.1986.tb04226.x) | ElliPro, its entire scoring basis (doi:10.1186/1471-2105-9-514) | ellipsoid from Taylor, Thornton and Turnell (doi:10.1016/0263-7855(83)80001-0); centre-of-mass modification stated in ElliPro's Methods | no, to be added |
| CX protrusion index | Ratio of external to internal volume in a sphere around the residue | Pintar, Carugo and Pongor (doi:10.1093/bioinformatics/18.7.980) | not used by any predictor in our survey | Pintar et al., as above | yes, `structure.StructureTrack.protrusion` |
| Half-sphere exposure (HSE) | Neighbour counts in the half-sphere around C-alpha containing the side chain (UHS) and the opposite half (DHS), reported separately and as DiscoTope 2.0's combination `-0.5*UHS - 0.25*DHS` | Hamelryck (doi:10.1002/prot.20379) | BEpro/PEPITO (doi:10.1093/bioinformatics/btn199); DiscoTope 2.0, Table S2 (doi:10.1371/journal.pcbi.1002829) | Hamelryck, as above; radius k as a swept parameter, with DiscoTope 2.0's per-fold range k = 12-14 as the reported setting | no, to be added |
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

The five scales the pipeline already carries, because they are what IEDB
ships and what a reader will expect to see compared:

| Scale | Reference | DOI |
|---|---|---|
| Parker hydrophilicity | Parker, Guo and Hodges 1986 | 10.1021/bi00367a013 |
| Emini surface accessibility | Emini et al. 1985 | 10.1128/jvi.55.3.836-839.1985 |
| Vihinen flexibility | Vihinen, Torkkila and Riikonen 1994 (AAindex VINM940101) | 10.1002/prot.340190207 |
| Kolaskar-Tongaonkar antigenicity | Kolaskar and Tongaonkar 1990 | 10.1016/0014-5793(90)80535-q |
| Chou-Fasman beta-turn propensity | Chou and Fasman 1978, Adv Enzymol 47:45-148 (AAindex CHOP780101) | no DOI resolved; cited by volume and page |

Two of these need a note. The flexibility table in `episieve/scales.py` was
labelled Karplus and Schulz until it was checked against the source; it is
not theirs, and the module records the correction. Emini's scale is
multiplicative by construction and is standardised on the log before use.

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
measurement of mobility, and it exists only for predicted structures. SEMA's
feature set is ESM-1v and ESM-IF1 embeddings and contains neither.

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
