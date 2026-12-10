# Measuring the same circularity at protein-protein interfaces

Kwangkook Lee

This document fixes the design before the measurement is made. Every choice
below was settled from the cross-table of the benchmark's unbound structures
and from the antibody-antigen study that precedes it, and none of it may be
changed once the numbers are in. It is committed first for that reason.

## What is being asked

The antibody-antigen study found that a feature read from a bound complex
measures the consequence of binding and not its cause: holding the antigens,
the residues and the labels fixed and changing only the coordinates, the
incremental AUC of the displacement parameter over accessibility fell from
+0.0997 to +0.0031. A reader may grant that and still object that it is a
fact about antibodies, or about that label set, rather than about interface
prediction. This measurement answers that objection or fails to: the same
comparison, on a benchmark built by other people for another purpose, where
the unbound structure of each partner is curated rather than searched for.

## Data

Protein-Protein Docking Benchmark 5.5, from Guest et al., Structure
29(6):606-621.e5 (2021), doi:10.1016/j.str.2021.01.005, which extends the 5.0
set of Vreven et al., J Mol Biol 427(19):3031-41 (2015),
doi:10.1016/j.jmb.2015.07.016. Distributed under CC BY 4.0; the terms, the
attribution they require and what is and is not redistributable are recorded
in `limits.md`. The version is stated as 5.5 wherever a figure from it is
reported, because 5.0 and 5.5 differ in both membership and classification.

The benchmark's own category codes, difficulty classes and pairings are used
as published. None of them is re-derived here. Its difficulty classes are
interface RMSD bands: rigid-body, medium, difficult.

## Arms

| Arm | Cases | Sides | Role |
|---|---|---|---|
| main, categories other than antibody | 190 | 380 | the analysis |
| antibody, categories AA and AS | 67 | 134 | comparison with the antibody-antigen study only |

The split follows the benchmark's own categories. The main arm is the point
of the exercise: it is where the claim stops being about antibodies. The
antibody arm is reported beside it so that the two studies can be compared on
one benchmark, and no dose-response is claimed within it, because it holds
three difficult cases.

## Labels

A residue of one partner is an interface residue when a heavy atom of it lies
within 4.5 A of a heavy atom of the other partner **in the bound complex**.
This is the same definition the antibody-antigen study uses for its contact
labels, and it is chosen for one property: it reads no solvent accessibility,
so it does not change when the coordinates the features are read from change.
The labels therefore come from one place, the bound complex, for both arms of
the comparison. Hydrogens are excluded, so a neutron structure is not
measured on a different scale.

Transfer to the unbound structure is by sequence alignment between the bound
chain and the unbound chain, and nothing else. A residue the alignment does
not place is **recorded, not discarded**: the per-case mapping loss is
reported, and the sensitivity analysis below repeats the measurement without
the cases that lose most.

## Strata

From the cross-table of 514 sides, already committed as
`../analysis/db5/crosstab.txt`:

| Stratum | Sides (all arms) | Sides (main) | Use |
|---|---|---|---|
| apo: no protein chain in contact in the deposited entry | 432 | 311 | stratum |
| homo-oligomer: only chains of the same sequence in contact | 63 | 54 | stratum |
| hetero: a protein of a different sequence in contact | 17 | 14 | listed case by case, not a stratum |
| not retrievable from PDBe | 2 | 1 | excluded, named |

The apo against homo-oligomer contrast is the same one the antibody-antigen
study used, where it gave +0.1217 against +0.0622, so the two are directly
comparable. The hetero sides are too few to carry a stratum: fourteen cases
in the main arm cannot support an interval, and reporting them as a third
level would invite a reader to read a trend off three points, one of which is
noise. They are listed individually with what they are bound to.

## Exclusions, declared in advance

**The sixteen cases whose unbound coordinates the benchmark generated
itself** are excluded from the main analysis. The benchmark's own table marks
them, with notes such as "Receptor Dimer Created": the deposited entry is a
monomer and the unbound file is an oligomer built from it. For those the
unbound coordinates are partly a model, so a bound-against-unbound difference
cannot be attributed to the change of binding state rather than to the
modelling. They are measured and reported as their own set. If the difference
is larger there, that supports the assembly result of the antibody-antigen
study rather than contradicting this one, and it is reported either way.

**Two entries, 1ERK and 4ZAI**, return 404 from PDBe. Both are obsolete, and
both have a successor: PDBe gives 1ERK as superseded by 5UMO since 1997-05-15
and 4ZAI by 7JNY since 2015-07-15. Neither successor is the data the benchmark
distributed, so neither is used, and the two sides are excluded.

The test is the displacement parameter. The benchmark's unbound files were
rigid-body superimposed onto the bound complex, which moves coordinates and
leaves B-factors untouched, so equal B-factors residue for residue mean the
same refinement and unequal ones mean a different experiment. Against
`4IZ7_r_u.pdb`, 5UMO shares 347 of 357 residue numbers with the same residue
type at every one of them, and agrees on **no** CA B-factor at all, with a
median absolute difference of 12.64 and a maximum of 55.59. Against
`5CBA_l_u.pdb`, 7JNY has the identical sequence and numbering over all 80
residues and agrees on 1 of 80, median difference 2.66. Substituting either
would mean comparing a bound structure against a reference the benchmark
never used, and for `bfactor_z` in particular it would substitute the
quantity being measured.

One of the two is worth recording as a property of the benchmark rather than
of this analysis: 1ERK was withdrawn from the PDB in 1997 and the benchmark,
published in 2015 and revised in 2021, distributes its coordinates still. A
benchmark cannot be blamed for an entry obsoleted after it was built, but this
one was obsoleted eighteen years before.

The exclusion is of the side, not the case: `4IZ7_A:B` keeps its ligand and
`5CBA_AB:E` keeps its receptor. The main arm therefore has 379 sides and the
antibody arm 133.

## Features

The twelve quantities of the antibody-antigen study that are defined on a
single chain: `rsa`, `ellipsoid_pi`, `cx`, `hse_up`, `hse_down`,
`hse_discotope2`, `bfactor_z`, `parker`, `emini`, `flexibility`,
`kolaskar_tongaonkar`, `chou_fasman_turn`. The code is reused from
`../analysis/feat/`; nothing is reimplemented, so a difference between the two
studies cannot come from a difference in the implementation.

Each feature is computed twice for every side:

- **bound**: the component's chains taken out of the bound complex.
- **unbound**: the coordinates the benchmark distributes for that side.

The main analysis reads both on the **isolated chain**: each chain of a
component is read on its own, as in the antibody-antigen study, so that a
partner chain of the same component does not bury part of the surface on one
side of the comparison and not the other. As an addition, the unbound side is
also read **as the benchmark distributes it**, assembly and all, and the
difference between the two readings is reported separately rather than folded
in. That difference is the cost of the coordinate convention, and it is the
kind of thing that is usually left unstated.

**Direction is not chosen here.** The constants are those already fixed in
`episieve.featscore.DIRECTION` from each source paper's own claim: +1 for
`rsa`, `ellipsoid_pi`, `cx`, `hse_discotope2`, `bfactor_z`, `parker`,
`emini`, `flexibility`, `kolaskar_tongaonkar`, `chou_fasman_turn`; -1 for
`hse_up` and `hse_down`, where a buried residue has more neighbours on the
side in question. A feature that scores below 0.5 is reported below 0.5 and
not reversed.

## Statistics

**Primary: out-of-fold incremental AUC over accessibility.** `rsa + feature`
is fitted with the scored case held out, so a gain cannot come from fitting
the case it is read on. One value per side, averaged over cases. The unit of
analysis is the case, not the residue: pooling residues would let the largest
interfaces set the result.

**Variance: cluster-robust sandwich, clustered on the case.** The two sides of
one case share a bound complex and a label set, so they are not independent.
The benchmark is already non-redundant at the level of SCOP superfamily
pairs, with three cases marked by the benchmark itself as exceptions, and
those three are flagged where they fall.

**Secondary: partial Spearman given RSA, and conditional AUC within deciles
of RSA.** Reported for every feature, as in the antibody-antigen study, so
the two sets of figures sit in the same frame.

**Test: sign test over cases, exact and two-sided, ties excluded**, with a
Holm correction across the features tested. The test comes after the effect
size, never instead of it.

**Dose-response across the three difficulty classes.** Interface RMSD is the
benchmark's own measure of how much the structure changes on binding, so if
the bound-unbound difference is caused by binding it should grow with it. If
it does not grow, that is reported as it comes out, with intervals, and no
property is inferred from the absence of a trend.

## Sensitivity analyses, specified now

1. **Hetero sides excluded**, and the dose-response recomputed, because the
   hetero fraction rises with difficulty in the main arm: 4 of 236 rigid-body
   sides against 6 of 64 difficult ones, 1.7% against 9.4%
   (`../analysis/db5/crosstab.txt`). That is confounded with difficulty by
   construction: a case is difficult because the structure changes a lot, and
   a reference bound to another protein is one reason it would. The rise is
   recorded as a limitation of the benchmark, not offered as a trend of its
   own, and the dose-response is shown to survive without those sides.
2. **The decile of cases with the greatest mapping loss excluded.**
3. **The generated-assembly cases**, reported as their own set as above.
4. **Connected components of cases as the held-out unit.** Added after the
   leakage audit in `../analysis/db5/fold_check.txt`, not at pre-registration,
   and said so here because the distinction matters: this is a sensitivity
   chosen in the knowledge of what the primary table already says.

   What the audit found, by identifier alone: chains outlive the case. In the
   main arm 19 chains belong to more than one case, touching 27 cases, which
   fall into 11 groups linked by a shared chain. On the sets the tables are
   actually computed on the counts are 16 chains, 25 cases and 10 groups for
   `bfactor_z`, and 19 chains, 27 cases and 11 groups for the other ten. So
   the case, which is the unit this design fixed, is the smaller of the two
   candidates: holding out a case leaves a recurring chain's coordinates and
   feature values in the pool through the other cases it belongs to.

   Why the addition comes now rather than then: the condition was never
   checked before the figures existed. Adding a sensitivity is the honest
   response to that; silently re-cutting the primary estimate would not be.

   **The primary estimate does not change.** It stays the out-of-fold
   incremental AUC fitted with the scored case held out, with its
   cluster-robust interval clustered on the case and its exact sign test over
   cases, exactly as specified above. The component-level figure is carried
   beside it, with the number of cases the larger unit moves, and neither
   figure is called the other's correction.

   The result is reported whichever way it comes out. If the difference
   survives the larger unit, that is reported. If it shrinks, vanishes or
   reverses, that is reported in the same table with the same prominence, and
   no estimate is restated afterwards to agree with it.

## Reporting

One table in `BENCHMARK.md`: feature by (bound incremental AUC, unbound
incremental AUC, difference, 95% CI, sign test, n). One table by difficulty
class. One table by stratum. Derived per-case tables to `../analysis/db5/`,
because the coordinate caches do not survive the container and the numbers
have to be recomputable without them.

Effect size is reported first, and beside it the gain as a percentage of
0.05 of AUC, the measured distance between the best-discriminating algorithm
and the next best in Rahman et al. 2016 (doi:10.1074/jbc.M116.729020), 0.75
for IUPred-L against 0.70 for BepiPred. That scale is external and published. No
threshold of our own is used, here or anywhere in this work.

## What is not permitted in this measurement

No weight or threshold is tuned to improve any figure. No negative result is
dropped. The benchmark's classification and pairings are not redefined. No
unpublished manuscript is cited.
