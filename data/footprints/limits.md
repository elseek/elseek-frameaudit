<!-- Copyright (c) 2026 Kwangkook Lee. Released under the MIT License. -->

# What the coverage verdicts do and do not claim

Every row of `coverage.tsv` is the result of one search: the antigen's own
SIFTS-mapped entries, plus the entries of the members of its UniRef cluster
that align to it at 0.70 identity or better over at least half its length.
An entry whose coordinates hold only part of a declared assembly supports no
negative verdict at all: the footprint may be in the part of the assembly the
file does not contain. Those entries are reported as `inconclusive` and are
not counted among the negatives.

A `no-coordinates-in-cluster` or `no-complex-in-relatives` verdict is a
statement about that neighbourhood, not about the whole structural record.

The distinction matters most for HPIV-2, where the published record does hold
solved structures of proteins in the same genus. The check below was run
against the reported structures of the parainfluenza virus 5 and mumps virus
glycoproteins, both orthorubulaviruses like HPIV-2.

## The structures that were checked

| entry | content | SIFTS accession | antibody chain |
| --- | --- | --- | --- |
| 4JF7 | PIV5 HN ectodomain | P04850 | none |
| 1Z4V, 1Z4W, 1Z4X, 1Z4Y, 1Z4Z, 1Z50 | PIV5 HN | P04850 | none |
| 3TSI | PIV5 HN fragment | P04850 | none |
| 1SVF, 2B9B, 4GIP, 4WSG | PIV5 F | P04849 | none |
| 5B2C, 5B2D | mumps HN, apo and with 3-sialyllactose | Q9WAF5 | none |
| 2FYZ, 9DRQ | mumps F, and F stabilised in the prefusion state | P11236 | none |

Every polymer chain of all sixteen entries was scanned against the germline
V-domain library at the same thresholds the harvest uses. Not one carries an
antibody chain: each is the glycoprotein alone or with a sugar ligand. The
monoclonal antibodies and the antigenic sites reported alongside the mumps
prefusion F structure are not in the deposited coordinates, so no footprint
could have been read from any of these entries however the search had been
scoped.

## Why the search did not reach them

Two gates exclude each one independently.

| relative | identity to the HPIV-2 protein | in the UniRef50 cluster | entries |
| --- | --- | --- | --- |
| P04850, PIV5 HN | 0.468 over 562 pairs | no | 8 |
| Q9WAF5, mumps HN | 0.407 over 568 pairs | no | 4 |
| P04849, PIV5 F | 0.474 over 529 pairs | no | 4 |
| P11236, mumps F | 0.396 over 530 pairs | no | 2 |

UniRef50 clusters at 50 percent identity, and all four fall below it, so none
is a member of the cluster the search walks. The 0.70 identity floor would
reject all four even if they were. The 40-member cap on the traversal is not
the cause here: the HPIV-2 HN and F clusters hold 36 and 22 members and both
were examined in full.

The cap was reached for three other antigens, and cost nothing. Sweeping every
member of the hMPV G cluster (106), the HPIV-1 HN cluster (116) and the HPIV-1
F cluster (29), rather than the first 40, finds no member of any of them with
a deposited entry.

## The four other empty antigens

For these the verdict holds without qualification. No entry for any human
metapneumovirus protein is an attachment G structure; the solved hMPV proteins
are L, F, P, N, M and M2-1. For HPIV-1 only the nucleoprotein is solved
(2CII), and for Sendai virus, its closest relative, only the nucleoprotein,
phosphoprotein and C' protein. No HPIV-2 protein is solved at all.

So the four parainfluenza glycoproteins and the hMPV attachment protein have
no experimental coordinates at any sequence distance, and the nearest solved
relatives of the HPIV-2 pair sit at 40 to 47 percent identity and are
unliganded. That is the structural gap, and it is a gap in the deposited
record rather than in this search.

## What would and would not close it

Replacing the cluster traversal with a sequence-similarity query over the
whole archive would make the neighbourhood exhaustive instead of sampled and
would reach across genus boundaries. It would not have produced a label here,
because the entries it would newly reach carry no antibody.

Reaching further also costs accuracy, and the label set already measures the
cost: `agreement`, the fraction of a transferred footprint's residues that the
source shares with the antigen, falls to 0.133 for the single footprint
transferred into the rotavirus polyprotein. Lowering the identity floor
without raising the agreement floor would add labels of that quality. The two
thresholds have to move together.

## The alignment the transfer uses, against the published one

A transferred label is placed by a sequence alignment, and the method it is
compared against specifies its own. Cia, Pucci and Rooman (2023,
*Brief. Bioinform.* **24**(1), bbac567; Methods 2.3 of
doi:10.1093/bib/bbac567) map the epitope residues of every antigen in a
cluster onto that cluster's representative structure, keeping a residue only
where the aligned residues are identical, and align with Biopython in local
mode, BLOSUM62, and the EMBOSS gap costs. This label set applies the same
per-residue rule but not the same alignment parameters.

| | this label set | Cia 2023 Methods 2.3 |
| --- | --- | --- |
| library | Biopython `PairwiseAligner` | Biopython |
| mode | global, terminal gaps free | local |
| matrix | BLOSUM62 | BLOSUM62 |
| gap open | 11, the BLAST default | 10, the EMBOSS default |
| gap extend | 1, the BLAST default | 0.5, the EMBOSS default |

Three parameters differ, and over this label set they move almost nothing. On
all 50 (antigen, source) pairs behind the 95 transferred footprints, 27 975
template positions align under both; one of them is placed at a different
reference position, three align only under one set and three only under the
other, and the positions a source holds identically differ by one in total.
Taking the union over each antigen's sources, as a label set does, none of
the twelve antigens with a transferred footprint would carry a different set
of identical positions. The primary set is the same table either way.

That equivalence is a consequence of the 0.70 identity floor, not a property
of the parameters. Below the floor they part company: on the four HPIV-2
comparisons the floor excludes, at 0.396 to 0.474 identity, up to 30 positions
are placed differently and the identical-position sets differ by 5 to 10.

| pair | identity | positions moved | identical positions, symmetric difference |
| --- | --- | --- | --- |
| HPIV-2 HN against PIV5 HN | 0.468 | 10 | 5 |
| HPIV-2 HN against mumps HN | 0.407 | 0 | 2 |
| HPIV-2 F against PIV5 F | 0.474 | 0 | 0 |
| HPIV-2 F against mumps F | 0.396 | 30 | 10 |

So the parameters are left as they are, and the reason is recorded rather than
assumed: a global alignment is what the rest of this package wants, because a
local one reports a high identity over one well-conserved domain and the
exposure tier reads a whole chain. The two tests
`test_above_the_identity_floor_the_two_parameter_sets_agree` and
`test_below_the_identity_floor_they_need_not_agree` pin both halves of the
measurement, and `test_the_aligner_parameters_are_pinned` makes a change to
the parameters deliberate.

## How many deposited antigen-antibody contacts are not interfaces

The restriction to the declared biological assembly was measured over every
antibody-containing entry the search reaches, 7,269 of them, read from the
asymmetric unit each deposition supplies. Of the 15,043 antigen-antibody
chain contacts in those files, 13,588 (90.3%) lie inside one declared
assembly and 1,455 (9.67%) cross an assembly boundary; 697 entries (9.6%)
hold at least one of the latter.

That pooled figure mixes two experiments which do not share the problem, and
the split is the honest form of the number:

| method | entries | contacts | not interfaces | |
| --- | --- | --- | --- | --- |
| X-ray diffraction | 5,585 | 8,537 | 1,455 | 17.04% |
| electron microscopy | 1,682 | 6,504 | 0 | 0.00% |

The zero is not an absence of restriction. Of the 1,682 reconstructions,
1,632 declare a single assembly covering every chain the pipeline reads, so
the rule applies and nothing crosses it; only 7 declare no assembly at all,
against 27 X-ray entries. A reconstruction deposits the particle, and there
are no crystallographic copies to confuse with it.

Within X-ray the rate follows the number of copies in the file, which is the
mechanism rather than a correlate of it:

| assemblies declared | entries | contacts | not interfaces | |
| --- | --- | --- | --- | --- |
| 1 | 3,389 | 3,296 | 0 | 0.00% |
| 2 | 1,617 | 3,228 | 715 | 22.15% |
| 3 | 151 | 343 | 114 | 33.24% |
| 4 or more | 401 | 1,670 | 626 | 37.49% |

The 43 reconstructions that declare several assemblies refuse nothing, which
is what separate complete particles in one file look like.

A refused contact is not a brush. The median is 5 antigen residues, the mean
5.9 and the maximum 27, and 292 of them (20.1%) involve 10 residues or more.
A rule that only removed incidental one-residue touches would be a different
rule with a different justification; this one removes interfaces that are
large enough to have been described.

For comparison, 327 single-residue contacts survive the rule, 2.41% of the
interfaces it keeps, and 674 contacts of three residues or fewer survive it
while passing the chain filters. Both are reported because a reader
discounting small contacts should know how many there are on each side of
the rule.

Entries needing a symmetry operator to build an assembly: 420 (5.8%), of
which 90 yield no antigen at all. These carry `needs_symmetry` and are
excluded from negative conclusions, because the file holds only part of the
assembly and a contact inside it can be absent from the coordinates.

The experimental method and the resolution behind these tables are read from
each file's own `_exptl` and refinement records rather than from a secondary
summary, since the claim they support is about what a given file contains.
Resolution, the covariate the B-factor control needs: X-ray median 2.24 A
(IQR 1.90-2.60, range 0.92-3.00, none missing); reconstructions median 2.80 A
(IQR 2.60-2.90, 8 missing).

Excluding reconstructions from the B-factor analysis, as its controls
require, costs rather more than it sounds: 4,909 passing antigen chains come
from X-ray entries and 4,449 from the rest, so that one feature is scored on
52.5% of the set while every other feature is scored on all of it. The
coverage is therefore reported per feature and not once for the table.

## The pooled refusal rate measures the method mix, not the defect

Reported over everything at once, the refusal rate falls, and the obvious
reading is that the defect is going away. It is not. The whole of the fall is
arithmetic, and the arithmetic is exact rather than approximate.

The rate is a pair-weighted mean of its two strata, and the reconstruction
stratum's rate is exactly zero. So the pooled rate *is* the diffraction share
of contact pairs multiplied by the diffraction rate, in every period, to the
last digit. The last column below is the product of the third and the fifth:

| deposited | entries | pairs | X-ray pairs | pooled | X-ray | EM | share x rate |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1986-1999 | 72 | 99 | 100.0% | 5.05% | 5.05% | - | 5.05% |
| 2000-2003 | 95 | 159 | 100.0% | 13.21% | 13.21% | - | 13.21% |
| 2004-2007 | 179 | 274 | 100.0% | 8.76% | 8.76% | - | 8.76% |
| 2008-2011 | 219 | 502 | 100.0% | 17.93% | 17.93% | - | 17.93% |
| 2012-2013 | 224 | 492 | 100.0% | 21.75% | 21.75% | - | 21.75% |
| 2014-2015 | 257 | 621 | 99.8% | 16.43% | 16.45% | 0.00% | 16.43% |
| 2016-2017 | 389 | 997 | 99.1% | 16.85% | 17.00% | 0.00% | 16.85% |
| 2018-2019 | 421 | 1,030 | 91.7% | 14.08% | 15.36% | 0.00% | 14.08% |
| 2020-2021 | 827 | 2,308 | 73.8% | 13.78% | 18.67% | 0.00% | 13.78% |
| 2022-2023 | 1,079 | 2,976 | 49.9% | 8.97% | 17.98% | 0.00% | 8.97% |
| 2024-2025 | 1,304 | 3,800 | 29.9% | 5.16% | 17.27% | 0.00% | 5.16% |
| *2026* | *139* | *1,785* | *7.6%* | *0.67%* | *8.82%* | *0.00%* | *0.67%* |

Nothing about the defect has to change for the pooled figure to fall. The
share falling is sufficient, and the share is what fell: 100% to 29.9% of
contact pairs. The 2026 row is italic because release lags deposition, so
entries deposited in 2026 are not yet a sample of 2026's depositions; it is
shown rather than dropped silently, and it is excluded from every estimate
below. The early periods are in the table because the published benchmarks
drew on those depositions, and a comparison that starts at 2012 would leave
out the material they were built from. The weight column is the share of
*contact pairs* that are diffraction, not the share of entries, because the
pairs are what the rate is a mean over; by entries the same column reads
100.0% to 36.6%.

### The diffraction rate tested rather than eyeballed

An earlier draft of this section said the diffraction rate was flat, from
17.00% to 17.27%. That was two cells of a table read by eye, and it is not
what the series does. The slope is fitted on the pairs themselves with the
deposition year centred, and reported per decade. Pairs are clustered inside
entries, one of which can contribute thirty refused or kept together, so the
interval is an entry-clustered sandwich and the p is from a permutation in
which whole entries are relabelled.

Over the whole span the diffraction rate **rises**: +2.77 percentage points per
decade (95% CI +0.75 to +4.79, permutation p 0.0045). The pooled rate falls,
-4.65 points per decade (CI -5.76 to -3.55, p 0.0005). The reconstruction
stratum has no slope to fit, having no refusals at all.

The rise is one bin. The earliest period holds 99 diffraction pairs, 34 of them
in a file that declares more than one assembly and could therefore refuse
anything, and it sits two decades from the centre of the span, so its leverage
is out of all proportion to its weight. Refitting from later start years:

| from | pooled, points per decade | X-ray, points per decade |
| --- | --- | --- |
| 1986 | -4.65 (-5.76 to -3.55) | +2.77 (+0.75 to +4.79) |
| 2000 | -5.86 (-7.11 to -4.61) | +2.07 (-0.15 to +4.29) |
| 2004 | -6.96 (-8.42 to -5.50) | +1.91 (-0.63 to +4.45) |
| 2008 | -9.42 (-11.21 to -7.63) | +0.22 (-2.87 to +3.30) |
| 2012 | -11.71 (-13.89 to -9.52) | +0.19 (-3.58 to +3.97) |
| 2016 | -14.15 (-17.10 to -11.20) | +2.52 (-2.43 to +7.48) |

So the statement the method table can carry is not that the diffraction rate is
flat in some absolute sense, and not that it has no trend. It is that **in no
window does the diffraction rate fall, and in every window the two intervals
are disjoint**. From 2008 onwards, which covers every published benchmark here,
the diffraction slope is +0.22 points per decade with an interval that excludes
a decline of even 2.9 points, while the pooled slope over the same window is
-9.42. Pooling does not dilute the trend. It reverses its sign.

A null result would not have carried that weight on its own: "no significant
trend" is also what a steep decline measured with wide bounds looks like. The
interval is what rules the decline out, which is why it is the interval and not
the p that is quoted.

Two things the trend is not. It is not a change in how many copies a file
holds, which would make the rise a change in what gets crystallised rather
than a property of crystallography: the rate rises with declared assemblies by
construction, 0.00%, 22.15%, 33.24%, 37.49% at 1, 2, 3 and 4 or more, and
putting assembly strata in the model moves the full-span slope only from +2.77
to +2.05 points per decade (CI +0.10 to +3.99). Restricting instead to the
files that can refuse at all gives a rate of 27.85% and a slope of +3.09 (CI
+0.21 to +5.97) over the whole span, +1.81 (CI -2.21 to +5.83) from 2008. And
it is not an artefact of the fitting unit: with the eleven complete periods as
the units, Mann-Kendall gives the diffraction series S +23, z +1.71, p 0.087,
the same direction with the power eleven points allow. The pooled series, over
the whole span, is not monotone at all by that test (S -5, p 0.755), because it
climbs to 21.75% by 2012-2013 before the reconstructions arrive and pull it
down; its decline is a feature of the last decade only, which is exactly the
decade a reader would be quoting it from.

Deposition dates come from PDBe's search index, since the updated coordinate
files are stripped of `_pdbx_database_status`. Reproduced by `../../analysis/full/trendtest.py`.

## A rate of zero for reconstructions is not a claim about label quality

The rule asks whether two chains in contact belong to one declared assembly. A
reconstruction deposits the particle, so the question has no opportunity to
fail: 1,632 of the 1,682 reconstructions here, 97.0%, declare a single assembly
covering every chain the pipeline reads. The zero is a property of the
deposition, and it says nothing about anything else. On the measures that do
bear on a label, reconstructions are the weaker of the two.

Units matter here, and they reverse the answer, so every figure carries its
unit. Three are available and they are not interchangeable. A *footprint* is
one antigen chain against one antibody, which is the row the label set has; a
*chain* is one piece of coordinate, which is what completeness is a property
of; an *antigen* is a UniProt accession, which is the unit the averages are
taken over. Reconstructions carry more antibodies per antigen chain and more
chains per entry, so each coarsening of the unit takes weight away from them:

| | X-ray | EM | X-ray | EM | X-ray | EM |
| --- | --- | --- | --- | --- | --- | --- |
| | footprint | footprint | chain | chain | antigen | antigen |
| rows | 4,909 | 4,449 | 4,117 | 2,976 | 878 | 329 |
| absent residues, median | 5.26% | **3.19%** | 5.29% | 5.31% | **4.74%** | 6.28% |
| absent residues, mean | 6.42% | 6.18% | 6.44% | 6.95% | 6.02% | 7.55% |
| resolution, median | 2.50 A | 2.65 A | 2.50 A | 2.70 A | 2.41 A | 2.79 A |

The same quantity reads "reconstructions are more complete" per footprint, "the
two are indistinguishable" per chain, and "reconstructions are less complete"
per antigen. Only the last is an answer to the question the design asks, since
only the antigen is the unit the averages use. The chain figures are not wrong;
they are answers to a different question, and quoting one of them as though it
settled the method comparison is the error.

An antigen solved by both methods has a representative in each column, so the
two antigen columns sum to more than the 1,148 antigens. The representative is
the chain that shows the most of the antigen with resolution breaking the tie,
which is the rule the feature build uses to choose the coordinates a feature is
read from, so the coverage figure and the scored object are the same object.
Reproduced by `../../analysis/full/units.py`.

Where the incompleteness sits matters more than how much there is, because a
residue inside an internal hole is labelled neither epitope nor non-epitope,
so the hole removes surface from the comparison without appearing in any
count. In antigen units, one representative per antigen:

| | X-ray | EM |
| --- | --- | --- |
| antigens | 878 | 329 |
| residues clipped from the ends, mean | 4.58% | 5.45% |
| residues lost inside the modelled span, mean | 1.43% | 2.09% |
| breaks per chain | 0.60 | 0.85 |
| median break length, residues | 5 | 9 |
| longest break | 68 | 85 |
| chains losing 5% or more of their span inside it | 10.1% | 15.2% |

Here the direction is the same at all three units, which is what distinguishes
it from the table above: per chain the same rows read 1.65% against 1.87%
inside and 11.4% against 16.2% losing 5% or more, and per footprint 1.66%
against 1.75% and 11.4% against 15.6%. A finding that survives the change of
unit and one that does not are different kinds of finding, and the internal
holes are the first kind.

Finally, reconstructions carry into the kept label set more of exactly what the
assembly rule was removing from diffraction entries, and the rule removes none
of it:

| among the interfaces the rule keeps | X-ray | EM |
| --- | --- | --- |
| interfaces | 7,082 | 6,504 |
| median contact size, residues | 16 | 11 |
| single-residue contacts | 1.43% | 3.47% |
| three residues or fewer | 4.96% | 11.21% |

So the sentence for Methods is that reconstructions are free of this defect and
not of the others, with the figures above as its support, rather than that
reconstructions are cleaner.

## Two defects of the published definition, opposite in sign

The two measurements above and the surface-gate measurement in
`../../docs/feature_survey.md` are a pair, and reading either alone gives the
wrong impression of what the published definition does. One admits labels that
no particle presents; the other refuses labels the coordinates demonstrate.
Their units and denominators are different, so both are stated.

| | assembly rule | surface gate |
| --- | --- | --- |
| what the published definition does | takes any antigen-antibody contact in the deposited file | labels a residue only if its free RSA reaches 0.10 |
| the error | **false positive**: a lattice contact becomes an epitope | **false negative**: a residue the antibody touches is labelled neither way |
| unit | antigen-antibody chain contact in the asymmetric unit | antigen residue with a heavy atom within 4.5 A of the antibody |
| denominator | 15,043 contacts (X-ray 8,537, EM 6,504) | 140,194 contact residues over 9,358 footprints |
| events | 1,455 (X-ray 1,455, EM 0) | 11,159 (X-ray 7,945, EM 3,214) |
| rate | 17.04% of X-ray contacts, 0.00% of EM | 9.22% of X-ray contacts, 5.95% of EM, 7.96% overall |
| in words | about one diffraction contact in six is not an interface | about one touched residue in 12.6 is never labelled |
| scales with copies in the file | yes: 0.00%, 22.15%, 33.24%, 37.49% at 1, 2, 3, 4+ assemblies | no: 8.76%, 9.14%, 11.82%, 10.27% on the same strata |
| moves with the unit of counting | the rate is per contact; pooling over methods hides it entirely | no: 7.96% per residue, 7.69% median per antigen |
| what it does to a score | rewards a method that marks lattice-facing surface | removes from the comparison the least exposed part of the epitope |

The asymmetry in the last two rows is why they are not the same kind of
problem. The assembly defect is a property of crystallography, with a
dose-response in the number of copies in the file and a rate of exactly zero
where there are no copies to confuse; pooling the two methods makes it look
like it is disappearing when only the method mix is changing. The gate's loss
has no dose-response, is present in reconstructions as well as in crystals, and
reads the same whether residues or antigens are counted. A reader can discount
the first by restricting to reconstructions. Nothing in the choice of
structures discounts the second.

Both are measured on the same 7,269 entries, from the coordinates rather than
from a summary, and both are rates over what the published definition itself
admits, not over a subset chosen here.
