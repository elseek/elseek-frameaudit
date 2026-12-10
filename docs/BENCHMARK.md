# Validation against experimentally determined epitopes

Kwangkook Lee

Blythe & Flower (2005) assessed 484 classical linear B-cell propensity
scales, over more than a million combinations of scale and plotting parameter,
and found that the best of them performed "only marginally better than
random". Any claim that a screen improves on them therefore has to
be measured. This document records how EpiSieve is measured, what the
measurement supports, the four places where it returned a negative result that
changed the software, and the five defects in its own inputs that checking
those inputs uncovered.

Everything here is reproducible from the command line. The sweeps are the same
command at successive settings of one flag:

```
episieve benchmark --viruses sars2 flua --genes S HA
episieve benchmark --viruses sars2 --genes S --unit patch
episieve benchmark --viruses sars2 flua flub hcov_oc43 --genes S HA --unit escape
episieve calibrate --burial
episieve calibrate --tier transfer
episieve calibrate --tier control
```

The last three are not benchmarks against labels but comparisons of one
exposure track against another, and between them they reproduce every figure
in the two structural-substitution chapters: the transfer table and its
identity correlations, the same-accession control that bounds them, and the
predicted-model table with the two correlations its account of the outliers
rests on. All three were moved into the package from the scripts that first
produced them, because a calibration that cannot be re-run is a claim and not
a measurement — and because moving the predicted one exposed a defect in its
script, described in that chapter.

The third prints the per-residue table and the shortlist test for each antigen
and then the same test pooled across them, which is how the escape chapter's
figures are obtained: one antigen's shortlist is a dozen peptides on a few
hundred residues and cannot resolve the size of shift at issue.

Figures are from a single run against the IEDB Query API, with SARS-CoV-2 spike
on PDB 7DWY and influenza A H1 haemagglutinin on PDB 9X6S. The IEDB grows, so
absolute values will move; the comparisons between methods on one label set are
the quantities of interest, and every one of them is reproducible by the command
that produced it.

## Three units of evaluation, because they answer different questions

**Linear peptide assays.** IEDB records both positive and negative B-cell assay
outcomes for synthetic peptides, and those outcomes are the labels: identical
sequences are collapsed, a sequence recorded with both outcomes is discarded,
and the rest are located in the reference by exact match.

Labels come from assay results only. Residues with no assay are excluded rather
than treated as negatives, which is the usual shortcut and inflates every
figure, because the tested fraction of a glycoprotein is small and biased
towards regions already suspected of being antigenic.

The unit of evaluation is the peptide, not the residue. Spike has been scanned
densely enough that all 1273 of its residues fall under some positive peptide,
so a residue-level evaluation has no negative class at all and cannot be
performed. At peptide level the two classes stay separate however dense the
scanning. Identical sequences are collapsed so that a peptide tested in ten
laboratories counts once, and a sequence recorded with both outcomes is
discarded rather than assigned one.

**Antibody footprints from solved complexes.** A peptide assay can only test
what a linear peptide presents, so it cannot say whether a site is reachable on
the folded, glycosylated, oligomeric protein. The residues an antibody actually
touches in a solved complex can. IEDB curates these as discontinuous epitopes
with the contact residues listed.

**Conformational patches against single footprints.** The two units above
score a per-residue track. A conformational patch is not a track: it is a
proposed site, and the question for it is whether the sites it proposes are the
ones antibodies occupy. Each patch is therefore compared with each footprint
individually. Pooling first would make the comparison meaningless — the 772
spike footprints together cover 486 of 1273 residues, concentrated in two
domains, so a patch placed anywhere in those domains would overlap the union.
Against one footprint at a time a patch has to reproduce a single antibody's
contact set.

### Not every discontinuous epitope is a footprint

IEDB files two different kinds of record under that heading, and only one of
them is an antibody footprint.

| spike records | n | median residues | below 8 residues |
|---|---|---|---|
| cites a PDB entry | 867 | 17 | 2 % |
| cites no structure | 671 | 3 | 74 % |

The second group is point annotation, usually an escape position, not a contact
surface. For influenza HA the imbalance is worse: 545 of 681 records cite no
structure, with a median of 2 residues.

An earlier version of this benchmark pooled both, which scattered
single-residue positives across the surface and made the label set measure
escape mapping as much as antibody reach. A cited structure is now required.
For spike that leaves 772 usable footprints of median 17 residues, from 919
structures and 687 antibodies — a number large enough that "never contacted" is
informative. For haemagglutinin it leaves 13 footprints from 9 antibodies, which
is not, and the HA contact benchmark is therefore reported as unusable rather
than as a weak second data point.

Negatives still rest on absence of evidence, so the number of distinct
antibodies behind them is printed with every result.

### Contact lists are numbered on the sequence that was crystallised

The residue identities in each list have to be checked. Of the 867 spike records
citing a structure, 579 agree with the reference as given, 190 agree only after
a shift (+3 for 123 of them, +2 for 34, +5 for 21, +4 for 9, +6 for 3, −1 for 1)
and 95 agree under no single shift.

The shifts are not the familiar variant substitutions. The records come from
Beta, Omicron and Delta spikes, which carry deletions, and IEDB numbers each
footprint on the variant that was solved. Taken at face value they mislabel
residues by up to a few positions, and three residues in the receptor-binding
motif is the difference between one loop and the next.

Every record is therefore shifted by the one offset that best explains it and
kept only if agreement then reaches 80 %. Offsets are searched outward from
zero and a tie keeps the smaller shift, because the null hypothesis is that a
record is already in reference numbering; breaking ties by whichever offset a
loop reaches first places a record at an arbitrary distant position that happens
to carry the same residues. Records needing more than one shift, as a sequence
with several deletions does, are discarded rather than guessed at.

### The structural track was numbered on the entry, not on the reference

The third input whose frame had to be checked is the structure. Exposure is
read through the SIFTS cross-reference of the entry, which gives each modelled
residue its position in the UniProt accession the entry is deposited under, and
that position was used directly as a position of the RefSeq reference. The two
are the same only when the UniProt entry and the RefSeq reference are the same
sequence, and for the catalogue they frequently are not: of the 37 antigens, 12
have a UniProt entry that annotates a different isolate.

For 11 of the 12 the two sequences are the same length, so the numbering
coincides and only residue identities differ, which a positional accessibility
track does not notice. The exception is influenza A haemagglutinin:

| | reference `NP_040980.1` | entry `P03452` |
|---|---|---|
| length | 566 | 565 |
| identity over aligned pairs | — | 0.986 |
| deletion at reference position | — | 145 |
| positions displaced by one residue | — | 421 of 566 |

The deletion is in the HA1 head, so every position from 145 to the C terminus —
including antigenic sites Sa, Sb, Ca and Cb, which is the part of the molecule
the whole exercise is about — carried the accessibility of its neighbour. The
antigen's own entry is now aligned to the reference and the SIFTS map composed
with that alignment, by the same mechanism that carries a relative's entry onto
a reference. The topology tier had been doing this since it was written and its
docstring names this very entry and its 565 residues, which is how the
discrepancy came to light: two tiers reading the same accession disagreed about
whether its numbering could be taken as the reference's.

### The surface mask had no second source

The fourth input is the one that decides which residues a candidate may be
called on at all. Topology comes from the curated UniProtKB feature table, and
where that cannot be read the chain is partitioned by Kyte-Doolittle
hydropathy instead. The fallback was written as a graceful degradation and
reported as one — the run warns that topology came from the heuristic — and the
warning understates what has happened, because the mask is not an annotation
hung on the side of the result. It is the set of residues a region can be
called on, and the set the propensity percentile is calibrated over, so losing
the curated table does not describe the same peptides less well. It reports
different peptides.

The curated table was fetched from one endpoint, with no mirror and no cache,
while the sequence it is checked against had both. Over several hours
`rest.uniprot.org` returned a connection reset to every request — the host was
reachable and the connection closed mid-exchange — and every antigen in the
catalogue fell back to hydropathy. That is what brought
the defect to light: a figure that should not have moved did. SARS-CoV-2 spike
returned 13 candidate regions where it had returned 12, on a byte-identical
homologue set, under an unchanged UniProt entry and the same deposited
structure.

Measured over the catalogue with the mask as the only thing that differs — same
cached sequences, same alignment, same conservation, the region call simply
repeated against the heuristic mask:

| | |
|---|---|
| antigens whose shortlist moved | **17 of 37** |
| antigens sharing no candidate at all | 3 |
| spans the heuristic reports and the curated table does not | 46 |
| spans only the curated table reports | 26 |
| candidates over the catalogue | 254 curated, 274 heuristic |

The 20 antigens that do not move are the soluble ones — nucleoproteins, matrix
proteins, the adenovirus capsid subunits — where both sources agree there is no
anchor to find. Every membrane protein moves, and the three that share nothing
are the small ones whose exposed part is a minority of the chain:

| antigen | accessible, curated | accessible, heuristic | candidates | shared |
|---|---|---|---|---|
| SARS-CoV-2 M | 21 of 222 | 222 | 1 against 3 | 0 |
| SARS-CoV-2 E | 13 of 75 | 43 | 1 against 1 | 0 |
| influenza A M2 | 22 of 97 | 97 | 1 against 2 | 0 |

For M the heuristic finds none of the three transmembrane helices and offers
the whole protein; for M2 it finds no anchor either, and the candidate it
returns sits on the cytoplasmic tail rather than on M2e, which is the one
conserved, protective, externally displayed stretch the antigen is screened
for. On influenza A haemagglutinin the counts coincide at six and only three
of the six spans do, so a count is not evidence that nothing moved.

Every figure in this document that is computed on a shortlist was therefore
re-taken with the curated mask, and the two chapters split. The practical-filter
chapter moved: the core panel holds 57 candidates against the 59 the heuristic
gave, and the counts derived from them moved with it, including which two
candidates stand highest in local identity to a human protein. The
conformational-patch chapter did not move at all — 199 patches on spike and 85
on RSV F, every ranking figure identical to three decimals — because a patch
seed needs resolved coordinates and the residues the two masks disagree about
on spike are the signal peptide and the cytoplasmic tail, which 7DWY does not
resolve. The escape chapter moved only where the shortlist did, which is
recorded with its own figures below. Nothing was carried over on the assumption
that a mask this small a difference could not matter.

The curated table is now read from UniProtKB or, when that endpoint does not
answer, from the EBI Proteins API, which serves the same records under
different key names and with the feature kinds spelled in the flat-file
vocabulary; both schemas are normalised before any module reads them. The
entry is cached on disk, so an outage cannot demote an antigen whose
annotation has already been read. And the warning now distinguishes an antigen
that has no curated entry from a run that asked for one and was refused,
naming the reason, because only the second means the result would have
differed an hour earlier.

### The surface mask answered a different question for one antigen

Reading the curated table correctly then exposed a second thing, which no
mirror fixes. A `Topological domain: Cytoplasmic` feature says a residue faces
the cytosol of the infected cell. For an enveloped virus's glycoprotein that is
also a statement about the particle, because the cytoplasmic side of the
membrane is the inside of the virion. For a picornavirus structural
polyprotein it is not. UniProt annotates the whole rhinovirus A precursor as
cytoplasmic, which is correct — the precursor is cytosolic throughout
replication — while the capsid proteins cleaved out of it form the exterior of
the particle.

Taken literally the annotation leaves the 2164-residue chain with **one**
accessible residue. One of the fourteen catalogued viruses therefore returned
no candidates at all, and said only that no accessible stretch of eight
residues existed. The heuristic, which is what ran while the curated table was
unreachable, made the opposite error: it finds no anchor in the precursor and
offers all 2164 residues, so of the 26 candidates it returns, **15** reach
outside VP2-VP1: two on VP4, which lines the inside of the shell, and thirteen
on the non-structural proteins, which are never on a particle at all.

An antigen may now carry an explicit surface span in the catalogue, used as the
ectodomain in place of the feature table. One does: residues 70-866 of
`NP_042288.1`, taken from the entry's own mature-chain features, being VP2
(70-336), VP3 (337-568) and VP1 (569-866). VP4 (2-69) lines the inner surface
and 867-2164 are the non-structural proteins. Positions stay in the
reference's frame, only the mask changes, and the run states the substitution.

The span is a claim about where an antibody can reach, so it is worth checking
against where antibody escape was actually mapped. Sherry et al. (1986) placed
all four human rhinovirus 14 neutralisation immunogens on VP1, VP2 and VP3 and
none on VP4: NIm-IA at VP1 91 and 95, NIm-IB at VP1 83, 85, 138 and 139, NIm-II
at VP2 158-162, NIm-III at VP3 72-78. Those residues are numbered on a species
B serotype, so the comparison with a species A reference is chain-relative and
approximate; the chain each site lies on is not.

With the span in place the antigen returns 11 candidates on 797 accessible
residues, distributed over all three exterior chains — two on VP2, two on VP3
and seven on VP1, which is the chain the dominant immunogens sit on. Two of the
eleven contain a mapped site: precursor 224-240 covers VP2 155-171, which spans
NIm-II at VP2 158-162, and precursor 658-668 covers VP1 90-100, which spans
NIm-IA at VP1 91 and 95. Both are among the least conserved of the eleven
(0.489 and 0.467 against a median of 0.746), so the conservation term ranks them
down, which is the behaviour the design intends and not a hit to claim credit
for. The check that matters is the one the span was introduced for: no candidate
now falls on VP4 or on a non-structural protein, against 15 of 26 before.

### The record quota was being spent on fragments

A second thing had to be checked about the input: that the sequences
conservation is computed from are the protein, and not the fragment of it that
a database happens to be full of. The length window was applied to the records
that came back and not to the search, so for an antigen whose database is
dominated by partial submissions the quota was spent before the window was
reached. Human metapneumovirus fusion protein is the clearest case: the search
returns records whose median length is 175 against a 539-residue reference,
because a partial F sequence is what hMPV genotyping studies submit, so of 400
fetched records 2 fell inside the window and de-duplication left **one**. The
run warned that conservation was unreliable, which it was; what it could not
say was that the data existed and had not been asked for.

With the window in the query — `SLEN` for Entrez, `length` for UniProtKB — 120
of 120 sampled records fell inside it. Re-taking every harvest in the
catalogue at the shipped settings:

| | before | after |
|---|---|---|
| antigens with a deeper set | — | 19 of 37 |
| antigens with a shallower set | — | 0 |
| median set size | 130 | 133 |
| antigens with fewer than 5 sequences | 1 (hMPV F) | 0 |

The antigens that gained most were the ones whose databases are fullest of
fragments: hMPV F 2 → 119, rhinovirus A polyprotein 221 → 332, adenovirus C
hexon 34 → 102, HCoV-OC43 S 151 → 216, HCoV-NL63 S 163 → 224, RSV G 202 → 251.
Thirteen antigens gained between one and eleven sequences, and at that size the
change cannot be separated from the database having grown between the two
harvests; the six above can. No antigen lost sequences, which is the result
that matters for a constraint added to a query: it narrowed what was fetched
without narrowing what was kept.

### The antigen's own frame was being substituted

The same question has to be asked of the antigen. Every coordinate this tool
reports is a position of the RefSeq reference named in the catalogue, so the
reference has to be the sequence the profiles were computed on. It was
guaranteed to be in the alignment set by its **sequence**, which is not the
same guarantee: the NCBI protein database returns the Swiss-Prot copy of a
RefSeq reference under its own `sp|` accession, and other strains of one virus
are often deposited with an identical sequence, so the harvest frequently
already contains the reference molecule. In those cases nothing in the set
carried the reference accession, and the alignment took its frame from whichever
record came first.

Of the 11 harvests held in the development cache at the shipped settings, 5 were
in this state, and 4 of the 5 then took their frame from a genuinely different
sequence:

| antigen | catalogued reference | frame actually used | effect |
|---|---|---|---|
| HCoV-HKU1 S | `YP_173238.1`, 1356 aa | `YHI28640.1`, 1351 aa | diverges from residue 2; every coordinate wrong |
| HCoV-229E S | `NP_073551.1`, 1173 aa | `YHG12514.1`, 1171 aa | diverges from residue 19 |
| HCoV-229E N | `NP_073556.1`, 389 aa | `YHG12518.1`, 389 aa | 10 substituted positions, numbering intact |
| Influenza B M1 | `NP_056664.1`, 248 aa | `sp\|Q71UK7.1\|`, 248 aa | 4 substituted positions, numbering intact |
| SARS-CoV-2 M | `YP_009724393.1`, 222 aa | `sp\|P0DTC5.1\|`, 222 aa | identical sequence; only the reported accession was wrong |

Apart from the cross-reactivity control below, which is reported from the
corrected run, no measurement in this document used an affected antigen; and
the benchmark would have absorbed a shift in any case, since it registers each
IEDB record against the profiled sequence by the offset search above. What the
defect reached was the output a user acts on: the peptide and the number beside
it. Membership is now tested on the accession, the duplicate record gives way
so that the depth of the set does not change, and an alignment whose reference
is not among its records raises rather than substituting one.

## Three confounders that had to be removed first

**Peptide length and position, for the peptide benchmark.** Both are properties
of how an antigen was studied rather than of its antigenicity. On spike they
reach ROC-AUC 0.450 and 0.507, so neither separates the classes and the
comparison stands as it is. Positive and negative peptide lengths are
near-identical, median 15 and 16 residues.

**Position, for the contact benchmark.** Here the confounding is severe.
Antibody footprints crowd into the N-terminal and receptor-binding domains, and
position along the chain alone reaches ROC-AUC 0.244 on spike — further from 0.5
than any method tested. An unstratified figure would reward whatever happens to
be high in those domains.

The Mann-Whitney statistic is therefore pooled over 50-residue windows, which
asks whether the score ranks contacted residues above non-contacted ones *among
residues of the same part of the protein*. That moves the position control from
0.244 to 0.456, and every conclusion below is stable from 15- to 200-residue
windows:

| stratum width | none | 200 | 100 | 50 | 25 | 15 |
|---|---|---|---|---|---|---|
| control: position in chain | 0.244 | 0.528 | 0.505 | 0.456 | 0.504 | 0.517 |
| accessibility term alone | 0.644 | 0.683 | 0.684 | 0.689 | 0.723 | 0.732 |
| CX protrusion alone | 0.638 | 0.677 | 0.677 | 0.684 | 0.712 | 0.726 |
| relative solvent accessibility alone | 0.631 | 0.671 | 0.674 | 0.676 | 0.706 | 0.713 |
| composite, shipped default | 0.620 | 0.621 | 0.603 | 0.593 | 0.641 | 0.633 |
| composite with glycan penalty | 0.567 | 0.570 | 0.563 | 0.547 | 0.575 | 0.579 |
| propensity scales only | 0.555 | 0.560 | 0.545 | 0.530 | 0.566 | 0.545 |
| conservation alone | 0.455 | 0.471 | 0.471 | 0.471 | 0.474 | 0.485 |
| glycan: unshielded fraction | 0.421 | 0.435 | 0.448 | 0.445 | 0.446 | 0.458 |

**Ties, for average precision.** Average precision is a function of the ranking,
so a score with many equal values does not determine it. Sorting stably leaves
tied blocks in sequence order, which silently rewards a track whose tied
residues sit early in the chain: before this was fixed, conservation on spike
reported an average precision of 0.753 against a ROC-AUC of 0.454, which is
arithmetically impossible. Tied blocks are now shuffled and the result averaged
over 64 permutations with a fixed seed. The null is computed the same way,
because a random ranking beats the positive rate — for 30 positives in 100 the
prevalence is 0.30 and the expected average precision 0.34, so reporting a gain
against prevalence would credit a useless track with four points of it.

## What the measurement supports

Position-stratified ROC-AUC on 772 antibody footprints of SARS-CoV-2 spike,
whole chain, 486 contacted and 787 never-contacted residues:

| track | ROC-AUC (stratified) | average precision |
|---|---|---|
| accessibility term alone | **0.689** | 0.493 |
| CX protrusion alone | 0.684 | 0.547 |
| relative solvent accessibility alone | 0.676 | 0.541 |
| composite without conservation | 0.598 | 0.457 |
| composite, shipped default | 0.593 | 0.447 |
| composite with the glycan penalty applied | 0.547 | 0.416 |
| propensity scales only (v0.1) | 0.530 | 0.409 |
| single scales: Parker, Chou-Fasman, Emini, flexibility, Kolaskar | 0.480-0.531 | 0.352-0.458 |
| conservation alone | 0.471 | 0.361 |
| glycan: unshielded fraction | 0.445 | 0.342 |
| control: position in chain | 0.456 | 0.260 |

Random-ranking average precision on this label set is 0.388.

Three things follow.

**Structure-measured accessibility is the one component with demonstrated
value.** It is the best single predictor by a clear margin, 0.689 against 0.530
for the propensity baseline, and it is what lifts the composite above that
baseline. On the linear peptide assays it is weaker than the propensity scales,
which is what one expects: a synthetic peptide has no tertiary structure, so a
measurement made on the folded protein cannot help predict how the peptide
behaves in isolation. The two label sets agreeing on different winners is a sign
that each is measuring what it should.

**The classical scales perform near chance.** They span 0.39 to 0.64 across both
label sets, with no scale consistently above the others — flexibility leads
on peptides at 0.635 and Kolaskar-Tongaonkar is inverted at 0.389; on contacts
the order changes and the spread narrows to 0.480-0.531. This reproduces the
Blythe & Flower result twenty years later, on data that did not exist when it
was published, and it is the reason the pipeline does not rank on propensity
alone.

**Neither label set can validate the conservation term, and conservation is
counter-predictive on both.** It reaches 0.456 on peptide assays and 0.471 on
contacts. This is expected rather than a defect: conserved sites on class I
fusion glycoproteins are immunologically subdominant, which is why breadth has
to be selected for deliberately instead of being inherited from where natural
responses happen to land. Both label sets measure immunodominance and structural
reachability; neither measures breadth of neutralisation across strains, which is
what the conservation term is for.

## Conformational patches

Patches are measured on the same footprints, as whole sites rather than as a
per-residue track. The size and shape parameters were taken from those
footprints, so the geometry is not an independent prediction and is not
reported as one; what is reported is whether the patches land where antibodies
land, and whether the score ranks the ones that do above the ones that do not.

**The geometry reproduces real footprints.** For each of the 772 spike
footprints the best-matching patch has a Jaccard index of 0.38 at the median
(IQR 0.31–0.46) — roughly what two 17-residue sets centred a few ångström apart
can reach. Sequence fragmentation agrees without having been fitted: a median
of 8 segments per patch against 8 per footprint (IQR 6–9 against 6–10).

**The cone earns its place.** Restricting candidates to 120° about the local
outward normal is not decoration. On RSV F and spike it drops 26 % of seeds
outright, for want of a same-facing pool, and among the seeds that survive both
settings only 2 % keep the same 17 residues as an unrestricted 18 Å search
(median Jaccard 0.55). Patch membership, not just the candidate pool, depends
on it.

**The ranking separates the components, and conservation points the other
way.** 199 patches, a hit counted at Jaccard ≥ 0.30 against some footprint,
61 hits and 138 misses, stratified in 50-residue windows of the seed position:

| track | ROC-AUC | stratified | AP | ΔAP |
|---|---|---|---|---|
| control: observed contacts | 0.906 | 0.849 | 0.805 | +0.481 |
| CX protrusion alone | 0.644 | 0.664 | 0.470 | +0.146 |
| accessibility term alone | 0.619 | 0.639 | 0.432 | +0.108 |
| relative solvent accessibility alone | 0.587 | 0.602 | 0.404 | +0.081 |
| patch score, shipped default | 0.583 | 0.620 | 0.390 | +0.066 |
| glycan: unshielded fraction | 0.348 | 0.325 | 0.255 | −0.069 |
| conservation alone | 0.316 | 0.449 | 0.243 | −0.081 |

The first row is a positive control, not a method: the mean number of
antibodies recorded as contacting a member of the patch, read from the same
records the labels come from. It has to score highly, because if a patch whose
residues are frequently contacted did *not* overlap footprints, the geometry
and the footprint mapping would disagree and the measurement would be broken.
At 0.906 they agree.

Everything else follows the pattern the residue-level benchmark already showed,
only more sharply. Measured accessibility ranks footprints above chance on its
own. Conservation ranks them far below chance, and still below chance within
position strata, so this is not the footprint record crowding into two domains.
The glycan term is counter-predictive again, a third independent measurement
saying the same thing about it. The shipped patch score sits between its two
components because that is what combining them does.

The figures are stable across hit thresholds: at Jaccard ≥ 0.20 (91 hits) the
patch score is 0.658 stratified against 0.345 for conservation and 0.690 for
protrusion; at ≥ 0.40 (36 hits), 0.541 against 0.361 and 0.582.

**This is the clearest statement of what the benchmark can and cannot settle.**
The footprint record is a record of where the natural and elicited antibody
repertoire has landed, which is immunodominant and therefore variable surface.
A tool whose purpose is to find conserved exposed sites is built to pass over
exactly that surface. The two objectives are different, and the patch
measurement quantifies the difference rather than leaving it as an assertion: on
the same 199 patches, the term that agrees with the footprint record scores
0.639 and the term that is meant to disagree with it scores 0.449.

Ranked against independently characterised antigenic sites — none of which set
any parameter — the ordering is the intended one. On spike the fusion peptide
(816–834, conservation 1.000) ranks 11th of 199 and the S2 stem helix
(1140–1160, 0.983) 13th, while the receptor-binding motif (438–506, 0.939)
ranks 108th; rank correlates with site conservation at Spearman −0.43. On
RSV F, site II — the palivizumab epitope, which the linear screen does not call
at all — ranks 29th of 85.

The one conserved site that ranks badly is instructive. The class 4 / CR3022
epitope of spike (369–386, conservation 0.987) ranks 195th, because in 7DWY it
is cryptic: mean relative solvent accessibility 0.218, with only 39 % of its
residues above the exposure boundary, the lowest of the sites examined. A
structure-based method reports the conformation it was given, and no amount of
conservation will raise a site the chosen model buries.

## Exposure transferred from a relative

Fourteen of the thirty-seven catalogued antigens have no structure deposited
under their own UniProt accession, and six of those have a close relative that
does, leaving twenty-nine of thirty-seven with coordinates in some tier. Substituting the relative's coordinates makes the strongest component of
the score available for them, so the question is what the substitution costs.

It was measured directly. Twenty pairs of UniProt entries that are homologues
and that both have their own deposited structure were assembled, spanning
identities from 0.31 to 0.98 and covering influenza A and B haemagglutinin and
neuraminidase, RSV and hMPV F, the four seasonal coronavirus spikes with
SARS-CoV-2 and SARS-CoV, and the coronavirus and pneumovirus nucleoproteins.
For each, one member's exposure track was transferred onto the other through
the same alignment the pipeline uses, and compared with the other's directly
measured track over the residues both entries model. Eighteen of the twenty
could be compared: one member of the influenza NA pair has no deposited entry
covering it, and one RSV F pair shares no modelled residue.
`episieve calibrate --tier transfer` prints the pairs, the two refusals with
their reasons, and every figure below.

| | median | range |
|---|---|---|
| Spearman correlation of relative accessibility | 0.738 | 0.568–0.937 |
| exposed/buried agreement at RSA ≥ 0.25 | 0.787 | 0.672–0.875 |
| mean absolute error in RSA | 0.109 | |
| Spearman correlation of CX protrusion | 0.797 | |

The result that matters is not in the table. **Agreement does not depend on
sequence identity over this range.** The correlation between a pair's identity
and the agreement it achieves is r = +0.152 for the rank correlation of
accessibility and r = +0.040 for the exposed/buried call: nothing. A transfer
at 98 % identity (RSV F subgroup A onto a second subgroup A strain) agrees at
ρ = 0.704; a transfer at 44 % identity (H3 haemagglutinin onto H1) agrees at
ρ = 0.794.

The control explains why. Fifty-five pairs of independent deposited entries of
the *same* UniProt accession were compared the same way, over ten accessions,
with no sequence difference at all:

| control, same accession | n | Spearman | exposed/buried | MAE |
|---|---|---|---|---|
| conformational state label agrees | 43 | 0.940 | 0.915 | 0.041 |
| state label agrees and chain count matches | 29 | 0.969 | 0.942 | 0.032 |
| state label differs | 12 | 0.684 | 0.779 | 0.111 |

Two structures of one protein in one state agree at ρ = 0.94, and at 0.97 when
the asymmetric unit also holds the same number of copies. Two structures of one
protein in different states agree at ρ = 0.68 — and transferred exposure, at
0.738, sits in that second band rather than the first, across the whole
identity range.

This control is the one figure in the document that moves on its own. It takes
the four best-covering entries of each accession from PDBe, so new depositions
enter it: the same-state median read 0.951 over 52 pairs when it was first
measured and reads 0.940 over 55 now, the three new pairs all being same-state.
The different-state band has not moved. `episieve calibrate --tier control`
re-measures it, and a reader comparing their own figure against this one should
expect the first number to have drifted and the conclusion not to have.

The error in a transfer is therefore dominated by conformational state and
oligomeric assembly, not by sequence divergence. A prefusion-for-postfusion
substitution of the same protein costs more agreement than sixty points of
identity. Three things follow, and all three are in the code:

- The template entry is selected under the same conformational preference as a
  direct structure, and the state actually obtained is reported. This is the
  change the measurement forced.
- The identity floor is not where the information is. It is kept at 60 % because
  no pair below 0.35 was measured and because accessibility conservation within
  protein families is documented to weaken below roughly that point (Rost &
  Sander 1994), not because a knee was found: none exists above 0.35 in this
  data. A reader who wants transfers from more distant relatives is not
  contradicted by the measurement, only by the absence of one.
- The coverage floor matters more than it looks. A relative that aligns over
  half the antigen leaves the other half unmodelled, and unmodelled positions
  fall back to propensity, which benchmarks at chance. Adenovirus C fibre is
  the live example: its template entry 1QIU resolves the head domain and 45 %
  of the reference, so more than half of that antigen is still scored on
  propensity, and the report says so.

The state-label comparison is noisy in both directions, which makes the
separation a floor rather than a ceiling. PDBe entry text does not always say
which state was solved, so `classify_conformation` returns `unknown` often;
pairs of `unknown` entries count as agreeing when they may not, and 4CCF
against 3RKI counts as disagreeing (`unknown` against `postfusion`) although
both are postfusion and they agree at ρ = 0.908.

## Exposure from a predicted model

Eight antigens have no coordinates in either experimental tier, and their
accessibility term falls back to propensity, which this chapter measures at a
stratified ROC-AUC of 0.530 against antibody footprints — not distinguishable
from chance. A predicted model is coordinates. The question is whether
coordinates a program produced carry the information coordinates an experiment
produced carry, and it is asked twice: against the measured exposure track the
prediction would replace, and against the antibody footprints themselves.

### How far it reaches, which is not far

Of the eight antigens, four have a model in the AlphaFold database at all.
RSV G, HPIV-1 F, HPIV-2 F and HPIV-2 HN have none. Of the four that do, two
clear the mean-pLDDT floor:

| antigen | accession | model | mean pLDDT | very low | verdict |
|---|---|---|---|---|---|
| influenza B M1 | P03489 | AF-0000000365760093 | 84.1 | 9 % | used, 84 % of the reference |
| HCoV-229E N | P15130 | AF-0000000365766219 | 71.1 | 33 % | used, 61 % of the reference |
| influenza A M2 | P06821 | AF-0000000211971561 | 68.4 | 5 % | refused |
| hMPV G | Q8QN55 | AF-0000000365770941 | 54.4 | 65 % | refused |

**The two that are refused are the two that should be.** Influenza A M2's
model is 60 % low confidence because the protein is mostly a transmembrane
helix, and the M2e ectodomain a vaccine targets is 23 residues. hMPV G's is
65 % very low because it is a mucin-like glycoprotein with little ordered
structure. Neither has a surface to measure, and the floor says so without
anyone having to look at the model. The tier therefore moves two antigens of
thirty-seven from propensity to coordinates, and the honest summary of its
reach is that number and not the size of the database.

### Does predicted exposure predict where antibodies bind?

This is the question the transfer calibration could not ask. Agreement with a
reference track is necessary but not sufficient: two tracks can agree closely
and both be uninformative. Spike is the one antigen with a deposited structure
*and* enough curated footprints to answer it directly, so the experimental
exposure track was replaced by the predicted one and the whole footprint
benchmark re-run against the same 772 footprints, 486 contacted and 787
never-contacted residues.

The result needed a control, because the pLDDT gate does not remove residues
at random. A ROC-AUC over a per-residue track is computed only on residues
carrying a finite value, so raising the floor discards disordered loops and
termini — and spike's footprints concentrate in the ordered NTD and RBD. The
control is the experimental track restricted to exactly the residues the gate
kept.

| exposure track | residues scored | RSA | protrusion | composite, accessibility only | composite, default |
|---|---|---|---|---|---|
| experimental 7DWY, as it comes | 1099 | 0.676 | 0.684 | 0.689 | 0.593 |
| predicted, no floor | 1273 | 0.668 | 0.652 | 0.682 | 0.587 |
| predicted, pLDDT ≥ 50 | 969 | 0.732 | 0.733 | 0.682 | 0.594 |
| *control:* experimental, those residues | 906 | 0.712 | 0.730 | 0.675 | 0.589 |
| predicted, pLDDT ≥ 70 (shipped) | 712 | **0.748** | 0.738 | 0.663 | 0.586 |
| *control:* experimental, those residues | 690 | **0.727** | 0.726 | 0.655 | 0.580 |
| predicted, pLDDT ≥ 90 | 85 | 0.887 | 0.820 | 0.548 | 0.545 |
| *control:* experimental, those residues | 85 | **0.905** | 0.815 | 0.546 | 0.545 |

Two things follow, and the second is the one that matters.

**The rise with the floor is the population, not the prediction.** At pLDDT ≥
70 the predicted RSA track reaches 0.748 against the experimental track's
0.676, which looks like a predicted model outperforming an experiment. It is
not: on those same residues the experimental track reaches 0.727, and at
pLDDT ≥ 90 — 85 residues — the experimental track reaches 0.905 against the
prediction's 0.887. The high-confidence subset is simply easier to call. Any
report of this comparison without the matched control would have claimed an
improvement that does not exist.

**Matched, the two are indistinguishable.** Against the same residues the
predicted and experimental tracks differ by 0.021 at the shipped floor and by
−0.018 at pLDDT ≥ 90: within noise, and in opposite directions. On the whole
chain, where the composite is defined for every residue and the comparison
needs no control, the default composite moves from 0.593 with the experimental
structure to 0.586 with the predicted one, and the accessibility-only
composite from 0.689 to 0.663. **A predicted model delivers the accessibility
component essentially intact.** That is the result that justifies the tier.

### The gate is not justified by this benchmark, and is kept anyway

The accessibility-only composite is *worse* with the gate than without it:
0.682 at no floor, 0.682 at 50, 0.663 at 70. Gated residues fall back to
propensity, and on spike propensity is worse than even an unsupported
predicted value. The footprint benchmark, in other words, mildly prefers no
gate at all.

The gate is kept for two reasons that this benchmark cannot see. The first is
the agreement calibration below, where it lifts the worst coronavirus spike
from 0.593 to 0.703 and SARS-CoV-2 spike from 0.613 to 0.776. The second is that a number a model does
not support should not be reported as a measurement, whatever it does to one
figure on one antigen — the tool's output is read by people deciding what to
synthesise, and 0.02 of ROC-AUC on spike is not worth a column of
accessibility values with nothing behind them. The floor is a setting,
`--min-plddt`, and this table is what a reader needs to move it.

### Agreement with the exposure track it replaces

The footprint comparison above is available for one antigen. The comparison
with the exposure track the prediction replaces is available for fifteen:
every catalogued antigen that has its own deposited structure *and* a model in
the database. Each predicted track was scored against the experimental one
over the residues both describe, with the same rank statistic the transfer
calibration used.

| antigen | entry | shared | ρ, all | ρ, pLDDT ≥ 70 | n ≥ 70 | mean pLDDT, kept | whole model |
|---|---|---|---|---|---|---|---|
| influenza B NA | 1B9V | 390 | 0.946 | 0.946 | 389 | 97.5 | 90.2 |
| influenza B HA | 9YWT | 500 | 0.874 | 0.917 | 427 | 87.8 | 77.9 |
| HCoV-HKU1 N | 7N45 | 138 | 0.798 | 0.866 | 128 | 89.4 | 68.0 |
| SARS-CoV-2 N | 9CJ6 | 135 | 0.845 | 0.833 | 125 | 89.6 | 67.4 |
| influenza A HA | 9X6S | 494 | 0.749 | 0.834 | 384 | 88.2 | 77.7 |
| HCoV-HKU1 S | 9BSW | 1194 | 0.680 | 0.832 | 806 | 82.5 | 68.9 |
| HCoV-NL63 S | 7KIP | 1192 | 0.690 | 0.789 | 734 | 81.5 | 67.4 |
| **median** | | | **0.704** | **0.782** | | | |
| HCoV-NL63 N | 5N4K | 130 | 0.779 | 0.782 | 121 | 89.7 | 70.8 |
| SARS-CoV-2 M | 7VGR | 198 | 0.760 | 0.778 | 184 | 87.2 | 80.4 |
| SARS-CoV-2 spike | 7DWY | 1099 | 0.613 | 0.776 | 690 | 81.9 | 67.1 |
| adenovirus C penton | 2C6S | 444 | 0.704 | 0.706 | 403 | 89.1 | 76.0 |
| HCoV-229E S | 7CYC | 959 | 0.593 | 0.703 | 647 | 82.5 | 68.7 |
| adenovirus C fibre | 1QIU | 264 | 0.675 | 0.666 | 244 | 85.3 | 79.1 |
| adenovirus C hexon | 1P2Z | 887 | 0.430 | 0.480 | 537 | 84.1 | 68.3 |
| influenza A NP | 2WFS | 426 | 0.377 | 0.367 | 322 | 88.3 | 77.5 |

The gate keeps a median of 85 % of the shared residues (range 61–100 %).
`episieve calibrate` prints this table, and the two analyses below it, from the
shipped code.

**The gated median, 0.782, sits above the homologue-transfer band.** Reading
exposure from a predicted model of the antigen agrees with the experiment
slightly better than reading it from a solved structure of a close relative
does (0.738), and both sit well below two entries of one protein in one
conformational state (0.940). Ungated the median is 0.704, between the
transfer band and the 0.684 of two entries in different states. This is the
measurement the gate is justified by: on spike it lifts agreement from 0.613
to 0.776, on HCoV-229E spike from 0.593 to 0.703, on HKU1 spike from 0.680 to
0.832.

**Two antigens disagree far more than the rest, and the obvious explanation
reaches only one of them.** Influenza A nucleoprotein agrees at ρ = 0.377 and
adenovirus C hexon at 0.430 — the only two below 0.59, and the gate rescues
neither. The first guess was assembly: NP polymerises into the helical
ribonucleoprotein, hexon trimerises to tile the capsid facet, and a
single-chain model cannot have those interfaces, so what it calls exposed the
experiment calls buried. That guess has a direction, so it was checked. The
number of copies of the chain in the experimental entry correlates with
agreement at ρ = −0.575 over the 15 antigens (−0.536 for the gated figure):
one-copy entries agree at a median 0.822, two copies at 0.779, three at 0.680,
and the nine-copy entry — 2WFS, influenza A NP — at 0.377, the worst in the
set. The direction is as predicted and the extreme case is where it predicts.

**The proxy fails at both ends of the range, and 1P2Z shows why.** That
entry's deposited coordinates hold a single hexon chain: the trimer is
author-and-software defined, generated by symmetry, and not in the file. So
episieve measured a monomer surface for the experiment as well, the two tracks
are objects of the same kind, and no assembly artefact separates them — yet
hexon is the worst agreement but one. Penton base fails in the other
direction: 2C6S holds 15 chains, three pentamers out of the 60-meric assembly
it records, and agrees at 0.704, because a subunit's burial is set by the
neighbours it touches and not by the number of copies in the file. Copies in
the entry is a proxy for how much of a surface assembly buries, it is a
usable one across the set, and on its own it leaves the worst case unexplained.

**The second cause is how a model packs its domains, and it is measurable.**
pLDDT is a local score: it reports how well a residue sits among its sequence
neighbours, not how two domains sit against each other, and a surface depends
on the second. So each residue's burial — its contacts within 10 Å, counted
within one copy of the chain, so that nothing here is an assembly effect — was
split into partners within 30 positions in sequence and partners beyond that,
and the two counts were ranked against the experiment separately. A model with
the local fold right and the arrangement wrong agrees on the near partners and
not on the far ones. The columns below are those two correlations, not
accessibility, and the rows are ordered by the difference:

| antigen | ρ(RSA) | burial, near | burial, far | near − far |
|---|---|---|---|---|
| adenovirus C fibre | 0.675 | 0.864 | 0.965 | −0.102 |
| adenovirus C penton | 0.704 | 0.901 | 0.949 | −0.048 |
| HCoV-NL63 N | 0.779 | 0.933 | 0.971 | −0.038 |
| SARS-CoV-2 N | 0.845 | 0.925 | 0.952 | −0.027 |
| influenza B HA | 0.874 | 0.868 | 0.893 | −0.025 |
| HCoV-HKU1 N | 0.798 | 0.817 | 0.836 | −0.019 |
| influenza A HA | 0.749 | 0.840 | 0.848 | −0.008 |
| influenza B NA | 0.946 | 0.986 | 0.984 | +0.001 |
| HCoV-HKU1 S | 0.680 | 0.822 | 0.743 | **+0.079** |
| influenza A NP | 0.377 | 0.765 | 0.685 | **+0.080** |
| SARS-CoV-2 spike | 0.613 | 0.791 | 0.688 | **+0.103** |
| HCoV-229E S | 0.593 | 0.800 | 0.687 | **+0.112** |
| SARS-CoV-2 M | 0.760 | 0.761 | 0.640 | **+0.121** |
| HCoV-NL63 S | 0.690 | 0.837 | 0.676 | **+0.161** |
| adenovirus C hexon | 0.430 | 0.740 | 0.509 | **+0.231** |

**Seven of the fifteen models carry a packing gap, and they are the ones that
agree worst.** Taking a gap to be 0.05 or more — influenza B NA's +0.001 is
noise, and nothing else falls between 0.001 and 0.079 — the eight without one
agree at a median 0.788, the seven with one at 0.613, and the size of the gap
correlates with agreement at ρ = −0.454 across all fifteen.
Hexon has the largest gap in the set, which is the answer the first
explanation could not give. All four coronavirus spikes are in the group,
which is the result worth carrying forward: a single-chain model of a large
multi-domain trimer puts its domains together without the trimer to put them
against, and the surface changes accordingly.

**The two causes are independent.** Copies in the entry and the packing gap
correlate at ρ = −0.142 — essentially not at all. They are separate failure
modes with separate signatures: assembly buries a surface the model cannot
know about, and a mispacked model buries the wrong parts of the surface it
does have. The first is visible in the deposited entry and is reported with
every predicted record. The second is not visible in pLDDT at all; the
predicted aligned error matrix is the quantity that measures it, and this tier
does not fetch it. That is the tier's sharpest limitation, it is stated here
rather than in a footnote, and `episieve calibrate --burial` is how a reader
checks it for an antigen of their own.

The failures are as informative as the agreements. Of the 23 antigens with
their own deposited structure, 15 yield a usable predicted track and eight do
not. Seven have no model at all — RSV F and N, hMPV F and N, influenza A M1,
HCoV-OC43 S and N — and the eighth, rhinovirus A, has a 21-residue fragment
model of a 2164-residue polyprotein, which the coverage floor refuses. The
database's cover of
viral reference proteomes is patchy in a way its size does not suggest, and a
tier that depends on it has to treat a missing model as the ordinary case.


## Practical filters

These terms do not enter the score. They are reported so that a candidate that
cannot be made, or that should not be made, is visible before anyone orders
peptide. Their value is in what they rule out, so what follows is what they
found on the ten-antigen core panel, 57 candidates.

### The FAO/WHO six-residue rule, measured against its own null

Forty-three of the 57 candidates (75 %) contain six or more consecutive
residues that occur somewhere in the reviewed human proteome, and so are
flagged by the FAO/WHO (2001) and Codex (2003) allergenicity criterion. **None
of the 57 exceeds its own composition-preserving shuffle** — the median shuffle
P is 0.95, the smallest over the whole panel is 0.10, and not one reaches
0.05.

The criterion is doing what a criterion with no null does. A hexamer drawn at
random from the proteome's own amino-acid composition is found in the human
proteome 13.3 % of the time; over the twenty or so hexamers in a
twenty-five-residue candidate, a hit is close to certain. The candidates with
the highest local identity to a human protein are the clearest case: RSV G
270–278 `SEGNPSPSQ` reaches 0.778 local identity against collagen XII
(COL12A1) and hMPV G 59–67 `TSESEHHTS` the same figure against SSMEM1 — both
low-complexity, Ser/Thr/Glu/Pro-rich stretches on the mucin-like ectodomain of
an attachment glycoprotein, and at shuffle P of 0.95 and 0.70. The rule flags
their composition, not their order.

Both numbers are reported: the criterion as published, because a regulator or
reviewer will ask for it, and the excess over the peptide's own shuffle, because
that is the quantity that carries information. The criterion's second limb —
35 % identity over an eighty-residue window — is reported as not evaluable for
a peptide shorter than eighty residues, rather than as a pass. Goodman et al.
(2008) reach the same conclusion about the rule from the allergen side.

### The candidate set is biased towards chemically fragile peptides

Thirty-four of 57 candidates carry at least one high-severity liability motif
from the Satława et al. (2024) table, 7 more reach only medium and 4 only low;
12 are clean at every grade.

This is a property of the pipeline, not of the antigens. The propensity scales
reward hydrophilic, flexible, turn-forming stretches, and `NG`, `NS` and
Asn-X-Thr are exactly that. The enrichment ratio is therefore printed in every
run, per severity grade, rather than left to be rediscovered. It is not scored:
a deamidation-prone epitope is still the right epitope if it is the conserved
exposed one, and the remedy is a sequence substitution at synthesis, which is
not a decision this tool should be making silently.

Ten of the 57 candidates contain a cysteine whose disulfide partner, read from
the coordinates as an SG–SG pair within 2.5 Å, lies outside the candidate's
span. Excising such a peptide leaves a free thiol that will dimerise or
scramble. Nothing in the sequence says so; it took the structure — and only six
of the ten antigens have one, so for the other four the question is reported as
unanswered rather than as a pass.

### Panel cross-reactivity, and a check that it fires

Across the core panel no candidate shares even a six-residue stretch with
another antigen in the panel — the longest identical run is 0 for all 57,
which is what ten antigens from four families should give.

A null result from a filter is only informative once the filter has been shown
to fire, so the same screen was run on two antigens that genuinely resemble
each other: the spike glycoproteins of HCoV-OC43 and HCoV-HKU1, both of
subgenus *Embecovirus* and 66.2 % identical over 1321 aligned positions. It
fires. Of the 36 candidates — 18 on each spike — seven share at least a
six-residue identical run with the other antigen, and two are flagged
reciprocally:

| candidate | peptide | longest identical run | identity over the aligned match | nearest |
|---|---|---|---|---|
| OC43 S 1114–1122 | `NECVKSQSS` | 8 | 0.89 | HKU1 S 1115–1123 `NECVKSQSP` |
| HKU1 S 1115–1123 | `NECVKSQSP` | 8 | 0.89 | OC43 S 1114–1122 |
| OC43 S 1192–1201 | `SGYYYPEPIT` | 7 | 0.80 | HKU1 S 1194–1203 `SYYYPEPISD` |
| HKU1 S 1194–1203 | `SYYYPEPISD` | 7 | 0.70 | OC43 S 1192–1201 |
| OC43 S 1092–1100 | `VSQQLSDST` | 7 | 0.78 | HKU1 S |
| OC43 S 344–351 | `KSVPSPLN` | 6 | 0.75 | HKU1 S |
| HKU1 S 927–934 | `NNCTGGSE` | 6 | 0.88 | OC43 S |

Six of the seven lie beyond residue 900, where the identity between these two
spikes is concentrated: in 100-residue blocks along OC43 spike the identity to
HKU1 runs from 0.48 to 0.67 up to residue 900 and from 0.69 to 0.85 after it.
Both reciprocal pairs are in S2. Transferred onto SARS-CoV-2 spike by global
alignment they fall at 1030–1038 (`SECVLGQSK`) and 1107–1116, and the third S2
candidate at 1008–1016 (`VTQQLIRAA`) — the heptad repeats and central helix of
the fusion machinery, not the receptor-binding domain, which is the part of a
spike where two endemic betacoronaviruses would be expected to agree. The
remaining candidate, OC43 344–351, maps to SARS-CoV-2 345–352 and shares no
residue with it; a short identical run between two spikes of one subgenus need
not be a homologous site.

Within the core panel the absence of shared peptides is a result; between two
betacoronaviruses of the same subgenus it would have been a bug.
`examples/run_cross_reactivity.sh` reproduces this run.

This control is also what exposed the reference-frame defect described above,
under "The antigen's own frame was being substituted". HKU1 spike had been
numbered against a 1351-residue
strain in place of its 1356-residue RefSeq reference; correcting it moved both
HKU1 positions in this table by four residues, changed the HKU1 candidate count
from 16 to 18, and reduced one reported identical run from 7 to 6. The table is
the corrected run.

## MHC prediction, checked against the two best-known epitopes

The class I and class II routes are delegated to the IEDB Analysis Resource and
are not reimplemented, so what has to be verified is that the request, the
parsing of the returned table and the rank cut-off together recover a binder
that is known to exist. Two positive controls were run, chosen because they are
the most studied peptide-MHC pairs there are:

| control | allele | expected peptide | recovered | percentile rank |
|---|---|---|---|---|
| influenza A HA 306–318 (Stern et al. 1994, the DR1 crystal ligand) | HLA-DRB1\*01:01 | `PKYVKQNTLKLAT` | yes, top-ranked of 21 | 0.23 |
| influenza A M1 58–66 | HLA-A\*02:01 | `GILGFVFTL` | yes, second of 5 | 0.09 |

Both are recovered at the top of their lists. The class II route in particular
needed this: it returns far fewer binders than class I under the same cut-off,
and an empty class II result and a working class II result that happens to find
nothing are indistinguishable from the output alone.

## Four negative results, and what was done about them

### Point annotations were polluting the contact label set

Described above. The correction raised the measured value of the structural
terms substantially — the accessibility term moved from 0.609 to 0.689 and the
propensity baseline from 0.557 to 0.530 — so the earlier figures understated the
gap. It also removed influenza HA from the contact benchmark entirely, leaving
one antigen where there had appeared to be two.

### The glycan penalty is reported, not applied

Version 0.2 multiplied the composite by a penalty for N-glycan shielding, on the
reasoning that a conserved exposed residue lying under a host-derived glycan is
not a target an antibody can be raised against. The measurement does not support
it, in four independent forms.

The modelled shielding track reaches a position-stratified ROC-AUC of 0.445.
Applying the penalty lowers agreement with contact from 0.593 to 0.547. And the
raw geometry says the same with none of the model's parameters in the way:
distance from each residue to the nearest modelled sequon asparagine predicts
contact at a stratified ROC-AUC of 0.501 over the whole chain and 0.490 among
exposed residues — exactly null. And at site level, where the unit is a whole
patch rather than a residue, the unshielded fraction of a patch predicts
footprint overlap at a stratified ROC-AUC of 0.325 — counter-predictive, not
merely uninformative.

The test is not underpowered. Of the 1273 spike residues, 329 carry some
shielding, and they are contacted *more* often than unshielded ones, 52.9 %
against 33.1 %. Restricting to exposed residues, where the comparison is between
reachable positions, leaves 154 shielded residues and the gap narrows to 59.1 %
against 48.9 % — so much of the association is exposure, since glycans sit on
exposed loops and exposed loops are what antibodies bind.

None of this refutes the glycan shield, which is well established, and the
reason is in the construction of the label set: a solved complex exists only
where an antibody did reach its site, so the sites a shield truly blocked are
largely absent from both classes. Antibodies also frequently incorporate glycans
into their epitopes, and structural constructs often carry non-native
glycoforms.

The conclusion is that the available label sets cannot resolve the term, not
that the term is wrong. A term with no measured support should not silently
reorder candidates, so shielding is computed and reported for every epitope — it
remains a real risk worth seeing — and the multiplicative penalty is off by
default. `--glycan-penalty` restores it.

### The biological assembly is now a selection criterion, and it changes nothing

The transfer calibration found that oligomeric assembly and conformational
state dominate the error in a measured exposure track, which is an argument for
choosing the entry that holds the assembly the protein forms on the virion. The
selector had always accepted that criterion as an argument and nothing ever
supplied it: the parameter sat unused. It is now filled from the first clause of
each antigen's UniProt SUBUNIT annotation — twenty of thirty-seven state one
definite homo-oligomer — and coverage is compared to within 5 % of the best
entry on offer so that the criterion can act rather than being outvoted by a
handful of ordered residues.

Measured over the whole catalogue, with and without the annotation, the entry
chosen is **the same for every one of the twenty-three antigens that have a
direct structure**. The footprint benchmark on SARS-CoV-2 spike is therefore
identical to three decimal places either way (protrusion 0.603, RSA 0.602,
accessibility term 0.550 on the exposed-residue unit). The one entry the
criterion moves is spike under `--conformation any`, where the three-chain 8CXQ
replaces the six-chain 7JJJ; under the shipped prefusion preference both
resolve to 7DWY.

This is a null result and is kept as one. What it says is that the previous
ranking — coverage, then target-chain count, then resolution — was already
picking assembly-complete entries, so the risk the calibration identified was
not being realised on this catalogue. The criterion is retained because it
removes a latent failure mode rather than an observed one: a user accession
whose best-covered entry is a monomeric crystal form would have been taken
silently, and now would not. The provenance line states the assembly either way,
and an entry short of it is warned about.

### The component weights are not tuned here, and the reason is the result

Raising the weight of the accessibility term improves agreement with antibody
contact monotonically, with no interior optimum, on both subsets:

| accessibility weight | 0.20 | 0.30 | 0.40 | 0.50 | 0.60 | 0.70 | 0.80 |
|---|---|---|---|---|---|---|---|
| whole chain | 0.579 | 0.604 | 0.620 | 0.638 | 0.651 | 0.664 | 0.675 |
| exposed residues only | 0.418 | 0.423 | 0.429 | 0.441 | 0.464 | 0.493 | 0.517 |

Read as a calibration this says to discard conservation and antigenicity and
rank on accessibility alone. Read correctly it says the benchmark's objective is
not the tool's. Maximising agreement with where antibodies have been observed to
bind is a different goal from selecting conserved targets that give protection
across strains, and the first is achieved by abandoning the second. The default
weights are therefore left as they are, and this scan is recorded as the
evidence for not moving them.

What would settle the weights is a label set that measures breadth: neutralising
antibodies scored across a strain panel, with their epitopes mapped. That
requires per-antibody neutralisation breadth linked to structural footprints,
which the IEDB does not expose in a form these queries can reach.

## The conservation term, measured against escape annotations

Conservation carries the largest single weight in the composite, 0.30, and
until now it was the one component with no independent label set behind it. The
footprint benchmark cannot test it: a footprint records where an antibody
reached, not whether the virus can afford to change there. The premise the tool
rests on — pick conserved epitopes and circulating variants will not escape
them — was therefore assumed rather than measured.

There is a label set for it, and it was being discarded. The footprint benchmark
keeps only IEDB discontinuous records that cite the PDB entry their residues
were read from, because the records that cite none are point annotations rather
than footprints (SARS-CoV-2 spike: 867 cited, median 17 residues; 671 uncited,
median 3). Those uncited records are alanine scans, mutagenesis panels and
escape selections, and each names a position at which substitution was found to
change antibody binding. That is a direct measurement of the quantity
conservation only approximates.

Four antigens yield enough of them to use:

| antigen | records | annotated positions | of | renumbered | discarded |
|---|---|---|---|---|---|
| SARS-CoV-2 S (P0DTC2) | 514 | 445 | 1273 | 47 | 8 |
| influenza A HA (P03452) | 312 | 221 | 566 | 248 | 229 |
| HCoV-OC43 S (P36334) | — | 43 | 1353 | — | — |
| influenza B HA (P03460) | — | 44 | 584 | — | — |

Haemagglutinin's 229 discarded records are the honest cost of the numbering: a
single offset per record reconciles a mature-chain annotation with a precursor
reference, but not the mixture of H3 numbering and subtype-specific insertions
that the HA literature uses, and a record whose residues still disagree with the
reference is dropped rather than forced into place.

### The direction is right and the effect is small

Per-residue, stratified in 50-residue windows so that the clustering of escape
mapping into studied domains cannot carry the result:

| track | spike ROC-AUC | spike strat. | HA ROC-AUC | HA strat. |
|---|---|---|---|---|
| variability (1 − conservation) | 0.559 | **0.550** | 0.566 | **0.529** |
| Wu–Kabat variability | 0.559 | 0.550 | 0.579 | 0.526 |
| conservation | 0.441 | 0.450 | 0.434 | 0.471 |
| structure: RSA | 0.534 | 0.527 | 0.550 | 0.552 |
| propensity only | 0.547 | 0.540 | 0.573 | 0.475 |
| composite (default) | 0.592 | 0.563 | 0.591 | 0.530 |
| recent-cohort conservation loss | — | — | 0.505 | 0.481 |
| control: position in chain | 0.298 | 0.491 | 0.331 | 0.556 |

Two independent proteins agree on the sign: escape-annotated positions are the
more variable ones, and conservation ranks them below average. That is the
premise, and it holds. The magnitude is another matter — 0.550 and 0.529
stratified, against a 0.500 null — so conservation separates the two classes
weakly, not sharply.

The temporal drift term does not separate them at all (0.481 stratified, 0.505
pooled). Recent loss of conservation relative to older cohorts was built to
mark sites under escape pressure, and on this label set it marks nothing. The
term is retained, because it is a penalty on an orthogonal quantity and the
label set is a poor test of a trend — an annotation carries no date, so a
position mapped in 2004 and never varied since counts the same as one drifting
now — but it is listed among the unvalidated components, not the validated ones.

### At the level the tool reports, the premise fails

A track can lean the right way and still lose the argument, because the
composite mixes it with exposure and propensity. The question a user has is
narrower: of the peptides the tool hands back, how many sit on positions escape
mapping has already flagged? Two nulls answer it. Same-length windows drawn
anywhere along the chain ask whether the shortlist beats picking at random;
windows drawn from the same decile of mean relative accessibility hold exposure
fixed, which matters because escape mapping and this tool both aim at the
exposed, protruding surface.

Pooled over the four antigens, 40 epitopes and 461 residues, 4000 draws each:

| conservation floor | antigens | epitopes | residues | observed | uniform null | ratio | p(depleted) |
|---|---|---|---|---|---|---|---|
| none | 4 | 40 | 461 | 0.269 | 0.199 | **1.35** | 0.89 |
| 0.90 | 2 | 28 | 288 | 0.191 | 0.172 | 1.11 | 0.66 |
| 0.95 | 2 | 25 | 251 | 0.203 | 0.174 | 1.17 | 0.72 |
| 0.98 | 2 | 17 | 170 | 0.106 | 0.154 | 0.69 | 0.30 |
| 0.99 | 2 | 14 | 130 | 0.123 | 0.143 | 0.86 | 0.46 |

The default shortlist is **enriched** in escape-annotated positions by a factor
of 1.35, not depleted. Against the accessibility-matched null the ratio falls to
1.14, so most of the enrichment is the exposure confound — but not all of it,
and the direction does not reverse. Per antigen, with the matched null:

| antigen | epitopes | observed | uniform | ratio | matched | ratio |
|---|---|---|---|---|---|---|
| SARS-CoV-2 S | 12 | 0.393 | 0.352 | 1.11 | 0.453 | 0.87 |
| influenza A HA | 6 | 0.494 | 0.401 | 1.23 | 0.412 | 1.20 |
| HCoV-OC43 S | 18 | 0.065 | 0.032 | 2.03 | 0.044 | 1.49 |
| influenza B HA | 4 | 0.304 | 0.077 | **3.93** | 0.083 | 3.67 |

One of the eight per-antigen tests clears 0.05: influenza B haemagglutinin is
enriched against the uniform null at p = 0.033, and that is the only p-value in
this chapter on either side of the threshold. Four shortlists tested against two
nulls is eight tests, so one tail at 0.033 is what a null distribution produces
about a third of the time; and influenza B HA carries 44 annotated positions in
584, drawn from a homologue set this benchmark separately flags as 6.9-fold
redundant, so the four peptides it contributes are the weakest row in the table
rather than the strongest finding. It is reported because it is the one result
that would have been suppressed by a round number.

Everywhere else the test cannot resolve the effect. With 4 to 18 peptides per
antigen it cannot resolve a 30 %
shift, and that is the honest summary: the shortlist is not demonstrably
protected, and it is not demonstrably worse than chance either. What is clear
is the absence of the effect the design intends. A 0.30 weight on conservation
does not pull a candidate off an antigenic loop, because the exposure and
propensity terms are pulling towards the same loops that escape mapping
studied.

### A hard floor is not the fix

Raising the floor moves the pooled ratio to 0.69 at 0.98, which is the right
direction, and the per-antigen sweep shows why it cannot be made the default:

| floor | spike epitopes | spike ratio vs matched | HA epitopes | OC43 epitopes | OC43 ratio vs matched |
|---|---|---|---|---|---|
| none | 12 | 0.87 | 6 | 18 | 1.49 |
| 0.90 | 11 | 0.78 | **0** | 17 | 1.63 |
| 0.95 | 10 | 0.89 | 0 | 15 | 1.37 |
| 0.97 | 9 | 0.94 | 0 | 14 | 1.57 |
| 0.98 | 6 | 0.61 | 0 | 11 | 0.00 |
| 0.99 | 5 | 0.95 | 0 | 9 | 0.00 |
| 0.995 | 4 | 0.71 | 0 | 8 | 0.00 |

Influenza A haemagglutinin empties at any floor from 0.90 up: every candidate
region on it falls below 90 % mean conservation in a homologue set that spans
subtypes, which is a fact about the antigen and not a defect in the filter. For
OC43 spike the floor does reach zero annotated residues at 0.98 while keeping
11 of 18 candidates, but with 43 annotated positions in 1353 the expected count
in the 105 residues those candidates span is between three and five, so
observing none is unremarkable. The spike
column is not monotone, which is what a weak signal looks like at this sample
size.

The deeper reason a floor cannot do this work is that escape substitutions are
rare variants. A few hundred homologues cannot resolve a position that is
conserved in 99 % of circulating sequences and escapes in the 1 % under
antibody pressure, so no threshold on that alignment distinguishes them. The
floor is shipped as `--min-conservation`, because a wide-strain-coverage
requirement is a legitimate design constraint and the number that is right
depends on how wide, but it is off by default and it is not presented as escape
protection.

### What is shipped instead

Where a direct measurement exists, it replaces the proxy. `--avoid-escape`
drops candidates more than a sixth of whose residues carry an escape
annotation, read from the same IEDB records. The threshold is a calibration,
not a validation — the filter is defined on those records, so its effect on
their density is arithmetic, and the escape benchmark is therefore always
reported for the unfiltered shortlist. What the sweep settles is the practical
trade:

| max annotated fraction | spike kept | density vs matched | HA kept | density vs matched | OC43 kept | density vs matched |
|---|---|---|---|---|---|---|
| 0 | **0** of 12 | — | 1 of 6 | 0.00 | 15 of 18 | 0.00 |
| 1/12 | 1 | 0.15 | 1 | 0.00 | 16 | 0.14 |
| **1/6** | 4 | 0.20 | 2 | 0.08 | 16 | 0.14 |
| 1/4 | 6 | 0.28 | 2 | 0.08 | 16 | 0.14 |
| 1/3 | 7 | 0.33 | 2 | 0.08 | 17 | 0.52 |
| 1 (off) | 12 | 0.87 | 6 | 1.20 | 18 | 1.49 |

Demanding no annotated residue at all empties the spike shortlist, because 445
of its 1273 positions carry one. One in six keeps 4 of 12 spike, 2 of 6 HA and
16 of 18 OC43 candidates, and brings the annotated density of what survives to
between a twelfth and a fifth of the accessibility-matched density on all three.
On SARS-CoV-2 spike the three survivors of both filters at `--min-conservation
0.95 --avoid-escape` are at 1136, 570 and 36 — outside the receptor-binding
domain, which is where the mapped escape is.

Two things are stated in every report that uses the filter. It cannot be
validated on the records that define it; and an antigen with no records is an
unstudied antigen, not a safe one, so the filter reports itself as inapplicable
rather than passed.

### What this label set cannot say

Escape mapping is done where people look. For spike that is the
receptor-binding and N-terminal domains, so positives cluster along the
sequence and only the stratified figure should be read. A position with no
annotation has usually not been tested, which is why there is no third class
here: unlike a footprint set, an escape map cannot report that a position was
tested and found irrelevant, and the negatives are simply the untested
remainder. Records reported negative — a variant that abolished binding — are a
different statement from the positives pooled here and are too few to carry a
class of their own (178 of 671 for spike, 45 of 545 for HA).

Settling the question would need held-out data of a kind these queries cannot
reach: deep mutational scanning of a full antigen against a panel of sera, with
an escape fraction per position rather than a binary annotation. That data
exists for the SARS-CoV-2 receptor-binding domain — Greaney et al. (2021a,
2021b) map every amino-acid substitution against monoclonal antibodies and
against convalescent plasma — but it is published as per-mutation escape
fractions in supplementary tables, not through an IEDB query, and the RBD is
one domain of one antigen. Against a quantitative escape fraction, conservation
could be calibrated rather than merely signed, and the weight could be set by
the data instead of left where the ablation scan found it indifferent.

## The same circularity, measured on a benchmark built by other people

The footprint measurement above holds the antigens, the residues and the labels
fixed and changes only the coordinates the features are read from. Doing that
takes the incremental AUC of the displacement parameter over accessibility from
+0.0997 to +0.0031, a thirty-two-fold fall. A reader may grant the arithmetic
and still object that it is a fact about antibodies, or about this label set, or
about the free references this pipeline went looking for. The objection is
reasonable, and the way to answer it is to run the same comparison on a
benchmark somebody else built, for a different purpose, where the unbound
structure of each partner was curated rather than searched for.

Protein-Protein Docking Benchmark 5.5 is that benchmark. Guest et al. (2021)
extend the set of Vreven et al. (2015) to 257 cases, each one a solved complex
paired with separately solved unbound structures of both partners, classified
by the benchmark's own three-way split on interface RMSD. The design of this
measurement was written down and committed before any of its numbers existed,
in `db5_design.md`, and nothing below departs from it. Labels are a heavy atom
within 4.5 Å of the other partner in the bound complex — the same definition the
footprint set uses, chosen because it reads no solvent accessibility and
therefore does not move when the coordinates do. The main arm is the 190
non-antibody cases; the 67 antibody cases are reported beside it so that the two
studies can be compared on one benchmark.

### What the distributed archive contains

The archive holds 1,084 coordinate files for 271 cases, of which the published
5.5 table lists 257. Only the 257 listed cases are used. Of the 472 reference
entries behind them, 430 are X-ray and 42 are NMR structures; 55 were released
before 1996. Every count in this section comes from
`../analysis/db5/archive.py` and can be regenerated from the archive.

Chain identifiers are not shared between a case's two files. `1AHW_r_b` names
its chains A and B where `1AHW_r_u` names them L and H, `1EXB_l_b` uses E, G, F,
H against A, B, C, D, and fifty-one files have no chain identifier at all. Bound
and unbound chains are therefore matched by sequence, on the number of
identically aligned residues rather than on the fraction of the shorter
sequence: in `3H11_BC:A` the caspase-8 component has chains of 229 and 4
modelled residues against reference chains of 241 and 1, and ranking by fraction
gives the single residue a perfect score and lets it claim the long chain's
partner.

**Why `bfactor_z` is measured on 177 cases and the other ten on 180.** A
within-chain z score of the temperature factor needs the factors within a
chain to differ. Of the 1,429 chains in the archive, 47 hold a single value
throughout the CA temperature-factor column, 37 of them 0.00, and 40 of the 47
are in unbound files; the 42 NMR entries among the 472 references carry no
crystallographic displacement parameter at all. On such a chain a within-chain
normalisation of the kind the published B-factor features use returns a
constant zero or divides by zero, so the quantity is undefined rather than
small, and nothing in the file announces it. The three cases those chains fall
in are dropped from that one comparison and kept in every other, which is the
whole of the difference between the two denominators. The choice is to drop
them rather than to substitute a zero, because a zero is a value the feature
did not measure.

### A check on the labels before anything is concluded from them

The benchmark publishes a buried-surface area for every case, computed by its
authors from the bound complex by a method of their own. The contact count
derived here is a different quantity and ought to track it. Over all 257 cases
the rank correlation is **+0.964**, and the ratio is tight: a median of 2.41
contact residues per 100 Å² of buried area, with the fifth to ninety-fifth
percentile running from 2.09 to 2.72. The labels are reading the interfaces the
benchmark's authors measured.

Transfer of those labels to the unbound chain is by sequence alignment and
nothing else, and a bound residue the alignment does not place is recorded
rather than discarded. The loss is small — median 0.000 over the 514 sides, mean
0.016 — and the one large value is real: for `1E6J_HL:P` the curated reference
1A43 models 72 residues of a 210-residue HIV-1 capsid chain, because it is a
structure of the C-terminal dimerization domain alone.

### Changing only the coordinates removes the whole effect

One value per side, averaged over cases; `rsa + feature` fitted with the scored
case held out, so no gain can come from fitting the case it is read on;
intervals cluster-robust on the case, because the two sides of one case share a
bound complex and a label set. Main arm, the ten generated-assembly cases
excluded in advance, 180 cases.

| feature | bound | free | drop | 95% CI of drop | of gap | +/- | p Holm |
|---|---|---|---|---|---|---|---|
| `bfactor_z` | +0.0829 | -0.0005 | **+0.0833** | +0.0695, +0.0972 | +167% | 143/34 | 4.61e-16 |
| `ellipsoid_pi` | -0.0006 | -0.0032 | +0.0026 | +0.0012, +0.0040 | +5.2% | 113/67 | 7.51e-03 |
| `cx` | -0.0003 | -0.0007 | +0.0004 | -0.0003, +0.0010 | +0.7% | 101/79 | 0.94 |
| `emini` | -0.0005 | -0.0009 | +0.0004 | -0.0005, +0.0012 | +0.7% | 96/84 | 1.00 |
| `kolaskar_tongaonkar` | -0.0029 | -0.0030 | +0.0001 | -0.0006, +0.0008 | +0.2% | 91/89 | 1.00 |
| `hse_down` | -0.0003 | -0.0002 | -0.0001 | -0.0005, +0.0003 | -0.2% | 92/88 | 1.00 |
| `parker` | -0.0016 | -0.0015 | -0.0001 | -0.0010, +0.0008 | -0.2% | 85/95 | 1.00 |
| `flexibility` | +0.0000 | +0.0009 | -0.0009 | -0.0024, +0.0006 | -1.7% | 85/95 | 1.00 |
| `chou_fasman_turn` | -0.0018 | -0.0008 | -0.0010 | -0.0021, +0.0001 | -2.0% | 80/100 | 1.00 |
| `hse_up` | -0.0110 | -0.0093 | -0.0017 | -0.0035, +0.0002 | -3.3% | 81/99 | 1.00 |
| `hse_discotope2` | -0.0113 | -0.0093 | -0.0020 | -0.0036, -0.0003 | -3.9% | 72/108 | 0.08 |

"Of gap" is the drop as a percentage of 0.05 of AUC, the measured distance
between the best-discriminating algorithm and the next best in Rahman et al.
(2016): "AUC = 0.75 for IUPred-L", "highly significantly better than Bepipred
(AUC = 0.70), the next-best algorithm". That scale is theirs and published; no
threshold of ours is used.

**Correction.** That scale is withdrawn, its source unverified: the sentence
the two values are quoted from could not be checked at its source from this
environment. The column stays, because each entry is a committed drop divided
by that number and the division is what was published, and the drops, the
intervals and the tests are untouched; what the column no longer carries is a
meaning outside this work. `../analysis/corrections.txt` holds the withdrawal
and the internal scale read in its place.

**Not for a table outside this repository.** The column stays where it was
published, and it does not go into a table of the manuscript. Every entry in
it is a committed drop divided by the withdrawn standard, so the column cannot
be read without the meaning that was withdrawn, and what it was for — saying
how large a drop is on a scale someone else had set — is exactly what the
withdrawal takes away. The quantities it is formed from are in the columns
beside it: the drop, its interval and its test are what a table outside this
repository carries instead, read against the internal scale in
`../analysis/corrections.txt`.

The denominators are not the same for every row, and the difference is the
constant-B chains above. `bfactor_z` is measured on 177 of the 180 cases, 328
of the 359 sides and 80,671 residues; the eight features that need neither a
temperature factor nor a half-sphere count are measured on all 180 cases, 359
sides and 83,978 residues; `hse_up`, `hse_down` and `hse_discotope2` on the
same 180 cases and 359 sides but 83,968 residues, ten of the residues having no
defined half-sphere count in one reading or the other. Every table below carries
its own case, side and residue counts in `db5_tables.txt` for the same
reason.

The displacement parameter is worth +0.083 of AUC over accessibility when it is
read from the bound complex and **nothing at all** — -0.0005, an interval that
would be indistinguishable from zero if it were wider than it is — when it is
read from a separately solved structure of the same protein, on the same
residues, against the same labels. The drop is more than three times the
distance that separated first from second place in the literature these
features come from. Every other feature moves by at most 0.0026, and the
features that move most, `hse_discotope2` and `hse_up`, move the other way:
they do very slightly better on the unbound coordinates. The eleven-feature
control is what makes the result readable. If swapping coordinates degraded
everything, the finding would be about coordinate quality; it degrades one
feature and leaves ten where they were.

On the rigid-body class alone, the 112 cases the benchmark itself classes as
moving least between bound and unbound, the same measurement gives +0.0928 from
the bound coordinates, -0.0006 from the free ones and a drop of **+0.0934**
(+0.0763, +0.1105), 96 cases down against 16 up, Holm-adjusted p 4.82e-14, on
210 sides and 46,251 residues. These are the cases where the two structures are
most nearly the same protein in the same shape, and the feature's whole
apparent contribution is still gone when the coordinates are the free ones.
This is a statement about that one class; what the three classes do relative to
one another is a separate question, taken up below.

Reading the unbound side as the benchmark distributes it, assembly and all, and
the bound side as the whole component rather than one chain at a time, gives
+0.0837 (+0.0700, +0.0974) for `bfactor_z` against +0.0833 for the isolated
chain. The coordinate convention is worth 0.0004 of AUC. That is the cost of a
choice usually left unstated, and here it is immaterial.

### The sign says what the mechanism is

The increments above are information, not agreement: a fitted combination may
give a feature a negative weight. The raw figures say which direction the
information runs, and they are reported in the direction each source paper
claimed — a feature that scores below 0.5 is reported below 0.5 and not
reversed.

| feature | AUC bound | AUC free | within-decile bound | within-decile free | rho given RSA bound | rho given RSA free |
|---|---|---|---|---|---|---|
| `bfactor_z` | 0.377 | 0.565 | 0.289 | 0.488 | -0.249 | -0.016 |
| `cx` | 0.637 | 0.636 | 0.501 | 0.518 | -0.010 | +0.006 |
| `hse_discotope2` | 0.628 | 0.625 | 0.500 | 0.510 | -0.012 | -0.002 |
| `ellipsoid_pi` | 0.593 | 0.597 | 0.472 | 0.490 | -0.051 | -0.030 |
| `emini` | 0.506 | 0.504 | 0.466 | 0.468 | -0.039 | -0.038 |
| `parker` | 0.505 | 0.504 | 0.464 | 0.467 | -0.042 | -0.040 |

Read from the bound complex, interface residues have *lower* within-chain
temperature factors than the rest: AUC 0.377 in the declared direction, 0.289
within deciles of accessibility, partial rank correlation -0.249. Read from the
unbound structure of the same protein, all three collapse towards chance —
0.565, 0.488, -0.016. The direction the source papers claimed, that mobile
residues are the antigenic ones, is the opposite of what a bound structure
shows, and what a bound structure shows is a consequence of binding: contacts
order the interface, and the refinement records that order. The figures are the
same ones the footprint set gives, where bound `bfactor_z` has AUC 0.382,
within-decile 0.293 and partial rho -0.224 — two label sets, two benchmarks, one
artefact.

**Which absolute AUC this is, and which one goes beside a drop.** Two
committed figures exist for the same quantity, and they are the same
estimator on different denominators. Both are the case-weighted mean of the
per-side AUC column of `../analysis/db5/db5_secondary.tsv.gz`: the mean of
the case means, each side weighted by the reciprocal of its case's side
count. The table above averages each reading over all the cases that reading
has, which for `bfactor_z` is 178 cases and 355 sides read bound against 179
cases and 332 sides read free, and the count this document prints beside such
a table is the bound one. `../analysis/db5/irmsd_confound.txt` averages both
readings over the 177 cases that carry an increment in both, and prints
0.3773 bound against 0.5655 free on that one denominator. **The paired figure
is the one to carry wherever an absolute AUC is set beside the drop**, because
the drop, its interval and its sign test are all the paired 177-case
quantities, and two figures whose denominators differ by one case and by two
cannot be subtracted. The table above stays what the design declares it,
a secondary statistic read on its own. For the ten control features the two
paths have identical denominators, 180 cases and 359 sides in both readings,
and the choice makes no difference to them.

**What neither absolute figure is.** For `bfactor_z` neither is side-matched:
inside the paired 177 cases the bound reading has 353 sides and the free one
328, the 25 that are bound-only being the sides whose free entry gives no
within-chain z score. Nor is either on the residue mask the gain beside it
uses, which keeps the residues finite in both readings so that the two gains
are on one set. So an absolute AUC here says where a reading stands and the
drop is not to be re-derived from the pair; the drop is measured directly, on
the shared mask, and is the quantity the intervals and the tests are of.

### It does not grow with how much the structure changes

Interface RMSD is the benchmark's own measure of how much each partner moves on
binding. If the bound-against-free difference were caused by binding, it should
grow with it.

| feature | rigid-body (112) | medium (35-37) | difficult (30-31) |
|---|---|---|---|
| `bfactor_z` | +0.0934 (+0.076, +0.110) | +0.0628 (+0.033, +0.093) | +0.0698 (+0.033, +0.107) |
| `ellipsoid_pi` | +0.0025 (+0.001, +0.004) | +0.0009 (-0.001, +0.003) | +0.0049 (+0.002, +0.008) |
| `hse_discotope2` | -0.0020 (-0.004, +0.000) | -0.0042 (-0.008, -0.001) | +0.0008 (-0.003, +0.005) |

It does not grow. The rigid-body class, where the two structures are most alike,
shows the largest drop, and the two harder classes are indistinguishable from
each other. Excluding the hetero sides leaves it where it was: +0.0933, +0.0639,
+0.0604. No property is inferred from the absence of a trend; the plain reading
is that the effect does not need a large conformational change, which is
consistent with a refinement signature rather than with a rearrangement, but
this measurement was not designed to separate those and does not.

### By the state of the reference, and in the antibody arm

The cross-table of all 514 sides, already committed as
`../analysis/db5/crosstab.txt`, places each unbound reference by what it is
bound to in its own entry: 311 of the 380 main-arm sides are apo, 54 are in a
homo-oligomer of the same sequence, 14 are bound to a protein of another
sequence, and one reference PDBe no longer serves. For `bfactor_z`:

| stratum | drop | 95% CI | cases | sides | residues |
|---|---|---|---|---|---|
| apo | +0.0817 | +0.0659, +0.0976 | 170 | 263 | 65,960 |
| homo-oligomer | +0.0855 | +0.0525, +0.1186 | 50 | 53 | 11,371 |
| hetero, listed not pooled | +0.0557 | +0.0002, +0.1112 | 12 | 12 | 3,340 |
| antibody arm | +0.1110 | +0.0860, +0.1360 | 61 | 116 | 35,099 |

The apo and homo-oligomer strata agree here, where in the footprint set they
differed: there the same drop was +0.1212 on apo references and +0.0554 on
homo-oligomeric ones. The hetero sides, whose reference is itself
bound to another protein and so is only partly free, give the smallest drop of
the three, which is the direction that reading predicts, on twelve cases and
with an interval that touches zero. They are listed case by case in
`db5_tables.txt` rather than made into a stratum: fourteen main-arm sides cannot
support one, and the hetero fraction rises with difficulty (1.7% of rigid-body
sides against 9.4% of difficult ones) in a way that is confounded with
difficulty by construction. That rise is a limitation of the benchmark, not a
trend of its own.

The antibody arm gives +0.1110 (+0.0860, +0.1360) over 61 cases. The footprint
set gives +0.0966 for the same quantity — +0.0997 bound against +0.0031 free —
over its 389 comparable antigen chains, with a label definition and a set of
free references built independently of this benchmark. Two sets assembled by
different people for different purposes return the same figure to within the
width of either interval.

### The three sensitivity analyses, specified in advance

**The ten main-arm cases whose unbound coordinates the benchmark built itself**
— its table marks them with notes such as "Receptor Dimer Created" — give
+0.0336 (-0.0381, +0.1053) for `bfactor_z`. Ten cases cannot settle anything and
the interval says so. They were excluded from the main analysis because their
unbound coordinates are partly a model, so a difference there cannot be
attributed to the change of binding state.

**Hetero sides excluded.** The dose-response survives unchanged, as above.

**The decile of cases losing most in label transfer excluded** — 18 cases, any
case losing more than 4.4% of its bound residues — leaves +0.0846 (+0.0704,
+0.0989) on 159 cases.

### Two entries the benchmark still distributes

`1ERK` and `4ZAI` return 404 from PDBe. Both are obsolete and both have a
successor: PDBe gives 5UMO for 1ERK since 1997-05-15 and 7JNY for 4ZAI since
2015-07-15. Neither successor is the data the benchmark distributed, and the
test that establishes it is the displacement parameter itself. The benchmark's
unbound files were rigid-body superimposed onto the bound complex, which moves
coordinates and leaves temperature factors untouched, so equal factors residue
for residue mean the same refinement and unequal ones mean a different
experiment. Against `4IZ7_r_u.pdb`, 5UMO shares 347 of 357 residue numbers with
the same residue type at every one of them and agrees on **no** CA temperature
factor at all, median absolute difference 12.64, maximum 55.59. Against
`5CBA_l_u.pdb`, 7JNY has the identical sequence and numbering over all 80
residues and agrees on 1 of 80, median difference 2.66. Substituting either
would mean comparing a bound structure against a reference the benchmark never
used, and for `bfactor_z` in particular it would substitute the quantity being
measured. Both sides are excluded and named.

The same test run over all 472 reference entries
(`../analysis/db5/obsolete.txt`) is a footnote to those two exclusions rather
than a result of its own: 470 of the entries are released and 2 are obsolete,
and **neither** of the two successors is the same refinement, so the repair
that suggests itself, substituting the entry PDBe serves now, works for 0 of
the 2. One detail of it is worth recording as a property of the benchmark: 1ERK
was withdrawn from the PDB in 1997, and a benchmark published in 2015 and
revised in 2021 distributes its coordinates still.

### What this adds, and what it does not

It answers the objection it was built to answer. The claim that a structural
feature read from a bound complex measures the consequence of binding rather
than its cause is not a fact about antibodies, about one label set, or about
references this pipeline chose. On 180 cases of a benchmark assembled by other
people, with references curated by them, the displacement parameter loses all
of its apparent skill when the coordinates are the ones a prospective user
would actually have.

It does not show that the other ten features are useless, or that they are
sound. On this benchmark none of them adds anything over accessibility in
either reading: the largest bound increment among them is +0.0000 for
`flexibility` and the rest are negative. That is a statement about these
features as single-residue quantities on protein-protein interfaces, measured
out of sample, and it is reported as it came out. Nor does it separate a
refinement signature from a genuine rigidification: both would produce exactly
this pattern, and distinguishing them would need the same complex refined twice
under different protocols, which no benchmark provides.

## Limits that remain

The units of evaluation are biased in ways no weighting here removes. Peptide assays
detect linear epitopes, so a method that finds conformational epitopes is
penalised for doing so. A negative peptide outcome may reflect the assay rather
than the antigen: wrong length, wrong context, a host that does not make that
response. Published negatives are far scarcer than positives. Solved complexes
are selected for antibodies that bound at all.

The patch unit inherits every bias of the footprint record and adds one of its
own: its geometry was taken from that record, so it cannot be used to argue
that the geometry is right. It can only show that patches land where footprints
land and that the score ranks them in the direction the design intends — which
is what the positive control and the component split are for. A patch is a
hypothesis about which surface residues are presented together; whether an
antibody can be raised against them, and whether it neutralises, these data
cannot say.

Exposure transfer is calibrated on 18 pairs, which is enough to show that
agreement is flat in identity and nowhere near enough to characterise the tails.
Nothing below 0.35 identity was measured at all; one pair sits between 0.35 and
0.40. The claim the measurement supports is narrow — that between roughly a
third and full identity, which relative is used matters far less than which
conformational state and which assembly its entry holds — and it should not be
read as licence to transfer from anything.

Two choices in the transfer are defaults, not findings. The antigen's own
coordinates always win, even when a relative's entry covers far more of the
protein: a 60-residue entry of the antigen is preferred to a 450-residue entry
of a 91 %-identical relative, and all the pipeline does is warn when the
structure it chose covers less than a quarter of the reference. Preferring
coverage over provenance would often give a better track and would also mean
reporting a relative's surface while the antigen's own is on file, so the
ordering is left as it is and `--pdb` is the way to override it. Second, a
template's entry must model at least 50 UniProt residues, which is an absolute
floor and therefore strict for a short protein: influenza M2 is 97 residues and
its relatives' entries, all NMR structures of the transmembrane helix at 23-43
residues, are refused. They would in any case have covered the channel and not
the M2e ectodomain that is the vaccine target, so M2 is left without a
structure rather than given one that models the wrong end of it.

The escape unit rests on four antigens and on a label set with no negative
class. Two of the four contribute fewer than fifty annotated positions, so
their epitope-level tests are decorative; the residue-level result is carried by
spike and influenza A haemagglutinin, which agree in sign and both give a
stratified figure within 0.05 of chance. Nothing in it is significant at the
epitope level, and the one clear statement — that the default shortlist is not
depleted in escape-annotated positions — is a null result about the tool, not a
measurement of escape risk. Three biases run through it: annotations exist where
people looked, an unannotated position is almost always an untested one, and the
records pooled here are the positives, so a variant that abolished binding is
counted the same way as one that merely altered it.

Three properties of the distributed benchmark archive remain, and each is
smaller than it first looked. Reading all 1,084 coordinate files twice, once as
distributed and once with columns 73 to 80 blanked, and comparing the element
assigned to each of the 2,301,348 atoms the two readings share, the pre-1996
footnote field resolves to an element and contradicts the atom name in two
files only, costing 16 atoms of 3 standard residues, so the hazard is real and
the loader's blanking of those columns absorbs it. The archive distributes
files for 271 cases where the published 5.5 table lists 257, the difference
being the fourteen cases of the withdrawn `AB` category whose files are still
served, so a case set assembled by reading the directory is 5% larger than the
one the documentation describes. Two of the 472 reference entries, 1ERK and
4ZAI, are obsolete, and the temperature-factor test above shows that neither
successor is the refinement the benchmark used, so both sides are excluded and
named rather than repaired. None of the three changes a number reported here,
and they are recorded because each would change one silently in a pipeline
that did not check: every count comes from `../analysis/db5/archive.py` and can
be regenerated from the archive.

The contact benchmark now rests on **one** antigen. SARS-CoV-2 spike supports it
well; after the provenance filter, no other catalogued antigen does — influenza
A HA has 13 usable footprints, influenza B HA 54 raw records, influenza A NP 11,
SARS-CoV-2 N 4. A conclusion from one antigen is a conclusion from one antigen,
which is stated rather than smoothed over, and the stratum-width scan is given
in full so that its stability can be judged rather than taken on trust.

## References

Blythe, M.J. & Flower, D.R. (2005) Benchmarking B cell epitope prediction:
underperformance of existing methods. *Protein Sci.* **14**, 246-248.

Satława, T., Tarkowski, M., Wróbel, S. et al. (2024) LAP: Liability Antibody
Profiler by sequence & structural mapping of natural and therapeutic
antibodies. *PLoS Comput. Biol.* **20**, e1011881.
doi:10.1371/journal.pcbi.1011881 (motif table and severity tiers.)

Codex Alimentarius Commission (2003) *Guideline for the Conduct of Food Safety
Assessment of Foods Derived from Recombinant-DNA Plants.* CAC/GL 45-2003.

FAO/WHO (2001) *Evaluation of Allergenicity of Genetically Modified Foods.*
Report of a Joint FAO/WHO Expert Consultation, Rome.

Goodman, R.E., Vieths, S., Sampson, H.A. et al. (2008) Allergenicity
assessment of genetically modified crops - what makes sense? *Nat. Biotechnol.*
**26**, 73-81.

Greaney, A.J., Starr, T.N., Gilchuk, P. et al. (2021a) Complete mapping of
mutations to the SARS-CoV-2 spike receptor-binding domain that escape antibody
recognition. *Cell Host Microbe* **29**, 44-57.e9.

Greaney, A.J., Starr, T.N., Barnes, C.O. et al. (2021b) Mapping mutations to the
SARS-CoV-2 RBD that escape binding by different classes of antibodies. *Nat.
Commun.* **12**, 4196.

Guest, J.D., Vreven, T., Zhou, J. et al. (2021) An expanded benchmark for
antibody-antigen docking and affinity prediction reveals insights into
antibody recognition determinants. *Structure* **29**, 606-621.e5.
doi:10.1016/j.str.2021.01.005

Hanley, J.A. & McNeil, B.J. (1982) The meaning and use of the area under a
receiver operating characteristic (ROC) curve. *Radiology* **143**, 29-36.

Rahman, Kh.S., Chowdhury, E.U., Sachse, K. & Kaltenboeck, B. (2016) Inadequate
reference datasets biased toward short non-epitopes confound B-cell epitope
prediction. *J. Biol. Chem.* **291**, 14585-14599. doi:10.1074/jbc.M116.729020

Rost, B. & Sander, C. (1994) Conservation and prediction of solvent
accessibility in protein families. *Proteins* **20**, 216-226.

Saito, T. & Rehmsmeier, M. (2015) The precision-recall plot is more informative
than the ROC plot when evaluating binary classifiers on imbalanced datasets.
*PLoS ONE* **10**, e0118432.

Stern, L.J., Brown, J.H., Jardetzky, T.S. et al. (1994) Crystal structure of
the human class II MHC protein HLA-DR1 complexed with an influenza virus
peptide. *Nature* **368**, 215-221.

Vita, R., Mahajan, S., Overton, J.A. et al. (2019) The Immune Epitope Database
(IEDB): 2018 update. *Nucleic Acids Res.* **47**, D339-D343.

Vreven, T., Moal, I.H., Vangone, A. et al. (2015) Updates to the integrated
protein-protein interaction benchmarks: docking benchmark version 5 and
affinity benchmark version 2. *J. Mol. Biol.* **427**, 3031-3041.
doi:10.1016/j.jmb.2015.07.016

Watanabe, Y., Allen, J.D., Wrapp, D., McLellan, J.S. & Crispin, M. (2020)
Site-specific glycan analysis of the SARS-CoV-2 spike. *Science* **369**,
330-333.
