# Methods

Kwangkook Lee

A description of the EpiSieve pipeline. Parameter values below
are the defaults; the `methods.txt` written alongside every run records the
values actually used, together with the alignment method and topology source
resolved at runtime.

## Sequence acquisition

Each target antigen is anchored to a RefSeq reference protein taken from the
corresponding RefSeq reference genome (for example `YP_009724390.1` for the
SARS-CoV-2 spike glycoprotein, from `NC_045512.2`). The reference defines the
residue numbering used throughout the analysis and in all reported coordinates.

Homologous sequences of the same protein are retrieved from the NCBI protein
database through the Entrez E-utilities, using an organism-restricted query
built from curated protein-name synonyms. The length window — within ±25 % of
the reference, which removes partial and fragmentary entries without excluding
genuine indel variation — is imposed in the query itself (`SLEN` for Entrez,
`length` for UniProtKB) as well as on the records that come back. Imposing it
only afterwards lets the record quota fill with fragments: a search for human
metapneumovirus fusion protein returns records whose median length is 175 of
the reference's 539, because partial F sequences are what genotyping studies
submit, so 400 fetched records yielded 2 inside the window and one unique
sequence. With the window in the query, 120 of 120 sampled records were inside
it and that antigen's set holds 119 sequences. Records are then collapsed to
unique sequences. The reference is guaranteed to be a member of the resulting set
under its own accession. Guaranteeing only that its sequence is present is not
sufficient: a harvest frequently returns the same molecule a second time under
a different accession, no record then carries the reference accession, and the
alignment would take its frame from whichever record came first, so every
reported coordinate would refer to that record while naming the reference.
Where the reference sequence is already present it is the duplicate that gives
way, which leaves the depth of the set unchanged. Requesting an alignment whose
reference is not among its records is an error rather than an occasion to
substitute one. Residue codes are upper-cased as each record is parsed: lower
case in a FASTA marks a soft-masked or unalignable region and names the same
residue, but every table used here is keyed on the upper-case code, so a
lower-case stretch would be read as unknown codes, returned at the scale mean
by every propensity scale and counted as a gap by the conservation statistics.
UniProtKB may be used as an alternative source.

## Alignment

Sequence sets are aligned with MAFFT (`--auto`) where a local installation is
available, otherwise with MUSCLE or Clustal Omega, otherwise through the MAFFT
service of the EMBL-EBI Job Dispatcher.

Where no aligner is reachable, a reference-anchored fallback is used: each
homologue is aligned pairwise to the reference by global alignment with affine
gap penalties (Gotoh algorithm, BLOSUM62, gap open −11, gap extend −1) and
projected onto the reference coordinates, with insertions relative to the
reference discarded and deletions recorded as gaps. The dynamic programme is
evaluated one row at a time; the match and "gap in the homologue" states depend
only on the preceding row, while the "gap in the reference" state is obtained in
closed form as a cumulative maximum, which makes the recurrence fully
vectorisable. The method used is recorded for every antigen.

## Conservation

For each residue *i* of the reference, the aligned column is reduced to the
observations among the 20 standard amino acids. Shannon entropy is

  H(i) = −Σ p(a,i) log₂ p(a,i)

over the residue types observed at *i*. Conservation is reported as

  C(i) = 1 − H(i) / log₂(min(20, n_obs(i)))

Normalising by the number of observations rather than by log₂(20) prevents a
shallow homologue set from appearing artificially conserved. Consensus residue,
consensus frequency, identity to the reference, gap fraction and the Wu–Kabat
variability coefficient are reported alongside. Runs with fewer than five
sequences for an antigen are flagged in the output.

### Sequence weighting

Counting aligned records equally treats a sequence database as a sample of
circulating diversity, which it is not: outbreak clusters, repeated submissions
of one strain and surveillance concentrated on a few lineages all inflate the
apparent conservation of whatever those records carry. Each sequence is
therefore given a position-based weight (Henikoff & Henikoff 1994): at a column
with *r* distinct residue types, a sequence carrying a type seen *n* times
receives 1/(rn), summed over columns and scaled to a mean of one. Frequencies
p(a,i) are weighted accordingly, and the normalising depth becomes the Kish
(1965) effective sample size

  N_eff = (Σ w_k)² / Σ w_k²

so that thirty records containing three distinct lineages are not reported with
the confidence of thirty. The correction is material where the database is
redundant and negligible where it is not: for influenza A haemagglutinin the
raw depth of 130 falls to an effective 67 (1.94×) and mean conservation by
0.051, while for SARS-CoV-2 spike 283 records give an effective 274 (1.03×) and
no appreciable change. Both figures are reported in every run.

Gap fraction is deliberately left as an unweighted count of records. It states
how complete the data are at a position, not how diverse they are, and weighting
it would conflate the two.

### Temporal stratification

Conservation averaged over all time hides antigenic drift: a site can be
invariant within every season and still have changed between them. Collection
dates are read from the GenBank source feature, bounded to 1918 or later so that
a stray number is rejected rather than placed in a cohort, and sequences are
split at five years before the newest date present rather than at a fixed
calendar year. Both cohorts must reach five members or no split is made.
Per-position drift is the historical conservation minus the recent, and enters
the composite as a penalty.

The split is only meaningful within one antigenic lineage. Where the retrieved
set spans subtypes the two cohorts differ by subtype as much as by date, so mean
pairwise identity below 0.80 raises a warning: influenza A haemagglutinin
reaches 0.666 and is flagged, RSV F reaches 0.967 and is not.

## Membrane topology

Most antigens screened here are membrane glycoproteins, and sequence-based
propensity methods will otherwise nominate peptides that are never displayed on
the virion surface. Topology is therefore taken from curated UniProtKB feature
annotations (`Signal`, `Transmembrane`, and `Topological domain`
Extracellular / Cytoplasmic), which supply the orientation directly, so type-I
anchors (influenza HA, SARS-CoV-2 S, RSV F) and type-II anchors (influenza NA,
RSV G) are both handled without an orientation assumption. The feature
coordinates mean something only against the entry's own sequence, so the entry
is aligned to the reference and its features are transferred through that
alignment; an entry below 95 % identity is rejected as describing a different
strain or subtype. Length equality is not required and would reject correct
entries — the A/Puerto Rico/8/1934 haemagglutinin P03452 is 565 residues
against a 566-residue reference while being 98.6 % identical — and is not
sufficient either, since influenza H1 and H3 haemagglutinins are both 565–566
residues and share about 44 % of their sequence.

The entry is fetched from UniProtKB or, when that endpoint does not answer,
from the EBI Proteins API, which serves the same records under different key
names; both schemas are normalised to one vocabulary before any module reads
them. The entry is then cached on disk, so that a later outage cannot demote an
antigen whose annotation has already been read. This matters more than the
word "annotation" suggests: the accessible mask is not a label attached to the
result but the set of residues a candidate may be called on, and the set the
propensity percentile is calibrated over, so losing the curated table moves the
reported peptides rather than merely describing them less well. Section
"The surface mask had no second source" of `docs/BENCHMARK.md` measures by how
much.

Curated topology answers a question about the infected cell, which for an
enveloped virus's glycoprotein is also a question about the particle: the
cytoplasmic side of the membrane is the inside of the virion. For a
picornavirus structural polyprotein it is not. UniProt annotates the whole
rhinovirus A precursor as cytoplasmic, correctly, because the precursor is
cytosolic throughout replication, while the capsid proteins cleaved out of it
form the exterior of the particle; taken literally the annotation leaves the
2164-residue chain with one accessible residue and the antigen with no
candidates at all. An antigen may therefore carry an explicit surface span in
the catalogue, which is used as the ectodomain in place of the feature table.
One does: rhinovirus A polyprotein, residues 70–866 of `NP_042288.1`, being
VP2, VP3 and VP1, which build the icosahedral shell. VP4 (2–69) lines the inner
surface and the non-structural proteins (867–2164) never appear on a particle.
Positions stay in the reference's own frame; only the mask changes, and the run
says so in a warning.

Where no entry can be read, topology is estimated from Kyte–Doolittle
hydropathy averaged over a 19-residue window. A hydrophobic run of at least 10
residues above +1.9 is taken as a membrane anchor only if it begins within the
C-terminal 30 % of the chain; internal hydrophobic runs are labelled *buried*
rather than treated as anchors, which prevents an internal segment such as the
SARS-CoV-2 fusion peptide from causing the entire downstream sequence to be
mislabelled as cytoplasmic. Signal peptides are detected separately at an
11-residue window above +2.2 within the N-terminal 40 residues. These thresholds
were set by profiling the known anchors and signal peptides of the catalogue
antigens against soluble controls (SARS-CoV-2 N, influenza NP). The source of
the topology, curated or heuristic, is recorded per antigen.

Residues in a signal peptide, a membrane anchor, or a cytoplasmic domain are
treated as inaccessible. *Buried* residues remain eligible but are penalised
through the hydropathy term, since internal hydrophobic segments can be genuine
if subdominant antibody targets.

## Linear B-cell epitope propensity

Five per-residue propensity profiles are computed over the reference sequence
by centred sliding windows:

| Profile | Window | Reference |
|---|---|---|
| Parker hydrophilicity | 7 | Parker et al. (1986) |
| Emini surface accessibility | 6 | Emini et al. (1985) |
| Normalised flexibility | 9 | Vihinen et al. (1994) |
| Kolaskar–Tongaonkar antigenicity | 7 | Kolaskar & Tongaonkar (1990) |
| Chou–Fasman β-turn propensity | 7 | Chou & Fasman (1978) |

Emini surface probability for a window of length *n* is the product of the
per-residue surface fractional probabilities divided by 0.37ⁿ, where 0.37 is the
mean surface fractional probability; values above 1.0 indicate greater than
average exposure. Residues outside the 20 standard amino acids take the mean of
the respective scale, so that unknown positions neither raise nor lower a
window.

Each profile is standardised robustly, as (x − median) / (1.4826 × MAD); the
Emini profile is standardised on a log scale because it is multiplicative by
construction. The combined profile is the weighted mean of the standardised
profiles (Parker, Emini and Kolaskar–Tongaonkar at weight 1.0;
flexibility and Chou–Fasman at 0.5) and is re-standardised, because
averaging partially correlated profiles compresses their spread.

## Region calling

Candidate epitopes are contiguous runs of residues above a threshold on the
combined profile, by default the 75th percentile, requiring 8–25 residues and
merging runs separated by at most 2 residues. Runs longer than the maximum are
split at their weakest interior position.

Both the calling and the percentile calibration are restricted to
surface-accessible residues. Calibrating over the whole chain allows an
inaccessible region to out-compete the ectodomain: influenza M2 has a short,
modestly hydrophilic ectodomain and a long, strongly charged cytoplasmic tail,
and a whole-protein percentile conceals M2e entirely. Where the accessible
stretch is too short for the percentile and the minimum length to be
simultaneously satisfiable, the threshold is relaxed just far enough to admit
the minimum length. Where no propensity peak of sufficient length exists within
an accessible stretch, the stretch itself is reported as a candidate, labelled
`whole-ectodomain` so that it is not confused with a propensity call; this keeps
short, highly conserved ectodomains such as M2e visible for conservation-driven
selection.

## MHC binding prediction

Where requested, peptide–MHC binding is predicted through the IEDB Analysis
Resource (NetMHCpan-4.1 EL for class I, NetMHCIIpan-4.0 EL for class II), with
each allele submitted independently. Class I predictions use 9-mers across the
IEDB class I reference panel; class II predictions use 15-mers across the class
II reference panel. Peptides with a predicted percentile rank ≤ 1.0 (class I) or
≤ 5.0 (class II) are retained and reduced to a per-residue promiscuity track
giving, for each residue, the number of distinct alleles with a predicted binder
covering it. Class I and class II tracks are each scaled by their panel size
before being combined, so that the two classes contribute equally. When the
service is unreachable, the run records that T-cell evidence is unavailable and
proceeds on the remaining criteria; no values are imputed.

## Structural accessibility

Where a structure of the antigen exists, exposure is measured from coordinates
rather than inferred from sequence. Entries are listed through the PDBe API for
the antigen's UniProt accession and ranked by conformational state, chain
composition, UniProt coverage, number of target chains and resolution. The
updated mmCIF is used, because it carries the SIFTS residue-level cross
reference `_pdbx_sifts_xref_db`; every residue is mapped to its UniProt position
through that table, joined to `_atom_site` on the label asymmetric unit and
sequence identifiers. A single PDB-to-UniProt offset is not safe. For PDB 4JHW
the author numbering runs 1-461 against UniProt 26-513, lengths that are not
consistent with any one offset, and the naive mapping reported RSV F antigenic
site Ø at a relative solvent accessibility of 0.073 — buried, which is
impossible for a site the antibody D25 binds. With per-residue SIFTS mapping the
same site reports 0.446 against a structural mean of 0.209.

A structural track is read in the numbering of the UniProt accession the entry
is deposited under, and the reported coordinates are positions of the RefSeq
reference, so the two numberings have to be the same one. For twelve of the
thirty-seven catalogued antigens the UniProt entry annotates a different
isolate from the RefSeq reference; in eleven of those the two sequences are the
same length and differ only in residue identity, so the numbering coincides,
but influenza A haemagglutinin P03452 is 565 residues against a 566-residue
reference with the deletion at reference position 145, which displaces 421 of
566 positions — the whole HA1 head. The antigen's own entry is therefore
aligned to the reference globally and the SIFTS map composed with that
alignment, by the same mechanism that carries a relative's entry onto a
reference, and the report distinguishes the two cases: re-numbering an
antigen's own entry substitutes nothing. Where the entry is identical to the
reference, as it is for twenty-five antigens, no composition is applied.

Chains that SIFTS does not map to the antigen are removed before any
calculation, so a bound Fab, nanobody or receptor in the same entry contributes
neither surface burial nor occlusion: exposure is what an antibody meets on the
free glycoprotein. All copies of the antigen are kept, because burial at an
oligomer interface is real.

Which copies are present is therefore part of the selection, not an accident of
the crystal form. The transfer calibration found that oligomeric assembly and
conformational state dominate the error in a measured exposure track, so the
number of copies the antigen forms on the virion is read from the first clause
of its UniProt SUBUNIT annotation and entered in the catalogue — twenty of the
thirty-seven antigens state one definite homo-oligomer, and the rest state a
homomultimer, a range of stoichiometries or nothing, where no number is entered
rather than one guessed. Candidates are then ranked on conformational state
first, then on coverage to within 5 % of the best on offer, then on how close
the asymmetric unit comes to the stated assembly, then on resolution. Comparing
coverage in a band rather than residue by residue is what lets the assembly
criterion act at all: deposited entries of one glycoprotein usually model nearly
the same construct, and an exact comparison lets three residues of extra ordered
loop outvote the difference the calibration says matters. A genuinely smaller
entry still loses, because residues an entry does not model are residues nothing
measures.

On the present catalogue this changes no entry in the shipped configuration,
which is reported rather than passed over: the entries that already won on
coverage and chain count also hold the biological assembly. The one case where
the criterion fires is SARS-CoV-2 spike under `--conformation any`, where it
takes the three-chain 8CXQ over the six-chain 7JJJ; under the shipped prefusion
preference both resolve to 7DWY. The provenance line now states the assembly
either way — "3 target chain(s) of a stated 3" — and a run whose entry holds
fewer chains than the annotation states is warned, because interfaces buried in
the assembly then read as exposed.

Solvent accessible surface area is computed by the Shrake-Rupley algorithm and
divided by the residue's theoretical maximum (Tien et al. 2013) to give relative
solvent accessibility, with the Rost & Sander boundary of 0.25 separating buried
from exposed. Local shape is summarised by the CX protrusion index (Pintar,
Carugo & Pongor 2002) at a 10 Å radius with 20.1 Å³ per atom, which distinguishes
a residue on a protruding loop from one on a flat face at the same accessibility.
Both tracks are standardised within the structure by median and median absolute
deviation and combined as a weighted geometric mean, relative solvent
accessibility 0.65 and protrusion 0.35.

For the class I fusion glycoproteins the conformational state decides which
surface is measured, and geometry does not identify it: prefusion and postfusion
RSV F do not separate by elongation or radius of gyration. State is therefore
read from curated PDBe entry titles and descriptions by pattern, never guessed
from coordinates, and the preferred state is a parameter defaulting to
prefusion. The effect is the expected one: site Ø is accessible in the prefusion
structure and the fusion peptide in the postfusion one.

Positions the structure does not model are left eligible rather than excluded.
Absence of coordinates is not evidence of burial, and the regions concerned are
usually disordered loops — the S1/S2 furin site at 677-688, cytoplasmic tails —
that a crystal or map simply does not resolve. The fraction of each candidate
that is modelled is reported, and a region modelled below half falls back to the
propensity estimate, with the source recorded per epitope.

## N-glycan shielding

Sequons are found as Asn-X-Ser/Thr with X not proline (Marshall 1972), by
lookahead so that overlapping sequons are both reported, and weighted by an
occupancy prior that is higher for threonine than serine (Gavel & von Heijne
1990). Where strain data are available each sequon also carries the fraction of
strains in which it is intact, computed on reference-frame columns rather than
raw alignment rows. On SARS-CoV-2 spike this recovers all 22 N-glycosylation
sites reported by Watanabe et al. (2020).

Where the antigen's UniProtKB entry carries `CARBOHYD` features, the N-linked
ones are mapped into the reference frame through the same pairwise alignment
the structural tracks use, and a sequon that coincides with one is marked as
observed rather than predicted. The mark is reported and never scored. A site
is annotated because somebody looked, so treating annotation as evidence of
occupancy would weight the most-studied antigens against themselves and leave
the sequons of an unstudied one looking unoccupied; the occupancy prior stays
the sequence-derived one for every sequon alike. All 22 spike sequons are
annotated in P0DTC2, which is why the agreement with Watanabe et al. above is
a check on the sequon search and not a restatement of the entry; on influenza A
haemagglutinin 6 of 8 are, the two unannotated ones being sequons present in
the reference isolate but not in the isolate the entry describes.

With coordinates, shielding falls from full within 8 Å of the asparagine side
chain to zero at 18 Å, restricted to a cone of 120° half-angle about the local
outward surface normal. The direction matters: an isotropic sphere masked RSV F
site Ø at 0.55, because on a convex surface most neighbours within 18 Å lie
tangentially rather than under the glycan. The half-angle was set by scanning
75° to 180° against nine independently characterised antigenic sites and taking
the value that agreed with the largest number, with the one disagreement
recorded in the source. Contributions are taken as the maximum over sequons
rather than summed, since two glycans over one residue do not make it more than
covered. Without coordinates only the sequon triplet itself is marked; a linear
window would mask residues far away in space while missing those the fold brings
close.

Shielding is reported for every candidate but, by default, does not enter the
composite. Measured against antibody footprints from solved complexes it carries
no information about which exposed residues antibodies reach once position along
the chain is controlled, and applying it lowers agreement with contact on both
antigens tested. The measurement, and the reasons the label sets cannot resolve
the term, are in `docs/BENCHMARK.md`; `--glycan-penalty` restores it.

## Conformational epitope patches

The propensity scales act on a sliding window of sequence, so a site assembled
from parts of the chain that are far apart cannot be expressed by them however
strong it is. Antigenic site II of the RSV fusion glycoprotein — the
palivizumab epitope, residues 254–277 — is the standard case, and most
neutralising epitopes on class I fusion glycoproteins are of the same kind.
Patches are built in the other direction: from the solved surface outward,
reported as the set of sequence segments each one happens to span. They are
built only when asked for (`--conformational`), because they need coordinates.

Every solvent-exposed residue (RSA ≥ 0.25) inside the ectodomain is taken as a
seed, and the nearest 17 residues of RSA ≥ 0.05 within 18 Å of it and within a
cone of 120° half-angle about the local outward surface normal are assigned to
it. Patches sharing more than half their residues with a better-scoring patch
are discarded as the same site seen from a neighbouring seed.

### Where the geometry comes from

None of those numbers is a guess. The 772 antibody footprints curated from
solved SARS-CoV-2 spike complexes (see `docs/BENCHMARK.md`) measure the shape
of a real paratope directly:

| quantity | median | IQR |
| --- | --- | --- |
| contact residues | 17 | 13–21 |
| radius of gyration | 10.7 Å | 9.1–12.0 |
| centroid to furthest residue | 17.7 Å | 14.7–20.4 |
| maximum extent across the footprint | 31.0 Å | 25.8–34.6 |
| segments in sequence | 8 | 6–10 |

The search radius is the measured centroid-to-edge distance. It agrees in
other units with the published interface areas: Lo Conte et al. (1999) found
that 52 of their 75 complexes bury 1,600 ± 400 Å² in total, about 800 Å² per
side.

The size is **fixed** at the measured median rather than left to the geometry,
for two reasons. A paratope buries a roughly constant area while a geometric
cap does not: on a sharp protrusion a cap of fixed radius collects six residues
and in a shallow groove forty. And a patch score is an average over its
members, so a short patch is averaged over fewer residues and reaches an
extreme value more easily — when short patches were admitted, score correlated
with patch size at *r* = −0.40 and the top decile of a 240-patch spike set
averaged 11.4 residues against 16.0 overall. Holding the count fixed removes
that artefact; the geometry then decides only *which* 17 residues.

Membership admits partially buried residues at RSA ≥ 0.05 rather than the 0.25
exposure boundary, because real footprints need it: of the 481 modelled spike
residues antibodies were recorded to contact, RSA ≥ 0.25 retains 42 % while
RSA ≥ 0.05 retains 82 %. Seeds must still be genuinely exposed, since a patch
should be centred on solvent-facing surface.

The cone is there because a plain distance ball is wrong on a convex surface,
for the same reason it was wrong for glycan shielding: most of what lies within
18 Å of a surface residue wraps round the protein rather than facing the same
way. The half-angle is 120°, the smallest scanned value whose candidate pool
reliably exceeds the 17 residues it has to supply — at 105° the pool has a
median of 14 residues on spike and 15 on RSV F, below what is needed, while at
120° it has 22 and 23. The cone is not cosmetic: on the two antigens tested it
drops 26 % of seeds outright, for want of a same-facing pool, and of the seeds
that survive in both settings only 2 % keep the same 17 residues (median
Jaccard 0.55 against an unrestricted search).

### Scoring

Patches are scored on conservation and measured accessibility only, as an
equally weighted geometric mean, with the drift penalty applied as for linear
epitopes. The propensity scales are deliberately absent: a discontinuous site
has no sequence window for them to act on, and measured against curated assay
data they perform close to chance even at the task they were built for.
Shielding, drift and sequon content are reported beside each patch rather than
folded in.

Patches are ranked within an antigen, not pooled across antigens, because the
number a given antigen yields depends on how much of it was solved.

## Exposure transferred from a relative

Twenty-three of the thirty-seven catalogued antigens have a structure
deposited under their own UniProt accession. For the remainder the measured accessibility
term — the strongest single component in the benchmark at a stratified ROC-AUC
of 0.689 — would be unavailable, and the candidate ranking would rest on
propensity scales that benchmark at chance. Most of those antigens nevertheless
have a close relative whose structure is solved: the same protein from another
strain, lineage or serotype.

Each such relative was found by searching the antigen's UniRef cluster:
members carrying a PDB cross-reference are asked of PDBe first, then the rest
of the membership in cluster order, because neither source alone is enough.
UniProt's cross-references lag PDBe by months — HPIV-1 HN P16071 has entry 9PUR
mapped in SIFTS and no PDB cross-reference at all, so a cross-reference search
reports no relative for it — while a capped walk of a large cluster misses a
good template by accident, which is what happens to influenza A neuraminidase,
whose one full-length relative sits far down a UniRef50 cluster of thousands. A
candidate must align above the identity floor and its best entry must model at
least fifty residues of the relative, the same floor direct selection applies,
so a template accepted by the search cannot be refused at run time. Among the
survivors the best identity sets a ceiling, everything within two points of it
counts as an equally good match — the calibration below puts the scatter
between two entries of one accession in one conformational state at a median
Spearman of 0.95, larger than anything a point or two of identity contributes —
and inside that band a reviewed Swiss-Prot entry is preferred for its curated
strain provenance, with resolution breaking what remains. HPIV-3 HN has four
relatives inside the band and the rule takes P08492 at 1.65 Å over Q81080,
1.2 points more identical at 3.29 Å. The relative's sequence is
aligned globally to the antigen's reference with BLOSUM62 and the BLAST gap
costs (−11 to open, −1 to extend), terminal gaps free so that a template
carrying an extra signal peptide is not penalised for the overhang. The
alignment yields a map from the relative's UniProt numbering to reference
position, which is composed with the entry's own SIFTS table before any
geometry is computed. Everything downstream — relative solvent accessibility,
CX protrusion, glycan cones, conformational patches — therefore runs unchanged
and in the antigen's own frame, and nothing in the calculation has to know that
the coordinates came from elsewhere. The alignment identity is recomputed on
every run rather than read from the table, so a template whose UniProt record
changes upstream is caught instead of trusted, and the transfer is named in the
structure's provenance line and in the report, because exposure read from a
relative is weaker evidence than exposure read from the antigen.

Two floors apply. A template below 60 % identity is refused, and so is one that
aligns over less than half the reference, which would otherwise be accepted and
leave most of the antigen unmodelled without saying so. The identity floor was
set by measurement rather than assumption: twenty homologous pairs in which
both members have their own structure were transferred in both directions and
compared with the directly measured track, and the resulting curve is reported
in `docs/BENCHMARK.md`. Its main finding changed the design. Agreement is
almost flat in identity between 35 % and 100 %, and is instead governed by
whether the two entries are in the same conformational state and the same
oligomeric assembly; a prefusion-for-postfusion substitution of the same
protein costs more agreement than sixty points of sequence identity. The
template entry is therefore selected under the same conformational preference
as a direct structure, and the state actually obtained is reported.

Six templates survive both floors, and they are listed rather than left
implicit because the provenance of a transferred surface is part of the result:

| antigen | own accession | template | identity | what the template is |
|---|---|---|---|---|
| `sars2/E` | P0DTC4 | P59637 | 96.0 % | SARS-CoV envelope protein; 5X29 is the pentameric NMR bundle |
| `flua/NA` | P03468 | Q9IGQ6 | 91.6 % | N1 neuraminidase of A/Brevig Mission/1/1918, the same subtype as the A/Puerto Rico/8/1934 reference; 6LXI models residues 1–469 |
| `flub/NP` | P04665 | C4LQ26 | 95.5 % | influenza B nucleoprotein of another strain; 3TJ0 covers 560 residues |
| `piv1/HN` | F1SWG5 | P16071 | 98.3 % | HPIV-1 strain Washington/1957 HN, sequence-identical to the catalogued TrEMBL entry |
| `piv3/F` | A0A220QKJ4 | P06828 | 96.3 % | HPIV-3 strain Wash/47885/57 F; 8DG8 is prefusion |
| `piv3/HN` | O89237 | P08492 | 94.8 % | HPIV-3 strain Wash/47885/57 HN; 4MZA at 1.65 Å models the dimeric sialidase head, residues 125–572 |

Two of these are worth singling out. Influenza A neuraminidase has two entries
filed under its own accession and both are eleven-residue peptides in complex,
so nothing can be read from its own coordinates at all; the 1918 N1 relative is
distant enough that only the UniRef50 cluster contains it, and its entry is a
Fab complex whose antibody is detached before the surface is computed. HPIV-3
HN has nothing deposited under the catalogued reference whatsoever. In both
cases the alternative is not a worse structure but no structure, and the
accessibility term — the strongest single component in the footprint benchmark —
would otherwise be absent.

Eight antigens remain without coordinates in any tier: influenza A M2 and B M1,
RSV and hMPV G, HPIV-1 F, HPIV-2 F and HN, and HCoV-229E N. For the first two
the obstacle is the fifty-residue coverage floor rather than the absence of
relatives — influenza A M2 has six relatives above 85 % identity, but every
deposited entry is an NMR structure of the transmembrane helix, 23 to 43
residues, which is not the M2e ectodomain a vaccine targets. For the
parainfluenza and 229E antigens no relative with any usable entry exists at
UniRef50. Those eight run on propensity-inferred accessibility and say so,
unless the predicted tier below is enabled, which reaches two of them.

The search also corrected the catalogue twice. For adenovirus C hexon and
fibre the entry the walk returned, P03277 and P03275, turned out to have
sequences identical to the RefSeq references NP_040525.1 and NP_040533.1, while
the accessions originally catalogued, A0A0E3Y4L9 and A0A516BBB8, were TrEMBL
records of slightly different strains with no mapped entry. Those two are not
transfers at all: the coordinates are the antigen's own, and the catalogue was
wrong. That is the outcome the search should produce wherever it can, and it is
checked for before a template is accepted.

## Exposure from a predicted model

Eight antigens have no coordinates in either experimental tier, and for them
the accessibility term — the strongest single component in the footprint
benchmark at a stratified ROC-AUC of 0.689 — is replaced by propensity, which
benchmarks at 0.530 and is not distinguishable from chance. A predicted model
is coordinates, and coordinates can be measured, so the AlphaFold Protein
Structure Database (Varadi et al. 2024) is consulted as a third and last
tier. It is off by default and enabled with `--predicted-structure`.

The tier is last for a reason that is not a matter of preference. A prediction
is evidence of a different kind from a diffraction or cryo-EM map, and a
reader of a candidate list has to be able to tell which kind produced it. The
tier is therefore reported as its own everywhere it appears: in the HTML
provenance line, in the `structure_tier` column of `antigens.tsv`, in a
console warning, and in a Methods sentence that calls it a prediction and not
a measurement.

Two properties of a database model are handled rather than hidden.

**It carries its own confidence.** pLDDT is written per residue in the
B-factor column. Residues below 70 — the boundary the AlphaFold authors draw
between confident backbone and low confidence (Jumper et al. 2021;
Tunyasuvunakool et al. 2021), and the one the database's own colouring uses —
are marked unmodelled and fall back to propensity. The gate is applied after
the surface has been computed, not before: a low-confidence neighbour is still
present in the model that was built, and deleting its atoms first would report
the residues around it as more exposed than the model says they are. A whole
model is refused when its mean pLDDT falls below the same floor, because a
model that is mostly low-confidence has no well-defined surface and a
per-residue accessibility read off it would dress a guess as a measurement.
The floor is a setting, `--min-plddt`, so a reader who disagrees can move it
and see what changes.

**It is a monomer.** The database serves one chain per entry. The transfer
calibration found that oligomeric assembly and conformational state, not
sequence divergence, dominate the error in a measured exposure track, and a
monomer of a homotrimeric glycoprotein never holds the stated assembly: every
interface buried on the virion reads as exposed. The record therefore carries
the antigen's own SUBUNIT chain count against a single modelled chain, in the
same words a deposited entry short of its assembly gets. Two screens are
withheld from a predicted model for the same reason. Glycan shielding falls
back to the sequence sequon inventory, and no conformational patch is grown,
because both are statements about a surface: a patch seeds on the most exposed
residues, which is exactly where the single-chain artefact is largest, so a
patch grown on a monomer would be centred on an interface the assembled
antigen buries. A one-dimensional exposure value averaged over a window
survives that error; a patch does not.

**What neither screen covers is how the pieces are packed.** pLDDT is a local
score, and a model can be confident residue by residue while two of its
domains sit against each other differently than they do in the crystal. A
surface depends on that arrangement, so the exposure track inherits the error
and no confidence floor sees it. The agreement calibration in
`docs/BENCHMARK.md` measures how often this happens by splitting each
residue's burial into contacts with partners near in sequence and contacts
with partners far from it: 7 of 15 models agree at least 0.05 worse on the
distant partners than on the near ones, those seven agree with the experiment
at a median 0.613 against 0.788 for the other eight, and all four coronavirus
spikes are among them. A monomer model of a large multi-domain trimer has no trimer to pack its
domains against. The predicted aligned error matrix is the quantity that
measures this directly, and this tier does not fetch it — which makes it the
tier's sharpest limitation. A reader with a solved structure of a relative
available should prefer it, which is why the transfer tier is tried first, and
`episieve calibrate --burial` is how the check is run on an antigen that has
both.

The database no longer holds one pipeline's output. Entries released since the
original AlphaFold2 deposition carry `toolUsed` values naming ColabFold
builds, so which program produced a model is read from the entry and reported
with it rather than assumed, in the same way the method of a deposited entry
is reported.

Residue numbering comes from the sequence rather than from SIFTS, because the
model is the UniProt sequence itself and there is no deposited entry to
cross-reference. Where the entry annotates a different isolate from the RefSeq
reference, the same global alignment the other two tiers use carries the model
into the reference frame, and a model below 60 % identity to the reference is
refused on the grounds the homologue tier applies to a template. Everything
after the map — chain selection, Shrake-Rupley, the CX protrusion index, the
standardisation — is the code a deposited entry goes through, so the two
cannot drift apart.

What the tier delivers is reported in `docs/BENCHMARK.md`: how far the
predicted exposure agrees with the experimental track it would replace,
measured on the antigens that have both, and how many of the eight uncovered
antigens it actually reaches. That comparison is a command, `episieve
calibrate`, and not a table alone: it runs the shipped tier against every
antigen with a deposited structure to referee it, prints the per-antigen rows
and the median, and with `--burial` prints the split described above. A
calibration a reader cannot re-run is a claim.

## Mimicry of the human proteome

A candidate epitope that reproduces a stretch of a human protein is a
tolerance and autoimmunity risk, and is also unlikely to raise a strong
response. Candidates are therefore screened against the human reviewed
proteome, downloaded from UniProt and held as a single concatenated string with
an offset index, so that a scan is one pass over roughly eleven megabytes
rather than twenty thousand separate searches.

Two measurements are made. The first is the longest exact match: every k-mer of
the candidate at the FAO/WHO floor of six residues is located in the proteome
and extended in both directions until it breaks, which finds the true longest
common substring rather than a heuristic approximation. The second is the best
local alignment, computed with BLOSUM62 in the Smith–Waterman sense over the
windows that the exact search identified, which catches conservative
substitution that an exact match misses.

The published criteria are reported and then qualified, because measurement
shows they do not mean what they are often taken to mean. The FAO/WHO (2001)
and Codex (2003) allergenicity rules flag any six contiguous identical
residues, and separately 35 % identity over an eighty-residue window; the
second is simply inapplicable to a peptide of fifteen to twenty-five residues
and is reported as not evaluable rather than as a pass. The first is reported
with a null distribution, because the rule generates matches at a rate that has
nothing to do with the sequence being tested: a random hexamer drawn from the
proteome's own composition matches somewhere in the human proteome 13.3 % of
the time, measured here by sampling. Each candidate is therefore compared with
its own composition-preserving shuffle, twenty by default, and the excess over
chance is what is reported. On the RSV F candidate set the naive rule flags
four of seven candidates, while none exceeds its own shuffle control (all
P ≥ 0.55). Goodman et al. (2008) reach the same conclusion about the rule from
a different direction, and the implementation here does not override the
criterion, it reports it alongside the chance rate so that a reader can see
which of the two the number reflects.

The same machinery is run a second time across the screen itself, as a
cross-reactivity check between the antigens in the panel: a candidate that
matches another panel antigen will raise antibodies that cannot distinguish
them, which matters when the panel is intended as a differential serological
assay rather than as a vaccine.

## Manufacturability

A peptide that cannot be made, or that degrades in the vial, is not a
candidate however well it scores. Each candidate is screened for the chemical
liability motifs tabulated by Satława et al. (2024) for therapeutic peptides,
reproduced verbatim with the paper's own severity grades: asparagine
deamidation (NG, NS high; NA, NH, NN, NT medium; SN, TN, KN low), Asp–Pro
cleavage, aspartate isomerisation, the N-linked glycosylation sequon,
hydrolysis at NP, Thr–Ser cleavage, tryptophan and methionine oxidation, and
the integrin-binding motifs. Motifs are found by lookahead so that overlapping
and consecutive hits are all reported rather than consumed.

Alongside the motifs, each candidate is characterised by isoelectric point on
the Bjellqvist scale, net charge at pH 7.4, Kyte–Doolittle GRAVY, aromaticity
on the Lobry–Gautier definition, the longest hydrophobic run, and its
cysteines. A cysteine is flagged when the structure shows it paired with a
partner that lies outside the candidate's span: excising such a peptide leaves
a free thiol that will dimerise or scramble, which is a synthesis problem the
sequence alone does not reveal. Disulfides are read from the coordinates as
SG–SG pairs within 2.5 Å. A candidate whose isoelectric point falls within one
unit of the working pH is flagged for solubility.

The screen produced a negative result about the pipeline itself, which is
reported rather than suppressed. The candidate set is enriched 1.75-fold in
high-severity liability motifs relative to the whole antigen. The mechanism is
not obscure: the propensity scales reward hydrophilic, flexible, turn-forming
stretches, and NG, NS and Asn-X-Thr look exactly like that. The enrichment is
reported per severity grade as a ratio against the antigen-wide rate, so that
the bias is visible in every run rather than having to be rediscovered.

## Population coverage

A set of T-cell epitopes is only useful if the HLA alleles that present them
are common in the population to be vaccinated. Coverage is estimated by the
method of Bui et al. (2006). Allele frequencies are normalised within each
locus so that they sum to one, as that paper's first equation requires;
genotype frequencies follow under Hardy–Weinberg, with a heterozygote counted
once for each of its two alleles and a homozygote counted once in total; the
per-locus distributions of the number of epitopes hit are then convolved across
loci under the assumption of linkage equilibrium between them, and PC90 — the
smallest number of epitopes covering 90 % of the population — is read off the
resulting distribution by interpolation. Class II alleles are keyed on the beta
chain, so that a DRB1 pair and a DQA1/DQB1 pair are both handled.

Equation 6 of the paper is printed with the convolution indices starting at
one. Taken as written that would require every locus to contribute a hit, and
the distributions would sum to less than one, contradicting the paper's own
equation 7. The convolution is therefore taken from zero, and the published
worked example is reproduced as a regression test: the single alleles A1 at
0.1518 and B8 at 0.0941 give 28.06 % and 17.93 % coverage respectively and
about 41 % in combination.

No allele frequency table is shipped. The IEDB population-coverage reference
data were not reachable from this environment, and inventing frequencies would
have produced a number that looks like a measurement and is not one. The tool
reads a user-supplied table in tab- or comma-separated form, detects
percentages against fractions per population, and refuses to report coverage
when no table is given.

## Composite scoring

Each candidate region is scored on components mapped to [0, 1]: mean
conservation; antigenicity as the logistic transform of the region's mean
combined propensity z-score; accessibility as the logistic transform of the
region's mean standardised log Emini probability; and, where available, MHC
promiscuity as the fraction of the allele panel covered.

Accessibility is measured from coordinates where a structure is available, as
described above, and inferred from propensity otherwise. In the inferred case it
is standardised within the protein rather than referred to the published Emini
cut-off of 1.0. That cut-off is a decision rule separating
above- from below-average exposure, not a scale: because the statistic is a
product of per-residue surface probabilities divided by 0.37ⁿ, a hydrophilic
hexapeptide routinely scores in the tens or hundreds. Expressing the component
as the raw value capped at 1.0 therefore pins every surface-exposed candidate at
exactly 1.0: in a 59-epitope screen of the core panel the term took a single
distinct value and contributed no ranking information. Standardising
within the protein recovers the full range (0.47–0.88 on the same screen).

Components are combined as a weighted geometric mean (conservation 0.30,
antigenicity 0.30, accessibility 0.20, MHC promiscuity 0.20; weights
renormalised when a component is absent). A geometric mean is used in preference
to a weighted sum because the criteria are not interchangeable: an epitope that
is highly antigenic but poorly conserved should not be rescued by averaging, so
a near-zero on any single axis constrains the composite.

The composite is multiplied by a hydropathy penalty derived from the mean
Kyte–Doolittle value of the region: 1.0 at or below neutral, decreasing linearly
to a floor of 0.25 at +2.5. A second penalty applies to loss of conservation in
recent strains relative to older ones: 1.0 at or below zero drift, decreasing to
a floor of 0.5. It is deliberately gentler than the hydropathy penalty, because
a drift estimate rests on how the two cohorts were sampled rather than on a
measurement.

Antigens are ranked by the mean composite score of their three best epitopes
multiplied by the antigen's mean conservation. Using the best three rather than
the single best rewards antigens offering several independent candidates, as
required for a multi-epitope construct or a peptide panel.

## Two constraints that the composite cannot express

A weight and a constraint do different work, and the escape-annotation
benchmark in `docs/BENCHMARK.md` is what forced the distinction. Conservation
carries the largest single weight, 0.30, yet a weighted geometric mean lets an
exposed, strongly antigenic loop keep a competitive score while being among the
most variable stretches of the antigen — and measured against positions that
antibody-escape mapping has flagged, that is exactly what happens: pooled over
four antigens the default shortlist is 1.35 times as dense in escape-annotated
positions as windows drawn anywhere on the same chain, and 1.14 times as dense
as windows matched on accessibility. Raising the weight cannot fix this, because
the exposure and propensity terms are pulling towards the same loops that
escape mapping studied. Only a filter removes them, so two are provided and both
are off by default.

**A conservation floor** (`--min-conservation`) discards a candidate region
whose mean weighted conservation falls below a stated value, before ranking. It
is a design constraint rather than a correction: how conserved a candidate must
be depends on how wide a strain population the construct has to cover, and that
is not a question the data answers. It is also not escape protection. Escape
substitutions are rare variants, and a few hundred homologues cannot separate a
position conserved in 99 % of circulating sequences that escapes in the 1 %
under antibody pressure from one that is simply invariant. The measured effect
of the floor is reported in full, including that influenza A haemagglutinin
yields no candidate at any floor from 0.90 upwards, every region on it falling
below that in a homologue set spanning subtypes.

**An escape filter** (`--avoid-escape`) replaces the proxy with the measurement
where one exists. IEDB's discontinuous B-cell records that cite no PDB entry are
not antibody footprints; they are alanine scans, mutagenesis panels and escape
selections, and each names a position at which substitution was found to change
antibody binding. Records reported positive are pooled, renumbered onto the
reference by the single offset that best reconciles each record's residues with
it, and a record that still disagrees after the search is discarded rather than
forced. A candidate is then dropped when more than a stated fraction of its
residues carry an annotation; the default admits one position in six, which
keeps 4 of 12 SARS-CoV-2 spike candidates, 2 of 6 influenza A haemagglutinin
candidates and 16 of 18 HCoV-OC43 spike candidates while bringing the annotated
density of the survivors to between a tenth and a fifth of the
accessibility-matched density on all three. Demanding none at all empties the
spike shortlist, because 445 of its 1273 positions carry an annotation.

Two statements accompany the filter in every report that uses it, because
without them the output would overclaim. A run that filters on these records
cannot be validated against them — the escape benchmark is therefore always
reported for the unfiltered shortlist — and an antigen with no records is an
unstudied antigen rather than a safe one, so the filter reports itself as
inapplicable rather than passed.

## Validation

### Quantitative benchmark

Region calls and per-residue scores are measured against curated assay outcomes
from the IEDB in two forms: positive and negative B-cell assays on synthetic
peptides, scored per assayed peptide; and antibody footprints from solved
complexes, scored per residue. Labels come from assay results, not from absence
of evidence, and residues or peptides with no assay are excluded.

Only discontinuous epitope records citing a PDB entry are taken as footprints.
IEDB files escape-position annotations under the same heading: for spike those
671 records have a median of 3 residues and 74 % fall below eight, against a
median of 17 and 2 % for the 867 records that cite a structure. Each record's
residue identities are then checked against the reference and the record shifted
by the one offset that explains it, because footprints are numbered on the
variant that was solved; records that no single offset explains are discarded.
Ranking is by ROC-AUC pooled over 50-residue windows, because position along the
chain alone separates contacted from non-contacted residues at ROC-AUC 0.244 and
would otherwise dominate. Average precision is averaged over random orderings
within tied scores, against a null computed the same way.

On 772 spike footprints of median 17 residues, from 919 structures and 687
antibodies, the position-stratified ROC-AUC is 0.593 for the composite against
0.530 for propensity scales alone, with the accessibility term at 0.689 the best
single predictor and the result stable from 15- to 200-residue strata. The
classical propensity scales span 0.39 to 0.64 across both label sets with no
scale consistently ahead, reproducing the near-chance result of Blythe & Flower
(2005) on data that did not exist when it was published. On the peptide assays
the structural term is weaker than propensity, as it must be: a synthetic
peptide has no tertiary structure for it to measure.

Three findings were negative and changed the software. Pooled escape
annotations were polluting the footprint labels, and excluding them widened the
gap between the structural terms and the propensity baseline. The glycan penalty
has no measurable support, in three independent forms including the
parameter-free distance to the nearest sequon, and is now reported rather than
applied. Raising the weight of the accessibility term improves agreement with
antibody contact monotonically with no interior optimum, which is read not as a
calibration but as evidence that the benchmark's objective differs from the
tool's: maximising agreement with where antibodies have been observed to bind is
achieved by discarding the conservation criterion, and conservation is what the
tool exists to apply. The default weights are therefore not tuned on this
benchmark. Full figures, controls and reasoning are in `docs/BENCHMARK.md`.

### Comparison with characterised antigenic sites

Region calls were compared against independently characterised antigenic sites
without tuning toward them. For the RSV fusion glycoprotein, antigenic site Ø
(residues 62–69) and site IV (422–471) were both recovered (calls at 64–74, and
at 417–428, 439–446 and 459–469 respectively). For the SARS-CoV-2 spike
glycoprotein, calls were recovered in the receptor-binding motif (440–448,
496–507), at the S1/S2 furin cleavage site (674–688) and in the HR2 stem helix
(1136–1165). The receptor-binding motif call carries the lowest conservation of
any top-ranked candidate, consistent with it being the region under the
strongest escape pressure.

Topology assignments were verified against UniProt annotations for type-I,
type-II and soluble antigens; the soluble controls SARS-CoV-2 N and influenza NP
were correctly reported as fully accessible with no membrane features. Feature
transfer from UniProt is by alignment rather than by assumed equal length, and
requires 95 % identity: a length-only check had accepted an H3 accession for
an H1 reference and an unrelated accession for human metapneumovirus G, both
of which the identity floor now rejects. How far below the floor those two
alignments fell was recorded in an earlier draft of this paragraph and is not
repeated, because no committed output carries either figure; what can be
checked is the floor itself, in `episieve.transfer`.

Structural tracks were checked against known biology. The most exposed and most
protruding region of spike is the HR2 stem helix (relative solvent accessibility
0.444, CX 1.56); the receptor-binding motif and the haemagglutinin
receptor-binding site are unshielded while the spike N-terminal domain supersite
is shielded; the mucin-like detector separates the O-glycosylated G proteins
(69-78 % of residues in mucin-like stretches) from the other antigens (11-15 %).

### Conformational patches against individual footprints

Patches were measured against the 772 curated spike footprints one footprint at
a time rather than against their union, which covers most of the surface and
would make almost any patch a hit. The patch set contains a geometric
counterpart to each footprint: the best-matching patch has a Jaccard index of
0.38 at the median (IQR 0.31–0.46), which is about what two 17-residue sets
centred a few ångström apart can attain. Segment counts agree as well — a
median of 8 segments per patch against 8 per footprint (IQR 6–9 against 6–10),
so the fragmentation the method reports is the fragmentation real epitopes have.

Ranking those patches is a different question, and the answer separates the
components (199 patches, hit at Jaccard ≥ 0.30, 61 positive; stratified in
50-residue windows of the seed position):

| track | ROC-AUC | stratified |
| --- | --- | --- |
| control: observed contacts | 0.906 | 0.849 |
| protrusion alone | 0.644 | 0.664 |
| accessibility alone | 0.619 | 0.639 |
| mean RSA alone | 0.587 | 0.602 |
| patch score (default) | 0.583 | 0.620 |
| unshielded fraction | 0.348 | 0.325 |
| conservation alone | 0.316 | 0.449 |

The first row is a positive control read from the same records as the labels,
not a prediction: a patch whose members are often contacted does overlap
footprints, which is what has to hold if the geometry and the footprint mapping
agree with each other. Measured accessibility then ranks footprints above
chance on its own. Conservation ranks them well *below* chance, and does so
within position strata, so it is not a confound of the footprint record
crowding into the receptor-binding and N-terminal domains. That is the expected
direction: the natural antibody repertoire concentrates on variable,
immunodominant surface, which is precisely the surface a search for conserved
epitopes is built to pass over. The default patch score inherits both, and its
middling figure is the arithmetic consequence of combining a term that agrees
with the footprint record and a term that is meant to disagree with it. The
conclusion is stable across hit thresholds of 0.20, 0.30 and 0.40.

### Patch ranking against characterised antigenic sites

Published antigenic sites were not used to set any parameter. For RSV F
(85 patches on 9B2X), site V ranks 13th, site Ø extension 21st, site II —
the palivizumab epitope the linear screen misses — 29th, site Ø 40th, site III
41st and site IV 49th. Coverage has a geometric ceiling, since a 17-residue
patch cannot cover a 50-residue annotation: sites IV and V are covered to 34 %
and 35 % against ceilings of 34 % and 35 %, and site II to 50 % against 71 %.
Every RSV F site is above 0.99 conserved in the homologue set, so there is no
conservation spread to rank on and the ordering there is accessibility.

For SARS-CoV-2 spike (199 patches on 7DWY) the ordering follows conservation,
as intended: the fusion peptide (816–834, conservation 1.000) ranks 11th and
the S2 stem helix (1140–1160, 0.983) 13th, while the receptor-binding motif
(438–506, 0.939) ranks 108th — rank correlates with site conservation at
Spearman −0.43. The one conserved site that ranks poorly is the class 4 /
CR3022 epitope (369–386, 0.987) at 195th, and the reason is measurable rather
than mysterious: it is cryptic in the closed prefusion trimer, with a mean RSA
of 0.218 and only 39 % of its residues exposed in 7DWY, the lowest of the sites
examined. A structure-based method reports the conformation it was given.

## Limitations

The propensity methods model sequence rather than structure and therefore
address linear epitopes only; the linear screen does not call the
palivizumab-binding site II of RSV F (254–277), a helix-turn-helix epitope.
Conformational patches address that class of site, but only where coordinates
exist, only in the conformation the chosen structure happens to be in — the
cryptic CR3022 epitope of spike is ranked poorly for exactly this reason — and
without the modelling of flexibility or of the paratope that a docking
calculation would bring. A patch is a hypothesis about which surface residues
are presented together, not a prediction that an antibody can be raised against
them. Hydrophobic but genuine targets, such as the SARS-CoV-2 fusion peptide,
are penalised rather than excluded by the linear screen.

Conservation estimates depend on the sampling of the retrieved homologue set,
which follows NCBI relevance ordering and is not a random sample of circulating
diversity. Sequence weighting discounts redundancy within that set but cannot
supply lineages the set omits. Antigens without a matching curated UniProt entry
fall back to heuristic topology, and antigens without a structure to the
propensity estimate of accessibility; both are reported as such. The heuristic
is not a near-substitute: measured over the catalogue it moves the reported
shortlist on most antigens and shares no candidate at all with the curated
table on several, so a run whose topology source reads "hydropathy heuristic"
for an antigen that has a curated entry should be re-run rather than read.

Neither available label set measures breadth of neutralisation across strains,
which is the property the conservation term is intended to capture, so that term
remains unvalidated. The quantitative benchmark rests on one densely
characterised antigen with a second as a consistency check, because no other
catalogued antigen has enough curated antibody footprints to support it.

## References

Blythe, M.J. & Flower, D.R. (2005) Benchmarking B cell epitope prediction:
underperformance of existing methods. *Protein Sci.* **14**, 246–248.

Chou, P.Y. & Fasman, G.D. (1978) Prediction of the secondary structure of
proteins from their amino acid sequence. *Adv. Enzymol. Relat. Areas Mol. Biol.*
**47**, 45–148.

Dana, J.M., Gutmanas, A., Tyagi, N. et al. (2019) SIFTS: updated Structure
Integration with Function, Taxonomy and Sequences resource allows 40-fold
increase in coverage of structure-based annotations for proteins. *Nucleic Acids
Res.* **47**, D482–D489.

Das, S.R., Hensley, S.E., David, A. et al. (2011) Fitness costs limit influenza
A virus hemagglutinin glycosylation as an immune evasion strategy. *Proc. Natl.
Acad. Sci. USA* **108**, E1417–E1422.

Emini, E.A., Hughes, J.V., Perlow, D.S. & Boger, J. (1985) Induction of
hepatitis A virus-neutralizing antibody by a virus-specific synthetic peptide.
*J. Virol.* **55**, 836–839.

Gavel, Y. & von Heijne, G. (1990) Sequence differences between glycosylated and
non-glycosylated Asn-X-Thr/Ser acceptor sites: implications for protein
engineering. *Protein Eng.* **3**, 433–442.

Henikoff, S. & Henikoff, J.G. (1994) Position-based sequence weights. *J. Mol.
Biol.* **243**, 574–578.

Jumper, J., Evans, R., Pritzel, A. et al. (2021) Highly accurate protein
structure prediction with AlphaFold. *Nature* **596**, 583–589.

Kish, L. (1965) *Survey Sampling.* Wiley, New York.

Kolaskar, A.S. & Tongaonkar, P.C. (1990) A semi-empirical method for prediction
of antigenic determinants on protein antigens. *FEBS Lett.* **276**, 172–174.

Kyte, J. & Doolittle, R.F. (1982) A simple method for displaying the hydropathic
character of a protein. *J. Mol. Biol.* **157**, 105–132.

Marshall, R.D. (1972) Glycoproteins. *Annu. Rev. Biochem.* **41**, 673–702.

McLellan, J.S., Chen, M., Leung, S. et al. (2013) Structure of RSV fusion
glycoprotein trimer bound to a prefusion-specific neutralizing antibody.
*Science* **340**, 1113–1117.

Parker, J.M., Guo, D. & Hodges, R.S. (1986) New hydrophilicity scale derived
from high-performance liquid chromatography peptide retention data: correlation
of predicted surface residues with antigenicity and X-ray-derived accessible
sites. *Biochemistry* **25**, 5425–5432.

Pintar, A., Carugo, O. & Pongor, S. (2002) CX, an algorithm that identifies
protruding atoms in proteins. *Bioinformatics* **18**, 980–984.

Rost, B. & Sander, C. (1994) Conservation and prediction of solvent
accessibility in protein families. *Proteins* **20**, 216–226.

Shannon, C.E. (1948) A mathematical theory of communication. *Bell Syst. Tech.
J.* **27**, 379–423.

Shrake, A. & Rupley, J.A. (1973) Environment and exposure to solvent of protein
atoms. Lysozyme and insulin. *J. Mol. Biol.* **79**, 351–371.

Tien, M.Z., Meyer, A.G., Sydykova, D.K., Spielman, S.J. & Wilke, C.O. (2013)
Maximum allowed solvent accessibilites of residues in proteins. *PLoS ONE* **8**,
e80635.

Tunyasuvunakool, K., Adler, J., Wu, Z. et al. (2021) Highly accurate protein
structure prediction for the human proteome. *Nature* **596**, 590–596.

Varadi, M., Bertoni, D., Magana, P. et al. (2024) AlphaFold Protein Structure
Database in 2024: providing structure coverage for over 214 million protein
sequences. *Nucleic Acids Res.* **52**, D368–D375.

Vihinen, M., Torkkila, E. & Riikonen, P. (1994) Accuracy of protein flexibility
predictions. *Proteins* **19**, 141–149.

Vita, R., Mahajan, S., Overton, J.A. et al. (2019) The Immune Epitope Database
(IEDB): 2018 update. *Nucleic Acids Res.* **47**, D339–D343.

Watanabe, Y., Allen, J.D., Wrapp, D., McLellan, J.S. & Crispin, M. (2020)
Site-specific glycan analysis of the SARS-CoV-2 spike. *Science* **369**,
330–333.

Wu, T.T. & Kabat, E.A. (1970) An analysis of the sequences of the variable
regions of Bence Jones proteins and myeloma light chains. *J. Exp. Med.* **132**,
211–250.
