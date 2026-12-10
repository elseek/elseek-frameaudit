# Changelog

Every entry names what was measured, because a version of this tool is a set of
claims and the measurements are what distinguish them from assertions. Numbers
cited here are reproduced in full in `docs/BENCHMARK.md`.

## 0.3.0

### The re-scoring design was amended once, before any predictor was run

`docs/rescore_design.md` was fixed before the measurement and allowed itself
one edit, to be made before any number was seen and recorded here. This is
that edit, and the provision is now spent. Nothing had been installed and no
predictor figure existed when it was made.

**The subjects changed.** The design named the two methods the IEDB Analysis
Resource serves for structure input. Neither can be run by this author as
things stand: one is distributed under a non-commercial licence and the
other's standalone is free for non-profit and academic use with industry use
at a fee, and the hosts that serve them answer this environment with a policy
denial besides. A design whose subjects cannot be run yields no measurement,
so the primary subjects are now three methods that anyone may install and
run, each of which takes coordinates, returns a per-residue continuous score
and ships its own weights, under Apache 2.0, MIT and GPL-3.0 respectively.
The licence text of each was read from the repository's own file at a named
commit and is quoted in `docs/open_predictor_survey.md`. The question being
asked is unchanged, and the change also means a reader can repeat the
measurement without asking anyone for permission.

**The two displaced methods became conditional, under a rule written before
the fact.** If permission to run either arrives before any bound-against-free
number has been read, it joins the primary subjects and the test family. If
it arrives afterwards it does not join, and is reported as a separate
post-hoc analysis with the order of events stated. The window closes on the
first primary figure, for both.

**The settings of each new subject were fixed, not left to the moment.**
Which trained model, read from the mapping in the distributed prediction
script rather than from a README: the antibody-antigen model, not the
protein-protein one, because the antigens are antibody-antigen. Ensemble
over the five cross-validation folds rather than a single fold, because that
is the tool's own default. The alignment-free variant, because the alignment
variant needs a sequence database that cannot be had here, a choice made on
what can be run and not on what scores better. Single chains, and the
coordinate file we hand it rather than a fetched assembly. For the second
method, the simplified model that needs only secondary-structure input,
which is its own shipped default, with the full profile model run once on
the method's own test sets as part of the reproduction check and nowhere
else.

**A mismatch was recorded rather than engineered away.** Two of the three
new subjects were trained on protein-protein interfaces while the labels
here are antibody contacts. The labels are not changed to match any method
and no method's definition is adopted for its own arm, because this
measurement is not a ranking of methods: it is one method's difference
between two coordinate sets of the same antigen. The consequence that cuts
against the measurement is written down with the rest, that a method scoring
near chance has little room to fall, so a null result for an interface
method is weaker evidence than a null result for an antibody method.

**The test family was fixed.** It is the methods actually run, three
pre-specified and at most five if the conditional rule admits the others.
Its composition is settled before any difference is read, by two rules that
can only act beforehand, and it is closed once the first difference is read:
not widened to dilute a p-value and not narrowed to rescue one, with the
count stated beside every p-value.

**A rule was written for dropping the third new subject.** Its preprocessing
needs a profile from a sequence database served over a protocol this
environment cannot use, and an embedding whose weights sit behind a denied
host. If that preprocessing cannot be installed it is dropped, and the
judgement is made on installability alone, before any number is read, and
may not be revisited after one is; the reason is reported as the step that
failed and the resource that was missing.

**A reproduction check was added, and it was absent before.** This is an
addition and not the strengthening of an existing item: the first version of
the document carried no reproduction check at all, which is recorded as an
omission rather than dressed up. Each of the three is a new installation
here, so each must first reproduce a figure its own authors report, on a
split and with labels its own repository ships, before it is used. All three
ship what that needs. The tolerance is fixed in advance at 0.01 absolute for
a ranking measure and 0.02 absolute for a measure that depends on a decision
threshold, the wider band because a threshold measure also depends on tie
handling and on where the threshold sits. A method that misses is not used,
and both figures are reported with the miss. A method for which no runnable
published figure exists is run but reported apart, outside the primary table
and outside the family, with the absence stated. The published figure is
read from each paper at the time of the check rather than written into the
design now, because no abstract of the three carries an absolute figure for
a named split and a number from memory has no place in a pre-specification.

**Training-set membership became checkable, which it was not.** The two
displaced methods put the question out of reach, one having no training set
and the other's list being unobtainable. All three new subjects ship the
chains they were trained on, so the entry and chain of each of the 389
antigens is looked up in each method's own shipped dataset, on both sides of
the pair, and the count is reported beside that method's figures and drives
one pre-specified sensitivity analysis. For the ensemble, membership is read
against the union of the folds, because a chain in one fold trained four of
the five models. What the check cannot answer is still named: a chain
matching no training entry may be a close relative of one, and that needs a
clustering tool this environment does not hold.

### Every citation in the repository was looked up, and six were wrong

Each DOI, bibliographic entry and number attributed to a source was resolved
one by one, against PubMed, Europe PMC and, where a publisher serves no full
text, the cited paper's own supplementary files or another paper's reference
list. Thirty DOIs resolve to the work the text claims. Six citations did not,
and each is corrected from the lookup rather than from memory.

- **The Liability Antibody Profiler was cited to an author, a title and a
  journal it does not have.** The reference read "Chomicz, D., Kondziela, M.,
  Debowski, M. et al. (2024) Liability antibody profiling: in silico
  identification of chemical liability motifs in therapeutic peptides and
  antibodies. *Comput. Struct. Biotechnol. J.*". No such title exists in
  PubMed or Europe PMC. The paper is Satława, T., Tarkowski, M., Wróbel, S.
  et al. (2024) *PLoS Comput. Biol.* **20**, e1011881,
  doi:10.1371/journal.pcbi.1011881. Its Table 1 does carry the motifs and the
  three severity tiers this tool reproduces — N[GS] high, N[AHNT] medium,
  [STK]N low, DP, D[DGHST], N[^P][ST], NP, TS, W, M — so what the code does was
  right and only the attribution was wrong.
- **Das et al. (2011), "Fitness costs limit influenza A virus hemagglutinin
  glycosylation as an immune evasion strategy", was cited as *PLoS Pathog.*
  **7**, e1002278.** Those coordinates belong to an unrelated paper on herpes
  simplex virus ICP4 and neovascularisation. The paper is *Proc. Natl. Acad.
  Sci. USA* **108**, E1417–E1422, doi:10.1073/pnas.1108754108.
- **Das et al., "Glycosylation focuses sequence variation in the influenza A
  virus H1 hemagglutinin globular domain", was dated 2011.** It is 2010,
  *PLoS Pathog.* **6**, e1001211, doi:10.1371/journal.ppat.1001211.
- **The UniProt Consortium was cited as (2024) *Nucleic Acids Res.* **52**,
  D609–D617.** Pages D609–D617 are volume **53** (2025).
- **The half-sphere radius was sourced from the wrong row of DiscoTope 2.0's
  table.** Its Table S2 defines the combination this feature computes,
  HSE = -0.5·UHS - 0.25·DHS, and 13 Å was taken from "DiscoTope 2.0's per-fold
  radius, 12 to 14 Å". In their Table S3 that range is the per-fold optimum for
  the upper half-sphere count alone; for the combination itself they report
  k = 16 to 18 Å. The radius is unchanged, because changing it would change a
  completed measurement, and is now stated as what it is: the midpoint of their
  UHS range, at the lower end of what they used for the combination.
- **Blythe & Flower were said to have benchmarked "484 combinations".** They
  assessed 484 propensity scales over more than a million combinations of scale
  and plotting parameter, and report that the best performed "only marginally
  better than random" rather than giving an AUC.

Four further corrections are smaller. The yardstick taken from Rahman et al.
2016 was glossed as the gap "over twelve antigen-antibody pairs"; the quoted
figures are verbatim in that paper, but no such count is, so the gloss is gone
and the quotation stands on its own. Lo Conte et al.'s interface area is now
given in their units, 1,600 ± 400 Å² buried in total over 52 of their 75
complexes. Three titles truncated at a colon are restored in full. SEMA's
feature set was attributed to "SEMA" where it is version 1.0's, and the method
had no citation at all; both are fixed.

That correction is itself corrected. The quoted figures could not be checked
at their source from this environment: the reachable part of the record
carries no area under the curve for any algorithm, and the open repository
that holds the article serves no full text for it, so "verbatim in that paper"
was more than had been established. The yardstick is withdrawn as a standard
of the field, every figure that was read against it stands, and
`../analysis/corrections.txt` keys the withdrawal to each committed place the
number appears.

Six references could not be reached at the time of the audit. One of them has
since been confirmed and its record pinned wherever it is cited: Cia, G.,
Pucci, F. & Rooman, M. (2023) Critical review of conformational B-cell epitope
prediction methods. *Brief. Bioinform.* **24**(1), bbac567,
doi:10.1093/bib/bbac567, PMID 36611255. The absence of a PubMed Central
deposit is confirmed as well, so the full text is still unreachable from this
environment and its numbers are still not quoted: a record confirmed in an
index is not a figure read in a paper. The five that remain are Karplus &
Schulz (1985), Kish (1965), Shannon (1948), Codex CAC/GL 45-2003 and the
FAO/WHO expert consultation of 2001. All five are classical sources, none of
them carries a measurement this work depends on, and each is cited for a
definition that is quoted in the text beside it.

`docs/CONVENTIONS.md` now carries the rule the audit produced: every citation
and every number attributed to a source is written from a lookup made at the
moment the sentence is written, in the manuscript as much as here, and checked
again when the draft is finished.


### Exposure for antigens with no structure of their own

- A transfer tier reads exposure from a curated close relative when nothing is
  deposited under the antigen's own accession, by composing a global BLOSUM62
  alignment with the entry's SIFTS table so that every downstream calculation
  runs in the antigen's own numbering. Templates below 60 % identity, or
  aligning over less than half the reference, are refused.
- Six templates ship: `sars2/E`, `flua/NA`, `flub/NP`, `piv1/HN`, `piv3/F` and
  `piv3/HN`. Coverage of the catalogue rises from 21 to 29 of 37 antigens with
  coordinates in some tier; 23 are direct and 8 have nothing in any tier.
- **Measured:** 18 homologous pairs in which both members have their own
  structure agree at a median Spearman of 0.738 on relative accessibility, and
  agreement does **not** depend on identity between 0.31 and 0.98 (r = +0.15).
  A same-accession control explains why: two entries of one protein in the
  same conformational state agree at 0.940 over 55 pairs, in different states
  at 0.684.
  Conformational state and oligomeric assembly dominate the error, not sequence
  divergence, so the template entry is selected under the same state preference
  as a direct structure.
- Template discovery asks PDBe about cluster members carrying a PDB
  cross-reference first and then walks the rest of the membership, because
  neither source alone suffices: UniProt's cross-references lag PDBe by months,
  and a capped walk of a large cluster misses a good template by accident.
  Within two points of the best identity the reviewed Swiss-Prot entry is
  preferred, then resolution — a margin justified by the same-accession
  scatter above.
- The search corrected the catalogue twice. Adenovirus C hexon and fibre are now
  P03277 and P03275, whose sequences are identical to the RefSeq references;
  the accessions previously catalogued were TrEMBL records of other strains
  with no mapped entry. Those two are direct structures, not transfers.

### Four published figures were stale, and the script meant to refresh them

- Every spike contact figure that depends on a propensity scale had drifted
  since the scale tables were checked against their sources. The propensity
  baseline is 0.530 stratified ROC-AUC and not 0.532, its average precision
  0.409 and not 0.407, and the shipped composite's unstratified figure 0.620
  and not 0.619. The stratum-width scan moved in six cells, all of them in the
  three rows that use a propensity scale.
- The cause is localised by what did **not** move: accessibility, RSA,
  protrusion, conservation and glycan shielding are identical to three
  decimals. The one apparent exception, the accessibility-only composite at
  0.644 against a published 0.643, is not an exception — that track falls back
  to the Emini scale on residues the structure does not model, of which spike
  has 174.
- The script that was supposed to regenerate the stratum-width table matched
  tracks by names the benchmark no longer emits (`v0.1 propensity only` for
  what is now `propensity only (pre-structure design)`) and skipped a row it
  could not find rather than failing. Three of the nine rows were therefore
  never refreshed. The replacement treats an unresolved name as an error.
- Every citation of the stale baseline was corrected: four in `BENCHMARK.md`,
  two in `METHODS.md`, three in `OVERVIEW.md`, two in `README.md` and one in a
  module docstring. A document that claims its commands reproduce its figures
  has to be true in the last digit it prints.

### Exposure from a predicted model, for the antigens with nothing deposited

- A third and last structural tier reads exposure from the AlphaFold Protein
  Structure Database (Varadi et al. 2024) when neither the antigen's own
  accession nor a curated relative has a deposited structure. Off by default,
  enabled with `--predicted-structure`, tried only after both experimental
  tiers have failed, and labelled as a prediction in the console, the HTML
  provenance line, the new `structure_tier` column of `antigens.tsv` and the
  Methods paragraph.
- **Measured, against antibody footprints.** The experimental exposure track
  of SARS-CoV-2 spike was replaced by the predicted one and the whole
  772-footprint benchmark re-run. The default composite moves from 0.593 to
  0.586 stratified ROC-AUC and the accessibility-only composite from 0.689 to
  0.663: a predicted model delivers the accessibility component essentially
  intact.
- **Measured, against the track it replaces.** Fifteen catalogued antigens
  have both a deposited structure and a model in the database. Predicted
  exposure agrees with the measured track at a median Spearman of 0.782 over
  the residues the gate keeps, range 0.367-0.946, which is above the 0.738 of
  a homologue transfer and well below the 0.940 of two entries of one protein
  in one conformational state. Ungated the median is 0.704. The gate is what
  separates those two figures: on spike it lifts agreement from 0.613 to
  0.776, on HCoV-229E spike from 0.593 to 0.703, on HKU1 spike from 0.680 to
  0.832. The comparison ships as `episieve calibrate`, so the table can be
  re-run rather than taken on trust.
- The two worst agreements are influenza A nucleoprotein (0.377) and
  adenovirus C hexon (0.430). Assembly explains the first and not the second,
  and the entry below says how that was established.
- **A control that changed the conclusion.** The predicted RSA track reaches
  0.748 at pLDDT ≥ 70 against the experimental track's 0.676, which reads as a
  prediction beating an experiment. Restricting the experimental track to the
  same residues gives 0.727, and at pLDDT ≥ 90 the experimental track reaches
  0.905 against the prediction's 0.887. The rise with the floor is the
  evaluated population — the gate discards disordered loops, and spike's
  footprints sit in the ordered domains — not the prediction. Reported without
  that control the tier would have carried a claim of improvement that does
  not exist.
- Residues below pLDDT 70, AlphaFold's confident boundary (Jumper et al. 2021;
  Tunyasuvunakool et al. 2021), are marked unmodelled and fall back to
  propensity. The gate runs **after** the surface calculation, because a
  low-confidence neighbour still occludes its surroundings in the model that
  was built; dropping its atoms first would report the residues around it as
  more exposed than the model says they are. A whole model is refused below
  the same mean.
- The reach is two antigens of thirty-seven, and that is the result. Four of
  the eight uncovered antigens have a model at all — RSV G, HPIV-1 F and
  HPIV-2 F and HN have none — and two of the four clear the mean floor:
  influenza B M1 at 84.1 and HCoV-229E N at 71.1. Influenza A M2 (68.4, 60 %
  low confidence: the protein is mostly a transmembrane helix) and hMPV G
  (54.4, 65 % very low: a mucin-like glycoprotein) are refused, which is the
  right answer for both.
- **The two worst outliers were diagnosed rather than explained away, and
  the diagnosis found a second failure mode.** Influenza A NP (ρ = 0.377) and
  adenovirus C hexon (0.430) are the only two antigens below 0.59. The monomer
  artefact was the obvious cause and it has a direction, so it was tested: the
  number of copies of the chain in the experimental entry correlates with
  agreement at ρ = −0.575 across the 15 antigens (−0.536 gated), with the
  nine-copy entry (2WFS, NP) worst. It does not cover hexon, whose entry 1P2Z
  holds a single chain — the trimer is generated by symmetry and absent from
  the coordinates, so the experiment was measured on a monomer too.
- Splitting each residue's burial by sequence distance, within one copy of the
  chain so that nothing in it is an assembly effect, found what does: 7 of the
  15 models agree at least 0.05 worse on partners far in sequence than on
  partners near in it, and nothing in the set falls between 0.001 and 0.079. Those seven agree with the experiment at a median 0.613 against 0.788
  for the other eight, the size of the gap correlates with agreement at
  ρ = −0.454, and hexon's gap of +0.231 is the largest in the set. All four
  coronavirus spikes are in that group: a single-chain model of a large
  multi-domain trimer has no trimer to pack its domains against. The two
  causes are independent — copies in the entry and the packing gap correlate
  at ρ = −0.142 — so the tier has two failure modes and not one. pLDDT sees
  neither; the predicted aligned error matrix would see the second, and the
  tier does not fetch it.
- The models are monomers, so glycan shielding falls back to the sequence
  sequon inventory and no conformational patch is grown on a predicted model.
  A patch seeds on the most exposed residues, which is exactly where the
  single-chain artefact is largest, so a patch grown on a monomer would be
  centred on an interface the assembled antigen buries.
- **Two defects found by writing the tests.** A model's residue numbering was
  computed from the entry's `uniprotStart`, but the database numbers a model's
  residues from 1 whatever that field says: the human rhinovirus A polyprotein
  entry begins at UniProt residue 1501 and its mmCIF numbers the same residues
  1 to 21, so every residue was placed at a key the file does not contain and
  the model was discarded as unmappable with nothing to say why. The numbering
  is now read from the coordinates. Separately, the sequence aligned onto the
  reference was the one the metadata reports rather than the one the
  coordinates carry; it is now the latter, since that is the sequence that has
  to be placed correctly.
- A fragment model must place at least 50 residues on the reference, the floor
  both experimental tiers apply to a deposited entry. Twenty-one residues of a
  2164-residue polyprotein is not a surface, whatever its confidence.
- `antigens.tsv` gained `structure_tier` and `structure`. The tier is one word
  — direct, homologue, predicted or none — so a reader working from the tables
  rather than the HTML cannot mistake a prediction for an experiment.
- Fixed in passing: `StructureRecord.tier` reported a structure re-numbered
  through the antigen's **own** entry as a homologue transfer. The coordinates
  are the antigen's and only the residue numbers came through an alignment, so
  the tier is now direct. Influenza A M1 was the visible case. The same
  mistake had been made in the first calibration pass, which filtered on the
  presence of a homology rather than on the tier and so left every re-numbered
  antigen out of the comparison.
- Fixed in passing: an antigen whose UniProt entry annotates a different
  isolate was warned that "exposure is re-numbered through" that entry before
  the tier was known, so a run that then fell back to a relative, or to a
  predicted model, carried both that sentence and "exposure transferred from"
  another accession. One of the two was always false. The note now waits until
  the tier is settled and is emitted only when the re-numbering is what
  actually carried the exposure.

### A calibration that could not be re-run, and the defect that hid in it

- `episieve calibrate` ships all three comparisons that justify the
  substituted structural tiers. `--tier predicted`, the default, runs the
  shipped predicted tier against every antigen whose own deposited structure
  can referee it and prints the per-antigen rows, the median against the
  transfer bands, and the correlation between agreement and the number of
  copies of the chain in the deposited entry; `--burial` adds the
  sequence-distance split. `--tier transfer` scores the 18 curated homologous
  pairs, with the identity correlations the tier's central claim rests on.
  `--tier control` compares deposited entries of one accession, the ceiling
  the other two are read against. Every figure in the two
  structural-substitution chapters of `docs/BENCHMARK.md` is this command's
  output.
- The transfer and control pair lists move into the package with the code, so
  the calibration is a command and not a description of one. Both reproduce
  their published figures exactly — median ρ 0.738 over 18 transfers, range
  0.568–0.937, exposed/buried 0.787, MAE 0.109, protrusion 0.797, identity
  against agreement r = +0.152 and +0.040 — which also confirms that the
  transfer calibration never had the ranking defect described below.
- **The same-accession control has drifted, because it is the one figure that
  can.** It takes the best-covering entries of each accession from PDBe, so
  new depositions enter it. The same-state band reads 0.940 over 55 pairs
  against the 0.951 over 52 first published; the three new pairs are all
  same-state. The different-state band is unchanged at 0.684, which is the
  half of the result the transfer tier's design depends on. Every citation of
  0.951 was corrected, and the chapter now says that this number is expected
  to move and the conclusion is not.
- Moving the predicted tier's calibration in found a defect in its
  arithmetic. That script ranked with `argsort(argsort(x))`,
  which hands every element a distinct rank and settles ties by position in
  the array. Relative accessibility has ties — buried residues share a value —
  and the burial counts and chain counts the outlier analysis correlates are
  small integers whose comparisons are mostly ties, so the published figures
  depended in part on the order the antigens happened to be listed in. The
  module ranks with averaged ties, which is the definition the coefficient is
  stated for, and a test pins that the two rankings disagree on this data
  rather than merely differing in tidiness.
- **Twenty-one of the thirty agreement figures moved, none by more than
  0.009, and two conclusions changed.** The medians are 0.704 ungated and
  0.782 gated, not 0.703 and 0.778; thirteen of the fifteen antigens moved in
  at least one of their two columns, the largest single change being hexon's
  gated figure at 0.480 against a published 0.489, and only HCoV-HKU1 N and
  SARS-CoV-2 spike are unchanged in both. The chain-count correlation is
  −0.575 and not −0.62. The burial split, recomputed over all fifteen
  antigens rather than the six the script sampled, overturned the claim that
  only hexon carries a packing gap: seven do, and the four coronavirus spikes
  are among them. No figure moved enough to change a decision the tool makes,
  which is the point — the defect was invisible from the outputs and had to be
  found in the code.
- The lesson is the one the stale-figures entry above records, arriving a
  second time: a figure produced by a script that does not ship is a figure
  nobody can check, including its author. All three calibrations now run from
  the package.

### The conservation term, and two filters

- `--unit escape` now prints the shortlist test pooled across the antigens
  scored in the same invocation, as well as per antigen. One antigen's
  shortlist is a dozen peptides on a few hundred residues and cannot resolve
  the size of shift at issue; summing the observed hits and the per-draw hit
  totals gives a joint one-sided permutation test, since each antigen's draws
  are independent of every other's. The accessibility-matched null exists only
  for antigens with coordinates, so it is pooled over that subset and reported
  with its own observed density and antigen count rather than compared against
  an observed density taken over all of them.

- `--unit escape` scores per-residue tracks against positions named by
  mutagenesis and antibody-escape mapping — IEDB discontinuous records that
  cite no PDB entry, which the footprint benchmark discards. Four antigens
  carry enough to use.
- **Measured, and the premise holds in sign:** variability separates
  escape-annotated positions from the rest at a stratified ROC-AUC of 0.550 on
  SARS-CoV-2 spike and 0.529 on influenza A haemagglutinin, so conservation
  ranks them below average. The effect is small. The temporal drift term,
  built to mark sites under escape pressure, reaches 0.481 and is listed among
  the unvalidated components.
- **Measured, and the premise fails at the level the tool reports:** pooled
  over four antigens the default shortlist is 1.35 times as dense in
  escape-annotated positions as same-length windows drawn anywhere, and 1.14
  times as dense as windows matched on accessibility. One of the eight
  per-antigen tails clears 0.05 — influenza B haemagglutinin, enriched against
  the uniform null at p = 0.033, which is what eight tests produce by chance
  about a third of the time — and nothing else approaches it at this sample
  size; the effect the design intends is absent.
- `--min-conservation FRAC` imposes a hard floor on a candidate's mean
  conservation. Off by default, and not presented as escape protection: escape
  substitutions are rare variants a few hundred homologues cannot resolve, and
  influenza A haemagglutinin yields no candidate at any floor from 0.90 up.
- `--avoid-escape` drops candidates more than a sixth of whose residues carry
  an escape annotation. On spike that leaves 4 of 12 candidates at a fifth of
  the accessibility-matched density. It cannot be validated on the records that
  define it, which every report using it states, and an antigen with no records
  is reported as unstudied rather than safe.

### Structure selection

- The biological assembly is now a selection criterion: the number of copies
  each antigen forms is read from the first clause of its UniProt SUBUNIT
  annotation (20 of 37 state one), and coverage is compared to within 5 % of
  the best entry on offer so the criterion can act.
- **Measured:** the entry chosen is unchanged for all 23 antigens with a direct
  structure, and the footprint benchmark is identical either way. Kept as a
  guard against a latent failure rather than claimed as an improvement.
- The provenance line states the assembly, and a run whose entry holds fewer
  chains than the annotation states is warned.

### Packaging, and what a fresh install actually delivered

- **Biopython is now a declared dependency.** It was imported lazily inside
  the functions that need it and declared nowhere, so `pip install episieve`
  in a clean environment produced a tool whose structural tier, chemical
  liability screen and local-alignment screen all failed at first use.
  **Measured** in a clean virtual environment with only the declared
  dependencies: SARS-CoV-2 spike scored 0.866 against the documented 0.870,
  because exposure had silently fallen back to propensity, which this
  document's own benchmark puts at chance. The structural tier is the one
  component shown to carry information, so an install without it is not a
  lighter version of this tool but a weaker one.
- A missing dependency is now reported as an action. `no structure used (No
  module named 'Bio')` has become `no structure used (biopython is not
  installed; run `pip install biopython` and re-run)`, with the
  distribution name rather than the import name, because `pip install Bio`
  installs an unrelated package.
- Warnings that mean a whole tier did not run are printed to stderr beside the
  progress line, not left in a column of `antigens.tsv`. Ordinary caveats stay
  in the notes, because printing every note trains a reader to ignore the ones
  that matter.
- A test now parses every import in the package and fails if one is not
  declared in `pyproject.toml`, so this class of defect fails in the repository
  rather than in somebody's install. PyPI classifiers added; no repository URL
  is claimed, since none exists yet.
- The `--fasta` route now says what it has to say on the console. It has no
  progress hook, so its warnings went only to the notes column, and a user
  screening their own antigen as a single sequence read `cons 1.000` with
  nothing to tell them that a one-record alignment gives 1.000 in every column
  by construction. That case is now its own message, in both routes, saying
  the conservation term carries no information rather than that it is
  "unreliable".
- Every command the documentation tells a reader to run was executed from a
  clean install of the built package: `list`, `screen` over the catalogue, the
  core panel, `screen --fasta`, and the three benchmark units. The core panel
  returns 57 candidates and the escape and patch chapters reproduce their
  published figures to the digit through the installed console script, which
  is what the reproducibility claim at the top of `docs/BENCHMARK.md` asserts.
- The methods paragraph no longer describes a glycan cone that was not
  projected. The clause was written for every run, so an antigen with no
  coordinates reported a geometric calculation that had not been performed;
  the run now states which antigens had coordinates and which were marked on
  the sequon triplet alone, and gives the count of sequons the entry annotates.

### Corrections

- The reference accession was being silently replaced. The reference was
  guaranteed to be in the alignment set by **sequence**, not by accession, so
  where a harvest returned the same molecule a second time under a different
  accession no record carried the reference accession, and the alignment took
  its frame from whichever record came first. **Measured** over the 11
  harvests cached at the shipped settings: 5 held the reference molecule under
  a second accession and so were affected — the NCBI protein database returns
  the Swiss-Prot copy of a RefSeq reference under its own `sp|` accession,
  which is the usual way this arises — and 4 of those 5 took their frame from a
  genuinely different sequence — HCoV-HKU1 spike was numbered
  against a 1351-residue strain in place of the 1356-residue reference, and
  diverged from it at residue 2, so every coordinate reported for that antigen
  was wrong. Influenza B M1 and HCoV-229E N kept their length but carried 4 and
  10 substituted positions. No published measurement in `docs/BENCHMARK.md`
  used an affected antigen. Membership is now tested on the accession, the
  duplicate gives way so that the depth is unchanged, and an alignment whose
  reference is absent raises rather than substituting one.
- A structural track was being placed at reference positions using the
  numbering of the UniProt accession the entry is deposited under, which
  assumes the catalogued entry and the RefSeq reference are the same sequence.
  **Measured** against all 37 antigens: 12 have an entry that differs from the
  reference, and for 11 of those the numbering still coincides, but influenza A
  haemagglutinin's entry P03452 is 565 residues against a 566-residue reference
  with the deletion at reference position 145, so 421 of 566 positions of the
  catalogue's second most studied antigen were displaced by one residue, across
  the whole HA1 head. The antigen's own entry is now aligned to the reference
  and the SIFTS map composed with that alignment, by the mechanism that already
  carries a relative's entry; the report distinguishes re-numbering from
  transfer, because re-numbering substitutes nothing. The topology tier had
  been doing this correctly since it was written, and its docstring names this
  very entry, which is where the discrepancy was found.
- UniProtKB entries are fetched from the EBI Proteins API when UniProt's own
  endpoint does not answer, and the curated feature table is cached on disk.
  Both serve the same records, under different key names and with the feature
  kinds spelled differently, so both schemas are normalised before any module
  reads them. An outage of UniProt alone was enough to take the structural
  tier with it, because the accession's sequence is what the entry's numbering
  is checked against, and worse, to demote every antigen's surface mask to the
  hydropathy heuristic. That mask is not an annotation: it is the set of
  residues a candidate may be called on, and the set the propensity percentile
  is calibrated over. **Measured** over the catalogue, with the mask as the
  only thing that differs: see `docs/BENCHMARK.md`, "The surface mask had no
  second source". The run already warned when topology came from the
  heuristic; what it could not say was that the annotation existed and had not
  been reached.
- A picornavirus structural polyprotein now carries an explicit surface span
  in the catalogue. UniProt annotates the whole rhinovirus A precursor as
  cytoplasmic, which is correct about the infected cell and wrong about the
  particle: the precursor is cytosolic throughout replication while the capsid
  proteins cleaved out of it form the exterior. Read literally the annotation
  left the 2164-residue chain with **one** accessible residue and the antigen
  with no candidates at all — one of the fourteen catalogued viruses returned
  nothing, and said only that no accessible stretch of eight residues existed.
  The span is residues 70–866 of `NP_042288.1`, being VP2, VP3 and VP1, which
  build the icosahedral shell; VP4 (2–69) lines the inner surface and the
  non-structural proteins never appear on a particle. Positions stay in the
  reference's frame, only the mask changes, and the run states the substitution.
- Collection dates are cached on disk, keyed on the unversioned accession
  because that is what GenPept's ACCESSION line carries and what the caller
  matches on. They were the one input re-fetched in full on every run, as
  GenPept flat files — a few hundred kilobytes per
  hundred accessions against a few kilobytes for the same records as FASTA —
  so a re-run of the catalogue spent most of its time re-reading dates it
  already knew. The cache distinguishes "fetched, carries no date" from "not
  yet asked", because conflating them would re-fetch the dateless majority of
  some harvests every time, and leaves an accession the server did not mention
  unknown, so a truncated response cannot freeze a record as undatable.
- The length window is now part of the harvest query, not only of the records
  that come back. Applied afterwards it let the record quota fill with
  fragments: human metapneumovirus fusion protein returned 400 records of
  median length 175 against a 539-residue reference, 2 fell inside the window
  and one survived de-duplication, so conservation for the principal hMPV
  antigen came from a single sequence. **Measured** by re-taking every harvest:
  19 of 37 antigens have a deeper set, none a shallower one, and no antigen is
  left under five sequences (hMPV F 2 → 119, rhinovirus A polyprotein
  221 → 332, adenovirus C hexon 34 → 102). The cache key records the constraint, so a harvest taken
  before it is not served to a run that asks for one taken with it.
- `--min-conservation` never reached the `--fasta` route: a user screening
  their own sequences got the unfiltered shortlist with no indication that the
  floor had been dropped. That route also ignored the conservation weighting
  and never ran developability or self-similarity. All four now apply, and the
  options that route genuinely cannot honour — `--avoid-escape`,
  `--conformational`, `--glycan-penalty` and `--allele-frequencies` without
  `--with-tcell` — are named in the run's warnings instead of passing in
  silence. Found by the end-to-end command-line tests added with them, which
  are the first tests to run the entry point rather than a module.
- Residue codes are upper-cased when a FASTA is parsed. No aligner reachable
  from this environment was found to emit lower case, so this closes a hazard
  rather than a measured failure: a soft-masked stretch would otherwise be read
  as unknown codes, scored at the scale mean by every propensity table and
  counted as a gap by the conservation statistics, all without a warning.
- Two propensity tables were wrong and are now pinned by value-for-value
  regressions against their AAindex entries. The Emini surface-probability
  table had asparagine and aspartate transposed and glutamate carrying
  arginine's value. The flexibility table was labelled Karplus & Schulz (1985)
  and is in fact the normalised flexibility of Vihinen et al. (1994); the
  attribution is corrected throughout.
- Two template notes stated the wrong organism and are corrected against
  UniProt: P16071 is HPIV-1 Washington/1957, not Sendai virus, and P06828 is
  HPIV-3 Wash/47885/57, not bovine respirovirus 3.
- Panel cross-reactivity no longer requires `--self-similarity`; the human
  columns are left blank when the proteome was not screened, rather than
  written as zero.
- Conformational-state warnings are raised only where PDBe distinguishes the
  states for that protein, so nucleoproteins and capsid proteins are no longer
  warned about for not being prefusion.
- A PDBe 404 for an unmapped accession is reported as "no PDB entry maps to
  this accession" rather than raised as an HTTP error, which is what kept the
  transfer tier from firing.

### Other

- Every file a run writes now names its author in its own metadata: the
  `Author` key for PNG and PDF, the Dublin Core `Creator` for SVG, and a
  `meta` element in the head of `report.html`. A figure leaves the run
  directory as soon as it goes into a manuscript, and the page is served on
  its own, so the attribution has to be inside the file. The key each writer
  accepts is held in one place, `report.file_metadata`, because a key a writer
  does not know is either dropped in silence or raised on.
- `epitopes.tsv` now carries the quantities the report describes in prose and
  the table had been leaving out: measured relative solvent accessibility, CX
  protrusion and which tier they came from, glycan shielding with the number of
  sequons in the candidate and how many of those the entry annotates, and the
  drift term with its penalty. Only exposure enters the score; the rest are
  reported, and a column a reader cannot find in the table cannot be checked.
  An unmodelled residue leaves exposure blank rather than zero, which would
  read as measured and buried.
- The methods paragraph no longer claims the human proteome was searched when
  it was not. A self-similarity holder is created for the panel
  cross-reactivity pass alone, with its human fields at their defaults, and the
  paragraph was written from it: every run with more than one antigen and
  without `--self-similarity` reported "not screened (0 proteins, 0.00 million
  residues)" and "uniformly random k-mers match this proteome at ." inside a
  sentence that otherwise reads as a result. The human clause is now emitted
  only when a proteome was read, and the panel comparison has a clause of its
  own.
- An N-linked sequon that coincides with a `CARBOHYD` feature in the antigen's
  UniProtKB entry is now marked as observed, the features being mapped into the
  reference frame through the same pairwise alignment the structural tracks
  use. The mark is reported and never scored, and **no figure in
  `docs/BENCHMARK.md` moves**: a site is annotated because somebody looked, so
  letting annotation raise an occupancy prior would weight the best-studied
  antigens against themselves and make an unstudied antigen's sequons look
  unoccupied. All 22 sequons of SARS-CoV-2 spike are annotated in P0DTC2 and 6
  of 8 on influenza A haemagglutinin, the two others being present in the
  reference isolate and not in the isolate the entry describes.
- Ablation track labels no longer carry a release number: `composite
  (default)`, `composite minus structure`, and so on.
- The Methods paragraph names the antigens it was written for, with their
  reference accessions, up to ten and then by pointing at `antigens.tsv`. A
  methods paragraph that does not say which sequences were screened cannot be
  used as one.
- The IEDB discontinuous query lives in one module, `episieve.iedb`, shared by
  the benchmark that reads those records as ground truth and the filter that
  reads them as a constraint — which is also where the note that the two cannot
  be combined belongs.
- A script of `analysis/` whose input is absent now refuses and names what to
  build, instead of printing a result with nothing in it. Two did the latter.
  The docking-benchmark scorer printed every heading and a row of zeroes when
  the feature records were missing, which a reviewer could read as a failed
  reproduction rather than as a missing input; the feature run itself wrote one
  error record per case and exited successfully when the coordinate archive was
  not unpacked. A third script already refused but did not say how to build
  what it wanted, and now does. Every script under `analysis/` was then run
  against an empty work directory to see which of the three things it does:
  all forty-seven now refuse, fail on the first open or on a missing argument,
  or need no work directory at all, which six of them do.
- The suite gained the first end-to-end tests of the command line itself, and
  four controls that are skipped where there is no network; pyflakes clean.
  How many tests there are is not recorded here, because the figure is stale
  one commit after it is written and `python3 -m pytest -q` prints the
  current one.

## 0.2.0

Structure, glycan and patch tiers; the quantitative IEDB benchmark; practical
filters and population coverage. See `docs/BENCHMARK.md` for the measurements
that set the defaults, including the three negative results that removed the
glycan penalty from the ranking, cleaned the footprint label set and left the
component weights untuned.

## 0.1.0

Sequence acquisition, alignment, conservation, five published propensity
scales, membrane topology, composite scoring and the report.
