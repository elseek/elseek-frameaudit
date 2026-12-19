# EpiSieve

Automated epitope-centric antigen screening for respiratory viruses.

This document describes the package on its own terms. The study this
repository was released for reads structures through that package and is
described in the README at the top of the repository.

**Kwangkook Lee**

Given a virus or a panel of viruses, EpiSieve returns a ranked list of
candidate B-cell epitopes and the antigens that carry them. It retrieves
sequences from public databases, aligns them, measures per-residue conservation
across circulating strains with redundancy and antigenic drift accounted for,
scores antigenic propensity with five published methods, measures surface
exposure from a solved structure where one exists, maps the N-glycan shield,
restricts candidates to the regions of the protein accessible to antibody, and
optionally adds MHC class I/II binding predictions from IEDB. Where coordinates
exist it can also grow discontinuous surface patches, for the conformational
sites a sliding sequence window cannot express.

Every reported value traces to a published method and a specific sequence
record; the ranking contains no trained model.

The ranking is measured, not asserted. Against 772 antibody footprints from 919
solved complexes of SARS-CoV-2 spike, the position-stratified ROC-AUC is 0.593
for the composite against 0.530 for the classical propensity scales alone, and
structure-measured accessibility is the strongest single component at 0.689.
Conformational patches are measured the same way, one footprint at a time
rather than against their union. Several findings came back negative and the
software changed accordingly: `docs/BENCHMARK.md` has the figures, the
controls, and what the benchmark cannot settle.

---

## Install

```bash
git clone <repository-url> && cd elseek-frameaudit
pip install -e ".[figures]"
```

Requires `numpy`, `requests` and `biopython`. Biopython is a hard requirement,
not a nicety: the structural tier, the chemical-liability screen and the
local-alignment step all run through it, and without it a run still completes
but reports a different shortlist from the one this document describes — it
will say so on stderr and in the `notes` column. `matplotlib` (the `figures`
extra) is genuinely optional and only draws the per-antigen figures.

Python ≥ 3.9 is declared and nothing in the code contradicts it; 3.11 and 3.13
are the versions the test suite has actually been run on.

An external aligner is optional but recommended. MAFFT, MUSCLE or Clustal
Omega is used if one is on `PATH`; otherwise MAFFT at the EBI, and failing that
a built-in reference-anchored pairwise aligner.

```bash
apt-get install mafft          # or: conda install -c bioconda mafft
```

Network access is needed for NCBI (`eutils.ncbi.nlm.nih.gov`) and UniProt
(`rest.uniprot.org`); `--with-tcell` additionally requires IEDB
(`tools-cluster-interface.iedb.org`).

---

## Quick start

```bash
# What is in the catalogue
episieve list

# Screen the surface antigens of the core respiratory panel
episieve screen --viruses core --roles surface --out results/

# One antigen, with T-cell predictions
episieve screen --viruses sars2 --genes S --with-tcell --out results/

# Your own sequences: first record is the reference, the rest the conservation set
episieve screen --fasta my_antigen.fasta --out results/

# Check a substituted structure against the one it stands in for
episieve calibrate
```

Output directory:

| File | Contents |
|---|---|
| `report.html` | Rankings, per-antigen detail, figures, methods |
| `epitopes.tsv` | Every candidate epitope with all component scores, measured exposure and protrusion, glycan shielding and sequon counts, chemical liabilities and the self-similarity screen |
| `antigens.tsv` | Antigen-level ranking |
| `patches.tsv` | Conformational patches, with `--conformational` |
| `candidate_peptides.fasta` | Top peptides, ready for synthesis or further analysis |
| `tracks/*.tsv` | Per-residue values for every profile |
| `figures/*.png` | Topology, propensity, conservation, MHC promiscuity |
| `methods.txt` | A methods paragraph describing the run that produced it |

---

## How it works

**1 · Acquisition.** Each catalogue antigen is anchored to a RefSeq reference
protein, which defines the coordinate frame for everything downstream.
Homologues of the same protein are harvested from NCBI (or UniProt), gated to
within ±25 % of the reference length to drop partial records, and de-duplicated.
The length window is part of the query, not only of the records that come back:
applied afterwards it let the record quota fill with the partial sequences that
genotyping studies submit, and hMPV F — a 539-residue antigen whose database
has a median record length of 175 — ended up with one unique sequence instead
of 119.

**2 · Alignment and conservation.** Sequences are aligned, then for every
residue of the reference EpiSieve computes Shannon entropy, consensus,
identity-to-reference, gap fraction and Wu–Kabat variability. Conservation is
`1 − H/H_max` with `H_max = log2(min(20, n_observed))`. Normalising against the
number of observations rather than a flat `log2(20)` prevents a shallow
homologue set from being reported as artificially conserved.

Sequences are weighted, because a database is not a sample of circulating
diversity: an outbreak cluster submitted thirty times would otherwise make
whatever it carries look invariant. Henikoff position-based weights replace the
record count with the Kish effective sample size — for influenza A HA, 130
records are worth an effective 67 and mean conservation falls by 0.051; for
SARS-CoV-2 spike, 283 are worth 274 and nothing changes. Both are reported.

Collection dates then split the set into recent and historical cohorts, so the
output distinguishes a site conserved among co-circulating strains from one
stable across years. The difference enters the score as a drift penalty. Where
the retrieved set spans subtypes the split confounds date with subtype, so mean
identity below 0.80 raises a warning.

**2b · Structure.** Where a solved structure of the antigen exists, exposure is
measured rather than inferred: relative solvent accessibility by Shrake–Rupley
against the Tien maximum, and the CX protrusion index, both from the updated
mmCIF with per-residue SIFTS mapping. A single PDB-to-UniProt offset is not
safe — on 4JHW it reported RSV F antigenic site Ø as buried, which cannot be
true of a site D25 binds; per-residue mapping gives 0.446 against a structural
mean of 0.209. Bound Fabs and receptors are removed first, so exposure is what
an antibody meets on the free glycoprotein; all copies of the antigen are kept,
because burial at an oligomer interface is real. For class I fusion proteins the
conformational state is read from curated PDBe titles, never guessed from
geometry, and defaults to prefusion. Where the UniProt entry the coordinates
are filed under annotates a different isolate from the RefSeq reference — true
of twelve of the thirty-seven antigens — the entry is aligned to the reference
and the SIFTS map composed with that alignment, rather than the two numberings
being assumed to agree: influenza A HA's entry is one residue shorter than its
reference, with the deletion in the HA1 head, which displaces 421 of 566
positions.

**2b′ · Exposure from a relative.** Fourteen of the thirty-seven catalogued
antigens have no structure filed under their own accession, and for them the
best-measured component of the score would simply be missing. Where a close
relative is solved — the same protein from another strain, lineage or serotype —
its coordinates are read in the antigen's own numbering, by composing a global
alignment with the entry's SIFTS table, and the transfer is named in the report.
What this costs was measured, not assumed: 18 homologous pairs in which both
members have their own structure agree at a median Spearman ρ of 0.738 on
relative accessibility, and **agreement does not depend on identity** between
0.31 and 0.98 (r = +0.15). The 55-pair same-accession control says why — two
entries of one protein in one state agree at ρ = 0.940, in different states at
0.684. Conformational state and oligomeric assembly dominate, not sequence
divergence, so the template entry is chosen under the same state preference as
a direct structure. Templates below 60 % identity, or covering less than half
the reference, are refused. `--no-transfer` turns it off.

**2b″ · Exposure from a predicted model (optional).** Eight antigens have
nothing in either experimental tier, and their accessibility term falls back
to propensity, which benchmarks at chance. `--predicted-structure` adds a
third and last tier for exactly those: an AlphaFold model (Varadi et al.
2024), tried only after both experimental tiers have failed, and named as a
prediction in the console, the HTML, the `structure_tier` column of
`antigens.tsv` and the Methods paragraph. What it costs was measured the
hard way: spike's experimental exposure track was replaced by its predicted
one and the whole 772-footprint benchmark re-run, which moves the default
composite from 0.593 to 0.586 stratified ROC-AUC and the accessibility-only
composite from 0.689 to 0.663. Agreement with the exposure track it replaces
was measured on all fifteen antigens that have both: median Spearman 0.782
over the residues the gate keeps, above the 0.738 of a homologue transfer and
below the 0.940 of two entries of one protein in one state. `episieve
calibrate` re-runs that comparison. It also found that the tier has two
failure modes rather than one: assembly, which the number of copies in the
deposited entry tracks at ρ = −0.575, and domain packing, which no
confidence score can see — 7 of the 15 models bury a residue wrongly with
respect to partners far away in sequence while getting its near neighbours
right, all four coronavirus spikes among them. Residues below pLDDT 70 are
marked unmodelled and fall back to propensity — after the surface is computed,
not before, because a low-confidence neighbour still occludes its
surroundings in the model that was built — and a model whose mean falls below
the same floor is refused whole. The database serves one chain, so glycan
shielding falls back to sequence and no conformational patch is grown on a
predicted model. The tier reaches two antigens of thirty-seven: four of the
eight have a model at all, and influenza A M2 (60 % low confidence, mostly a
transmembrane helix) and hMPV G (65 % very low, mucin-like) are refused,
which is the right answer for both.

**2c · Glycan shield.** Asn-X-Ser/Thr sequons are located and, with
coordinates, shielding is projected as a distance-graded cone about the local
outward surface normal. On spike this recovers all 22 sites reported by Watanabe
et al. (2020). A sequon that coincides with a `CARBOHYD` feature in the
antigen's UniProtKB entry is marked as observed rather than predicted; the mark
is reported and never scored, because a site is annotated when somebody looked
and letting that raise an occupancy prior would make an unstudied antigen's
sequons look unoccupied. Shielding is reported for every candidate but does not
enter the score by default: measured against antibody footprints it carries no
information about which exposed residues antibodies reach. `--glycan-penalty`
applies it anyway.

**2d · Conformational patches (optional).** A sliding sequence window cannot
express a site assembled from distant parts of the chain, which is most
neutralising epitopes on a class I fusion glycoprotein. With `--conformational`,
every exposed ectodomain residue seeds a patch of the nearest 17 surface
residues within 18 Å and within a 120° cone about the local outward normal —
the measured median size and centroid-to-edge distance of 772 antibody
footprints, so the geometry comes from data rather than from taste. Patches are
scored on conservation and measured accessibility, with no propensity term, and
reported as the sequence segments they span.

**3 · Topology.** Most antigens in the catalogue are membrane glycoproteins,
and propensity methods applied to the whole chain will nominate peptides in the
cytoplasmic tail. Curated
`Signal` / `Transmembrane` / `Topological domain` features are read from
UniProtKB and used to partition the chain; the entry length must match the
reference or the annotation is rejected. Where no curated entry exists, a
Kyte–Doolittle heuristic is used instead and labelled as such in the output.
Because the orientation comes from the annotation, type-I (influenza HA,
SARS-CoV-2 S, RSV F) and type-II (influenza NA, RSV G) anchors are both handled
correctly.

**4 · B-cell propensity.** Five scales are computed as per-residue profiles:
Parker hydrophilicity, Emini surface accessibility, Vihinen flexibility,
Kolaskar–Tongaonkar antigenicity and Chou–Fasman β-turn propensity. Each is
converted to a robust z-score (median/MAD, so a transmembrane helix cannot
compress the rest of the protein), combined as a weighted mean, and
re-standardised so the threshold is in interpretable units.

**5 · Region calling.** Residues above a percentile of the combined profile are
merged into regions. Both the calling and the percentile calibration are
confined to surface-accessible residues; otherwise a hydrophilic cytoplasmic
tail competes with the ectodomain and suppresses it.

**6 · T-cell binding (optional).** MHC binding is a learned function, so
EpiSieve delegates it to IEDB rather than reimplementing it. Results are reduced
to a per-residue *promiscuity* track: how many reference alleles have a
predicted binder covering that residue. If IEDB is unreachable the run records
that fact and proceeds on the remaining evidence; no value is imputed.

**7 · Scoring.** Components are combined with a weighted geometric mean rather
than a weighted sum, so that a near-zero on any one axis constrains the
composite instead of being averaged away. Kyte–Doolittle hydropathy and
antigenic drift are applied multiplicatively.

Conservation is used directly; antigenicity is a logistic transform of a
standardised score. Accessibility comes from coordinates where a structure was
resolved, and from propensity otherwise, with the source recorded on every
epitope. In the inferred case it is standardised within the protein rather than
compared to Emini's published cut-off of 1.0. That cut-off is a decision rule,
and because the statistic is a product over the window divided by 0.37ⁿ, every
surface-exposed candidate clears it by one to two orders of magnitude, which
would pin the term at 1.0 for all of them.

```
composite = GM(conservation, antigenicity, accessibility, [MHC promiscuity])
            × hydropathy_penalty × drift_penalty
antigen_score = mean(top 3 epitope composites) × mean conservation
```

### Runtime

Without `--with-tcell` a run is dominated by downloads: the core panel's ten
surface antigens take a few minutes on a cold cache and seconds on a warm one
(`--cache`, on by default). Alignment is not the bottleneck: MAFFT handles
these sets in seconds, and the built-in fallback aligner is vectorised
(a 1273 x 1270 pairwise alignment takes about 0.07 s).

`--with-tcell` is substantially slower. IEDB is a shared public service and
submissions are queued, so expect several minutes per allele per antigen; a
222-residue protein against three alleles took about 15 minutes in testing.
Scope it accordingly: screen first without T-cell predictions, then
re-run `--with-tcell` on the handful of antigens worth the wait, and prefer
`--alleles-i`/`--alleles-ii` over `--reference-panel` unless you need the full
25-allele coverage.

---

## Does it find real epitopes?

### Measured against curated assay data

`episieve benchmark --viruses sars2 --genes S` scores every component against
the IEDB. Two label sets are used, because they answer different questions:
positive **and negative** B-cell assays on synthetic peptides, and antibody
footprints read off solved complexes. Labels come from assay results only;
residues with no assay are excluded, rather than counted as negatives, which is
the usual shortcut and inflates every figure.

Only records citing a solved structure are used as footprints: IEDB files
escape-position annotations under the same heading, and for spike those 671
records have a median of 3 residues against 17 for the 867 that cite a
structure. Stratification is not optional either — position along the chain
alone reaches 0.244 unstratified, further from chance than any method tested,
because footprints crowd into the N-terminal and receptor-binding domains.

Position-stratified ROC-AUC on 772 spike footprints (919 structures, 687
antibodies; 486 contacted and 787 never-contacted residues):

| track | stratified ROC-AUC |
|---|---|
| accessibility term alone | **0.689** |
| CX protrusion alone | 0.684 |
| relative solvent accessibility alone | 0.676 |
| composite, shipped default | 0.593 |
| composite with the glycan penalty applied | 0.547 |
| propensity scales only (v0.1) | 0.530 |
| single propensity scales | 0.480–0.531 |
| conservation alone | 0.471 |
| glycan: unshielded fraction | 0.445 |
| control: position in chain | 0.456 |

Stable from 15- to 200-residue strata; the full scan is in the document.

- **Structure-measured accessibility is the one component with demonstrated
  value**, and it is what lifts the composite above the propensity baseline. On
  the peptide assays it is weaker than propensity, as it should be: a synthetic
  peptide has no tertiary structure for it to measure.
- **The classical scales perform near chance** — 0.39 to 0.64 across both label
  sets, with no scale consistently ahead — reproducing Blythe & Flower (2005) on
  data that did not exist when they published it.
- **Four findings came back negative.** Pooled escape annotations were
  polluting the footprint labels, and removing them *widened* the gap the
  structural terms close. The glycan penalty has no measurable support, in three
  independent forms including parameter-free distance to the nearest sequon, so
  it is now reported rather than applied. Preferring the entry that holds the
  antigen's stated biological assembly — a criterion the transfer calibration
  argues for and the selector had never been given — changes the chosen entry
  for none of the twenty-three antigens with a direct structure, so it is kept
  as a guard against a latent failure rather than claimed as an improvement.
  And raising the accessibility weight
  improves the benchmark monotonically with no interior optimum, which is why
  the weights are **not** tuned on it: doing so would mean discarding the
  conservation criterion the tool exists to apply. Conservation is
  *counter*-predictive on both label sets, which is expected — conserved sites
  are immunologically subdominant, and neither label set measures breadth.

`docs/BENCHMARK.md` has the full tables, the confounder analysis, and the
limits.

### The conservation term, measured against escape annotations

Conservation carries the largest single weight, 0.30, and the two label sets
above cannot test it: a footprint records where an antibody reached, not whether
the virus can afford to change there. The records the footprint filter discards
*can*. IEDB's discontinuous records that cite no structure are alanine scans,
mutagenesis panels and escape selections, each naming a position at which
substitution altered antibody binding, and four catalogued antigens carry enough
of them to use (spike 445 annotated positions of 1273; influenza A HA 221 of
566; OC43 spike 43 of 1353; influenza B HA 44 of 584).

Per residue, stratified in 50-residue windows, the premise holds in sign on both
large label sets: variability separates escape-annotated positions from the rest
at 0.550 (spike) and 0.529 (HA), so conservation ranks them below average. The
effect is small, and the temporal drift term — built to mark sites under escape
pressure — reaches 0.481, which is nothing.

At the level the tool reports, it fails. Pooled over the four antigens (40
epitopes, 461 residues, 4000 permutation draws each), the default shortlist is
**1.35 times as dense** in escape-annotated positions as same-length windows
drawn anywhere on the chain, and 1.14 times as dense as windows matched on
accessibility. One of the eight per-antigen tails clears 0.05 — influenza B HA,
enriched against the uniform null at p = 0.033, which eight tests produce by
chance about a third of the time — and nothing else approaches it at this sample
size. The effect the design intends is absent either way: a 0.30 weight does not
pull a candidate off an antigenic loop, because exposure and propensity pull
towards the same loops escape mapping studied.

Two filters follow from that, both off by default. `--min-conservation F`
imposes a hard floor, which is a legitimate strain-coverage constraint but not
escape protection — escape substitutions are rare variants that a few hundred
homologues cannot resolve, and influenza A HA yields no candidate at any floor
from 0.90 up. `--avoid-escape` uses the annotations themselves, dropping a
candidate more than a sixth of whose residues carry one; on spike that leaves 4
of 12 candidates at a fifth of the matched density. It cannot be validated on
the records that define it, which the report says, and an antigen with no
records is reported as unstudied rather than safe.

### Conformational patches, measured against single footprints

Patches are compared with each of the 772 spike footprints individually, since
their union covers 486 residues in two domains and a patch placed anywhere
there would overlap it. The best-matching patch per footprint reaches a Jaccard
index of 0.38 (IQR 0.31–0.46), and sequence fragmentation agrees without having
been fitted — a median of 8 segments per patch against 8 per footprint.

Ranking them (199 patches, hit at Jaccard ≥ 0.30, stratified by seed position):

| track | ROC-AUC | stratified |
|---|---|---|
| control: observed contacts | 0.906 | 0.849 |
| CX protrusion alone | 0.644 | 0.664 |
| accessibility term alone | 0.619 | 0.639 |
| patch score, shipped default | 0.583 | 0.620 |
| conservation alone | 0.316 | 0.449 |

The first row is a positive control read from the same records as the labels,
and it has to be high or the measurement would be broken. The last is the point
worth keeping: conservation ranks antibody footprints *below* chance, within
position strata, because the repertoire concentrates on variable immunodominant
surface — which is exactly the surface a search for conserved epitopes is built
to pass over. The two objectives differ, and the measurement says by how much.

Against published sites, the ordering is the intended one: on spike, the fusion
peptide ranks 11th of 199 and the S2 stem helix 13th while the receptor-binding
motif ranks 108th (Spearman −0.43 between rank and site conservation); on
RSV F, site II — which the linear screen never calls — ranks 29th of 85.

### Checked against characterised antigenic sites

With no tuning toward them:

| Antigen | Known site | Result |
|---|---|---|
| RSV F | antigenic site Ø (62–69) | called 64–74 |
| RSV F | antigenic site IV (422–471) | called 417–428, 439–446, 459–469 |
| SARS-CoV-2 S | RBM / ACE2 interface (438–506) | called 440–448, 496–507 |
| SARS-CoV-2 S | S1/S2 furin site (677–688) | called 674–688 |
| SARS-CoV-2 S | HR2 stem helix (1140–1160) | called 1136–1155, 1156–1165 |

The RBM call (440–448) also carries the lowest conservation of any top hit
(0.82), correctly reflecting that this is the region under the strongest immune
escape pressure.

Topology was checked against UniProt annotations for type-I, type-II and soluble
antigens, including the soluble negative controls SARS-CoV-2 N and influenza NP,
which are correctly reported as fully accessible with no membrane features.

Structural tracks were checked the same way. Prefusion and postfusion RSV F
reproduce the site Ø / fusion-peptide switch quantitatively; the most exposed
and most protruding region of spike is the HR2 stem helix (RSA 0.444, CX 1.56);
the glycan map recovers all 22 spike sites of Watanabe et al. (2020), shields
the N-terminal domain supersite, and leaves the receptor-binding motif and the
HA receptor-binding site open.

---

## Limitations

These are real and worth stating plainly.

- **The linear screen finds linear epitopes only.** The propensity methods
  model sequence, not structure, so the palivizumab site II of RSV F (254–277),
  a helix-turn-helix epitope, is not called and should not be expected to be.
  `--conformational` addresses that class of site, but only where coordinates
  exist and only in the conformation the chosen structure is in: the cryptic
  CR3022 epitope of spike ranks 195th of 199 patches because 7DWY buries it
  (mean RSA 0.218, 39 % of residues exposed). A patch says which surface
  residues are presented together, not that an antibody can be raised against
  them.
- **Buried hydrophobic targets score poorly.** The SARS-CoV-2 fusion peptide is
  a genuine broadly-neutralising target but is penalised as hydrophobic. It is
  labelled `buried` rather than excluded, so it stays visible in the output.
- **Propensity ≠ immunogenicity.** Influenza M2e is a well-established
  conserved target with no propensity peak. EpiSieve reports it as a
  `whole-ectodomain` candidate, explicitly flagged, to be judged on conservation
  instead of being silently dropped or quietly promoted.
- **Conservation depends on sampling.** `--retmax` controls how many homologues
  are harvested, and NCBI relevance ordering is not a random sample of
  circulating diversity. Sequence weighting discounts redundancy inside the set
  but cannot supply lineages the set omits. Runs with fewer than five sequences
  are flagged, as is redundancy above 1.5-fold.
- **The conservation term is unvalidated.** No available label set measures
  breadth of neutralisation across strains, which is what the term is for, and
  on all of them conservation points the wrong way — most sharply at patch
  level, where it reaches 0.449 stratified against 0.639 for accessibility. Settling it needs
  neutralisation breadth linked to mapped epitopes, which the IEDB does not
  expose in a reachable form.
- **The quantitative benchmark rests on one antigen.** SARS-CoV-2 spike is
  densely characterised. Once escape-position annotations are excluded, no other
  catalogued antigen has enough curated antibody footprints to support the
  contact benchmark — influenza A HA drops to 13 usable footprints from 9
  antibodies, influenza B HA has 54 raw records, influenza A NP 11, SARS-CoV-2
  N 4. The peptide benchmark is broader but measures a different thing.
- **The heuristic topology is a fallback, not a substitute.** All 37 catalogued
  antigens now resolve to a curated UniProtKB feature table, read from UniProt
  or from the EBI Proteins API and cached on disk. Where neither can be read —
  a user accession with no curated entry, or `--offline-topology` — the chain
  is partitioned by hydropathy instead, and that changes the result rather than
  annotating it less well: the mask is the set of residues a candidate may be
  called on and the set the propensity percentile is calibrated over. Measured
  over the catalogue, 17 of 37 shortlists move and 3 share no candidate at all
  (`docs/BENCHMARK.md`). The output names the source per antigen, and says
  whether a curated table was absent or merely unreachable.
- **GISAID is not integrated** (it is not an open REST service). Supply such
  sequences through `--fasta`.

---

## Catalogue

14 viruses, 37 antigens, each anchored to a verified RefSeq accession.

Influenza A (HA, NA, NP, M1, M2) · Influenza B (HA, NA, NP, M1) · SARS-CoV-2
(S, N, M, E) · RSV A (F, G, N) · hMPV (F, G, N) · PIV 1/2/3 (F, HN) · HCoV
229E / OC43 / NL63 / HKU1 (S, N) · Human adenovirus C (hexon, penton, fiber) ·
Rhinovirus A (polyprotein)

Panels: `core`, `influenza`, `coronaviruses`, `paramyxo`, `broad`.

---

## Key options

```
--viruses KEY...        virus keys or a panel name
--genes GENE...         restrict to named genes (S, HA, F, ...)
--roles ROLE...         surface | internal | accessory
--retmax N              homologues per antigen (default 400)
--percentile P          calling cut-off, percentile of the combined profile (default 75)
--min-length / --max-length    peptide length bounds (default 8–25)
--min-conservation F    drop candidates below F mean conservation (off by default)
--avoid-escape          drop candidates sitting on positions that escape mapping
                        has flagged, read from IEDB (off by default)
--max-escape-fraction F  share of a candidate that may be escape-annotated (default 1/6)
--no-topology-filter    report all zones instead of ectodomain only
--offline-topology      skip UniProt; use the hydropathy heuristic
--no-structure          skip PDBe; infer accessibility from propensity alone
--no-transfer           do not read exposure from a curated close relative when
                        the antigen's own accession has nothing deposited
--predicted-structure   last resort: read exposure from an AlphaFold model when
                        neither experimental tier has one (off by default)
--min-plddt X           treat a predicted residue below this pLDDT as unmodelled
                        (default 70, AlphaFold's confident boundary)
--pdb VIRUS/GENE=ID     pin a structure, e.g. rsv/F=8dg9 sars2/S=7upw
--conformation {prefusion,postfusion,any}    preferred state (default prefusion)
--no-glycan             skip the sequon and shielding analysis
--glycan-penalty        let shielding lower the score (off by default; see docs/BENCHMARK.md)
--conformational        also grow discontinuous surface patches (needs coordinates)
--patch-limit N         keep at most N patches per antigen (default 50)
--with-tcell            add IEDB MHC class I/II predictions
--reference-panel       use the full 25-allele IEDB class I reference panel
--align {auto,local,ebi,pairwise}
--ncbi-api-key KEY      raises the NCBI rate limit from 3 to 10 requests/s
```

Scoring the pipeline against curated assay data:

```
episieve benchmark --viruses sars2 --genes S
episieve benchmark --viruses sars2 flua --genes S HA --unit contact exposed
episieve benchmark --viruses sars2 --genes S --host "Homo sapiens"
episieve benchmark --viruses sars2 --genes S --unit patch
episieve benchmark --viruses sars2 flua --genes S HA --unit escape
```

`--unit escape` is the only unit that tests the conservation term. It prints the
per-residue table and then the same labels against the reported shortlist, with
both permutation tails, because the result there is enrichment rather than
depletion and a one-sided table would read as reassurance.

Checking a substituted structure against the one it stands in for:

```
episieve calibrate
episieve calibrate --burial
episieve calibrate --tier transfer
episieve calibrate --tier control
```

Two of the three structural tiers put substituted coordinates in place of
coordinates the antigen does not have, and both are measured rather than
asserted. `--tier predicted`, the default, gives every antigen that has a
deposited structure a predicted one as well and compares the two exposure
tracks residue by residue. `--tier transfer` reads a curated relative's
structure into each of 18 pairs and scores it against the directly measured
track. `--tier control` compares two deposited entries of one protein, which
is the ceiling the other two are read against. Each prints the per-pair rows,
the medians, and the correlations the documented conclusions rest on.

`--burial` splits each predicted comparison by how far a burying partner lies
in sequence, which separates a model that has the local fold wrong from one
that has the local fold right and the domains packed wrongly. A confidence
floor cannot see the second, because pLDDT is a local measure.

---

## References

Methods implemented directly:

- Parker, Guo & Hodges (1986) *Biochemistry* **25**, 5425–5432. Hydrophilicity.
- Emini et al. (1985) *J. Virol.* **55**, 836–839. Surface accessibility.
- Vihinen, Torkkila & Riikonen (1994) *Proteins* **19**, 141–149. Flexibility.
- Kolaskar & Tongaonkar (1990) *FEBS Lett.* **276**, 172–174. Antigenicity.
- Chou & Fasman (1978) *Adv. Enzymol.* **47**, 45–148. β-turn propensity.
- Kyte & Doolittle (1982) *J. Mol. Biol.* **157**, 105–132. Hydropathy.
- Shannon (1948) *Bell Syst. Tech. J.* **27**, 379–423. Entropy.
- Wu & Kabat (1970) *J. Exp. Med.* **132**, 211–250. Variability.
- Henikoff & Henikoff (1992) *PNAS* **89**, 10915–10919. BLOSUM62.
- Henikoff & Henikoff (1994) *J. Mol. Biol.* **243**, 574–578. Sequence weights.
- Kish (1965) *Survey Sampling.* Wiley. Effective sample size.
- Shrake & Rupley (1973) *J. Mol. Biol.* **79**, 351–371. Accessible surface.
- Tien et al. (2013) *PLoS ONE* **8**, e80635. Maximum accessible surface.
- Rost & Sander (1994) *Proteins* **20**, 216–226. Buried/exposed boundary.
- Pintar, Carugo & Pongor (2002) *Bioinformatics* **18**, 980–984. CX protrusion.
- Marshall (1972) *Annu. Rev. Biochem.* **41**, 673–702. N-glycosylation sequon.
- Gavel & von Heijne (1990) *Protein Eng.* **3**, 433–442. Sequon occupancy.
- Hanley & McNeil (1982) *Radiology* **143**, 29–36. Area under the ROC curve.
- Saito & Rehmsmeier (2015) *PLoS ONE* **10**, e0118432. Precision-recall.

Benchmarks and structural biology the design is held against:

- Blythe & Flower (2005) *Protein Sci.* **14**, 246–248. Propensity scales at chance.
- Watanabe et al. (2020) *Science* **369**, 330–333. Spike glycan sites.
- McLellan et al. (2013) *Science* **340**, 1113–1117. Prefusion RSV F, site Ø.
- Das et al. (2011) *PNAS* **108**, E1417–E1422. HA glycan accumulation.

Services and resources used:

- Sayers et al. (2024) *Nucleic Acids Res.* **52**, D33–D43. NCBI.
- UniProt Consortium (2025) *Nucleic Acids Res.* **53**, D609–D617.
- Katoh & Standley (2013) *Mol. Biol. Evol.* **30**, 772–780. MAFFT.
- Madeira et al. (2024) *Nucleic Acids Res.* **52**, W521–W525. EBI Job Dispatcher.
- Vita et al. (2019) *Nucleic Acids Res.* **47**, D339–D343. IEDB.
- Armstrong et al. (2020) *Nucleic Acids Res.* **48**, D335–D343. PDBe.
- Dana et al. (2019) *Nucleic Acids Res.* **47**, D482–D489. SIFTS.
- Cock et al. (2009) *Bioinformatics* **25**, 1422–1423. Biopython.
- Reynisson et al. (2020) *Nucleic Acids Res.* **48**, W449–W454. NetMHCpan-4.1.
- Weiskopf et al. (2013) *PNAS* **110**, E2046–E2053. Class I reference panel.
- Greenbaum et al. (2011) *Immunogenetics* **63**, 325–335. Class II reference panel.

---

## Documentation

| file | what is in it |
|---|---|
| `docs/METHODS.md` | every method, every parameter, and the source of each |
| `docs/BENCHMARK.md` | the measurements, including the four negative results |
| `docs/OVERVIEW.md` | what the tool is for and how it differs, in Korean |
| `docs/CHANGELOG.md` | what each version claims, and what was measured for it |
| `docs/CONVENTIONS.md` | the rules this repository holds to, and what each one cost |

Runnable examples, each a complete invocation with the options that produced a
documented result:

| script | what it runs |
|---|---|
| `examples/run_core_panel.sh` | the ten-antigen core respiratory panel |
| `examples/run_sars2_spike_tcell.sh` | one antigen with class I and class II predictions |
| `examples/run_structure_transfer.sh` | exposure read from a relative's structure |
| `examples/run_predicted_structure.sh` | the antigens with no coordinates at all, on an AlphaFold model |
| `examples/run_escape_filters.sh` | the conservation floor and the escape filter |
| `examples/run_cross_reactivity.sh` | the panel cross-reactivity positive control |
| `examples/run_own_fasta.sh` | your own sequences instead of the catalogue |
| `examples/run_calibration.sh` | a substituted structure checked against the one it replaces |
| `examples/run_footprints.sh` | antibody footprints read out of solved complexes |

---

## Author

Kwangkook Lee
ELSEEK Inc, 1F, 48-27, Saneopdanji 1-gil, Pungsan-eup, Andong-si,
Gyeongsangbuk-do 36618, Republic of Korea
<k.lee@elseek.bio>

## Citation

If this software is used in published work, please cite it as:

> Kwangkook Lee (2026) *EpiSieve: automated epitope-centric antigen screening for
> respiratory viruses*, version 0.3.0.

Machine-readable metadata is in `CITATION.cff`.

## License

MIT. Copyright (c) 2026 ELSEEK Inc. See `LICENSE`.
