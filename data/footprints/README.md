<!-- Copyright (c) 2026 Kwangkook Lee. Released under the MIT License. -->

# Footprint label set

Antibody footprints read directly out of solved antigen--antibody complexes,
for the antigens in `episieve.catalog`. A footprint is the set of antigen
residues with a heavy atom within 4.5 A of a heavy atom of a paired antibody,
numbered in the antigen's own UniProt frame through the SIFTS residue
mapping. Nothing here is curated from the literature: the label is a distance
measurement on deposited coordinates, so an epitope missing from this set is
missing because no complex has been solved, not because a curator did not
reach it.

Antibody chains are recognised by scanning every polymer chain against the 29
germline V-domain profile HMMs that ANARCI ships, and keeping hits at
E <= 1e-5 with a bit score of at least 80. The floor does the real work: a
measured antibody heavy chain scores 211.1 bits and a camelid nanobody 217.8,
while CD4's V-set immunoglobulin domain, the nearest thing to a false
positive in a viral complex, scores 28.3 bits yet still clears the E-value
by four orders of magnitude. Chains whose best hit is a T-cell receptor locus
are not antibodies and are excluded. Heavy and light chains are paired
strongest-contact-first, refusing to merge two chains of the same locus, so
neighbouring Fabs on a symmetric complex stay separate footprints and a lone
nanobody stays a footprint of its own.

## Files

| file | what it holds |
| --- | --- |
| `footprints_primary.tsv` | the primary label set: one row per distinct antibody |
| `footprints_sensitivity.tsv` | the sensitivity label set, the same antibodies with every residue kept |
| `manifest.json` | the thresholds these tables were built at, and the digests of the harvest shards behind them |
| `provenance.tsv` | one row per (antigen, source accession): what that accession contributed |
| `coverage.tsv` | one row per catalogued antigen, including those that gave nothing |
| `limits.md` | what the coverage verdicts claim, checked against the published record |

### The two label sets

A footprint read from the antigen's own entry needs no decision: every residue
is in contact and every residue is identical to itself. A footprint
transferred from a relative does, because the alignment places it on the right
positions whether or not the side chains there are the same.

In the **primary** set a transferred footprint contributes only the positions
where the relative carries the same residue as the antigen. The rule is per
residue, not per footprint, which is what lets it avoid a threshold: a
footprint half of whose positions are conserved contributes that half, where a
floor on the footprint average would have had to keep or drop all of it. The
0.70 identity floor on a relative and this per-residue rule are the same
convention at two scales, and the scale is the one the critical review of
conformational B-cell epitope prediction methods applies when it clusters
antigens (doi:10.1093/bib/bbac567).

In the **sensitivity** set every residue of every footprint is kept. A residue
that differs is still a true statement about where an antibody bound, and it
is the right label for a benchmark of exposure or protrusion; it is the wrong
label for a question about escape. Reporting both says how much of a
conclusion rests on the choice.

What the rule costs, measured over this set:

| | sensitivity | primary | kept |
| --- | --- | --- | --- |
| footprints | 1239 | 1239 | 100 % |
| transferred footprints | 95 | 95 | 100 % |
| residue positions of transferred footprints | 2177 | 1955 | 89.8 % |
| distinct positive residues | 2206 | 2126 | 96.4 % |

No footprint loses every position, so the two sets hold the same 1239
antibodies and differ only in which residues each contributes. The loss is
concentrated: eight of the eighteen antigens are identical in both, and of the
rest only the rotavirus polyprotein changes character, its single transferred
footprint shrinking from 15 residues to the 2 the source holds identically. That
footprint is the one whose transferred fraction is 0.133, and the per-residue
rule reduces it to what it can support rather than deciding its fate with a
number. Reproduced by `../../analysis/labelcost.py`, which needs nothing but
the two tables beside this file.

### Columns of a label table

`footprint` is a stable identifier within the antigen, ordered by decreasing
footprint size. `entries` lists every PDB entry the antibody was seen in;
copies of one antibody share a sequence key and collapse to the union of the
residues they touch, because a residue within 4.5 A in a well-ordered copy is
in contact whether or not its neighbour was modelled in the others. `from` is
the accession the coordinates were read through, equal to `accession` when the
entry is mapped to the antigen itself. `agreement` is the fraction of the
footprint's own residues that the source shares with the antigen; it is 1.000
for an entry read in the antigen's own frame and below 1 for a footprint
transferred from a relative.

Of the 1239 footprints, 1144 come from the antigen's own entries and 95 are
transferred from a relative. `residues` holds what that footprint contributes
to the set the file names, so the same `footprint` identifier can list fewer
residues in the primary table than in the sensitivity one.

### `provenance.tsv`

SIFTS assigns each entry to the accession of the isolate that was solved, which
splits the evidence for a virus with many sequenced strains. Of the four
entries SIFTS maps to the catalogued influenza B haemagglutinin, none is an
antibody complex, while the complexes published for the same protein belong to
other isolates' accessions and are invisible to a search on the catalogued one.
Those accessions are found through the UniRef cluster, their complexes are read
and re-numbered into the antigen's frame, and this table records which
accession each label came from and at what sequence identity, so a transferred
label can be traced without re-running the harvest.

### `coverage.tsv`

`status` is one of five values, ordered by how far the search got so that the
categories do not overlap:

| status | meaning |
| --- | --- |
| `footprints` | at least one antibody complex was read |
| `inconclusive` | entries were read and gave no footprint, but at least one of them cannot be read as a negative: see below |
| `no-complex-in-relatives` | relatives carrying coordinates were found and their entries were read, and none held a paired antibody |
| `no-complex-in-own-entries` | the antigen has deposited entries but no relative carries any, and none of its own entries held a paired antibody |
| `no-coordinates-in-cluster` | neither the antigen nor any cluster member examined has a deposited entry |

`inconclusive` takes precedence over the three negative verdicts, because a
negative verdict is a claim about the antigen and those entries do not support
one. An entry is inconclusive when `_pdbx_struct_assembly_gen` declares an
assembly that a symmetry operator generates, so the coordinates hold only part
of it and a contact inside it may be absent from the file; or when a contact
was refused for crossing an assembly boundary, so the entry does contain a
touch, just not an interface. `Harvest.inconclusive` lists those entries and
`Harvest.conclusive_negatives` lists the rest, so the two are never summed.

The columns `entries_inconclusive` and `entries_conclusive_negative` carry
those counts per antigen, and a row with `entries_inconclusive` above zero
carries no negative verdict whatever the other columns say.

Each verdict is scoped to the search that produced it: the antigen's own
entries, plus the entries of cluster members aligning at 0.70 identity or
better. A protein solved at a greater sequence distance is outside that scope,
and `limits.md` records a check of the verdicts against the published record,
including the sixteen parainfluenza virus 5 and mumps virus glycoprotein
structures that lie outside the HPIV-2 clusters. None of the sixteen carries
an antibody chain, so none would have added a label.

`cluster` names the UniRef cluster the relative search used. UniRef90 is
searched first and UniRef50 only if the narrower cluster yields nothing;
influenza A neuraminidase forces the second level, going from no relatives at
UniRef90 to 18 at UniRef50. `cluster_members` is the size of that cluster and
`members_examined` how many were looked at, capped at 40, so a row where the
two differ records a truncated search rather than an exhausted one.

`relative_entries` sums what each relative carries and `relative_read` counts
the entries actually read. They differ where two relatives are mapped to the
same entry: entries are read once per antigen, so the shared entry is counted
once in `relative_read` and once per relative in `relative_entries`. Every
difference in this table is of that kind. For `sars2/S` the two columns are 34
and 0 because its 2276 own entries were harvested without a relative search.

`footprints` and `residues` are the sensitivity set's; `footprints_primary`
and `residues_primary` the primary set's. `coverage` is the fraction of the
antigen's residues covered by at least one footprint, and `coverage_primary`
the same under the per-residue rule. It is highest for the antigens with the deepest structural record
(0.563 for the SARS-CoV-2 spike over 1060 antibodies) and reaches 0.371 and
0.391 for the RSV and hMPV fusion proteins, neither of which has any curated
contact to compare against.

## Reproducing

```sh
episieve footprints --viruses rsv --genes F --find-relatives \
    --label-set primary --out footprints.tsv
```

`--find-relatives` turns on the UniRef search; without it only the antigen's
own entries are read. `--out` writes both sets at once, the `residues` and
`identical` columns holding each, and `--label-set` chooses only which the
printed summary counts. A sibling `.manifest.json` records the thresholds the
run used and the digest of the table, so a later stage names its inputs
instead of matching them with a glob. The scan needs HMMER on the path and the ANARCI profile
library, located through `EPISIEVE_IG_HMM`; `examples/run_footprints.sh`
documents both installs.


## The table predates the assembly rule

The counts in `coverage.tsv` as published were produced before footprint
reading was restricted to the deposited biological assembly, so they include
contacts between crystallographic copies and they carry no `inconclusive`
verdict. They are kept as they were measured rather than edited in place, and
the table is regenerated from the current reader; until it is, read the
distribution of `status` as superseded.
