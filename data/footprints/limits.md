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
compared against specifies its own. Cia, Pucci and Rooman (Methods 2.3 of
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
