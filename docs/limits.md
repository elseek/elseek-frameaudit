# Distribution terms of the data this work uses

What may be redistributed, and what a paper may state, for each external
dataset. Measurement limits are a different question and are recorded with
the measurements, in `../data/footprints/limits.md` for the footprint label
set and under Limitations in `feature_survey.md`.

## Protein-Protein Docking Benchmark (Weng lab / Pierce lab)

**Licence: Creative Commons Attribution 4.0 International.** Stated on the
benchmark's own distribution page, which carries the line "This work is
licensed under a Creative Commons Attribution 4.0 International License"
beside the two papers it asks to be cited. CC BY 4.0 permits
redistribution, including of modified and derived forms, for any purpose
including commercial, on condition of attribution. So a derived table of
case identifiers, categories and per-case measurements may be committed
here and published as supplementary material, and the coordinate files
themselves could be redistributed, though there is no reason to since they
are also in the PDB.

What attribution requires us to do: cite both papers the page names, and
say which version of the benchmark was used. The page asks for Vreven et
al. 2015 (doi:10.1016/j.jmb.2015.07.016) for the docking and affinity
benchmarks, and Guest et al. (doi:10.1016/j.str.2021.01.005) for the
antibody-antigen expansion. The page itself describes the second as
"(submitted)", which it no longer is: it appeared in Structure 29(6),
606-621.e5, 2021. The published version is cited and the page's wording is
not followed on this point.

**Where it is served.** `zlab.umassmed.edu/benchmark/` redirects to
`zlab.wenglab.org/benchmark/`, which is the live host; the Pierce lab also
keeps a repository at `github.com/piercelab/docking_benchmark`. The page
serves `benchmark5.5.tgz` and `Table_BM5.5.xlsx`.

**The version served is not the version named in the request.** The page
distributes benchmark 5.5, 257 cases. Vreven et al. 2015 describes version
5.0, 230 cases. The difference is the antibody-antigen expansion of Guest
et al., and it is not purely additive: the page records that the former
`AB` category, "Antibody-Antigen complexes without unbound antibodies", has
been removed. A case list for 5.0 alone is therefore not recoverable from
this page, and any claim to have used 5.0 would have to come from the
version table in the repository rather than from here.

**The categories, taken from the page and not redefined.** Difficulty is
the benchmark's own three-way split on interface RMSD, and the complex
category is its own two-letter label: `EI` enzyme-inhibitor, `ES`
enzyme-substrate, `ER` enzyme with a regulatory or accessory chain, `AA`
antibody-antigen, `AS` antigen with a single-domain antibody, and the `OG`,
`OR`, `OX` others. Counts as the page lists them:

| Category | Rigid-body | Medium | Difficult | Total |
|---|---|---|---|---|
| AA antibody-antigen | 38 | 14 | 3 | 55 |
| AS antigen / single domain | 6 | 6 | 0 | 12 |
| EI enzyme-inhibitor | 38 | 3 | 4 | 45 |
| ER enzyme / regulatory chain | 13 | 7 | 6 | 26 |
| ES enzyme-substrate | 10 | 3 | 4 | 17 |
| OG others, G protein | 11 | 9 | 3 | 23 |
| OR others, receptor | 16 | 2 | 6 | 24 |
| OX others | 30 | 16 | 9 | 55 |
| **Total** | **162** | **60** | **35** | **257** |

The page's own difficulty headers give 162, 60 and 35, which the parsed
rows reproduce exactly, so the table above is the page's content and not a
reconstruction of it.

**The split this work uses.** `AA` and `AS` together are the antibody arm,
because a single-domain antibody is an antibody; everything else is the
main arm. The main analysis is the main arm, since the point of the
exercise is that the circularity is not peculiar to antibodies, and the
antibody arm is reported separately for comparison with the footprint work.

| Arm | Rigid-body | Medium | Difficult | Total |
|---|---|---|---|---|
| main (EI, ES, ER, OG, OR, OX) | 118 | 40 | 32 | 190 |
| antibody (AA, AS) | 44 | 20 | 3 | 67 |

The per-case list is committed at `../analysis/db5/cases_bm55.tsv` and the
page text it was parsed from at `../analysis/db5/benchmark_page.txt`, so
the split can be checked without refetching the site.

One consequence of the difficulty split is worth stating before any
measurement is made: the antibody arm has 3 difficult cases against the
main arm's 32. A dose-response over difficulty is therefore testable on the
main arm and barely testable on the antibody arm, which is a reason to
report them apart rather than an artefact of how they were divided.
