# One figure, from coordinates, in forty-five seconds

```sh
./run.sh
```

That is the whole of it. No network, no cache, no arguments.

The command decompresses sixty coordinate files, computes all twelve
structural features on the bound and on the unbound structure of each of
fifteen docking-benchmark cases, and recomputes the quantity the paper's
central claim rests on: how much of `bfactor_z`'s apparent skill at finding
an interface is present before the interface forms. It then compares the
result with `expected.tsv` and says whether the two agree.

| | |
|---|---|
| Run time | 45 s on four cores, of which 43 s is the feature computation |
| Peak disk | 24 MB: 9.4 MB of decompressed coordinates, 2.4 MB of feature records, the rest transient |
| In the repository | 2.5 MB of gzipped coordinates, 60 files |
| Needs | Python 3, NumPy, Biopython. No network. |
| Writes | `work/` beside this file, which is ignored by git |

## What it should print

```
  quantity       recomputed     expected   difference
  bound              0.0927       0.0927     +0.00000
  free              -0.0020      -0.0020     -0.00002
  drop               0.0947       0.0947     +0.00002
  lo                 0.0607       0.0607     +0.00003
  hi                 0.1287       0.1287     +0.00000
  ...
MATCHES to within 0.0001 of AUC.
```

`bound` is the out-of-sample incremental AUC of `rsa + bfactor_z` over `rsa`
alone when both are read off the bound complex. `free` is the same quantity
when both are read off the unbound structures of the same proteins, over the
same residues, against the same labels, which come from the bound complex
and do not move. `drop` is the difference, one value per case. `lo` and `hi`
are a 95% interval clustered on the case, since the two sides of one case
share a complex and a label set.

The feature's whole apparent skill is in the coordinates it was read from.
Read off the structure a prospective user would actually have, it is worth
nothing: -0.0020, which is on the wrong side of zero.

## Why fifteen cases, and which fifteen

The fifteen are a fixed set, committed in `cases.txt` and shipped with the
coordinates they name. Nothing here is sampled at run time and there is no
seed to record: the rule is **the first fifteen case identifiers in
ascending order among those the main arm measures `bfactor_z` on**, which is
a prefix of an alphabet and reproduces exactly on any machine.

Where that order comes from, since a prefix is only as result-independent as
its ordering: the identifiers are Docking Benchmark 5.5's own case names,
assigned by its authors, and the order is their plain ascending sort. It is
fixed by the benchmark's nomenclature and by nothing measured here -- the
same list falls out of `sort` on the case column of
`../components_bm55.tsv` whether any feature has been computed or not. No
alternative ordering was tried.

The full main arm measures `bfactor_z` on 177 of its 180 cases and gives
+0.0833 [+0.0695, +0.0972]. How fifteen compares with that, and what a
subset of any size is worth, is measured in
`../subset_power.txt` -- refitting each subset as a run on those cases alone
would, since the increment is out-of-fold with the case held out and a
fifteen-case run fits on fourteen cases where the full arm fits on 176.

Two findings, which answer different questions:

- **Direction is robust.** Over 200 random subsets at each size, the drop is
  positive in 100% of draws at every size from nine cases upward, and in 94%
  at six. A small subset essentially cannot show the effect backwards.
- **Significance is not.** The exact sign test clears 0.05 in 37.5% of draws
  at ten cases, 74.0% at fifteen and 87.0% at twenty. A quarter of
  fifteen-case subsets miss nominal significance through sampling alone.

Walking the prefix upward against the rule -- each interval containing the
other's point estimate, and p below 0.05 -- the smallest size that passes is
**thirteen**, at +0.0923 [+0.0562, +0.1283]. Fifteen is not that minimum and
is not presented as it. Two things separate them. The exact test's critical
count steps at fifteen, which tolerates three negatives where thirteen and
fourteen tolerate two, and the measured power follows the step rather than
the size: 63.5% at thirteen, 49.5% at fourteen, 74.0% at fifteen. Fifteen is
the first size past the step above the minimum, and it is the size shipped.
`../subset_power.txt` prints every size the rule accepts and rejects, so the
choice can be checked against its alternatives rather than taken on trust.

## What fifteen cases cannot say

**This example demonstrates reproducibility. The inference rests on all 180
cases.** Every number the paper reports comes from the full run; this exists
so that the pipeline can be run rather than read.

A run of it that reports a p-value above 0.05 has not failed to reproduce.
At fifteen cases the sign test clears 0.05 in 74% of subsets, so a quarter
of equally valid fifteen-case sets miss it, and the committed set is one
draw from that distribution rather than a guarantee about it. What
reproduces is `expected.tsv` to within 1e-4, which is a statement about the
arithmetic; what the direction and size of the drop establish is a statement
about the full arm.

Fifteen cases cannot support the paper's figure, only agree with it. The
interval here is two and a half times as wide as the full one -- 0.068 of
AUC against 0.028 -- the sign test rests on
fifteen comparisons rather than 177, and the Holm correction across twelve
features leaves `bfactor_z` as the only survivor by a margin that twenty
cases would widen and ten would erase.

Nor is this a sensitivity analysis. The subset is alphabetical, so it is
neither random nor stratified: it happens to contain protease-inhibitor and
enzyme-substrate complexes and no antibody-antigen case at all, which is a
property of where the alphabet starts and of nothing else.

## Reproducing the whole analysis

`../../README.md` gives the full path: the work-directory layout, the size of
each cache, and the build order. The docking-benchmark arm needs only
`db5/structures/`, 184 MB for 1,084 files, and runs as `db5/features.py`
four times with `--shards 4 --shard 0..3`, then `db5/score.py`. The other
arms need about 19 GB of coordinate caches, nearly all of it two PDBe
mirrors, and are what the 9 GB and 9 GB rows of that table describe.

## The coordinates in this directory

`structures/` holds sixty files of Protein-Protein Docking Benchmark 5.5,
gzipped and otherwise byte-identical to the archive its authors distribute.
They are fifteen of its 257 cases, four files each: the bound and the
unbound structure of each binding partner.

The benchmark is the work of the Weng and Pierce laboratories and is
distributed under a Creative Commons Attribution 4.0 International License,
stated on <https://zlab.wenglab.org/benchmark/>, which is what allows them
to be redistributed here. The citation that page asks for:

> Vreven T, Moal IH, Vangone A, Pierce BG, Kastritis PL, Torchala M,
> Chaleil R, Jiménez-García B, Bates PA, Fernandez-Recio J, Bonvin AMJJ,
> Weng Z. Updates to the integrated protein-protein interaction benchmarks:
> docking benchmark version 5 and affinity benchmark version 2.
> *J Mol Biol* 427(19):3031-41 (2015). doi:10.1016/j.jmb.2015.07.016

The code in this directory is the author's and is under the MIT License, as
the rest of the repository is. The two licences cover different files: the
coordinates are theirs, the scripts are not.

## If it does not match

The comparison prints both columns and names the quantities that differ,
because which one differs says what went wrong. A difference in `residues`
or `sides` means the coordinates were read differently, so the structures or
the parser changed. A difference in `drop` with the counts intact means the
arithmetic changed, which on a different BLAS can move the last digit of a
logistic fit; the tolerance is 1e-4 of AUC and a real difference will be far
larger than that. A difference in `cases` means a case was dropped, and
`features.py` prints a line per case saying which.
