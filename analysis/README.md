# The scripts behind the footprint figures

Every figure in `../docs/feature_survey.md` and
`../data/footprints/limits.md` was produced by one of the scripts here,
and those documents cite them by the paths they have in this directory:
`feat/maskcell.py`, `feat/cells.py`, `full/trendtest.py`,
`feat/build_features.py`, `labelcost.py`. Each is cited only where its
output is committed beside it, so a figure in a document can be traced to
the run that produced it rather than to a rerun that may differ.

A script here whose output was never committed cites nothing and is cited by
nothing. `full/units.py`, `full/gaps.py` and `full/emquality.py` are in that
position: they read `full/entries.jsonl`, which no committed script can
build, and the figures they once produced have been removed from the
documents rather than left standing on a run nobody can repeat.

These are analysis scripts, not part of the package. They read the label set
and the coordinate caches, both large and neither kept here, so a rerun from
coordinates needs them rebuilt first. The next section says where they go and
how big they are.

One figure does not need any of it. `db5/minimal/` holds fifteen cases of
Docking Benchmark 5.5, 2.5 MB of gzipped coordinates, and recomputes the
bound-against-free drop of `bfactor_z` from them in forty-five seconds with
no network and no cache:

```sh
analysis/db5/minimal/run.sh
```

It compares what it computes with the figure the run behind the paper
produced and says whether the two agree. `db5/minimal/README.md` gives the
rule that fixed the fifteen cases, what they cannot say, and the licence the
coordinates carry.

## The work directory

Every script here reads and writes one directory, named by `EPISIEVE_WORK`
or, with that unset, `work/` beside the repository. Nothing in it is
committed: it holds coordinate caches that run to tens of gigabytes, and the
figures in the documents are reproducible from the derived files listed at
the end of this page without rebuilding it.

A reviewer who wants to rerun from coordinates needs the layout below. The
sizes are what the runs behind the published figures actually used.

| Path under the work directory | What it holds | Size | Built by |
|---|---|---|---|
| `bench/cif/` | PDBe `_updated.cif` of every antibody-antigen entry in the label set, 7,270 entries | 9.0 GB | `full/build.py` |
| `apo/cif/` | the same for every antibody-free reference the walk accepted, 3,866 entries | 9.0 GB | `full/apo2.py` |
| `full/entries.jsonl` | one record per entry: chains, accessions, method, resolution, contacts | 30 MB with its siblings | `full/build.py` |
| `full/accession_walk.json` | the reference search, one record per accession | within the 30 MB | `full/apo2.py` |
| `feat/antigens.jsonl` | the per-antigen feature table, 1,122 antigens | 142 MB with its siblings | `feat/build_features.py` |
| `feat/boundfree.jsonl`, `feat/freestrat.jsonl` | the bound and free readings of every shared position | within the 142 MB | `feat/boundfree.py`, `feat/freestrat.py` |
| `feat/tfcif/` | PDBe `_updated.cif` of the bound and the antibody-free entry of every antigen in the three-frame pairing, 663 entries | 974 MB | fetched by `feat/three_frames.py` |
| `feat/afdb/` | the predicted model the AlphaFold database serves for each antigen that has one, 334 models with the metadata record of each, every model kept both as served and uncompressed | 191 MB | `feat/afdb_fetch.py` |
| `feat/three_frames.jsonl` | all eleven features in three coordinate frames, one record per antigen, with the committed bound and free columns beside the recomputation | 26 MB | `feat/three_frames.py` |
| `gate/contacts.jsonl` | the contact-residue table the gate sweep reads, 9,358 rows | 5.9 MB | `gate/sweep.py` |
| `abdb/sabdab_summary_all.csv` | the SAbDab summary, downloaded once | 18 MB | fetched by `full/sabdab.py` |
| `db5/cif/` | PDBe entries of the docking benchmark's unbound structures, 480 entries | 366 MB | `db5/classify.py` |
| `db5/structures/` | the coordinate files of Docking Benchmark 5.5 as its own archive distributes them, 1,084 files for 271 cases | 184 MB | downloaded, not built |
| `db5/features.*.jsonl` | the per-residue features and contact labels of all 514 sides in four coordinate readings, written in four shards | 48 MB | `db5/features.py` |

About 20 GB in all, nearly all of it coordinates, and about 9 GB of that is
the reference cache that only the bound-against-free comparison needs. The
caches are separate because they were built by different walks and a single
directory would have hidden which entries came from which. The three-frame
pairing names 661 distinct entries over its 333 antigens rather than two each,
because a deposited entry that serves two antigens is cached once.

Build order, since each stage reads the one before: `full/build.py`, then
`feat/build_features.py`, then `gate/sweep.py` and `full/apo2.py`, then
`feat/boundfree.py` and `feat/freestrat.py`. The three-frame stage comes after
those and reads `feat/freestrat.jsonl`: `feat/afdb_fetch.py` for the models,
then `feat/three_frames.py`, which fetches the deposited entries it needs into
`feat/tfcif/` as it goes. The docking-benchmark stage is
independent of all of them and needs only `db5/structures/`: `db5/features.py`
four times with `--shards 4 --shard 0..3`, then `db5/score.py`, and
`db5/archive.py` for the counts about the archive itself. `db5/classify.py`
and `db5/obsolete.py` need the network and are what `db5/cif/` is for.

## Two inputs no script here writes

The `full/` arm cannot be run from a clean checkout, and the two reasons are
recorded here rather than discovered by whoever tries.

`full/build.py` reads `bench/funnel_entries.json` and takes its entry pool
from that file's `b_literal` list. No script in this repository writes that
file, and `b_literal` appears nowhere else in it. The name refers to the
literal reading of the published R-factor filter, the one
`episieve.benchset.EntryMetadata.passes(require_r_factor=False)` implements,
so the file is the entry pool under that reading; but the step that built it
was not committed.

`full/sabdab.py` reads `abdb/sabdab_summary_all.csv`. The table above says
that script fetches it. It does not: the script only opens it. And the
download it would have used is no longer served. The bulk summary endpoint
under `opig.stats.ox.ac.uk/webapps/` now answers 404 or redirects to
`sabdab.opig.stats.ox.ac.uk`, where SAbDab2 is a single-page application and
every path under `/sabdab/` returns the same 2 kB HTML shell rather than a
table. So even a correct fetching script would not reproduce the summary the
label set was built from.

What follows from it, for anyone rebuilding:

- The arm's outputs that are committed (`full/assembly_boundary.txt`,
  `full/tables.md`, `full/trendtest.txt`, `full/trend.md`,
  `full/accession_walk.json`, `full/walk_resume.txt`) are the record of the
  run that produced the figures. They are readable; they are not rerunnable.
- The two missing inputs are small, a JSON list of entry identifiers and an
  18 MB CSV, so committing them is the repair, not rebuilding the 9 GB cache.
  Until they are committed, `gate/sweep.py` cannot run either, because it
  reads `full/entries.jsonl`, which `full/build.py` writes.
- `analysis/claims.py` checks every number asserted in a docstring, a
  comment or a document against the numbers the committed outputs hold, and
  exits non-zero while any unmatched one is not written down in
  `analysis/claims_accounted.tsv` with what it is. It checks a rate
  separately and differently: a rate is derived from two counts, so its own
  value matching an output proves nothing, and what has to be traceable is
  the count it is a rate of. `tests/test_claims.py` runs both with the
  suite, so an unread number cannot reach a draft.
- `analysis/labelcost.py` prints what the per-residue identity rule costs,
  from the two label tables in `../data/footprints/` and nothing else. It is
  the one script here that needs no work directory, no network and no cache,
  which is why its output is committed beside it: the figure was in
  `../data/footprints/README.md` with no output behind it, and a row count
  is not written in the file it counts, so the audit had no way to see it.
- The numbers the two missing inputs were supposed to account for have been
  **deleted from the documents** rather than left standing: the peptide-assay
  counts for spike, the surface-gate rate, the footprint residue counts, the
  sequence-harvest totals. Twelve sentences, one cause. The surface-gate
  write-up in `../docs/feature_survey.md` went whole, and the paired-defect
  table in `../data/footprints/limits.md` became a single-defect table.
  The completeness-by-unit tables, the internal-break table and the
  kept-contact sizes went the same way, from `full/units.py`, `full/gaps.py`
  and `full/emquality.py`, when the rate rule found them. Whoever commits
  the two inputs can measure them again and write them back; until then the
  repository asserts nothing it cannot show.

Every other script states its inputs at the top and takes its settings from
the environment, which is how the sensitivity runs were done. Each is resumable
from what is already on disk, because the walks take hours and were in fact
interrupted.

| Directory | What it measures |
|---|---|
| `full/` | the label set itself: the assembly-boundary correction, resolution, the refusal-rate trend, and the walk for antibody-free references. Its completeness and counting-unit scripts have no committed output and nothing in the documents rests on them |
| `feat/` | the features: the 2x2, the four surface masks, the out-of-sample incremental AUC, and the bound-against-free comparison |
| `gate/` | the published surface gate: the threshold sweep and what the gate drops. **Written, never run**, and nothing in the documents rests on it: its input is one of the two missing above |
| `db5/` | Docking Benchmark 5.5: the state of every unbound reference, and the bound-against-free comparison on a benchmark built by other people |

The B-factor figures in `feat/score_v2.txt` and `feat/increment.txt` are
superseded. Both were read from complexes, where the antibody orders the
interface, and the incremental gains they report for `rsa + bfactor_z`,
+0.1456 on the X-ray subset and +0.1087 over the whole set, are circularity
and are not results. `feat/freetable.txt` has what replaces them: on
antibody-free coordinates over the same 389 antigens the gain is +0.0031 and
holds for 52.7% of them, which is where every other feature sits. The
superseded files are kept because the gap between the two readings is itself
the measurement and because a file should show what the run actually printed.

Five files are derived data rather than output, and are kept because the
coordinates they came from are not. For the docking benchmark,
`db5/db5_increments.tsv.gz` holds the out-of-fold AUC of the base and of
base-plus-feature for every side, feature and coordinate reading, and
`db5/db5_secondary.tsv.gz` the per-side AUC, within-decile AUC and partial
rank correlation; `db5/score.py --reuse` rebuilds every table in
`db5_tables.txt` from the two without recomputing an increment, though
it still reads the feature shards for the side and residue counts. For the
footprint set, `feat/freestrat.jsonl.gz` holds the bound and free values of
every shared position, `feat/boundfree.jsonl.gz` the per-antigen agreement
summary, and `feat/freetable_per_antigen.tsv` the per-antigen result of the
controlled comparison. Rebuilding those three needs the 9 GB reference cache,
which means walking and downloading the references again; everything in
`feat/bftable.txt`, `feat/freetable.txt` and `feat/freetable_xray.txt` can be
recomputed from them without touching the network. Every archive here is written with no file name
and no modification time in its gzip header, so none carries a build time.

The three-frame stage is the one the headline comparison is read from, and its
derived file is not committed here: `work/feat/three_frames.jsonl` is 26 MB of
per-residue values and is rebuilt by `feat/three_frames.py` from the two
coordinate caches above. What is committed is what that file was reduced to.
`feat/predicted_frame.tsv` holds every antigen's gain in each frame for each
feature and comparison, with the sign of the unrounded difference in its own
column, and `feat/predicted_plddt.tsv` the confidence of every model kept;
`feat/predicted_frame.py` rebuilds its whole report from
`work/feat/three_frames.jsonl` alone, with no coordinates and no network.
`display/intervals.py` reads that same file for the half of its own table
that stands on antigens; the other half stands on the benchmark's committed
per-side increments and needs nothing fetched.
`feat/case_candidates.py` needs the coordinates as well, because the
displacement and the interface it measures are not in any committed file, and
it reads them from `work/feat/tfcif/`. `feat/keep_sensitivity.py` reads a
second copy of the three-frame file, `work/feat/three_frames_driver.jsonl`,
which is the same reading with the other of the two keep rules.

The whole three-frame stage, from a checkout that already holds
`work/feat/freestrat.jsonl`, is four commands run from the repository root:

```sh
python3 analysis/feat/afdb_fetch.py
python3 analysis/feat/three_frames.py
python3 analysis/feat/predicted_frame.py
python3 analysis/feat/case_candidates.py
python3 analysis/feat/display_case.py --accession P61823
```

The first two need the network and take hours; the third needs neither and
takes seconds; the fourth and fifth need the cache the second built. Each
takes the paths above as options, so a cache somewhere else is passed rather
than moved. The last writes the three coordinate frames of one antigen into
`feat/display_case/`, superposed on the complex, with the labels and the
committed per-position values in a table beside them. The table and the
record of what was written are committed; the coordinate files are not,
because this repository commits no coordinates, and the rule and its reason
are in `.gitignore`. One command writes them again.

`display/fig1.py` draws the design of the work from those coordinate files and
from the cached entry of the complex: the complex a label is read from, the
three frames of that antigen over the positions all of them hold, a schematic
of the quantity, and the counts of the sets, each read from the committed
report that carries it. It maps no value onto a coordinate and holds no
result. It is written with `python3 analysis/display/fig1.py`, and with
`--palette light` in the other palette; the two drawings and their records are
committed, and writing them again needs the coordinate files above.

## What a clean checkout can regenerate

A committed output here is in one of three states, and which one it is in
matters to anyone who means to check a figure rather than read it.

**Regenerable from this repository alone**, with no network and no cache to
build. Every command below is run from the repository root:

| Output | Command |
|---|---|
| the figure of `db5/minimal/expected.tsv` | `analysis/db5/minimal/run.sh` |
| `labelcost.txt` | `python3 analysis/labelcost.py` |
| `feat/signtest.txt` | `python3 analysis/feat/signtest.py` |
| `feat/concentrate.txt` | `python3 analysis/feat/concentrate.py analysis/feat/increment_gains.tsv` |
| `db5/components_bm55.tsv` | `python3 analysis/db5/components.py analysis/db5/benchmark_table.json analysis/db5/cases_bm55.tsv OUT` |
| `db5/crosstab.txt` | `python3 analysis/db5/crosstab.py analysis/db5/components_bm55.tsv analysis/db5/unbound_states.jsonl --table analysis/db5/benchmark_table.json` |
| `db5/db5_generated_sensitivity.txt` | `python3 analysis/db5/generated_sensitivity.py` |
| `feat/bftable.txt` | `python3 analysis/feat/bftable.py` |
| `feat/freetable.txt`, `feat/freetable_per_antigen.tsv` | `python3 analysis/feat/freetable.py` |
| `feat/freetable_xray.txt` | `python3 analysis/feat/freexray.py` |
| `db5/citation.txt` | `python3 analysis/db5/citation.py` |
| `display/fig2a.tsv` to `display/fig2d.tsv`, `display/fig2_tables.txt` | `python3 analysis/display/fig2_tables.py` |
| `display/feature_labels.tsv`, `display/feature_labels.txt` | `python3 analysis/display/feature_labels.py` |
| `display/paired_gains.tsv`, `display/paired_gains.txt` | `python3 analysis/display/paired_gains.py` |
| `display/fig2.png`, `display/fig2.pdf`, `display/fig2.txt` | `python3 analysis/display/fig2.py` |
| `display/fig2_light.png`, `display/fig2_light.pdf`, `display/fig2_light.txt` | `python3 analysis/display/fig2.py --palette light` |
| `claims.txt` | `python3 analysis/claims.py` |

`feat/bftable.txt`, `feat/freetable.txt`, `feat/freetable_xray.txt` and
`display/paired_gains.tsv` read an uncompressed file under the work directory
rather than the archive committed here, so one step comes first:

```sh
mkdir -p work/feat
gunzip -c analysis/feat/boundfree.jsonl.gz > work/feat/boundfree.jsonl
gunzip -c analysis/feat/freestrat.jsonl.gz > work/feat/freestrat.jsonl
```

The four tables under `display/` are mostly copies: each row carries the file
and the line its value was copied from, assembled so that a drawing can read
one table instead of four reports. Two things in them are not copies. The
interval beside each increment is measured by `display/intervals.py`, on the
single reading its row stands on, which no committed report prints; and the
per-antigen table of the paired set is measured by `display/paired_gains.py`,
because the committed table of that set prints the means and not the values
behind them. Each checks itself against the committed figure before it writes
anything and stops if that figure or its count has moved, and each record says
it was computed after the primary analysis and adds nothing to it.
`display/feature_labels.tsv` holds the name each feature is given in a
drawing, beside the work each name is read from, and marks the one feature
whose quantity is not the same in every frame. `display/fig2.py` draws the
four tables with those names, takes the one quantity it annotates that they
do not carry from the committed benchmark report, and writes the drawing at
the size it is meant to be printed at, with a record of what it drew and of
the choices that are not forced by the data.

The colour and the marker shape of each coordinate frame are not set in that
script. They are held in `display/palette.py`, which every drawing script
reads, so that a frame is the same colour and the same shape in every drawing
of this work. That module holds two palettes and a drawing is made in the one
named: the same marks in the same places, the series coloured differently. The
one used when none is named is written under the plain name and the other
beside it under its own. The module measures how far apart the colours of each
stand, as drawn, under the two red-green forms of colour-vision deficiency and
in greyscale, and every record a drawing writes carries those figures and the
reason they settled which palette is used.
The width of the page, the lettering sizes and the way a drawing is saved are
held in the same module for the same reason, as are the three colours a
drawing of a complex uses that belong to no frame.

Each of these reproduces its committed output to the byte, apart from the line
that prints where the output went. The minimal example checks itself against
`expected.tsv` and says so; the audit rewrites `claims.txt` in place, and
`tests/test_claims.py` fails when a number in it is unaccounted for.

**Regenerable once coordinates are fetched again.** Every other output in
`feat/` and `db5/`, and `display/intervals.tsv` with its record, is in this
state. What each needs is a cache of the table above, or, for
`feat/hse_radius.py`, the entries named in `feat/freestrat.jsonl.gz` refetched
one at a time; either way the source is still served, and either way it is
network time, up to hours and about 20 GB of disk for a full cache. A script in this state refuses when its input is
absent and names what to build, because the alternative is worse than an
error: `db5/score.py --reuse` reads the two committed per-side tables instead
of recomputing them, but every table it prints also prints side, residue and
mapping-loss counts read from the records, so without them it used to print a
table of zeroes that a reader could mistake for a failed reproduction.

**An execution record, not reproducible.** The committed outputs of `full/`
are the record of a run whose entry pool no committed script writes and whose
other input is no longer served, for the two reasons the section above gives.
They are readable; they are not rerunnable. Nothing in `gate/` has an output
at all, for the first of those two reasons.

## What produced the committed outputs

Python 3.13.18, NumPy 2.5.3 and Biopython 1.88 wrote every output committed
here. A rerun should match those before a difference in the last decimal
place is read as a difference in the measurement.

Every draw in this repository is seeded from a constant written beside it:
`20260101` for the shuffles in `feat/oligomer.py`, `feat/oligomer2.py`,
`feat/labels_oligomer.py`, `full/gaps.py` and `full/apo2.py`, `20260102` for
`gate/sweep.py`, `20260103` for the permutation p of `full/trendtest.py`, and
`11` for the subset draws of `db5/subset_power.py`; inside the package,
`benchmark.AP_TIE_SEED` for the tie-breaking orderings and 0 for the escape
draws. None reads a clock or an environment variable, so a rerun on the same
inputs returns the same number rather than a number from the same
distribution. The one tolerance anywhere is in `db5/minimal/reproduce.py`,
which allows 1e-4 of AUC against the committed figure because a different
BLAS orders its sums differently.
