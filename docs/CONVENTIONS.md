# Conventions

Rules that hold across the repository. Each one is here because breaking it
has cost something measurable, and the cost is recorded beside the rule.

## Citations

**Every citation and every number attributed to a source is written from a
lookup, at the moment the sentence is written. Never from memory, and never
from inference about what a paper of that title would say.** This holds for
the manuscript as well: look the reference up where the sentence is written,
and check every citation again after the draft is finished.

The rule exists because the audit recorded under 0.3.0 in `CHANGELOG.md`
resolved the thirty distinct DOIs in the repository one by one and found six
citations wrong. One of them, for the chemical-liability motif table, named an
author, a title and a journal that do not exist anywhere in PubMed or Europe
PMC, while the motifs the code reproduces came from a real paper by different
authors. Two more cited coordinates that resolve to an unrelated paper, which
is the failure a plausible-looking reference produces: the DOI resolves, the
page loads, and nothing says it is the wrong article. A seventh number was
attributed to the wrong row of a supplementary table.

What follows from that:

- A citation is checked against four fields together, not one: title, authors,
  year and journal. A DOI that resolves is not a citation that is right.
- A number taken from a paper is quoted in the paper's own units, and the row
  or table it came from is named. "484 combinations" was 484 scales.
- Where the full text cannot be reached, say so and do not quote its numbers.
  A bibliographic record confirmed in an index is not the same as a figure
  read in the paper.
- A correction is made from the lookup result. Not from a guess at what the
  reference should have been.

## Numbers this project measured itself

**A number asserted in prose is traceable to the run that produced it, or it
is not asserted.** The same discipline as the citation rule, turned inward:
a figure of our own is as capable of going stale as a reference is, and it
goes stale more quietly, because nothing resolves and fails.

The rule exists because a docstring was found still asserting a figure that
had been retracted and corrected everywhere else. `without_tail` in
`../analysis/db5/features.py` went on saying that one file of the docking
benchmark mistypes a residue's worth of atoms, after that claim had been
re-measured and the document corrected, because nothing connected the
docstring to the measurement. The corrected version now carries the counts
from the run, and the run is named.

`../analysis/claims.py` makes the connection mechanical, and
`tests/test_claims.py` makes it a condition of the build. The script
collects every number any committed output holds, then every number
asserted in a sentence of a docstring, a comment or a document, and reports
the sentences asserting a number that no output holds and that nobody has
yet written down. It exits non-zero while any such sentence remains, so the
check runs with the tests rather than from memory before a draft.

**Each unmatched number is read once and recorded in
`../analysis/claims_accounted.tsv`, with what it is.** A number no run
produced is not by itself a defect: a page range in a citation, a parameter
the design chose, a figure rounded for a column are all untraceable and all
correct. What is a defect is a number nobody has looked at. So the file
carries one line per number -- the file it is asserted in, its value, and
the account -- and the report then holds only what has not been read.
Keying on the value rather than the line means editing the prose around a
figure does not invalidate the account of the figure.

An account opening with `awaiting:` is the one kind that is not a
resolution. It admits the number is a result that no committed output
carries, and names the run that would carry it. Those are listed apart, and
they are the work still to do.

What the current list says:

- Of the sentences in the repository that assert a number, none is unread.
  Twelve assert a result no committed output carries, and all twelve are
  recorded as awaiting a run. The script prints the totals; this section
  does not repeat them, because a section that states its own count
  changes it.
- The twelve are a gap in the record rather than an error in a number: the
  peptide-assay counts for spike, the surface-gate rate, the footprint
  residue counts and the sequence-harvest totals. They share one cause.
  Every one descends from `work/full/entries.jsonl`, and `full/build.py`
  builds that from `bench/funnel_entries.json`, which no committed script
  writes, so the arm cannot be run from a clean checkout at all --
  `../analysis/README.md` records the two missing inputs. Compute is not
  the obstacle: the set's membership is.
- The assembly-boundary figures are not among them and were wrongly grouped
  with them when this section was first written: 17.04%, 22.15%, 33.24% and
  37.49% all appear in `../analysis/full/assembly_boundary.txt`, which is
  committed, which is why `../data/footprints/limits.md` raises no flag at
  all.
- Design constants no longer appear. A two-place decimal below a hundred is
  a parameter rather than a measurement -- the composite's 0.30
  conservation weight, the Jaccard thresholds -- and the rule the script
  documents, at least three decimal places or a value of a hundred, now
  excludes them. The 4,000 permutation draws clear the threshold and are
  accounted for by naming `ESCAPE_DRAWS` in `../episieve/benchmark.py`.
- Two defects in the check itself were worth more than the list it
  produced, and both inflated it. It compared the spelling of a decimal
  rather than its value, so a document writing 0.680 to keep a column even
  never met the 0.68 its run wrote: thirty-one correct figures were
  reported as unaccounted for. And it counted every file on disk, so a
  scratch table of seven thousand residues written by running the minimal
  example could stand in as evidence a reviewer would never receive. The
  comparison is now by value and the outputs are the committed ones only.
  A count falling is not the same as a record improving, which is why both
  are named here.
- The check cannot catch a sentence whose number is right and whose claim is
  wrong. The `without_tail` docstring was of exactly that kind until it was
  quantified, which is the argument for quantifying a claim rather than
  stating its direction.

## What a run writes

- Every file a run produces carries the author in its own metadata, by way of
  `report.file_metadata`: the `Author` key for PNG and PDF, the Dublin Core
  `Creator` for SVG, and a `meta` element in the head of `report.html`. A
  figure leaves the run directory as soon as it goes into a manuscript, so the
  attribution has to be inside the file. A new output format is given its key
  in that one function rather than at the call site.
- Every Python file opens with the copyright and licence line.
- An analysis output is named after the quantity it reports, not after the
  position it held in a working list, and a printed heading names the same
  quantity.

## Prose

- Comments and docstrings are punctuated as ordinary sentences: parentheses
  for an aside, a colon where what follows is the evidence for the clause
  before it, commas for an apposition, a full stop where a sentence is
  carrying two. No pair of hyphens standing in for a dash.
- A comment says why, not what. A comment that restates the line below it is
  deleted rather than reworded.
## Local configuration

Per-machine settings, environment files and notebook checkpoints are ignored
rather than committed. Nothing a run needs is read from them, and the first
two can carry credentials.
