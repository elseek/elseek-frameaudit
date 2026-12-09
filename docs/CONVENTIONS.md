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

- Of the sentences in the repository that assert a number, none is unread
  and none asserts a result no committed output carries. The script prints
  the totals; this section does not repeat them, because a section that
  states its own count changes it.
- Twelve sentences did assert such a result, and the resolution was to
  **delete them** rather than to soften them. They shared one cause: the
  peptide-assay counts for spike, the surface-gate rate, the footprint
  residue counts and the sequence-harvest totals all descend from
  `work/full/entries.jsonl`, and `full/build.py` builds that from
  `bench/funnel_entries.json`, which no committed script writes, so the arm
  cannot be run from a clean checkout at all. Compute was never the
  obstacle; the set's membership was. Running an arm that had never been
  run, at the point where everything else was frozen, was the larger risk.
- Deleting a number does not license restating it in words. A sentence that
  loses its figures loses the claim, not just the digits: the surface-gate
  section went whole, and the paired-defect table in
  `../data/footprints/limits.md` became a single-defect table rather than a
  pair with one side described qualitatively.
- The assembly-boundary figures are not among them and were wrongly grouped
  with them when this section was first written: 17.04%, 22.15%, 33.24% and
  37.49% all appear in `../analysis/full/assembly_boundary.txt`, which is
  committed.
- **Three blind spots in the rule hid more than the rule caught, and all
  three are closed.** Each was found by reading the passages the flagged
  integers pointed into, not by the check itself.

  The first: table cells were skipped. A cell is usually a figure copied
  from an output, which was the reason given -- true, and beside the point,
  because a figure copied from an output matches it and is never reported.
  What the skipping hid was the cells that match nothing. The surface
  gate's whole quantitative record sat in one table in
  `../data/footprints/limits.md` -- its denominator, its event count, its
  rate by method and by stratum -- and the check looked at no part of it.
  An earlier version of this section said that file "raises no flag at
  all", which was true and meant nothing. Cells are now read, one claim
  each.

  The second: a decimal below the floor had to carry three decimal places.
  That was meant to keep design constants out and kept measurements out
  instead. The gate's headline, one touched residue in twelve never
  labelled, is a one-place percentage and was never checked once, although
  the integers in the same sentence were. Every decimal is now checked
  whatever its size, and design constants -- the composite's conservation
  weight, the Jaccard thresholds, the permutation draws -- are named in the
  ledger, which is where an exception belongs.

  The third: the guard that keeps a digit run inside an identifier from
  counting as a quantity was written with `\w`, which in Python is
  Unicode-aware. It therefore rejected every number a Korean particle
  follows. In the Korean overview `481개` was invisible, and `0.25는` was
  read as the integer 0, because the match backtracked off the decimal to
  find a position the guard allowed and the floor then dropped what was
  left. One document was being checked on a sixth fewer numbers than it
  states, and the decimals it states were checked as zero. A guard against
  identifiers only ever needed to name ASCII, since identifiers are ASCII.

  Closing all three took the sentences checked from about seven hundred to
  about two and a half thousand, and the first run found a number that had
  already been deleted once: the sequence-harvest totals were removed from
  two documents and survived in a third, in a table cell, where nothing
  could see them. That is the argument for closing it before the manuscript
  is written rather than after, since a manuscript's numbers are mostly in
  tables.
- **A rate is checked by its denominator, not by its own value.** A rate is
  derived from two counts, so finding its value in an output says nothing
  about it: in a corpus of this size almost any short rate matches
  something by arithmetic accident. The developability enrichment showed
  what that costs. Its ratio matched a committed output to the digit while
  the catalogue count it was a ratio of appeared in no output at all, the
  check passed it, and it was caught by reading.

  So a block of prose that states a rate must also state a count the
  outputs carry, or cite the output the figures came from, or be quoting
  the rate in order to withdraw it. The unit is the block -- a paragraph,
  or a whole table -- because a table states its denominator in one row and
  its rate in another, and a check scoped to the cell would report every
  well-documented table here as undocumented.

  Two limits are deliberate. A rate must carry a decimal place to be
  checked, because in this repository a round percentage is a parameter: a
  0.70 identity floor written as 70 %, a 5 % step, a 90 % ellipsoid.
  Demanding a denominator for every round percentage reported twenty-five
  thresholds against fourteen measurements, and the remedy would have been
  to admit each threshold into the ledger by value, which would then have
  excused a measurement that happened to share it. The cost is that a
  measurement rounded to a round percentage is not checked. And a block
  that states a traceable count passes whatever its rates are, because a
  reader can divide: the check asks for the two counts and leaves the
  arithmetic alone.

  The rule found the rest of the unrunnable arm on its first run. The
  completeness-by-unit tables, the internal-break table and the kept-contact
  sizes in `../data/footprints/limits.md`, and the two passages reading them
  in `feature_survey.md`, all came from `full/units.py`, `full/gaps.py` and
  `full/emquality.py`, none of which has a committed output or an input any
  committed script can build. They are deleted on the same ground as the
  gate, and this time by the rule rather than by judgement.

  It also found a figure that was simply wrong. The candidate-state shares
  of the reference walk were given as 66.7 %, 21.3 % and 10.0 % usable,
  split 8.0 % apo and 2.0 % homo-oligomer. The committed
  `full/walk_resume.txt` gives the counts: 2,914, 873, 348 and 216 of 4,389
  examined. Four of the five shares were wrong and the homo-oligomer share
  was wrong by a factor of two and a half. The one-place percentage the
  second blind spot had hidden was among them, and it was wrong.
- **A small integer matches by chance, so a clean report is weaker than it
  looks.** This is the same fact the denominator rule turns on. The
  committed outputs hold more than 100,000 distinct numbers,
  and almost any three- or four-digit integer appears somewhere among them. When
  the gate's figures were checked one by one, most of its percentages were
  found "in a committed output" -- every one of them in a per-residue
  accessibility table that has nothing to do with the gate. Digit matching
  is evidence for a long decimal and nearly none for a short integer. The
  reliable test is structural: which arm wrote the output, and whether that
  arm can be run. That is the test that condemned the gate; the audit's
  part was to point at the passage.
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
