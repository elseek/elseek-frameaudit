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
