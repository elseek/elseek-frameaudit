# The published figures each subject has to reproduce

Kwangkook Lee

`rescore_design.md` requires that a subject reproduce a figure its own
authors report before it is used, within a tolerance that document fixed in
advance, and that the published value be read from the paper at the time of
the check rather than written into the design from memory. This document is
that reading for GraphPPIS, recorded before anything was computed.

**Nothing here was measured by us.** No prediction was run, no metric was
computed, and no comparison was made. Every number below was read off the
article and is reproduced as printed. The run comes next and is reported
separately, so that the target cannot be adjusted once the result is known.

## How the article was read, and what that cost

The article is subscription-only. It carries no entry in the open full-text
archive, the European mirror records it as not open access with no deposited
copy, and a direct request to the publisher's page from this environment was
refused with a client error by the site itself. The page was served through
the fetch tool, which returns a bounded window of the page verbatim and a
model-written summary of the rest.

That distinction decided how this was done. A first read returned the tables
only inside the summary, and a summary of a table is not a table: it is a
paraphrase that can transcribe a digit wrongly without showing that it has.
Those values were therefore discarded. A second read was taken at an offset
that put the tables inside the verbatim window, and everything below comes
from that verbatim portion. Where the verbatim window ends, the remainder is
the reference list, and no table or result value falls in it.

The source is not one whose prose may be quoted at length here, so quoted
sentences are kept short and two long captions are given in paraphrase,
marked as such. Numeric values are not paraphrase: they are as printed.

Three internal checks say the transcription is sound, and they are recorded
because a reader cannot repeat the read from here:

- the full model's row in the ablation table and its row in the comparison
  table agree on both figures they share;
- the sentence in the first results section states the same two pairs of
  figures as the ablation table's full-model row;
- the sentence in the third results section states the same two figures as
  the independent-set table's first column group.

## The model this work runs

`rescore_design.md` fixed the simplified model, the one that replaces the two
sequence profiles with a substitution matrix, because the full model needs
databases this environment cannot obtain. The article prints that variant as
one row of its ablation table, under a name marked with an asterisk, and the
table's own note explains the mark:

> GraphPPIS* is a computationally efficient version which replaces
> evolutionary information with BLOSUM62 encoding.

Its published figures are four, and only four:

```
Source: the ablation table, row "GraphPPIS*"
  five-fold cross-validation   AUROC   0.761 +/- 0.001
  five-fold cross-validation   AUPRC   0.378 +/- 0.003
  independent test (Test_60)   AUROC   0.768
  independent test (Test_60)   AUPRC   0.388

Not reported anywhere in the article for this variant:
  accuracy, precision, recall, F1, MCC            on any set
  any figure at all                               on Test_315
  any figure at all                               on Btest_31 or UBtest_31
```

The article's only prose about it is that it "achieves slightly worse yet
satisfactory performance", with the loss stated as a relative reduction in
AUROC on the test set rather than as an absolute figure.

So the check for the model this work actually runs rests on **two** numbers,
the independent-set AUROC and AUPRC. The cross-validation pair is not a
target: reproducing it would mean retraining the model, which is not what a
reproduction check is for and is not what the shipped weights are.

## The full model, which the check also runs

The full model is not used on our antigens. It is run once, on the article's
own sets, because its two profiles ship precomputed for exactly those sets,
and that widens the check from two numbers to a dozen. Its figures:

```
Source: the ablation table, row "GraphPPIS" (printed in bold)
  five-fold cross-validation   AUROC   0.783 +/- 0.002
  five-fold cross-validation   AUPRC   0.423 +/- 0.003
  independent test (Test_60)   AUROC   0.786
  independent test (Test_60)   AUPRC   0.429

Caption, in paraphrase (the printed caption is too long to quote here):
  the AUROC and AUPRC of five-fold cross-validation and of the independent
  test, using each feature alone or excluding each feature in turn from the
  final combination.
```

```
Source: the comparison table, caption as printed:
  "Performance comparison with other methods on Test_60"
Column order as printed: Method | ACC | Precision | Recall | F1 | MCC |
                         AUROC | AUPRC
Row "GraphPPIS", as printed (bold marks on Recall, F1, MCC, AUROC):
  ACC        0.776
  Precision  0.368
  Recall     0.584
  F1         0.451
  MCC        0.333
  AUROC      0.786
  AUPRC      0.429

Neighbouring row kept for the check, "GraphPPIS (no contact)", as printed:
  0.741 | 0.317 | 0.554 | 0.403 | 0.269 | 0.744 | 0.355
```

```
Source: the independent-set table, caption as printed:
  "Performance comparison with other structure-based methods on the
   independent Test_315 and UBtest_31"
Column groups as printed: Test_315 | Btest_31 | UBtest_31,
each carrying MCC and AUPRC and nothing else.
Row "GraphPPIS", as printed (bold in every cell):
  Test_315    MCC 0.336    AUPRC 0.423
  Btest_31    MCC 0.328    AUPRC 0.395
  UBtest_31   MCC 0.280    AUPRC 0.323

Not in this table: accuracy, precision, recall, F1, AUROC.
```

## The threshold the article used, which the check has to use too

Four of the metrics above are not threshold-free, and the article states how
its threshold was chosen:

> a threshold ... determined by maximizing F1-score for each model

AUROC and AUPRC need no threshold. Accuracy, precision, recall, F1 and MCC
all do, and they are reproducible only under that same rule, so the check
applies it rather than a threshold of ours. The thresholds the distributed
prediction script prints are not that rule's output and are not used for the
check.

## What Btest_31 turned out to be

The third set is not a third collection of proteins. The independent-set
table's own note says so:

> Here, Btest_31 represents the 31 bound structures in Test_60 that have
> known monomeric structures.

So Btest_31 and UBtest_31 are the same proteins in two coordinate states,
bound and unbound, and the article reports the same method's figures on both.
That is recorded here because it is part of reading the tables correctly, and
for no other reason. What it means for this work's own question is not
discussed here and is not to be read off this document: it belongs to the
measurement, which has its own pre-specified analysis, and that analysis is
not touched by this reading.

## The tolerance, taken from the design and not revised

`rescore_design.md` fixed the bands before any of this was read, and they are
applied as they stand:

```
  ranking measure                       absolute 0.01   AUROC
  measure depending on a threshold      absolute 0.02   AUPRC, MCC, F1,
                                                        precision, recall
```

One thing about that is worth stating rather than quietly fixing. The design
files AUPRC under measures that depend on a decision threshold, and AUPRC does
not depend on one; it is a summary of the whole precision-recall curve, as
AUROC is of the whole receiver curve. The band is nonetheless applied as the
design wrote it, because the design was fixed before the figures were read and
a tolerance widened or narrowed afterwards is no tolerance at all. The band
the design gives AUPRC is the looser of the two, so applying it as written can
only let a reproduction pass more easily, never fail one that would otherwise
have passed, and that direction is recorded so a reader can judge it.

## What becomes a target, and what cannot

```
Target, the model this work runs (simplified):
  Test_60      AUROC    published 0.768    band 0.01
  Test_60      AUPRC    published 0.388    band 0.02

Target, the full model, on sets whose features ship precomputed:
  Test_60      ACC, Precision, Recall, F1, MCC, AUROC, AUPRC
  Test_315     MCC, AUPRC
  Btest_31     MCC, AUPRC
  UBtest_31    MCC, AUPRC

Not a target, and why:
  any cross-validation figure      would need the model retrained
  any simplified-model figure
    outside Test_60                never published, so nothing to compare
  anything in the supplementary
    material                       not served as text to this environment
```

A method that misses its band is not used, and both figures are reported with
the difference between them. A method that passes is used and is in the test
family. Those are the design's own consequences and this document does not
add to them.

## What was not read

The supplementary tables and figures were not served as text and were not
read. No other source for any of these numbers was consulted: not a later
paper that tabulates this method among its comparisons, not a preprint, not
the method's own web page. Two hosts that serve article metadata refused this
environment and were not retried or substituted. No number in this document
came from anywhere but the article page named above.
