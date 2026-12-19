# elseek-frameaudit

Code for a study of what a structure-based epitope predictor loses when the
antibody that defined its labels is taken away, and `FrameAudit`, the check
that measures it.

**Kwangkook Lee**

An epitope label is defined by contact with an antibody. A structure solved
with that antibody bound therefore carries the label's own cause in its
coordinates, and a descriptor read from it is read in a setting the
prospective use never reaches: an antigen met before any antibody against it
is known has no bound structure at all. No train-test split reaches that,
because the descriptor and the label come from the same structures whichever
side of the split one falls on.

This repository holds the pipeline that read the structures, the analysis
that measured the difference, the scripts that drew every figure, and the
text output each script produced beside the script that produced it, so that
a figure traces to the run behind it rather than to a rerun that may differ.

---

## FrameAudit

`analysis/frameaudit.py` takes a table of per-antigen areas under the curve in
two frames, one row per antigen, and reports the difference taken inside each
antigen, so that an antigen easy in both frames cannot carry the mean. It
returns the two means, the difference, the 95% interval of the cluster-robust
mean clustered on the antigen, and the exact two-sided sign test over
antigens with ties set aside.

```sh
python analysis/frameaudit.py TABLE.tsv --antigen accession --bound auc_bound --free auc_free
```

It computes nothing a reader cannot check by hand, and a test in `tests/`
holds it to the figures reported for the paired antigens released here.

## Reproducing a figure without the caches

`analysis/db5/minimal/` holds fifteen cases of Protein-Protein Docking
Benchmark 5.5, 2.5 MB of gzipped coordinates, and recomputes the
bound-against-free drop from them in about forty-five seconds, with no
network access:

```sh
analysis/db5/minimal/run.sh
```

It compares what it computes with the committed figure and says whether the
two agree. The full reproduction path, including the layout and size of the
coordinate caches and the order the stages run in, is in
`analysis/README.md`.

---

## What is here

| path | what it holds |
|---|---|
| `analysis/` | the analysis scripts and the output each one produced |
| `analysis/frameaudit.py` | the check described above |
| `episieve/` | the package the structures were read and scored through |
| `data/` | the label sets, and what was measured about their limits |
| `docs/` | the method, the design decisions, and what each measurement cannot settle |
| `tests/` | the test suite |
| `examples/` | complete invocations of the package |

`docs/EPISIEVE.md` documents the package on its own terms: it screens
respiratory virus antigens for conserved, surface-accessible linear B-cell
epitopes, and this study uses its structure-reading and scoring tiers rather
than its screening output.

## Install

```sh
pip install -e ".[figures]"
```

Requires `numpy`, `requests` and `biopython`; `matplotlib` draws the figures.
Python 3.9 or later is declared, and 3.11 and 3.13 are the versions the test
suite has been run on.

## Author

Kwangkook Lee
ELSEEK Inc, 1F, 48-27, Saneopdanji 1-gil, Pungsan-eup, Andong-si,
Gyeongsangbuk-do 36618, Republic of Korea
<k.lee@elseek.bio>

## License

MIT. Copyright (c) 2026 ELSEEK Inc. See `LICENSE`.
