# The scripts behind the footprint figures

Every figure in `../docs/feature_survey.md` and
`../data/footprints/limits.md` was produced by one of the scripts here,
and those documents cite them by the paths they have in this directory:
`feat/maskcell.py`, `full/trendtest.py`, `full/units.py`,
`feat/build_features.py`. The text output each one produced is kept beside
it, so a figure in a document can be traced to the run that produced it
rather than to a rerun that may differ.

These are analysis scripts, not part of the package. They read the label
set and the coordinate cache, both of which are large and are not kept here,
so a rerun needs those rebuilt first: `full/build.py` assembles the entry
list, `feat/build_features.py` the per-antigen feature tables, and
`gate/sweep.py` the contact-residue table. Each script states its inputs at
the top and takes its settings from the environment, which is how the
sensitivity runs were done.

| Directory | What it measures |
|---|---|
| `full/` | the label set itself: completeness, resolution, counting units, the refusal-rate trend, and the walk for antibody-free references |
| `feat/` | the features: the 2x2, the four surface masks, the out-of-sample incremental AUC, and the bound-against-free comparison |
| `gate/` | the published surface gate: the threshold sweep and what the gate drops |

The B-factor figures in `feat/score_v2.txt` and `feat/increment.txt` are
superseded. Both were read from complexes, where the antibody orders the
interface, and `feat/bftable.txt` shows what that was worth: the feature
inverts, scoring 0.437 from the complex and 0.608 from an antibody-free
structure of the same protein on the same labels. The incremental gains those
two files report for `rsa + bfactor_z`, +0.1456 on the X-ray subset and
+0.1087 over the whole set, are circularity and are not results. They are
kept because the size of the gap between the bound and the free reading is
itself the measurement, and because a file should show what the run actually
printed.
