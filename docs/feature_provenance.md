# Where the eleven scored features come from, and what still runs

`feature_survey.md` states a source for every feature it scores, in a table
cell, and `episieve/featscore.py` repeats it in `SOURCES` so that a feature
cannot be added without one. Neither answers the second question a reader
asks about a feature list: whether anybody's live service still computes the
quantity. A quantity can have an unambiguous citation and no running
implementation anywhere, and that is not a weakness in the citation. It is
the fact the comparison rests on, so it is written down here rather than
left to be inferred from the absence of a tool name.

Three things are recorded: the paper each quantity comes from, what the IEDB
Analysis Resource serves now, and what could not be reached from this
environment. The eleven are the features the feature study scores. RSA is
not among them; it is the base the eleven are scored over, and its own
sources are in `feature_survey.md` beside theirs.

## The paper each quantity comes from

Each author list, year and DOI below was read from the record of the paper
itself rather than from a citing work, because the citing literature
attributes two of these quantities to the wrong source and one of those
errors was in this repository until it was checked.

| Feature | Introduced to antigenicity by | DOI | Computed here by |
|---|---|---|---|
| `bfactor_z` | Westhof et al. 1984 | 10.1038/311123a0 | `featurise.py`, within-chain z of the deposited B column |
| `ellipsoid_pi` | Thornton et al. 1986 | 10.1002/j.1460-2075.1986.tb04226.x | `structure.ellipsoid_protrusion` |
| `cx` | Pintar, Carugo and Pongor 2002 | 10.1093/bioinformatics/18.7.980 | `structure.StructureTrack.protrusion` |
| `hse_up` | Hamelryck 2005 | 10.1002/prot.20379 | `structure.half_sphere_exposure` |
| `hse_down` | Hamelryck 2005 | 10.1002/prot.20379 | `structure.half_sphere_exposure` |
| `hse_discotope2` | the quantity from Hamelryck 2005, the combination `-0.5*UHS - 0.25*DHS` from Kringelum et al. 2012 | 10.1002/prot.20379; 10.1371/journal.pcbi.1002829 | `structure.discotope2_hse` |
| `parker` | Parker, Guo and Hodges 1986 | 10.1021/bi00367a013 | `scales.PARKER_HYDROPHILICITY` |
| `emini` | Emini et al. 1985 | 10.1128/jvi.55.3.836-839.1985 | `scales.EMINI_SURFACE_PROB` |
| `kolaskar_tongaonkar` | Kolaskar and Tongaonkar 1990 | 10.1016/0014-5793(90)80535-q | `scales.KOLASKAR_TONGAONKAR_ANTIGENICITY` |
| `flexibility` | Vihinen, Torkkila and Riikonen 1994 (AAindex VINM940101) | 10.1002/prot.340190207 | `scales.VIHINEN_FLEXIBILITY` |
| `chou_fasman_turn` | Chou and Fasman 1978 | 10.1002/9780470122921.ch2 | `scales.CHOU_FASMAN_TURN` |

Four references stand behind cells above rather than beside them, and each
is cited where it is used.

| What it supports | Reference | DOI |
|---|---|---|
| the ellipsoid the protrusion index is measured against | Taylor, Thornton and Turnell 1983 | 10.1016/0263-7855(83)80001-0 |
| the centre-of-mass form of the protrusion index, as against the C-alpha form | Ponomarenko et al. 2008, ElliPro | 10.1186/1471-2105-9-514 |
| the method the flexibility scale follows, whose table is not the one used here | Karplus and Schulz 1985 | 10.1007/BF01195768 |
| turn propensity as an antigenicity predictor, which is the ground the IEDB cites for its beta-turn method | Pellequer, Westhof and Van Regenmortel 1993 | 10.1016/0165-2478(93)90072-a |

Two rows need their divided attribution stating plainly.

`hse_discotope2` is not one paper's quantity. The half-sphere counts are
Hamelryck's; the weighted combination of the upper and lower counts, and the
weights themselves, are DiscoTope 2.0's, from its Table S2. Scoring the
combination without scoring the two counts separately would attribute the
result to whichever of the two papers a reader guessed, so all three are
scored under their own names.

`flexibility` is the one feature whose table and whose method come from
different authors. The method is Karplus and Schulz's: a scale built from
the temperature factors of alpha carbons. The twenty values in
`episieve/scales.py` are Vihinen's, and the module records that they were
labelled Karplus and Schulz until they were compared against the source.
The correction is in the code, which makes the code right and the citation
in `feature_survey.md` the thing that had to be brought into line.

## What the IEDB Analysis Resource serves now

Read once from the two documentation pages the resource serves for its
B-cell tools, at `nextgen-tools.iedb.org/docs/tools/bcell_sequence/` and
`.../bcell_structure/`, and cross-checked against the method identifiers in
the front-end bundle those pages are served with, so that the list is what
the interface offers and not only what the documentation describes.

| Input | Method | Kind | Default window | Identifier in the front end |
|---|---|---|---|---|
| sequence | BepiPred-3.0 | model | 9 | `bepipred-3.0` |
| sequence | Chou & Fasman beta-turn | scale | 7 | `chou_fasman-1.0` |
| sequence | Emini surface accessibility | scale | 6 | `emini-1.0` |
| sequence | Karplus & Schulz flexibility | scale | 7 | `karplus_schulz-1.0` |
| sequence | Kolaskar & Tongaonkar antigenicity | scale | 7 | `kolaskar_tongaonkar-1.0` |
| sequence | Parker hydrophilicity | scale | 7 | `parker-1.0` |
| structure | ElliPro | geometric | - | `ellipro` |
| structure | DiscoTope-3.0 | model | - | `discotope` |

So five propensity scales, two models and one geometric method. Against the
eleven:

| Standing | How many | Which |
|---|---|---|
| the same quantity, the same definition | 5 | `chou_fasman_turn`, `emini`, `kolaskar_tongaonkar`, `parker`, `ellipsoid_pi` |
| the same slot, a different table | 1 | `flexibility` |
| not served at all | 5 | `bfactor_z`, `cx`, `hse_up`, `hse_down`, `hse_discotope2` |

Six of the eleven are in the tools a reader can run today, five of them
under definitions that match ours. The five that are absent are not absent
by accident, and the half-sphere counts are the informative case: the
structure tool serves DiscoTope-3.0, whose feature set is sequence and
structure embeddings, RSA, the model confidence of a predicted structure,
the antigen's length and a residue encoding, and the half-sphere counts went
out of the resource with version 2.0. The quantity is still computable — it
ships in Biopython as `Bio.PDB.HSExposure`, which is the author's own code —
but a library is not a service, and no epitope service here computes it.

`flexibility` is the single slot where the resource and this work disagree
about the table rather than about the quantity. The page states the method
it serves: "The center is the first amino acid of the six-amino-acid window;
three scales describe flexibility instead of one." This work carries one
averaged scale, Vihinen's, at a window of nine. The resource therefore
serves a flexibility method in that slot, and does not serve the table used
here.

### The four scale tables, value by value

The sequence page prints the twenty values of four of its five scales. Each
was compared against the corresponding table in `episieve/scales.py` by
value, residue by residue.

| Scale | Values compared | Agreeing | Mismatching |
|---|---|---|---|
| Chou & Fasman beta-turn | 20 | 20 | 0 |
| Emini surface accessibility | 20 | 20 | 0 |
| Kolaskar & Tongaonkar antigenicity | 20 | 20 | 0 |
| Parker hydrophilicity | 20 | 20 | 0 |
| Karplus & Schulz flexibility | - | - | - |

Nothing mismatched in any of the four. The fifth has no table on the page,
for the reason quoted above, so there is nothing there to compare the
Vihinen table against, and the agreement of the other four says nothing
about it either way.

What this establishes is the tables and only the tables. Window length,
which residue of the window carries the score, and whether the values are
combined by a mean or by a product are separate choices, recorded for this
work in `episieve/featurise.py`; they are not all the same as the page's,
and a scale table that matches value for value can still produce a
different profile. The comparison was run against the pages as fetched. No
output file is committed for it, because the pages are not committed, and
refetching them is what reproduces it.

## What could not be reached, and why

Reachability was measured once per host. The proxy answers a denied host
with `CONNECT tunnel failed, response 403`, which is a policy decision of
this environment and not evidence about the host, so a denial here says
nothing about whether the service behind it is alive. Denials were not
retried, and no denied question was answered from another host.

| Host | Result | What it gates |
|---|---|---|
| `nextgen-tools.iedb.org` | reachable | the two tool documentation pages and the front-end bundle read above |
| `www.iedb.org` | reachable | the resource's own pages |
| `api-nextgen-tools.iedb.org` | 403 | the method list the interface calls at run time, as against the one it documents |
| `tools.iedb.org` | 403 | the legacy tool pages, and which DiscoTope version they serve |
| `help.iedb.org`, `docs.iedb.org`, `b-cell.iedb.org` | 403 | the resource's help and documentation outside the next-generation site |
| `services.healthtech.dtu.dk` | 403 | whether the DiscoTope 2.0 and BepiPred servers still answer |
| `ftp.icgeb.trieste.it` | not probed | the CX distribution the original paper names. It is an FTP address and this environment reaches outward only through an HTTPS proxy, so it was not attempted at all |

Four questions are therefore unanswered, and are recorded as unanswered
rather than filled in from the literature:

- whether the legacy site still serves a DiscoTope version, and which.
- whether DiscoTope 2.0's own server still answers, which is what would
  settle whether `hse_discotope2` runs in any public service.
- whether BEpro, the other published method carrying half-sphere exposure,
  still answers at the address its paper gives.
- whether CX is still distributed from the address its paper gives.

None of the four changes a number measured here. Each would change a
sentence about what the field currently runs, which is why the sentences
above are written to the checks that were actually made.

## Where the reason for each feature is written down

In two places, and they agree. `feature_survey.md` carries the per-feature
table, under a standing condition:

> Every feature below is drawn from a published structure-based B-cell
> epitope predictor or from the paper that introduced the quantity to
> antigenicity. Nothing is included because it seemed plausible.

And `episieve/featscore.py` carries the same sources as code, with the
reason for keeping them there:

> Where each feature comes from: the paper that introduced it to
> antigenicity and the predictor that carries it. Sources are stated here
> so that a feature cannot be added without one.

A feature with no entry in `SOURCES` is a feature the package will not
describe, which is the mechanical form of the condition the document
states in prose.
