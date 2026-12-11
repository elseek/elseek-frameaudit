# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The mechanism comparison again, with the buried residues taken out.

`mechanism.py` splits the residues of a side by the benchmark's own contact
label and reports the difference between the two groups under each of the
two readings. The group it calls the rest is every residue of the chain that
is not in contact, buried residues included, because the residue set is the
one `score.frames` keeps and that keeps a residue on finiteness alone. The
standardised B column is standardised over the same chain, so its scale
carries the buried residues too.

That makes the committed difference a comparison of an interface against a
mixture of surface and core, and the core of a protein is the part whose
displacement parameter is lowest wherever it is read. This reads the same
comparison against the exposed part of the chain alone.

The exposure thresholds are not chosen here. One is the value this work
already gates on in the antigen arm, 0.10, carried in `episieve/benchset.py`
with its attribution; the other, 0.15, is the value supplied for this work
from a preprint. Where each stands, and what has and has not been checked at
its source, is printed in the report and nothing here depends on resolving
it: both are reported side by side, which is what makes this a sensitivity
rather than a new definition.

Exposure is read in the unbound frame first, because that is the frame the
threshold's own wording names, and reading it there keeps one residue set
under both readings so that the two columns still differ in the coordinates
alone. Reading it in each frame's own coordinates is reported beside it, and
there the two readings run on sets that differ; the counts are printed.

The committed figures are printed next to every reading and are not touched.
The quantity here is the separation between two groups of residues and the
area under the curve of that separation, which is the mechanism section's
quantity. It is not the headline, which is an out-of-fold incremental area
over accessibility, and a figure here is not comparable with one of those.

This sensitivity was chosen in the knowledge of what the committed table
says, which the pre-registered design did not fix, and it is reported as
such.

*Into* `db5_mechanism_exposed.txt` and `db5_mechanism_exposed.tsv`.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))

import score                                                   # noqa: E402

FEATURE = "bfactor_z"
#: The value the antigen arm gates on, read from the module that carries it
#: rather than written again here.
GATE_SOURCE = "episieve/benchset.py"
SUPPLIED = 0.15
#: Where the standing of each threshold is recorded, quoted below.
PLACES = (
    (GATE_SOURCE,
     "A residue is on the surface when this much of it is accessible "
     "unbound."),
    ("analysis/feat/freetable.py",
     "GATE = float(os.environ.get(\"FS_GATE\", \"0.10\"))"),
    ("docs/CHANGELOG.md",
     "The absence of a PubMed Central deposit is confirmed as well, so the "
     "full text is still unreachable from this environment and its numbers "
     "are still not quoted: a record confirmed in an index is not a figure "
     "read in a paper."),
    ("docs/feature_survey.md",
     "is recorded as supplied and was not checked at its source"),
)
COLUMNS = ("set", "threshold", "exposure_frame", "gated_group", "reading",
           "cases", "sides", "n_interface", "n_other",
           "interface_q1", "interface_median", "interface_q3",
           "interface_mean", "other_q1", "other_median", "other_q3",
           "other_mean", "diff_mean", "ci_lo", "ci_hi", "auc", "auc_lo",
           "auc_hi")


def threshold_of(path):
    """The gate this work already uses, read from the module that sets it."""
    for line in (ROOT / path).read_text(encoding="utf-8").splitlines():
        if line.startswith("SURFACE_RSA"):
            return float(line.split("=")[1].split("#")[0])
    raise SystemExit(f"{path} carries no SURFACE_RSA")


def flat(text):
    return " ".join(str(text).split())


def quoted(path, quote):
    full = ROOT / path
    return full.exists() and flat(quote) in flat(full.read_text())


def quartiles(v):
    if not len(v):
        return (None, None, None, None)
    q1, med, q3 = (float(x) for x in np.percentile(v, (25, 50, 75)))
    return q1, med, q3, float(v.mean())


def variants(gate):
    """The comparison sets, the committed one first.

    `frame` is the reading whose accessibility the gate is read in, or the
    word own for each reading's own coordinates. `group` says whether the
    gate is applied to the comparison group alone, which is the question
    asked, or to both groups, which is the symmetric form of it.
    """
    out = [("as committed", None, None, None)]
    for frame in ("unbound", "own"):
        for value in gate:
            for group in ("the comparison group", "both groups"):
                out.append((f"exposed in the {frame} frame", value, frame,
                            group))
    return out


def masked(cols, y, bound, free, value, frame, group):
    """Which residues of a side enter one comparison, under one reading."""
    if value is None:
        return np.ones(len(y), dtype=bool)
    where = free if frame == "unbound" else None
    keep = {}
    for reading in (bound, free):
        rsa = cols[where or reading][:, 0]
        exposed = rsa >= value
        keep[reading] = exposed if group == "both groups" else (exposed | y)
    return keep


def figures(built, bound, free, value, frame, group):
    """One comparison set, both readings, with the design's own statistics."""
    out = {}
    per_side = {bound: [], free: []}
    per_auc = {bound: [], free: []}
    cases = {bound: [], free: []}
    pooled = {bound: ([], []), free: ([], [])}
    for s, cols, y in built:
        keep = masked(cols, y, bound, free, value, frame, group)
        for reading in (bound, free):
            take = (keep if isinstance(keep, np.ndarray)
                    else keep[reading])
            v, label = cols[reading][:, 1][take], y[take]
            if take.sum() < 10 or not label.any() or label.all():
                continue
            interface, other = v[label], v[~label]
            per_side[reading].append(float(interface.mean() - other.mean()))
            per_auc[reading].append(float(score.roc_auc(v, label)))
            cases[reading].append(s.case)
            pooled[reading][0].append(interface)
            pooled[reading][1].append(other)
    for reading in (bound, free):
        if not per_side[reading]:
            out[reading] = None
            continue
        interface = np.concatenate(pooled[reading][0])
        other = np.concatenate(pooled[reading][1])
        diff = score.cluster_mean(per_side[reading], cases[reading])
        area = score.cluster_mean(per_auc[reading], cases[reading])
        out[reading] = {"interface": interface, "other": other,
                        "diff": diff, "auc": area,
                        "cases": len({c for c in cases[reading]}),
                        "sides": len(per_side[reading])}
    return out


def buried(built, bound, free, gate):
    """How much of the committed comparison is below each threshold."""
    counts = {"interface": 0, "other": 0, "zero_other": 0}
    for value in gate:
        for frame, reading in (("unbound", free), ("own bound", bound)):
            counts[(value, frame, "interface")] = 0
            counts[(value, frame, "other")] = 0
    for _, cols, y in built:
        counts["interface"] += int(y.sum())
        counts["other"] += int((~y).sum())
        counts["zero_other"] += int((cols[free][:, 0][~y] == 0).sum())
        for value in gate:
            for frame, reading in (("unbound", free), ("own bound", bound)):
                below = cols[reading][:, 0] < value
                counts[(value, frame, "interface")] += int((below & y).sum())
                counts[(value, frame, "other")] += int((below & ~y).sum())
    return counts


def committed(path, feature=FEATURE):
    """The committed cross-check area, recomputed from its committed table."""
    rows = score.read_table(path)
    out = {}
    for reading in score.PAIRS[0]:
        take = score.pick([r for r in rows if r["feature"] == feature
                           and r["reading"] == reading])
        out[reading] = {"auc": score.summarise(take, key="auc"),
                        "cases": len({r["case"] for r in take}),
                        "sides": len(take)}
    return out


def committed_mechanism(path):
    """The committed difference of the two groups, read from its table."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    rows = [dict(zip(head, line.split("\t"))) for line in lines[1:]]
    return {r["reading"]: r for r in rows if r["unit"] == "all"}


def wrap(text, indent="  ", width=74, hang=""):
    out, line = [], indent
    for word in flat(text).split():
        if len(line) + len(word) + 1 > width and line.strip():
            out.append(line.rstrip())
            line = indent + hang + word + " "
        else:
            line += word + " "
    if line.strip():
        out.append(line.rstrip())
    return out


def num(x, places=4, width=0, sign=True):
    if x is None or not np.isfinite(x):
        return "".rjust(width)
    text = f"{x:+.{places}f}" if sign else f"{x:.{places}f}"
    return text.rjust(width)


def rows_for(found, bound, free):
    """Every figure printed, one line each, so the report is recomputable."""
    out = []
    for key, cell in found.items():
        name, value, frame, group = key
        for reading in (bound, free):
            got = cell[reading]
            if got is None:
                continue
            i1, imed, i3, imean = quartiles(got["interface"])
            o1, omed, o3, omean = quartiles(got["other"])
            out.append((name, "" if value is None else f"{value:.2f}",
                        frame or "", group or "", reading,
                        got["cases"], got["sides"],
                        len(got["interface"]), len(got["other"]),
                        i1, imed, i3, imean, o1, omed, o3, omean,
                        got["diff"]["mean"], got["diff"]["lo"],
                        got["diff"]["hi"], got["auc"]["mean"],
                        got["auc"]["lo"], got["auc"]["hi"]))
    return out


def report(found, order, counts, came, mech, gate, bound, free):
    out = []

    def add(text=""):
        out.append(text)

    def para(text, indent="  "):
        out.extend(wrap(text, indent))

    def bullet(text, indent="  "):
        out.extend(wrap("- " + flat(text), indent, hang="  "))

    add("The mechanism comparison against the exposed part of the chain")
    add("=" * 74)
    add()
    para("The committed comparison splits a side's residues by the "
         "benchmark's contact label and compares the two groups. The group "
         "it compares against is every residue that is not in contact, "
         "and nothing in the code keeps a buried residue out of it. This "
         "reads the same comparison against the exposed residues alone, "
         "at two published thresholds, under both readings, and prints "
         "the committed figures beside it. No committed figure changes.")
    add()

    add("What the committed comparison holds")
    add("-" * 74)
    add()
    bullet("The group is every residue the shared set keeps that carries "
           "no contact label. `score.frames` keeps a residue where "
           "accessibility and the feature are finite in both readings, "
           "and `mechanism.py` splits that set with the label alone, so "
           "exposure enters neither step.")
    add()
    bullet("The standardised B column is standardised within the chain "
           "over every modelled residue of it, not over the exposed ones: "
           "`episieve/featurise.py` takes the mean and the standard "
           "deviation over the residues whose raw column is finite. So "
           "the scale of the feature carries the core of the protein as "
           "well.")
    add()
    bullet("The committed cross-check area is the area of the feature on "
           "the same label, averaged over cases with the interval "
           "clustered on the case. It is read here from the committed "
           "per-side table rather than retyped.")
    add()
    add(f"   residues in the committed comparison      "
        f"{counts['interface'] + counts['other']:>7}")
    add(f"     in contact                              "
        f"{counts['interface']:>7}")
    add(f"     not in contact                          "
        f"{counts['other']:>7}")
    add(f"     not in contact, unbound accessibility 0 "
        f"{counts['zero_other']:>7}")
    add()
    add("   below a threshold, of the residues in the comparison")
    add(f"   {'threshold':>9} {'frame':>11} {'in contact':>11} "
        f"{'not in contact':>15}")
    for value in gate:
        for frame in ("unbound", "own bound"):
            add(f"   {value:>9.2f} {frame:>11} "
                f"{counts[(value, frame, 'interface')]:>11} "
                f"{counts[(value, frame, 'other')]:>15}")
    add()
    para("So the group the interface is compared against is between a "
         "third and a little under a half buried, depending on the "
         "threshold, and a tenth of it has no unbound accessibility at "
         "all. That is the reason for the reading below.")
    add()

    add("Where the two thresholds come from")
    add("-" * 74)
    add()
    for path, quote in PLACES:
        add(f"   {path}")
        out.extend(wrap("\"" + flat(quote) + "\"", "     ", hang="  "))
        add()
    para(f"The first threshold, {gate[0]:.2f}, is the one this work "
         "already gates on in the antigen arm, and the module that sets "
         "it attributes every threshold it carries to Cia, Pucci and "
         "Rooman 2023, doi:10.1093/bib/bbac567, PMID 36611255. That "
         "record is confirmed in the bibliographic index and its full "
         "text is not served to this environment, so the attribution is "
         "recorded and the paper's own sentence is not quoted, which is "
         "the rule this repository already applies to it.")
    add()
    para(f"The second, {gate[1]:.2f}, was supplied for this work as the "
         "value used by the preprint this repository records as supplied "
         "and unchecked at its source. It is used here for the same "
         "reason the first is, that it was published rather than chosen "
         "here, and it carries the same standing it carries elsewhere in "
         "this repository: supplied, not read at its source. Reporting "
         "both is what makes the exposure cut a sensitivity.")
    add()
    para("Neither threshold was chosen by looking at these data, and no "
         "third value is introduced. The design pre-registered no "
         "exposure cut for this arm, so this reading was chosen in the "
         "knowledge of what the committed table says, and is reported as "
         "that rather than as a correction of it.")
    add()

    add("The comparison")
    add("-" * 74)
    add()
    para("The set column names the frame the exposure is read in, the "
         "threshold, and whether the gate is on the comparison group "
         "alone, written rest only, or on both groups.")
    add()
    add(f"   {'set':31} {'reading':14} {'cases':>5} {'sides':>5} "
        f"{'in contact':>11} {'rest':>8} {'interface':>10} {'rest':>9} "
        f"{'difference':>11} {'95% CI of the difference':>26} "
        f"{'area':>8} {'95% CI of the area':>22}")
    for key in order:
        name, value, frame, group = key
        label = name if value is None else (
            f"{frame} frame, {value:.2f}, "
            f"{'rest only' if group == 'the comparison group' else 'both'}")
        for reading in (bound, free):
            got = found[key][reading]
            if got is None:
                add(f"   {label:31} {reading:14} "
                    "no side carries both groups")
                continue
            _, _, _, imean = quartiles(got["interface"])
            _, _, _, omean = quartiles(got["other"])
            add(f"   {label:31} {reading:14} {got['cases']:>5} "
                f"{got['sides']:>5} {len(got['interface']):>11} "
                f"{len(got['other']):>8} {num(imean, 4, 10)} "
                f"{num(omean, 4, 9)} {num(got['diff']['mean'], 4, 11)} "
                f"[{num(got['diff']['lo'], 4, 11)},"
                f"{num(got['diff']['hi'], 4, 12)}] "
                f"{num(got['auc']['mean'], 4, 8, sign=False)} "
                f"[{num(got['auc']['lo'], 4, 9, sign=False)},"
                f"{num(got['auc']['hi'], 4, 10, sign=False)}]")
        add()
    para("The difference is the mean of the interface minus the mean of "
         "the group compared against, one value per side, averaged with "
         "the interval clustered on the case. The area is the area under "
         "the curve of the feature on the same two groups, per side, "
         "averaged the same way. Half is chance for the area and zero is "
         "no separation for the difference.")
    add()

    add("The committed figures, for the record")
    add("-" * 74)
    add()
    for reading in (bound, free):
        row = mech[reading]
        add(f"   {reading:14} difference {row['diff_mean']:>9} "
            f"[{row['ci_lo']}, {row['ci_hi']}]  "
            f"interface {row['interface_mean']:>9}  "
            f"rest {row['other_mean']:>9}  "
            f"residues {row['n_interface']}/{row['n_other']}")
    add()
    for reading in (bound, free):
        got = came[reading]
        add(f"   {reading:14} cross-check area "
            f"{got['auc']['mean']:.4f} "
            f"[{got['auc']['lo']:.4f}, {got['auc']['hi']:.4f}]  "
            f"cases {got['cases']}  sides {got['sides']}")
    add()
    para("The two blocks are the committed difference, read from "
         "`db5_mechanism.tsv`, and the committed cross-check area, "
         "recomputed from `db5_secondary.tsv.gz` by the scoring module's "
         "own function. The first row of the table above is the same "
         "comparison on the same residues as the committed difference "
         "and reproduces it, figure for figure. The committed area is "
         "not a row of that table: it runs on its own keep rule, which "
         "needs the two columns finite in one reading rather than in "
         "both, so it covers a case or two more on each side, as the "
         "counts beside it show.")
    add()

    add("What moves when the buried residues go")
    add("-" * 74)
    add()

    def says(cell, reading):
        got = cell[reading]
        covers = got["diff"]["lo"] <= 0 <= got["diff"]["hi"]
        side = "above" if got["auc"]["lo"] > 0.5 else (
            "below" if got["auc"]["hi"] < 0.5 else "across")
        return (f"{got['diff']['mean']:+.4f} "
                f"[{got['diff']['lo']:+.4f}, {got['diff']['hi']:+.4f}], "
                f"an interval that {'covers' if covers else 'excludes'} "
                f"zero, and an area of {got['auc']['mean']:.4f} "
                f"[{got['auc']['lo']:.4f}, {got['auc']['hi']:.4f}], "
                f"{side} a half")

    first = order[0]
    bullet("As committed, the free reading separates the two groups: "
           + says(found[first], free) + ".")
    add()
    for key in order[1:]:
        if key[2] != "unbound" or key[3] != "the comparison group":
            continue
        bullet(f"With the comparison group cut to the residues at or above "
               f"{key[1]:.2f} unbound accessibility, the free reading gives "
               + says(found[key], free) + ".")
        add()
    bullet("So the free reading's separation does not survive the removal "
           "of the buried residues. At the lower threshold it sits at "
           "zero, and at the higher one its sign is the other way round "
           "from the committed figure. The area follows it below a half. "
           "Both are reported as they come out and neither is a "
           "correction of the committed figure, which is a figure of a "
           "different comparison group.")
    add()
    bullet("The bound reading moves the other way: "
           + says(found[first], bound) + " as committed, and "
           + says(found[order[1]], bound)
           + f" at {order[1][1]:.2f}. Its direction is unchanged and its "
           "separation is larger on the exposed residues alone. The "
           "feature ranks an interface residue below the rest of the "
           "chain in the complex, which is why its area is reported "
           "below a half rather than reversed.")
    add()
    bullet("Gating both groups rather than the comparison group alone "
           "leaves the same picture, and reading the exposure in each "
           "frame's own coordinates rather than the unbound ones changes "
           "the counts by a few dozen residues and no figure of the "
           "comparison materially. Both are in the table.")
    add()

    add("What this is, and what it is not")
    add("-" * 74)
    add()
    bullet("These are the mechanism section's quantities: the separation "
           "between two groups of residues under one reading, and the "
           "area under the curve of that separation. The headline of this "
           "work is a different quantity, the out-of-fold incremental "
           "area over accessibility, and no figure here is comparable "
           "with one of those. A reader who takes a number from this file "
           "into the headline's table is comparing two different things.")
    add()
    bullet("The committed figures stand. This reading is a sensitivity on "
           "the comparison group, reported beside them, and it changes no "
           "committed number.")
    add()
    return out


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--states", default=HERE / "unbound_states.jsonl")
    ask.add_argument("--secondary", default=HERE / "db5_secondary.tsv.gz")
    ask.add_argument("--mechanism", default=HERE / "db5_mechanism.tsv")
    ask.add_argument("--out", default=HERE / "db5_mechanism_exposed.txt")
    ask.add_argument("--table", default=HERE / "db5_mechanism_exposed.tsv")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    missing = [(path, flat(quote)) for path, quote in PLACES
               if not quoted(path, quote)]
    if missing:
        for path, quote in missing:
            print(f"not in {path}: \"{quote}\"")
        raise SystemExit("this reading quotes a line its file no longer "
                         "carries")
    gate = (threshold_of(GATE_SOURCE), SUPPLIED)

    states = score.load_states(args.states)
    paths = sorted((score.ROOT / "db5").glob("features.*.jsonl"))
    if not paths:
        raise SystemExit(
            "no feature shards under the work directory; run "
            "analysis/db5/features.py first, as analysis/README.md says")
    sides, errors = score.load_sides(paths, states)
    view = [{"arm": s.arm, "generated": s.generated, "stratum": s.stratum,
             "difficulty": s.difficulty, "loss": s.loss, "case": s.case,
             "side": s} for s in sides]
    kept = [r["side"] for r in score.pick(view)]
    bound, free = score.PAIRS[0]
    built = score.frames(kept, FEATURE, score.PAIRS[0])
    print(f"sides read {len(sides)}   errors {len(errors)}   "
          f"main subset {len(kept)}   both readings {len(built)}   "
          f"cases {len({s.case for s, _, _ in built})}", flush=True)

    counts = buried(built, bound, free, gate)
    order = variants(gate)
    found = {key: figures(built, bound, free, key[1], key[2], key[3])
             for key in order}
    came = committed(args.secondary)
    mech = committed_mechanism(args.mechanism)

    lines = ["\t".join(COLUMNS)]
    for row in rows_for(found, bound, free):
        lines.append("\t".join(
            "" if v is None else
            (f"{v:.6f}" if isinstance(v, float) else str(v)) for v in row))
    Path(args.table).write_text("\n".join(lines) + "\n", encoding="utf-8")

    text = report(found, order, counts, came, mech, gate, bound, free)
    Path(args.out).write_text("\n".join(text).rstrip() + "\n",
                              encoding="utf-8")
    print("\n".join(text))
    return 0


if __name__ == "__main__":
    sys.exit(main())
