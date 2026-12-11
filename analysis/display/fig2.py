# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The four-part drawing of what each descriptor adds, and where it stops.

Nothing is measured here. Every value drawn is read from one of the four
assembled tables beside this script, which carry the file and the line
each of their own values was copied from, so a reader who doubts a
marker can walk from the drawing to the committed report in two steps.
The three figures this script does not take from those tables, the rank
correlation and its interval, are read from the committed benchmark
report, and the run stops if the table they stand in has moved.

Three choices are deliberate and are written down in the record beside
the output rather than left in the code.

The two interval plots share one horizontal range, so a marker's
distance from the reference line means the same thing in both, and they
share one row order, so a row sits at the same height in both. The order
is the one the antigen path's bound reading gives, descending.

The displacement axis is logarithmic. The record says what the
distribution looks like on each scale and why that settles it, and notes
that a rank correlation is unchanged by the transform, so the figure
annotated on that axis is the one the committed report measured.

Each series is given a colour and a marker shape, and either alone
separates it. The palette is a published set designed for colour-vision
deficiency; the record names it and says why these entries.
"""
import argparse
import importlib.util
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT))

from episieve import report as writer                           # noqa: E402

_LOADED = {}


def module_from(name, relative):
    """Load a sibling script as a module, so its readers are reused."""
    if name not in _LOADED:
        spec = importlib.util.spec_from_file_location(
            f"_draw_{name}", ROOT / relative)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        _LOADED[name] = module
    return _LOADED[name]


#: The assembled tables and their column headers, read rather than
#: restated, so a change to either is a failure here and not a silent
#: mismatch between the drawing and the table it draws.
copied = module_from("copied", "analysis/display/fig2_tables.py")

LABELS = HERE / "feature_labels.tsv"
CONFOUND = ROOT / "analysis" / "db5" / "irmsd_confound.txt"
CORRELATION_HEADING = "The rank correlation with displacement"
SUBJECT = "bfactor_z"

#: The Color Universal Design set of Okabe and Ito. Blue, orange and
#: bluish green are three of the eight, and are the three the set's own
#: guidance pairs when a reader may be unable to separate red and green.
FRAME_COLOUR = {"bound": "#0072B2", "free": "#E69F00",
                "predicted": "#009E73"}
FRAME_MARKER = {"bound": "o", "free": "s", "predicted": "^"}
FRAME_NAME = {"bound": "bound", "free": "free",
              "predicted": "predicted"}
INK = "black"

#: A full page across, in millimetres, and the height the four parts
#: need at that width. The figure is written at its printed size, so a
#: size in points here is a size in points on the page.
WIDTH_MM, HEIGHT_MM = 183.0, 152.0
MM = 25.4
#: No lettering in the output falls below this, in points.
SMALLEST_PT = 7.0
BODY_PT, TICK_PT, LETTER_PT = 7.5, 7.0, 9.0
DPI = 600

#: The horizontal range both interval plots are drawn on.
GAIN_RANGE = (-0.02, 0.14)
#: The range both axes of the paired comparison are drawn on. One range
#: for both is what puts the line of equality at forty-five degrees.
PAIRED_RANGE = (-0.55, 0.45)

OUTPUTS = ("fig2.png", "fig2.pdf", "fig2.txt")


def rel(path):
    """A file, named as this repository's own tree names it."""
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def labels(path=None):
    """The name each feature is given in a drawing."""
    path = LABELS if path is None else path
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    if header[:2] != ["identifier", "label"]:
        raise SystemExit(f"{rel(path)} no longer opens with the two "
                         f"columns this script reads")
    out = {}
    for line in lines[1:]:
        field = line.split("\t")
        if len(field) >= 2:
            out[field[0]] = field[1]
    return out


def table(name, header):
    """One assembled table, as a list of dictionaries."""
    rows = copied.rows_of(HERE / name, header)
    return [dict(zip(header, field)) for _, field in rows]


def correlation(path=None):
    """The committed rank correlation of the subject, and its interval."""
    path = CONFOUND if path is None else path
    lines = path.read_text(encoding="utf-8").splitlines()
    start = next((i for i, text in enumerate(lines)
                  if text.strip() == CORRELATION_HEADING), None)
    if start is None:
        raise SystemExit(f"{rel(path)} no longer carries "
                         f"\"{CORRELATION_HEADING}\"")
    for i in range(start + 1, len(lines)):
        field = lines[i].split()
        if field[:1] == [SUBJECT]:
            lo, hi = field[3].strip("[]").split(",")
            return {"cases": field[1], "rho": field[2], "lo": lo,
                    "hi": hi, "source": f"{rel(path)}:{i + 1}"}
        if field and field[0].startswith("="):
            break
    raise SystemExit(f"{rel(path)} no longer carries a row of {SUBJECT} "
                     f"under \"{CORRELATION_HEADING}\"")


def edges_of(bands):
    """The band cuts, read out of the names the committed table gives.

    The cuts are the benchmark's own and are not restated here: every
    number in them is taken from the band names in the copied table, and
    the open bands have to agree with the closed one or the run stops.
    """
    found = {}
    for band in bands:
        found[band] = [float(n) for n in re.findall(r"\d+\.\d+", band)]
    closed = [b for b, n in found.items() if len(n) == 2]
    if len(closed) != 1:
        raise SystemExit("the copied table no longer carries one band "
                         "with two cuts in its name")
    low, high = found[closed[0]]
    below = [b for b, n in found.items()
             if len(n) == 1 and n[0] == low and b != closed[0]]
    above = [b for b, n in found.items()
             if len(n) == 1 and n[0] == high and b != closed[0]]
    if not below or not above:
        raise SystemExit("the open bands of the copied table no longer "
                         "agree with the cuts of the closed one")
    return (low, high), {below[0]: (None, low), closed[0]: (low, high),
                         above[0]: (high, None)}


def order_of(rows):
    """The features, by the antigen path's bound increment, descending."""
    bound = {row["feature"]: float(row["increment"]) for row in rows
             if row["frame"] == "bound"}
    return sorted(bound, key=lambda name: -bound[name])


def stacked(label, longest=17):
    """A row name, broken over two lines when it is long.

    A name that carries a parenthesis breaks before it, because that is
    where the name itself divides. Any other long name breaks at the
    space nearest its middle. Nothing is shortened: the whole name
    stands, which is what lets a reader match a row to the table.
    """
    if len(label) <= longest:
        return label
    if " (" in label:
        head, tail = label.split(" (", 1)
        return f"{head}\n({tail}"
    spaces = [i for i, c in enumerate(label) if c == " "]
    if not spaces:
        return label
    at = min(spaces, key=lambda i: abs(i - len(label) / 2))
    return label[:at] + "\n" + label[at + 1:]


def letter(ax, mark):
    """A part's letter, outside its frame at the upper left."""
    ax.text(-0.01, 1.0, mark, transform=ax.transAxes, fontsize=LETTER_PT,
            fontweight="bold", color=INK, ha="right", va="bottom")


def forest(ax, rows, order, frames, name, offsets):
    """Markers and interval bars, one row per feature, one per frame."""
    seen = {}
    for row in rows:
        seen[(row["feature"], row["frame"])] = row
    for i, feature in enumerate(order):
        for frame, step in zip(frames, offsets):
            row = seen.get((feature, frame))
            if row is None:
                continue
            value = float(row["increment"])
            low, high = float(row["ci_low"]), float(row["ci_high"])
            ax.errorbar(
                value, -i + step,
                xerr=[[value - low], [high - value]],
                fmt=FRAME_MARKER[frame], markersize=3.0,
                color=FRAME_COLOUR[frame], ecolor=FRAME_COLOUR[frame],
                elinewidth=0.7, capsize=1.3, capthick=0.7,
                markeredgewidth=0.0, zorder=3)
    ax.axvline(0.0, color=INK, linewidth=0.6, zorder=2)
    ax.set_yticks([-i for i in range(len(order))])
    ax.set_yticklabels([stacked(name[f]) for f in order])
    ax.set_ylim(-len(order) + 0.4, 0.6)
    ax.set_xlim(*GAIN_RANGE)
    ax.set_xlabel("incremental AUC over RSA")
    handles = [ax.plot([], [], FRAME_MARKER[f], color=FRAME_COLOUR[f],
                       markersize=3.0, markeredgewidth=0.0,
                       label=FRAME_NAME[f])[0] for f in frames]
    ax.legend(handles=handles, loc="lower right", frameon=False,
              fontsize=SMALLEST_PT, handletextpad=0.4,
              borderaxespad=0.3, labelspacing=0.3)


def paired(ax, rows):
    """Each antigen once: the two readings against each other."""
    x = np.array([float(row["bound"]) for row in rows])
    y = np.array([float(row["free"]) for row in rows])
    ax.plot(PAIRED_RANGE, PAIRED_RANGE, color=INK, linewidth=0.7,
            linestyle=(0, (4, 2)), zorder=2)
    ax.axhline(0.0, color=INK, linewidth=0.4, alpha=0.35, zorder=1)
    ax.axvline(0.0, color=INK, linewidth=0.4, alpha=0.35, zorder=1)
    ax.plot(x, y, "o", markersize=2.2, markerfacecolor="none",
            markeredgecolor=INK, markeredgewidth=0.45, zorder=3)
    ax.set_xlim(*PAIRED_RANGE)
    ax.set_ylim(*PAIRED_RANGE)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("incremental AUC over RSA, bound")
    ax.set_ylabel("incremental AUC over RSA, free")
    higher = int(np.sum(x > y))
    lower = int(np.sum(x < y))
    ax.text(0.97, 0.06, f"bound higher, {higher}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=SMALLEST_PT, color=INK)
    ax.text(0.04, 0.94, f"free higher, {lower}", transform=ax.transAxes,
            ha="left", va="top", fontsize=SMALLEST_PT, color=INK)
    return higher, lower, len(rows)


def displacement(ax, rows, cuts, spans, found):
    """Each case once: the loss against the displacement, on a log axis."""
    x = np.array([float(row["irmsd"]) for row in rows])
    y = np.array([float(row["loss"]) for row in rows])
    left, right = float(np.min(x)) * 0.8, float(np.max(x)) * 1.25
    ax.set_xscale("log")
    ax.axhline(0.0, color=INK, linewidth=0.4, alpha=0.35, zorder=1)
    for cut in cuts:
        ax.axvline(cut, color=INK, linewidth=0.7,
                   linestyle=(0, (2, 2)), zorder=2)
    ax.plot(x, y, "o", markersize=2.2, markerfacecolor="none",
            markeredgecolor=INK, markeredgewidth=0.45, zorder=3)
    means = {}
    for band, (low, high) in spans.items():
        pick = [row for row in rows if row["band"] == band]
        if not pick:
            continue
        value = float(np.mean([float(row["loss"]) for row in pick]))
        means[band] = (value, len(pick))
        ax.plot([left if low is None else low,
                 right if high is None else high],
                [value, value], color=INK, linewidth=1.4,
                solid_capstyle="butt", zorder=4)
    ax.set_xlim(left, right)
    ax.set_xticks([0.5, 1.0, 2.0, 5.0])
    ax.set_xticklabels(["0.5", "1", "2", "5"])
    ax.set_xlabel("interface RMSD (Å)")
    ax.set_ylabel("loss in incremental AUC, bound less free")
    ax.text(0.03, 0.04,
            f"$\\rho$ = {found['rho']} ({found['lo']}, {found['hi']})",
            transform=ax.transAxes, ha="left", va="bottom",
            fontsize=SMALLEST_PT, color=INK,
            bbox={"facecolor": "white", "edgecolor": "none",
                  "pad": 1.5})
    return means, (left, right)


def luminance(colour):
    """Relative luminance of a hex colour, on the sRGB definition."""
    raw = [int(colour[i:i + 2], 16) / 255.0 for i in (1, 3, 5)]
    lit = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
           for c in raw]
    return sum(w * c for w, c in zip((0.2126, 0.7152, 0.0722), lit))


def spread(values):
    """How much of each scale's width the left fifth of it holds."""
    values = np.asarray(values, dtype=float)
    out = {}
    for name, scaled in (("linear", values), ("log", np.log10(values))):
        edge = scaled.min() + (scaled.max() - scaled.min()) / 5.0
        out[name] = float(np.mean(scaled < edge))
    return out


def wrap(text, indent="  ", width=74):
    out, line = [], indent
    for word in str(text).split():
        if line.strip() and len(line) + len(word) + 1 > width:
            out.append(line.rstrip())
            line = indent
        line += word + " "
    if line.strip():
        out.append(line.rstrip())
    return out


LIMITS = (
    "Nothing in this drawing is a measurement. Every value in it is read "
    "from a table that names the committed report and the line each of "
    "its own values came from, and the rank correlation is read from the "
    "committed report itself. A reader who wants the figure rather than "
    "the picture should read those files.",
    "The three sets drawn are three different sets, and the drawing "
    "cannot be read across them. The antigen path's two readings stand "
    "on the antigens an antibody-free reference exists for; the three "
    "frames stand on the antigens all three frames can be scored on, "
    "which is a smaller set; the benchmark stands on cases, not "
    "antigens. The text beside the drawing carries each count.",
    "The interval on a single reading is a quantity neither design "
    "fixes. What both designs fix is the difference between two "
    "readings, which is what every committed interval is on. The single "
    "readings were given intervals after the primary analysis, for this "
    "drawing, and the record of that measurement says so in its first "
    "paragraph.",
    "The band means drawn across the displacement axis are means inside "
    "bands the benchmark defines, and the bands are not the benchmark's "
    "own difficulty classes, which carry a second condition this "
    "repository's committed tables do not hold.",
    "The lettering is DejaVu Sans, which is what this environment "
    "carries. A production setting may want a different face; the size "
    "floor above is what matters for reading and is met whatever the "
    "face.",
)


def record(found, built, palette, shares, means, correlated):
    """The record beside the drawing: what was drawn, and what was chosen."""
    out = []

    def add(text=""):
        out.append(text)

    def para(text):
        out.extend(wrap(text))
        add()

    def bullet(text):
        body = wrap(text, indent="    ")
        body[0] = "  - " + body[0].strip()
        out.extend(body)
        add()

    add("The four-part drawing of what each descriptor adds")
    add("=" * 74)
    add()
    para("This file records what was drawn, from where, and the choices "
         "that are not forced by the data. The drawing itself carries no "
         "measurement: each of its four parts reads one assembled table "
         "in this directory, and those tables carry the committed report "
         "and line behind every value in them.")

    add("What each part draws")
    add("-" * 74)
    add()
    add("  part  rows  unit     set                      read from")
    for mark, rows, unit, where, name in built:
        add(f"  {mark}     {rows:>4}  {unit:<8} {where:<24} {name}")
    add()
    para("The count beside each letter is the rows drawn, which are the "
         "rows of the table named at the end of that line. Where a row "
         "of an interval plot stands on fewer units than its "
         "neighbours, the table it came from carries that count on the "
         "row itself, and the text beside the drawing states both.")

    add("The two interval plots")
    add("-" * 74)
    add()
    para(f"Both are drawn on one horizontal range, "
         f"[{GAIN_RANGE[0]}, {GAIN_RANGE[1]}] of incremental AUC, which "
         f"holds every interval end in both tables. A marker's distance "
         f"from the reference line therefore means the same in both, "
         f"which is the comparison the drawing is for: the same eleven "
         f"descriptors, measured once on antigens and once on cases.")
    para("Both are drawn in one row order, the order the antigen path's "
         "bound reading gives, descending. The alternative, sorting each "
         "by its own bound reading, would put a descriptor at two "
         "heights and invite a reader to compare rows that are not the "
         "same row. The order is stated here because it is a choice and "
         "not a property of either table.")
    add("  the order, top to bottom")
    for i, name in enumerate(found["order"], start=1):
        add(f"    {i:>2}  {name}")
    add()

    add("The displacement axis")
    add("-" * 74)
    add()
    para(f"Logarithmic, on the distribution. Of the cases drawn, "
         f"{shares['linear']:.3f} of them fall in the left fifth of the "
         f"range on a linear axis and {shares['log']:.3f} in the left "
         f"fifth on a logarithmic one. On the linear axis three "
         f"quarters of the cases are pressed into a fifth of the width "
         f"and the band the benchmark cuts first cannot be read; on the "
         f"logarithmic axis the cases are spread across it.")
    para("The quantity annotated on that axis is a rank correlation, "
         "which is unchanged by any increasing transform of either "
         "variable. So the logarithmic axis does not change the figure "
         "the annotation carries, and the annotation is the committed "
         "one rather than a second measurement.")
    add(f"  rank correlation, as committed   {correlated['rho']} "
        f"[{correlated['lo']},{correlated['hi']}] on "
        f"{correlated['cases']} cases")
    add(f"  read from                        {correlated['source']}")
    add()
    add("  band                 cases   mean loss")
    for band, (value, count) in means.items():
        add(f"  {band:<20} {count:>5}   {value:+.4f}")
    add()
    para("The band cuts drawn as broken vertical lines are the "
         "benchmark's own. They are not written in this script: they are "
         "read out of the band names the copied table carries, and the "
         "two open bands have to agree with the closed one or the run "
         "stops.")

    add("The colours and the marker shapes")
    add("-" * 74)
    add()
    para("Each series carries a colour and a marker shape, and either "
         "alone separates it. That redundancy, and not the choice of "
         "hues, is what makes the drawing readable to a reader with "
         "colour-vision deficiency, and it is also what makes it "
         "readable in a monochrome print.")
    add("  series       colour    luminance   marker")
    for frame, colour, lit, mark in palette:
        add(f"  {frame:<12} {colour}   {lit:.3f}       {mark}")
    add()
    para("The hues are three entries of the Color Universal Design set "
         "of Okabe and Ito, a published palette whose entries are chosen "
         "to stay distinguishable under the common forms of "
         "colour-vision deficiency. Blue, orange and bluish green are "
         "the three that set's own guidance pairs when red against green "
         "cannot be relied on. They were not sampled from any published "
         "drawing: no such drawing is in this repository, and a colour "
         "read off a printed figure is not the colour its author set.")
    para("The three differ in luminance as well as in hue, by the sRGB "
         "definition quoted above, so they separate in a greyscale "
         "reproduction in the same order they separate in colour.")

    add("Sizes")
    add("-" * 74)
    add()
    add(f"  width                 {WIDTH_MM:.0f} mm, a full page across")
    add(f"  height                {HEIGHT_MM:.0f} mm")
    add(f"  smallest lettering    {SMALLEST_PT:.0f} pt")
    add(f"  body lettering        {BODY_PT:.1f} pt")
    add(f"  part letters          {LETTER_PT:.0f} pt, bold")
    add(f"  raster resolution     {DPI} dots per inch")
    add()
    para("The drawing is written at the size it is meant to be printed "
         "at, so a size in points here is a size in points on the page "
         "and nothing is scaled afterwards. A reader who scales it down "
         "breaks the floor on the lettering.")

    add("What the text beside the drawing has to say")
    add("-" * 74)
    add()
    para("Four things cannot be left to the drawing, because a marker "
         "cannot carry them:")
    for text in BESIDE:
        bullet(text)

    add("Limits")
    add("-" * 74)
    add()
    for text in LIMITS:
        bullet(text)
    return out


BESIDE = (
    "The set each part stands on, and its count. The four parts stand on "
    "three different sets, and two of them carry a smaller count on some "
    "rows than on others.",
    "That every interval is a cluster-robust interval, clustered on the "
    "unit of analysis, and that none of them is a resampling interval.",
    "That the interval on a single reading was measured after the "
    "primary analysis, for the drawing, and that the quantity the "
    "designs fix is the difference between two readings.",
    "That one row of the interval plots is not one quantity in all three "
    "frames: where there are coordinates it is the within-chain z score "
    "of the deposited isotropic displacement parameter, and in the "
    "predicted frame the within-chain z score of a model confidence "
    "estimate.",
)


def draw(name):
    """The whole drawing, and everything the record has to state of it."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.size": BODY_PT, "axes.labelsize": BODY_PT,
        "xtick.labelsize": TICK_PT, "ytick.labelsize": TICK_PT,
        "axes.edgecolor": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "text.color": INK,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 2.2,
        "ytick.major.size": 2.2, "axes.spines.top": False,
        "axes.spines.right": False, "pdf.fonttype": 42,
        "ps.fonttype": 42, "savefig.transparent": False,
    })

    frames = table("fig2a.tsv", copied.FIG2A)
    pairs = table("fig2b.tsv", copied.FIG2B)
    cases = table("fig2c.tsv", copied.FIG2C)
    per_case = table("fig2d.tsv", copied.FIG2D)
    correlated = correlation()
    cuts, spans = edges_of({row["band"] for row in per_case})
    order = order_of(frames)

    fig = plt.figure(figsize=(WIDTH_MM / MM, HEIGHT_MM / MM))
    grid = fig.add_gridspec(2, 2, left=0.155, right=0.985, bottom=0.075,
                            top=0.965, wspace=0.42, hspace=0.30,
                            width_ratios=(1.0, 0.92))
    top_left = fig.add_subplot(grid[0, 0])
    top_right = fig.add_subplot(grid[0, 1])
    low_left = fig.add_subplot(grid[1, 0])
    low_right = fig.add_subplot(grid[1, 1])

    forest(top_left, frames, order, ("bound", "free", "predicted"),
           name, (0.26, 0.0, -0.26))
    higher, lower, paired_rows = paired(top_right, pairs)
    forest(low_left, cases, order, ("bound", "free"), name, (0.18, -0.18))
    means, span = displacement(low_right, per_case, cuts, spans,
                               correlated)
    for ax, mark in ((top_left, "a"), (top_right, "b"),
                     (low_left, "c"), (low_right, "d")):
        letter(ax, mark)

    shares = spread([float(row["irmsd"]) for row in per_case])
    palette = [(FRAME_NAME[f], FRAME_COLOUR[f],
                luminance(FRAME_COLOUR[f]), FRAME_MARKER[f])
               for f in ("bound", "free", "predicted")]
    built = (
        ("a", len(frames), "antigen", "three frames", "fig2a.tsv"),
        ("b", len(pairs), "antigen", "paired", "fig2b.tsv"),
        ("c", len(cases), "case", "benchmark", "fig2c.tsv"),
        ("d", len(per_case), "case", "benchmark", "fig2d.tsv"),
    )
    found = {"order": [name[f] for f in order], "higher": higher,
             "lower": lower, "paired": paired_rows, "span": span}
    return fig, found, built, palette, shares, means, correlated


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the drawing and its record go")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    name = labels()
    fig, found, built, palette, shares, means, correlated = draw(name)
    written = []
    for stem in ("fig2.png", "fig2.pdf"):
        path = args.out / stem
        extra = dict(writer.file_metadata(path))
        if path.suffix.lower() == ".pdf":
            # No clock reaches a file this repository commits.
            extra["CreationDate"] = None
        fig.savefig(path, dpi=DPI, metadata=extra)
        written.append(path)
    text = record(found, built, palette, shares, means, correlated)
    path = args.out / "fig2.txt"
    path.write_text("\n".join(text) + "\n", encoding="utf-8")
    written.append(path)
    if not args.quiet:
        for mark, rows, unit, where, source in built:
            print(f"{mark}  {rows:>4} {unit}s of the {where} set, "
                  f"from {source}")
        print(f"the paired comparison: bound higher {found['higher']}, "
              f"free higher {found['lower']}, of {found['paired']}")
        for path in written:
            print(f"written to {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
