# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The four-part drawing of what the coordinate frame does to a predictor.

Nothing is measured here. Every value drawn is read from one of the
four tables beside this script, which carry the file and the heading
each of their own values was copied from, so a reader who doubts a
marker can walk from the drawing to the committed report in two steps.

The four parts answer, in the order a reader asks them: is the tool
installed as its authors published it; does the antibody-trained tool
read the two frames differently; does the interface-trained tool; and
how large is the difference and how certain.

Four choices are deliberate and are written down in the record beside
the output rather than left in the code.

The first part is drawn as the distance from the published figure
rather than as the figure itself, because the seven measures of one
tool and the one measure of the other stand on different scales and a
plot of the figures themselves would compare nothing. The band each
measure was checked within is drawn around its own row, since a
ranking measure is allowed half what a threshold-dependent one is.

The second and third parts are drawn with the grammar the paired
comparison of the second drawing already uses: one range on both axes,
a dashed line of equality, open circles, and the two counts in the
corners. A reader who has read that drawing has nothing to learn here.

Both are drawn on one range, shared between them, so that a point's
distance from the line of equality means the same in the two parts and
the spread of one tool can be read against the other.

The series of this drawing are two methods and not two frames, so they
take no frame's colour. They are told apart by line style, which
survives greyscale, and the frame colours appear only on the axis
labels of the two paired parts, where they name which frame each axis
holds.
"""
import argparse
import csv
import importlib.util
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


shared = module_from("palette", "analysis/display/palette.py")
INK = shared.INK
BASE = "fig3"
WIDTH_MM, MM, DPI = shared.WIDTH_MM, shared.MM, shared.DPI
SMALLEST_PT = shared.SMALLEST_PT
BODY_PT, TICK_PT, LETTER_PT = shared.BODY_PT, shared.TICK_PT, shared.LETTER_PT
HEIGHT_MM = 150.0

#: The two subjects, in the order every part lists them, and how each
#: is drawn where both stand in one part.
METHODS = ("scannet", "graphppis")
METHOD_LINE = {"scannet": "solid", "graphppis": (0, (3, 2))}

#: The share of the extent left clear on each side of the paired parts,
#: so that no marker is cut by the frame. The same figure the second
#: drawing leaves.
PAIRED_MARGIN = 0.03
#: The width of a bin of the fourth part, in AUC. Chosen so that the
#: spread of either method falls in about forty bins.
BIN = 0.025


def table(name):
    with (HERE / name).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def checks(ax, rows):
    """Each published measure: how far this installation stands from it."""
    places = list(range(len(rows)))[::-1]
    widest = 0.0
    for place, row in zip(places, rows):
        half = (float(row["high"]) - float(row["low"])) / 2.0
        widest = max(widest, half)
        ax.plot([-half, half], [place, place], color=INK, linewidth=3.2,
                alpha=0.14, solid_capstyle="butt", zorder=1)
        ax.plot([float(row["difference"])], [place], "o", markersize=3.0,
                markerfacecolor=INK, markeredgecolor=INK, zorder=3)
    ax.axvline(0.0, color=INK, linewidth=0.6, zorder=2)
    ax.set_yticks(places)
    ax.set_yticklabels([f"{row['method_name']}  {row['measure']}"
                        for row in rows])
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlim(-widest * 1.25, widest * 1.25)
    ax.set_xlabel("difference from the published figure")
    ax.text(0.5, 1.02, "published", transform=ax.transAxes, ha="center",
            va="bottom", fontsize=SMALLEST_PT, color=INK)
    return widest


def held_range(every):
    low, high = float(min(every)), float(max(every))
    clear = PAIRED_MARGIN * (high - low)
    return (low - clear, high + clear)


def paired(ax, rows, held, colour, title):
    """Each antigen once: the two readings of one method against each other."""
    x = np.array([float(row["bound"]) for row in rows])
    y = np.array([float(row["free"]) for row in rows])
    ax.plot(held, held, color=INK, linewidth=0.7, linestyle=(0, (4, 2)),
            zorder=2)
    ax.plot(x, y, "o", markersize=2.2, markerfacecolor="none",
            markeredgecolor=INK, markeredgewidth=0.45, zorder=3)
    ax.set_xlim(*held)
    ax.set_ylim(*held)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("AUC, bound", color=colour["bound"])
    ax.set_ylabel("AUC, free", color=colour["free"])
    ax.set_title(title, fontsize=BODY_PT, color=INK, pad=3.0)
    higher = int(np.sum(x > y))
    lower = int(np.sum(x < y))
    ax.text(0.97, 0.06, f"bound higher, {higher}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=SMALLEST_PT, color=INK)
    ax.text(0.04, 0.94, f"free higher, {lower}", transform=ax.transAxes,
            ha="left", va="top", fontsize=SMALLEST_PT, color=INK)
    return higher, lower


#: How each set of the overlap table is named beside its interval.
SET_NAME = {"every antigen": "all",
            "antigens it was fitted on": "fitted on",
            "those antigens removed": "never fitted on"}


def spread(ax, strip, drops, summary, arms):
    """The drop of every antigen, and the mean the test was made on.

    Two plots stand one above the other. The lower is the drop of every
    antigen, one outlined histogram for each method so that neither
    hides the other. The upper is the mean of each method with its
    interval, on an axis of its own.

    The upper is not drawn on the lower's axis, though both are in AUC.
    The spread of the antigens runs across more than a whole unit of
    AUC and an interval is a few hundredths wide, so on one axis the
    intervals are two dots and a reader cannot see which of them holds
    nought. That is the one thing the part exists to show, so the
    interval is given the scale it needs and the axis says what that
    scale is.
    """
    every = [v for values in drops.values() for v in values]
    low, high = min(every), max(every)
    edges = np.arange(np.floor(low / BIN) * BIN,
                      np.ceil(high / BIN) * BIN + BIN, BIN)
    tallest = 0
    for method in METHODS:
        counts, _ = np.histogram(drops[method], bins=edges)
        tallest = max(tallest, int(counts.max()))
        ax.step(np.append(edges, edges[-1]), np.append(np.append(0, counts), 0),
                where="pre", color=INK, linewidth=0.8,
                linestyle=METHOD_LINE[method], zorder=3,
                label=summary[method]["method_name"])
    ax.legend(loc="upper left", frameon=False, fontsize=SMALLEST_PT,
              handlelength=2.4, borderaxespad=0.1, labelspacing=0.25,
              handletextpad=0.5)
    ax.axvline(0.0, color=INK, linewidth=0.6, alpha=0.5, zorder=2)
    ax.set_xlim(low - (high - low) * 0.03, high + (high - low) * 0.03)
    ax.set_ylim(0, tallest * 1.08)
    ax.set_xlabel("drop in AUC, bound minus free, one antigen")
    ax.set_ylabel("antigens")

    ends = [float(row[w]) for row in arms for w in ("low", "high")]
    widest = max(max(ends) - 0.0, 0.0 - min(ends))
    strip.axvline(0.0, color=INK, linewidth=0.6, alpha=0.5, zorder=2)
    for n, row in enumerate(arms):
        place = len(arms) - 1 - n
        strip.plot([float(row["low"]), float(row["high"])], [place, place],
                   color=INK, linewidth=1.0, solid_capstyle="butt", zorder=4)
        strip.plot([float(row["drop"])], [place], "o", markersize=3.0,
                   markerfacecolor=INK, markeredgecolor=INK, zorder=5)
    strip.set_yticks(range(len(arms)))
    strip.set_yticklabels([f"{row['method_name']}, {SET_NAME[row['set']]}"
                           f" {row['antigens']}" for row in arms[::-1]])
    strip.set_ylim(-0.7, len(arms) - 0.3)
    strip.set_xlim(min(ends) - widest * 0.30, max(ends) + widest * 0.30)
    strip.tick_params(axis="x", pad=1.5)
    strip.set_xlabel("mean drop, and its 95% interval", labelpad=1.5)
    strip.xaxis.set_label_position("top")
    strip.xaxis.tick_top()
    strip.spines["bottom"].set_visible(False)
    strip.spines["top"].set_visible(True)
    return edges, tallest, (min(ends), max(ends))


def labels_of(summary):
    return {m: summary[m]["method_name"] for m in METHODS}


def draw(palette=None):
    colour = shared.colours(palette)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(shared.style())

    checked = table("fig3a.tsv")
    per = {"scannet": table("fig3b.tsv"), "graphppis": table("fig3c.tsv")}
    arms = table("fig3d.tsv")
    summary = {row["method"]: row for row in arms
               if row["set"] == "every antigen"}
    if set(summary) != set(METHODS):
        raise SystemExit("fig3d.tsv carries no full-set row for each of "
                         + ", ".join(METHODS))

    every = [float(row[w]) for method in METHODS for row in per[method]
             for w in ("bound", "free")]
    held = held_range(every)
    drops = {m: [float(row["drop"]) for row in per[m]] for m in METHODS}

    fig = plt.figure(figsize=shared.page(HEIGHT_MM))
    # The fourth part names a method and a set on every row, so its
    # lettering reaches further left than any other part's and the
    # columns are set wide enough apart to hold it.
    grid = fig.add_gridspec(2, 2, left=0.145, right=0.985, bottom=0.075,
                            top=0.945, wspace=0.78, hspace=0.42,
                            width_ratios=(1.0, 0.86))
    top_left = fig.add_subplot(grid[0, 0])
    top_right = fig.add_subplot(grid[0, 1])
    low_left = fig.add_subplot(grid[1, 0])
    #: The fourth part is two plots of one quantity at two scales, so
    #: its cell is split and both keep the one letter.
    split = grid[1, 1].subgridspec(2, 1, height_ratios=(1.0, 2.6), hspace=0.52)
    strip = fig.add_subplot(split[0])
    low_right = fig.add_subplot(split[1])

    widest = checks(top_left, checked)
    counts = {}
    counts["scannet"] = paired(top_right, per["scannet"], held, colour,
                               summary["scannet"]["method_name"])
    counts["graphppis"] = paired(low_left, per["graphppis"], held, colour,
                                 summary["graphppis"]["method_name"])
    edges, tallest, ends = spread(low_right, strip, drops, summary, arms)

    for ax, mark in ((top_left, "a"), (top_right, "b"),
                     (low_left, "c"), (strip, "d")):
        shared.letter(ax, mark)

    found = {"held": held, "widest": widest, "counts": counts, "ends": ends,
             "edges": (float(edges[0]), float(edges[-1])), "tallest": tallest,
             "extent": (min(every), max(every)),
             "drop_extent": (min(v for d in drops.values() for v in d),
                             max(v for d in drops.values() for v in d))}
    built = (("a", len(checked), "measure", "reproduction check", "fig3a.tsv"),
             ("b", len(per["scannet"]), "antigen", "ScanNet", "fig3b.tsv"),
             ("c", len(per["graphppis"]), "antigen", "GraphPPIS", "fig3c.tsv"),
             ("d", len(arms), "set", "the overlap arms",
              "fig3d.tsv, over the antigens of the two above"))
    return fig, found, built, checked, arms


def record(found, built, palette, checked, arms):
    summary = {row["method"]: row for row in arms
               if row["set"] == "every antigen"}
    out = []

    def add(text=""):
        out.append(text)

    def para(text):
        out.extend(shared.wrap(text))
        add()

    add("The four-part drawing of what the frame does to a predictor")
    add("=" * 74)
    add()
    out.extend(shared.wrap(
        "This file records what was drawn, from where, and the choices "
        "that are not forced. Nothing in the drawing is measured by the "
        "script that draws it: every value is read from the tables "
        "named below, which carry the report and the heading each of "
        "their values was copied from."))
    add()

    add("What each part draws")
    add("-" * 74)
    add()
    add("  part  rows  unit     set                      read from")
    for mark, rows, unit, where, source in built:
        add(f"  {mark}     {rows:>4}  {unit:<8} {where:<24} {source}")
    add()

    add("The reproduction checks")
    add("-" * 74)
    add()
    para("Each row is one published measure of one tool. The marker is "
         "this installation's figure less the published one, so the "
         "vertical line is the published figure itself and a marker on "
         "it is an exact reproduction. The bar behind each marker is "
         "the band that measure was checked within, which was fixed "
         "before either figure existed.")
    para("The figures themselves are not drawn. Seven of the eight "
         "measures belong to one tool and one to the other, and they "
         "stand on different scales, so a plot of the figures would put "
         "an AUCPR of 0.178 beside an accuracy of 0.776 and compare "
         "nothing. The distance from the published figure is the one "
         "quantity every row shares.")
    para(f"The widest band drawn is {found['widest']:.3f}, and the axis "
         f"is held at a quarter again of it on each side so that no bar "
         f"meets the frame. A ranking measure is checked within 0.01 "
         f"and a measure that rests on a threshold within 0.02; both "
         f"bands are drawn at their own width and neither is scaled to "
         f"the other.")
    add("  tool and measure          published        here   difference")
    for row in checked:
        add(f"  {row['method_name'] + '  ' + row['measure']:<26}"
            f"{row['published']:>10}{row['here']:>12}{row['difference']:>13}")
    add()

    add("The two paired parts")
    add("-" * 74)
    add()
    para(f"Both are drawn on one range, "
         f"[{found['held'][0]:+.3f}, {found['held'][1]:+.3f}], which is "
         f"what puts the line of equality at forty-five degrees. The "
         f"range is read off the points of both parts together: they "
         f"span [{found['extent'][0]:+.3f}, {found['extent'][1]:+.3f}], "
         f"and {PAIRED_MARGIN:.2f} of that extent is left clear on each "
         f"side.")
    para("One range serves both so that a point's distance from the "
         "line means the same thing in the two parts. Had each been "
         "drawn on its own range, the method whose antigens spread less "
         "would have been drawn larger, and a reader would have had to "
         "undo that before comparing them.")
    for method in METHODS:
        higher, lower = found["counts"][method]
        add(f"  {summary[method]['method_name']}")
        add(f"    antigens whose bound reading is the higher   {higher:>5}")
        add(f"    antigens whose free reading is the higher    {lower:>5}")
        add(f"    antigens drawn                               "
            f"{higher + lower:>5}")
    add()
    para("The counts in this record and in the corners of the drawing "
         "are antigens on either side of the line of equality. They are "
         "not the sign test: that test is on the same quantity and is "
         "reported in the fourth part and in the report, and a tie "
         "falls out of it where here it falls on the line.")
    add()

    add("The distribution of the drop")
    add("-" * 74)
    add()
    para(f"One histogram for each method, drawn as an outline so that "
         f"neither hides the other, over bins of {BIN:.3f} of AUC. The "
         f"drops span "
         f"[{found['drop_extent'][0]:+.3f}, {found['drop_extent'][1]:+.3f}] "
         f"and the bins run from {found['edges'][0]:+.3f} to "
         f"{found['edges'][1]:+.3f}. The tallest bin holds "
         f"{found['tallest']} antigens.")
    para(f"Above the histograms, on an axis of its own, stands the mean "
         f"of each method with its interval. The two intervals together "
         f"run from {found['ends'][0]:+.4f} to {found['ends'][1]:+.4f}, "
         f"which is a fiftieth of the width the histograms need. Drawn "
         f"on the histograms' axis they would be two dots, and whether "
         f"an interval holds nought is the one thing this part is for, "
         f"so they are given the scale that shows it and the axis above "
         f"them says what that scale is. The mean is the cluster-robust "
         f"mean over antigens and the interval its ninety-five per cent "
         f"interval, both copied from the report.")
    add("  method      set                           n     drop"
        "            95% CI     drop/rise          p")
    for row in arms:
        add(f"  {row['method_name']:<11} {row['set']:<24}"
            f"{row['antigens']:>6}{row['drop']:>9}  "
            f"[{row['low']}, {row['high']}]{row['dropped']:>7}/"
            f"{row['rose']:<5}{row['p']:>10}")
    add()
    para("Four sets are drawn and not two. A method was fitted on "
         "structures, and some of them are the bound side of our pairs; "
         "the measurement is a difference taken inside each antigen, so "
         "an advantage that falls on the bound side only does not "
         "cancel but is added to the drop. The set is therefore split, "
         "and the row with those antigens removed is the row that "
         "overlap cannot push.")
    para("The second method is drawn on its full set alone. One antigen "
         "of the 389 carries an entry it was fitted on, and a split "
         "that moves one antigen is not a split.")

    add("The series and how they are told apart")
    add("-" * 74)
    add()
    para("The series of this drawing are two methods, and a method is "
         "not a frame. The colours this work holds belong to the "
         "frames, so giving one of them to a method would make a colour "
         "mean two things across the drawings. The methods are "
         "therefore told apart by line style, a solid outline and a "
         "dashed one, which survives greyscale and needs no colour at "
         "all.")
    para("The frame colours appear in one place: the axis labels of the "
         "two paired parts, where they name which frame each axis "
         "holds. Nothing is encoded by them that the label does not "
         "already say in words.")
    out.extend(shared.section(palette))
    add()
    out.extend(shared.sizes(HEIGHT_MM))
    out.extend(shared.wrap(shared.lettering()))
    add()

    add("Limits")
    add("-" * 74)
    add()
    para("The drawing shows two methods. Two cannot separate what the "
         "split between them follows, and the report says so where the "
         "split is read. Nothing in the drawing is offered as a "
         "demonstration of why one method moves and the other does not.")
    para("The second method sits near one half in both frames. A method "
         "with little discrimination to lose cannot be shown to have "
         "lost any, and its part of this drawing is to be read with "
         "that in view.")
    return out


def outputs(palette):
    stem = shared.stem_of(BASE, palette)
    return f"{stem}.png", f"{stem}.pdf", f"{stem}.txt"


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the drawing and its record go")
    ask.add_argument("--palette", choices=sorted(shared.PALETTES),
                     default=shared.DEFAULT_PALETTE,
                     help="the palette the axis labels are drawn in")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    fig, found, built, checked, arms = draw(args.palette)
    named = {row["method"]: row["method_name"] for row in arms}
    written = []
    image, vector, text_name = outputs(args.palette)
    for stem in (image, vector):
        written.append(shared.save(fig, args.out / stem, writer.file_metadata))
    text = record(found, built, args.palette, checked, arms)
    path = args.out / text_name
    path.write_text("\n".join(text) + "\n", encoding="utf-8")
    written.append(path)
    if not args.quiet:
        for mark, rows, unit, where, source in built:
            print(f"{mark}  {rows:>4} {unit}s of the {where} set, "
                  f"from {source}")
        for method in METHODS:
            higher, lower = found["counts"][method]
            print(f"{named[method]}: bound higher {higher}, "
                  f"free higher {lower}")
        print(f"drawn in the palette named {args.palette}")
        for path in written:
            print(f"written to {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
