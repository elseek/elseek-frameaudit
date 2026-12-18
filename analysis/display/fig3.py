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
HEIGHT_MM = 118.0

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
    ax.set_ylabel("AUC, antibody-free", color=colour["free"])
    ax.set_title(title, fontsize=BODY_PT, color=INK, pad=3.0)
    higher = int(np.sum(x > y))
    lower = int(np.sum(x < y))
    ax.text(0.97, 0.06, f"bound higher, {higher}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=SMALLEST_PT, color=INK)
    ax.text(0.04, 0.94, f"antibody-free\nhigher, {lower}", transform=ax.transAxes,
            ha="left", va="top", fontsize=SMALLEST_PT, color=INK)
    return higher, lower


#: How each set is named beside its interval. A set of the benchmark is
#: named for the labels it was read against, because those are interface
#: residues and not epitopes, and the reader is not to take the six rows
#: for six readings of one thing.
SET_NAME = {"every antigen": "all",
            "antigens it was fitted on": "fitted on",
            "those antigens removed": "not fitted on",
            "the antigens, every unit": "all",
            "the benchmark, every case": "interfaces, all",
            "the benchmark, fitted-on cases out": "interfaces, not fitted on"}


def intervals(ax, arms):
    """The mean drop of every set, each with its 95% interval.

    One row for each set, grouped by predictor and in the order the table
    gives them. The quantity is the same in every row -- the mean, over the
    units of that set, of the difference taken inside a unit -- but the
    units are not: the first predictor's rows and the second's first row
    are antigens read against antibody contacts, and the second's remaining
    rows are benchmark cases read against protein-protein interfaces. The
    row names say which, and the record says it again.

    The drop of a single antigen is not drawn here. It is already in the
    two paired parts, where a point's distance from the line of equality
    is that antigen's drop, so a histogram of the same quantity would put
    one number on the page twice.
    """
    ends = [float(row[w]) for row in arms for w in ("low", "high")]
    widest = max(max(ends) - 0.0, 0.0 - min(ends))
    ax.axvline(0.0, color=INK, linewidth=0.6, alpha=0.5, zorder=2)
    for n, row in enumerate(arms):
        place = len(arms) - 1 - n
        ax.plot([float(row["low"]), float(row["high"])], [place, place],
                color=INK, linewidth=1.0, solid_capstyle="butt", zorder=4,
                linestyle=METHOD_LINE[row["method"]])
        ax.plot([float(row["drop"])], [place], "o", markersize=3.2,
                markerfacecolor=INK, markeredgecolor=INK, zorder=5)
    ax.set_yticks(range(len(arms)))
    ax.set_yticklabels(
        [f"{row['method_name']}, {SET_NAME[row['set']]}  {row['antigens']}"
         for row in arms[::-1]])
    ax.set_ylim(-0.6, len(arms) - 0.4)
    ax.set_xlim(min(ends) - widest * 0.22, max(ends) + widest * 0.22)
    ax.set_xlabel("mean drop in AUC, bound minus antibody-free, "
                  "with its 95% interval")
    ax.tick_params(axis="y", length=0)
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    return (min(ends), max(ends))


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
    #: The row of each predictor that stands for its whole antigen set,
    #: which is the row the paired parts are drawn from.
    WHOLE = {"scannet": "every antigen", "graphppis": "the antigens, every unit"}
    summary = {m: next(r for r in arms
                       if r["method"] == m and r["set"] == WHOLE[m])
               for m in METHODS}

    every = [float(row[w]) for method in METHODS for row in per[method]
             for w in ("bound", "free")]
    held = held_range(every)

    fig = plt.figure(figsize=shared.page(HEIGHT_MM))
    # The three paired parts stand in one row and the fourth below them,
    # across the page: its rows name a predictor and a set, and that
    # lettering does not fit beside another part.
    # Two grids and not one. The first part names a tool and a measure on
    # every row and the fourth names a tool and a set, and the two want
    # different room on the left; one grid would give the wider of them to
    # the paired parts as well, which need none.
    upper = fig.add_gridspec(1, 3, left=0.155, right=0.985, bottom=0.545,
                             top=0.955, wspace=0.42)
    lower = fig.add_gridspec(1, 1, left=0.285, right=0.985, bottom=0.095,
                             top=0.425)
    top_left = fig.add_subplot(upper[0, 0])
    top_mid = fig.add_subplot(upper[0, 1])
    top_right = fig.add_subplot(upper[0, 2])
    foot = fig.add_subplot(lower[0, 0])

    widest = checks(top_left, checked)
    counts = {}
    counts["scannet"] = paired(top_mid, per["scannet"], held, colour,
                               summary["scannet"]["method_name"])
    counts["graphppis"] = paired(top_right, per["graphppis"], held, colour,
                                 summary["graphppis"]["method_name"])
    ends = intervals(foot, arms)

    for ax, mark in ((top_left, "a"), (top_mid, "b"),
                     (top_right, "c"), (foot, "d")):
        shared.letter(ax, mark)

    found = {"held": held, "widest": widest, "counts": counts, "ends": ends,
             "extent": (min(every), max(every))}
    built = (("a", len(checked), "measure", "reproduction check", "fig3a.tsv"),
             ("b", len(per["scannet"]), "antigen", "ScanNet", "fig3b.tsv"),
             ("c", len(per["graphppis"]), "antigen", "GraphPPIS", "fig3c.tsv"),
             ("d", len(arms), "set", "every set measured", "fig3d.tsv"))
    return fig, found, built, checked, arms


def record(found, built, palette, checked, arms):
    WHOLE = {"scannet": "every antigen", "graphppis": "the antigens, every unit"}
    summary = {m: next(r for r in arms
                       if r["method"] == m and r["set"] == WHOLE[m])
               for m in METHODS}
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
    para("The figures themselves are not drawn. They stand on different "
         "scales, so a plot of the figures would put an AUCPR of 0.178 "
         "beside an accuracy of 0.776 and compare nothing. The distance "
         "from the published figure is the one quantity every row shares.")
    para("The last two rows are the second tool's simplified model, which "
         "is the model this work measures with and the one its "
         "distribution runs by default; the rows above them are its full "
         "model, whose figures are the ones the field quotes. Both are "
         "checked, because a check of the full model would not cover the "
         "model that produced the measurement.")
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

    add("The mean of every set")
    add("-" * 74)
    add()
    para(f"One row for each set measured, with its ninety-five per cent "
         f"interval. The intervals together run from "
         f"{found['ends'][0]:+.4f} to {found['ends'][1]:+.4f}. The mean is "
         f"the cluster-robust mean over the units of that set and the "
         f"interval is that mean's, both copied from the report; neither "
         f"is obtained by resampling.")
    para("The drop of a single unit is not drawn again here. It is "
         "already in the two paired parts, where a point's distance from "
         "the line of equality is that unit's drop, so a histogram of the "
         "same quantity would put one number on the page twice.")
    add("  method      set                           n     drop"
        "            95% CI     drop/rise          p   unit     labels")
    for row in arms:
        add(f"  {row['method_name']:<11} {row['set']:<27}"
            f"{row['antigens']:>4}  {row['drop']:>7}"
            f"  [{row['low']}, {row['high']}]"
            f"{row['dropped'] + '/' + row['rose']:>11}"
            f"{row['p']:>11}   {row['unit']:<8} {row['labels']}")
    add()
    para("Six rows and not two. A method was fitted on structures, and "
         "some of them are the bound side of our pairs; the measurement "
         "is a difference taken inside each unit, so an advantage that "
         "falls on the bound side only does not cancel but is added to "
         "the drop. Each set is therefore split where the overlap is "
         "large enough to split it, and the row with those units removed "
         "is the row the overlap cannot push.")
    para("The last two rows are not antigens and not epitopes. They are "
         "the benchmark's cases, read against protein-protein interfaces, "
         "which is the quantity that tool was fitted on. They stand here "
         "because the same tool, read against antibody contacts, sits so "
         "near one half that it has no discrimination to lose; a tool "
         "cannot be shown to lose what it does not have, and the "
         "benchmark rows are where it has it. The two sets are read apart "
         "and are never pooled.")
    add()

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
