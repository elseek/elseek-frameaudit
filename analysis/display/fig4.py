# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The two-part drawing of what the benchmark adds to the mean.

The benchmark's eleven descriptors, read in both frames, are already drawn
in the third part of the second figure. This drawing does not draw them
again. It carries the two things that part cannot show: the spread over
cases that the mean is taken from, and the mean on each part of the
benchmark the design splits it by.

Nothing is measured here. Both parts are read from the tables
`fig4_tables.py` writes, and each row of those carries the heading of the
report it was copied from, or -- for the per-case table, which the report
does not print -- the committed per-side table and the module whose own
subsetting produced it.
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
BASE = "fig4"
WIDTH_MM, MM, DPI = shared.WIDTH_MM, shared.MM, shared.DPI
SMALLEST_PT = shared.SMALLEST_PT
BODY_PT, TICK_PT, LETTER_PT = shared.BODY_PT, shared.TICK_PT, shared.LETTER_PT
HEIGHT_MM = 95.0

#: How each part of the benchmark is named beside its interval, and the
#: order the parts are drawn in.
SHOWN = {"every case": "every case",
         "Rigid-body": "rigid-body", "Medium": "medium",
         "Difficult": "difficult",
         "apo": "apo", "homo_oligomer": "homo-oligomer", "hetero": "hetero",
         "the antibody arm": "the antibody arm"}
#: What each group of rows is. The name is set on a row of its own
#: above the group, in italic, the way a figure that splits a set by
#: more than one property sets it. Appended to the first row of the
#: group instead, it is read as part of that row's own name.
GROUP = {"all": "", "difficulty": "by difficulty",
         "interface": "by the unbound side", "antibody": "a separate set"}

#: The share of the extent left clear above and below the points of the
#: first part, so that no marker is cut by the frame.
MARGIN = 0.04


def table(name):
    with (HERE / name).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cases(ax, rows, colour):
    """Every case in both frames, so that the mean can be read against them.

    Two columns of points, one for each frame, with a line joining the two
    readings of a case. The line is what makes the part worth drawing: a
    mean of this size could be carried by a few cases, and whether it is
    can only be seen case by case.
    """
    bound = np.array([float(r["bound"]) for r in rows])
    free = np.array([float(r["free"]) for r in rows])
    for a, b in zip(bound, free):
        ax.plot([0, 1], [a, b], color=INK, linewidth=0.3, alpha=0.25,
                zorder=2)
    ax.plot(np.zeros_like(bound), bound, "o", markersize=2.2,
            markerfacecolor="none", markeredgecolor=colour["bound"],
            markeredgewidth=0.6, zorder=4)
    ax.plot(np.ones_like(free), free, "s", markersize=2.0,
            markerfacecolor="none", markeredgecolor=colour["free"],
            markeredgewidth=0.6, zorder=4)
    for x, values, name in ((0, bound, "bound"), (1, free, "free")):
        middle = float(np.median(values))
        ax.plot([x - 0.17, x + 0.17], [middle, middle],
                color=colour[name], linewidth=1.4, solid_capstyle="butt",
                zorder=5)
    ax.axhline(0.0, color=INK, linewidth=0.6, alpha=0.5, zorder=1)
    low, high = float(min(bound.min(), free.min())), float(bound.max())
    clear = MARGIN * (high - low)
    ax.set_ylim(low - clear, high + clear)
    ax.set_xlim(-0.42, 1.42)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["bound", "antibody-free"])
    for tick, name in zip(ax.get_xticklabels(), ("bound", "free")):
        tick.set_color(colour[name])
    ax.set_ylabel("incremental AUC over accessibility, one case")
    return {"cases": len(rows),
            "bound": (float(bound.min()), float(np.median(bound)),
                      float(bound.max())),
            "free": (float(free.min()), float(np.median(free)),
                     float(free.max())),
            "dropped": int((bound > free).sum())}


def parts(ax, rows):
    """The mean drop on each part of the benchmark, with its interval."""
    ends = [float(r[w]) for r in rows for w in ("low", "high")]
    whole = next(r for r in rows if r["group"] == "all")
    ax.axvline(0.0, color=INK, linewidth=0.6, alpha=0.5, zorder=2)
    ax.axvline(float(whole["drop"]), color=INK, linewidth=0.6,
               linestyle=(0, (2, 2)), alpha=0.45, zorder=2)
    slots, seen = [], set()
    for row in rows:
        said = GROUP[row["group"]]
        if said and row["group"] not in seen:
            slots.append((None, said))
        seen.add(row["group"])
        slots.append((row, f"{SHOWN[row['set']]}  {row['cases']}"))
    for n, (row, text) in enumerate(slots):
        if row is None:
            continue
        place = len(slots) - 1 - n
        ax.plot([float(row["low"]), float(row["high"])], [place, place],
                color=INK, linewidth=1.0, solid_capstyle="butt", zorder=4)
        ax.plot([float(row["drop"])], [place], "o", markersize=3.2,
                markerfacecolor=INK, markeredgecolor=INK, zorder=5)
    ax.set_yticks(range(len(slots)))
    ax.set_yticklabels([text for _, text in slots][::-1])
    for label, (row, _) in zip(ax.get_yticklabels(), slots[::-1]):
        if row is None:
            label.set_style("italic")
    ax.set_ylim(-0.6, len(slots) - 0.4)
    widest = max(max(ends) - 0.0, 0.0 - min(ends))
    ax.set_xlim(min(ends) - widest * 0.12, max(ends) + widest * 0.12)
    ax.set_xlabel("mean drop in AUC, bound minus unbound (95% interval)")
    ax.tick_params(axis="y", length=0)
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    return (min(ends), max(ends)), float(whole["drop"])


def draw(palette=None):
    colour = shared.colours(palette)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(shared.style())
    per_case = table("fig4a.tsv")
    split = table("fig4b.tsv")

    fig = plt.figure(figsize=shared.page(HEIGHT_MM))
    # The second part names a set and a count on every row, so its
    # lettering reaches further left than the first part's and the two
    # columns are set wide apart to hold it.
    grid = fig.add_gridspec(1, 2, left=0.075, right=0.985, bottom=0.165,
                            top=0.955, wspace=0.62, width_ratios=(1.0, 1.25))
    left = fig.add_subplot(grid[0, 0])
    right = fig.add_subplot(grid[0, 1])

    spread = cases(left, per_case, colour)
    ends, whole = parts(right, split)
    for ax, mark in ((left, "a"), (right, "b")):
        shared.letter(ax, mark)
    found = {"spread": spread, "ends": ends, "whole": whole}
    built = (("a", len(per_case), "case", "the main arm", "fig4a.tsv"),
             ("b", len(split), "set", "the parts of the benchmark",
              "fig4b.tsv"))
    return fig, found, built, split


def record(found, built, palette, split):
    out = []

    def add(text=""):
        out.append(text)

    def para(text):
        out.extend(shared.wrap(text))
        add()

    add("The two-part drawing of what the benchmark adds to the mean")
    add("=" * 74)
    add()
    para("This file records what was drawn, from where, and the choices "
         "that are not forced. Nothing in the drawing is measured by the "
         "script that draws it: every value is read from the tables named "
         "below, which carry the heading each of their values was copied "
         "from.")

    add("What each part draws")
    add("-" * 74)
    add()
    add("  part  rows  unit     set                          read from")
    for mark, rows, unit, where, source in built:
        add(f"  {mark}     {rows:>4}  {unit:<8} {where:<28} {source}")
    add()
    para("The eleven descriptors read in both frames on this benchmark are "
         "not here. They are already drawn, in the third part of the "
         "second figure, from a table read out of the same heading of the "
         "same report. Drawing them again would put one measurement on the "
         "page twice, and the two parts here are what that part cannot "
         "show.")

    add("Every case, in both frames")
    add("-" * 74)
    add()
    spread = found["spread"]
    para(f"One point for each of the {spread['cases']} cases in each frame, "
         f"with a line joining a case's two readings. A mean of this size "
         f"can be produced by a few extreme cases, and whether it is cannot "
         f"be read off a mean. The lines are what answer it.")
    add("  frame            lowest     median    highest")
    for name in ("bound", "free"):
        low, middle, high = spread[name]
        add(f"  {name:<12}{low:>+11.4f}{middle:>+11.4f}{high:>+11.4f}")
    add()
    para(f"The bound readings run over {spread['bound'][2] - spread['bound'][0]:.3f} "
         f"of AUC and the free readings over "
         f"{spread['free'][2] - spread['free'][0]:.3f}. The bound frame is "
         f"the higher in {spread['dropped']} of the {spread['cases']} cases. "
         f"So the two frames do not merely sit at different levels: nearly "
         f"all of the variation in the measurement belongs to the bound "
         f"frame, and it is gone when the partner is taken away.")
    para("The horizontal axis carries no quantity. It holds two frames "
         "side by side, and the only thing read along it is which of a "
         "case's two readings is the higher. The bar across each column is "
         "that column's median.")

    add("The parts of the benchmark")
    add("-" * 74)
    add()
    para("One row for each part the design splits the benchmark by, with "
         "its ninety-five per cent interval. The broken vertical line is "
         f"the mean over every case, {found['whole']:+.4f}, so that a part "
         f"is read against the whole and not only against nought. The "
         f"intervals together run from {found['ends'][0]:+.4f} to "
         f"{found['ends'][1]:+.4f}.")
    add("  group                set                 n     drop"
        "            95% CI")
    for row in split:
        add(f"  {GROUP[row['group']] or 'the whole arm':<20} "
            f"{SHOWN[row['set']]:<18}{row['cases']:>4}  {row['drop']:>7}"
            f"  [{row['low']}, {row['high']}]")
    add()
    para("The difficulty classes are properties of a complex and their "
         "counts sum to the whole arm. The classes of the unbound side are "
         "properties of a side, so a complex that gives two sides can enter "
         "two of them and their counts sum past it. The antibody arm is not "
         "part of the whole arm at all: it is the set this work's own "
         "antigens come from, scored here on the benchmark's own labels, "
         "and it stands at the foot for that comparison.")
    para("The intervals overlap one another and overlap the whole arm. "
         "Nothing in this part is offered as a difference between parts; "
         "what it shows is that no part carries the mean on its own.")

    add("The colours and the marker shapes")
    add("-" * 74)
    add()
    para("The two frames take the colours and the shapes this work gives "
         "them everywhere: a circle for the bound reading and a square for "
         "the antibody-free one, in the colours the record of the first "
         "drawing sets out. The second part is one quantity in one colour "
         "and takes the lettering's ink.")
    out.extend(shared.section(palette))

    add("Sizes")
    add("-" * 74)
    add()
    out.extend(shared.sizes(HEIGHT_MM))
    out.extend(shared.wrap(shared.lettering()))
    add()

    add("Limits")
    add("-" * 74)
    add()
    para("The labels of this benchmark are interface residues and not "
         "epitopes, and most of its complexes are not antibody-antigen. "
         "That is the point of reading it -- a result that holds here is "
         "not a property of our own set -- and it is also the reason no "
         "figure here is comparable with one from the antigen path.")
    para("The hetero class holds twelve cases and its interval is the "
         "widest of the eight. It is drawn because leaving out the parts "
         "that are small would make the agreement between the parts look "
         "firmer than it is.")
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
                     help="the palette the two frames are drawn in")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    fig, found, built, split = draw(args.palette)
    written = []
    image, vector, text_name = outputs(args.palette)
    for stem in (image, vector):
        written.append(shared.save(fig, args.out / stem, writer.file_metadata))
    path = args.out / text_name
    path.write_text("\n".join(record(found, built, args.palette, split)) + "\n",
                    encoding="utf-8")
    written.append(path)
    if not args.quiet:
        for mark, rows, unit, where, source in built:
            print(f"{mark}  {rows:>4} {unit}s of {where}, from {source}")
        print(f"drawn in the palette named {args.palette}")
        for path in written:
            print(f"written to {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
