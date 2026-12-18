# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The three-part drawing of what the temperature column reports.

The loss the earlier figures measure has one descriptor behind it, and
this drawing is the mechanical reading of that descriptor: what the
standardised B column says about an interface, in each frame, and against
which group of residues it says it.

The order of the parts is the order of the argument. The group the
interface is compared against is a third buried, so part of what the
registered comparison reports is the difference between a surface and a
core; the first part is that count. The second part is every side, in
both frames, so that the mean is read against the spread it was taken
from rather than on its own. The third is the contrast under each
comparison group, where the reading from bound coordinates grows and the
reading from unbound coordinates falls onto zero.

Nothing is measured here. Every value is read from the tables
`fig5_tables.py` writes, and each row of those carries the committed file
it was copied from.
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
BASE = "fig5"
WIDTH_MM, MM, DPI = shared.WIDTH_MM, shared.MM, shared.DPI
BODY_PT, TICK_PT, LETTER_PT = shared.BODY_PT, shared.TICK_PT, shared.LETTER_PT
HEIGHT_MM = 84.0

#: The groups of the first part: the name the table carries, the name
#: the page carries, and the group whose count the bar begins at. The
#: two parts of the group not in contact are drawn end to end under it,
#: on its own scale, so that the eye adds them to the bar above.
STEPS = (("in contact", "in contact", None),
         ("not in contact", "not in contact", None),
         ("below the exposure cut", "below the exposure cut", None),
         ("exposed and not in contact", "exposed", "below the exposure cut"))

#: The order the comparison groups are drawn in, and the short name each
#: carries on the page.
GROUPS = (("every residue not in contact", "every residue\nnot in contact"),
          ("exposed residues only", "exposed residues\nonly"),
          ("exposed on both sides", "exposed on\nboth sides"))

#: The share of the extent left clear at each end of the second part.
MARGIN = 0.04


def table(name):
    with (HERE / name).open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def signed(text):
    """A minus sign the way the rest of the drawing sets it."""
    text = str(text)
    if text.startswith("-") and text[1:2].isdigit():
        return "\u2212" + text[1:]
    return text


def groups(ax, rows):
    """What the group compared against holds, residue by residue.

    Every bar is on one scale and begins where its count begins, so the
    two parts of the group not in contact lie end to end under it and
    their lengths add to its length. The drawing refuses a table in
    which they do not.
    """
    held = {r["group"]: int(r["residues"]) for r in rows}
    whole = held["not in contact"]
    parts = held["below the exposure cut"] + held["exposed and not in contact"]
    if parts != whole:
        raise SystemExit(f"the two parts hold {parts} residues and the "
                         f"group they divide holds {whole}")
    places, labels = [], []
    for n, (name, shown, after) in enumerate(STEPS):
        place = len(STEPS) - 1 - n
        left = held[after] / whole if after else 0.0
        ax.barh(place, held[name] / whole, left=left, height=0.52,
                color="0.86", edgecolor=INK, linewidth=0.6, zorder=3)
        ax.text(left + held[name] / whole + 0.03, place, f"{held[name]:,}",
                va="center", ha="left", fontsize=BODY_PT, fontweight="bold",
                zorder=4)
        places.append(place)
        labels.append(shown)
    # where the first part ends and the second begins, carried up to the
    # bar the two divide
    cut = held["below the exposure cut"] / whole
    ax.plot([cut, cut], [0.26, 2.26], color=INK, linewidth=0.5,
            linestyle=(0, (2, 2)), zorder=2)
    ax.set_yticks(places)
    ax.set_yticklabels(labels)
    ax.set_xlim(0.0, 1.42)
    ax.set_ylim(-0.6, len(STEPS) - 0.4)
    ax.set_xticks([])
    ax.tick_params(axis="y", length=0)
    for side in ("left", "right", "top", "bottom"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("residues of the comparison", x=0.5 / 1.42 * 1.0)
    return held


def sides(ax, rows, colour):
    """Every side in both frames, so the mean is read against its spread."""
    bound = np.array([float(r["bound"]) for r in rows], float)
    free = np.array([float(r["free"]) for r in rows], float)
    for one, two in zip(bound, free):
        ax.plot([0, 1], [one, two], color=INK, linewidth=0.3, alpha=0.22,
                zorder=2)
    ax.plot(np.zeros_like(bound), bound, "o", markersize=2.0,
            markerfacecolor="none", markeredgecolor=colour["bound"],
            markeredgewidth=0.55, zorder=4)
    ax.plot(np.ones_like(free), free, "s", markersize=1.9,
            markerfacecolor="none", markeredgecolor=colour["free"],
            markeredgewidth=0.55, zorder=4)
    for x, values, name in ((0, bound, "bound"), (1, free, "free")):
        middle = float(np.median(values))
        ax.plot([x - 0.17, x + 0.17], [middle, middle], color=colour[name],
                linewidth=1.4, solid_capstyle="butt", zorder=5)
    ax.axhline(0.0, color=INK, linewidth=0.6, alpha=0.5, zorder=1)
    low, high = float(min(bound.min(), free.min())), float(max(bound.max(),
                                                              free.max()))
    clear = MARGIN * (high - low)
    ax.set_ylim(low - clear, high + clear)
    ax.set_xlim(-0.62, 1.62)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["bound", "unbound"])
    for tick, name in zip(ax.get_xticklabels(), ("bound", "free")):
        tick.set_color(colour[name])
    ax.set_ylabel("interface less the rest of the chain,\none side")
    return {"sides": len(rows),
            "bound": (float(bound.min()), float(np.median(bound)),
                      float(bound.max())),
            "free": (float(free.min()), float(np.median(free)),
                     float(free.max()))}


def plt_line(colour, marker, name):
    """One entry of a key, drawn the way the points of that series are."""
    from matplotlib.lines import Line2D
    return Line2D([], [], color=colour, marker=marker, markersize=3.4,
                  markerfacecolor=colour, markeredgecolor=colour,
                  linewidth=1.1, label=name)


def under(ax, rows, colour):
    """The contrast under each comparison group, with its interval."""
    index = {(r["group"], r["frame"]): r for r in rows}
    ends = [float(r[w]) for r in rows for w in ("low", "high")]
    ax.axvline(0.0, color=INK, linewidth=0.6, alpha=0.5, zorder=2)
    places, labels = [], []
    for n, (name, shown) in enumerate(GROUPS):
        base = (len(GROUPS) - 1 - n) * 2.0
        for step, (frame, key) in enumerate((("bound", "bound"),
                                             ("unbound", "free"))):
            row = index[(name, frame)]
            place = base + (0.34 if step == 0 else -0.34)
            ax.plot([float(row["low"]), float(row["high"])], [place, place],
                    color=colour[key], linewidth=1.1, solid_capstyle="butt",
                    zorder=4)
            ax.plot([float(row["difference"])], [place],
                    shared.FRAME_MARKER[key], markersize=3.4,
                    markerfacecolor=colour[key], markeredgecolor=colour[key],
                    zorder=5)
        places.append(base)
        labels.append(shown)
    ax.set_yticks(places)
    ax.set_yticklabels(labels)
    # room above the first row for the key, so no marker is under it
    ax.set_ylim(-0.95, (len(GROUPS) - 1) * 2.0 + 1.75)
    widest = max(max(ends), -min(ends))
    ax.set_xlim(min(ends) - widest * 0.10, max(ends) + widest * 0.16)
    ax.set_xlabel("interface less the comparison group")
    keys = [plt_line(colour[k], shared.FRAME_MARKER[k], n)
            for k, n in (("bound", "bound"), ("free", "unbound"))]
    # kept clear of the line at zero, which runs the height of the part
    ax.legend(handles=keys, loc="upper left", frameon=False,
              handletextpad=0.5, borderaxespad=0.0, labelspacing=0.3)
    ax.tick_params(axis="y", length=0)
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    return {(r["group"], r["frame"]): (r["difference"], r["low"], r["high"])
            for r in rows}


def draw(palette=None):
    colour = shared.colours(palette)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(shared.style())
    counts, per_side, under_each = (table("fig5a.tsv"), table("fig5b.tsv"),
                                    table("fig5c.tsv"))

    fig = plt.figure(figsize=shared.page(HEIGHT_MM))
    # The first and the third parts name their rows down the left, so
    # both are set wide; the second carries two columns of points and
    # needs the least room of the three.
    grid = fig.add_gridspec(1, 3, left=0.205, right=0.952, bottom=0.215,
                            top=0.90, wspace=0.78,
                            width_ratios=(0.78, 1.06, 1.14))
    first = fig.add_subplot(grid[0, 0])
    second = fig.add_subplot(grid[0, 1])
    third = fig.add_subplot(grid[0, 2])

    held = groups(first, counts)
    spread = sides(second, per_side, colour)
    shown = under(third, under_each, colour)
    for ax, mark in ((first, "a"), (second, "b"), (third, "c")):
        shared.letter(ax, mark)
    found = {"held": held, "spread": spread, "shown": shown}
    built = (("a", len(counts), "group", "the comparison group", "fig5a.tsv"),
             ("b", len(per_side), "side", "the main arm", "fig5b.tsv"),
             ("c", len(under_each), "reading", "three comparison groups",
              "fig5c.tsv"))
    return fig, found, built


def record(found, built, palette):
    out = []

    def add(text=""):
        out.append(text)

    def para(text):
        out.extend(shared.wrap(text))
        add()

    add("The three-part drawing of what the temperature column reports")
    add("=" * 74)
    add()
    para("This file records what was drawn, from where, and the choices "
         "that are not forced. Nothing in the drawing is measured by the "
         "script that draws it: every value is read from the tables named "
         "below, which carry the committed file each of their values was "
         "copied from.")

    add("What each part draws")
    add("-" * 74)
    add()
    add("  part  rows  unit      set                        read from")
    for mark, rows, unit, where, source in built:
        add(f"  {mark}     {rows:>4}  {unit:<9} {where:<26} {source}")
    add()

    add("The group the interface is compared against")
    add("-" * 74)
    add()
    held = found["held"]
    para("The registered comparison takes the interface against every "
         "residue that carries no contact label, and nothing in that rule "
         "keeps a buried residue out. The first part is the count, so that "
         "a reader sees what the group holds before reading what the "
         "comparison says about it.")
    for name, _, _ in STEPS:
        add(f"  {name:<32}{held[name]:>8,}")
    add()

    add("Every side, in both frames")
    add("-" * 74)
    add()
    spread = found["spread"]
    para(f"One point for each of the {spread['sides']} sides in each frame, "
         f"with a line joining a side's two readings. The bar across each "
         f"column is that column's median. A contrast of this size can be "
         f"carried by a few sides, and whether it is cannot be read off a "
         f"mean.")
    add("  frame            lowest     median    highest")
    for name in ("bound", "free"):
        low, middle, high = spread[name]
        add(f"  {name:<12}{low:>+11.4f}{middle:>+11.4f}{high:>+11.4f}")
    add()

    add("The contrast under each comparison group")
    add("-" * 74)
    add()
    para("The interval is the 95% interval of the mean over sides "
         "clustered on the case, as the committed table carries it. "
         "Neither the mean nor the interval is obtained by resampling, and "
         "nothing here draws a random number.")
    add("  group                          frame           value"
        "        interval")
    for name, _ in GROUPS:
        for frame in ("bound", "unbound"):
            value, low, high = found["shown"][(name, frame)]
            add(f"  {name:<30} {frame:<14} {value:>8}"
                f"   {low} to {high}")
    add()

    out.extend(shared.sizes(HEIGHT_MM))
    out.extend(shared.wrap(shared.lettering()))
    add()

    add("Limits")
    add("-" * 74)
    add()
    para("The exposure cut of the second and third groups was not part of "
         "the registered design and was applied after the primary reading "
         "was taken. Both are drawn, and the registered one is first, so "
         "that the figure shows what was fixed beforehand beside what the "
         "published comparison asks for.")
    para("This is the benchmark arm, whose labels are interface residues "
         "and not epitopes. Its contrast is therefore not comparable with "
         "a figure from the antigen path, and it is drawn because the "
         "mechanical reading needs a set in which both frames carry a "
         "temperature column for the same residues.")
    return out


def outputs(palette):
    stem = BASE if palette == shared.DEFAULT_PALETTE else f"{BASE}_{palette}"
    return f"{stem}.png", f"{stem}.pdf", f"{stem}.txt"


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the drawing and its record are written")
    ask.add_argument("--palette", default=shared.DEFAULT_PALETTE,
                     help="the palette the two frames are drawn in")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    fig, found, built = draw(args.palette)
    written = []
    image, vector, text_name = outputs(args.palette)
    for stem in (image, vector):
        written.append(shared.save(fig, args.out / stem, writer.file_metadata))
    path = args.out / text_name
    path.write_text("\n".join(record(found, built, args.palette)) + "\n",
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
