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

Each series is given a colour and a marker shape. Two palettes are
held here and chosen by name, and the record of each drawing measures
how far apart the three colours of both stand: as drawn, under the two
common forms of colour-vision deficiency, and in greyscale. Where a
palette's colours close up, the shapes are what still separates the
series, and the record says which pairs that is true of.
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

#: The palettes a drawing can be made in, by name. The first is the one
#: the drawing is made in when none is asked for. Its three values were
#: given for this drawing and are held as given. The second is three
#: entries of the Color Universal Design set of Okabe and Ito: blue,
#: orange and bluish green, which that set's own guidance pairs when a
#: reader may be unable to separate red from green.
PALETTES = {
    "light": {"bound": "#0CCEFC", "free": "#B29DD9",
              "predicted": "#FCB08D"},
    "okabe-ito": {"bound": "#0072B2", "free": "#E69F00",
                  "predicted": "#009E73"},
}
DEFAULT_PALETTE = "light"
PALETTE_NOTE = {
    "light": (
        "Three light hues, given as values for this drawing and held as "
        "given. This script read them from no file, and nothing in this "
        "repository was sampled for them."),
    "okabe-ito": (
        "Three entries of the Color Universal Design set of Okabe and "
        "Ito, a published palette whose entries are chosen to stay "
        "distinguishable under the common forms of colour-vision "
        "deficiency. Blue, orange and bluish green are the three that "
        "set's own guidance pairs when red against green cannot be "
        "relied on. They were not sampled from any published drawing."),
}
FRAMES = ("bound", "free", "predicted")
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
#: The paired comparison is drawn on one range for both axes, which is
#: what puts the line of equality at forty-five degrees. The range is the
#: extent of the points themselves, both readings together, with this
#: fraction of that extent left clear on each side so that no marker is
#: cut by the frame.
PAIRED_MARGIN = 0.03
SUFFIXES = (".png", ".pdf", ".txt")


def stem_of(palette):
    """The name a drawing in one palette is written under."""
    if palette not in PALETTES:
        raise SystemExit(f"no palette is named {palette!r}; the palettes "
                         f"are " + ", ".join(sorted(PALETTES)))
    return "fig2" if palette == DEFAULT_PALETTE else f"fig2_{palette}"


def outputs(palette=DEFAULT_PALETTE):
    """The files one drawing is written to."""
    return tuple(stem_of(palette) + suffix for suffix in SUFFIXES)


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


def forest(ax, rows, order, frames, name, offsets, colour):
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
                color=colour[frame], ecolor=colour[frame],
                elinewidth=0.7, capsize=1.3, capthick=0.7,
                markeredgewidth=0.0, zorder=3)
    ax.axvline(0.0, color=INK, linewidth=0.6, zorder=2)
    ax.set_yticks([-i for i in range(len(order))])
    ax.set_yticklabels([stacked(name[f]) for f in order])
    ax.set_ylim(-len(order) + 0.4, 0.6)
    ax.set_xlim(*GAIN_RANGE)
    ax.set_xlabel("incremental AUC over RSA")
    handles = [ax.plot([], [], FRAME_MARKER[f], color=colour[f],
                       markersize=3.0, markeredgewidth=0.0,
                       label=FRAME_NAME[f])[0] for f in frames]
    ax.legend(handles=handles, loc="lower right", frameon=False,
              fontsize=SMALLEST_PT, handletextpad=0.4,
              borderaxespad=0.3, labelspacing=0.3)


def paired(ax, rows):
    """Each antigen once: the two readings against each other.

    Both axes take one range, and the range is read off the points. The
    interval plots are on a much narrower one, and that is as it should
    be: a mean over antigens moves far less than an antigen does.
    """
    x = np.array([float(row["bound"]) for row in rows])
    y = np.array([float(row["free"]) for row in rows])
    held = paired_range(x, y)
    ax.plot(held, held, color=INK, linewidth=0.7,
            linestyle=(0, (4, 2)), zorder=2)
    ax.axhline(0.0, color=INK, linewidth=0.4, alpha=0.35, zorder=1)
    ax.axvline(0.0, color=INK, linewidth=0.4, alpha=0.35, zorder=1)
    ax.plot(x, y, "o", markersize=2.2, markerfacecolor="none",
            markeredgecolor=INK, markeredgewidth=0.45, zorder=3)
    ax.set_xlim(*held)
    ax.set_ylim(*held)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("incremental AUC over RSA, bound")
    ax.set_ylabel("incremental AUC over RSA, free")
    higher = int(np.sum(x > y))
    lower = int(np.sum(x < y))
    ax.text(0.97, 0.06, f"bound higher, {higher}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=SMALLEST_PT, color=INK)
    ax.text(0.04, 0.94, f"free higher, {lower}", transform=ax.transAxes,
            ha="left", va="top", fontsize=SMALLEST_PT, color=INK)
    return higher, lower, len(rows), held


def paired_range(x, y):
    """One range for both axes: the extent of the points, and a margin."""
    low = float(min(np.min(x), np.min(y)))
    high = float(max(np.max(x), np.max(y)))
    clear = PAIRED_MARGIN * (high - low)
    return (low - clear, high + clear)


def extent_of(rows):
    """Where a band's own cases begin and end on the displacement axis.

    A mean is drawn across the cases it is a mean of and no further. A
    bar carried on to the frame, or to the cut, would stand over a
    stretch of the axis that holds no case.
    """
    values = [float(row["irmsd"]) for row in rows]
    return (min(values), max(values))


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
    for band in spans:
        pick = [row for row in rows if row["band"] == band]
        if not pick:
            continue
        value = float(np.mean([float(row["loss"]) for row in pick]))
        reach = extent_of(pick)
        means[band] = (value, len(pick), reach)
        ax.plot(reach, [value, value], color=INK, linewidth=1.4,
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


#: Linear sRGB to the tristimulus values of the sRGB definition, and
#: the daylight white those values are scaled by on the way to CIELAB.
TO_XYZ = ((0.4124564, 0.3575761, 0.1804375),
          (0.2126729, 0.7151522, 0.0721750),
          (0.0193339, 0.1191920, 0.9503041))
WHITE_POINT = (0.95047, 1.0, 1.08883)
#: Linear RGB to cone responses, and the response a dichromat lacks
#: rebuilt from the two that remain, as Vienot, Brettel and Mollon set
#: them for their simulation of the two red-green forms. The constants
#: are checked rather than trusted: the construction leaves white and
#: blue where they are, and a test holds this copy of it to that.
TO_CONES = ((17.8824, 43.5161, 4.11935),
            (3.45565, 27.1554, 3.86714),
            (0.0299566, 0.184309, 1.46709))
REBUILT = {"protan": (0, (0.0, 2.02344, -2.52581)),
           "deutan": (1, (0.494207, 0.0, 1.24827))}
#: The conditions a palette is looked at under, in the order printed.
CONDITIONS = ("as drawn", "protan", "deutan", "greyscale")


def linear(colour):
    """A hex colour as linear sRGB, each channel from nought to one."""
    raw = [int(colour[i:i + 2], 16) / 255.0 for i in (1, 3, 5)]
    return [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
            for c in raw]


def times(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def inverse(matrix):
    """The inverse of a three by three matrix, by its cofactors."""
    (a, b, c), (d, e, f), (g, h, i) = matrix
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return (((e * i - f * h) / det, (c * h - b * i) / det,
             (b * f - c * e) / det),
            ((f * g - d * i) / det, (a * i - c * g) / det,
             (c * d - a * f) / det),
            ((d * h - e * g) / det, (b * g - a * h) / det,
             (a * e - b * d) / det))


FROM_CONES = inverse(TO_CONES)


def luminance(colour):
    """Relative luminance of a hex colour, on the sRGB definition."""
    return times(TO_XYZ, linear(colour))[1]


def seen(rgb, condition):
    """A linear colour as it stands under one viewing condition.

    Greyscale keeps the luminance and nothing else. The two red-green
    forms replace the missing cone response with the one the simulation
    rebuilds from the other two, and bring the result back to linear
    RGB, held inside the range a display can show.
    """
    if condition == "as drawn":
        return list(rgb)
    if condition == "greyscale":
        grey = times(TO_XYZ, rgb)[1]
        return [grey, grey, grey]
    at, row = REBUILT[condition]
    cones = times(TO_CONES, rgb)
    cones[at] = sum(a * b for a, b in zip(row, cones))
    return [min(1.0, max(0.0, c)) for c in times(FROM_CONES, cones)]


def lab(rgb):
    """A linear sRGB colour in CIELAB."""
    scaled = [v / w for v, w in zip(times(TO_XYZ, rgb), WHITE_POINT)]
    f = [s ** (1.0 / 3.0) if s > 216.0 / 24389.0
         else (24389.0 / 27.0 * s + 16.0) / 116.0 for s in scaled]
    return (116.0 * f[1] - 16.0, 500.0 * (f[0] - f[1]),
            200.0 * (f[1] - f[2]))


def apart(one, other, condition):
    """The CIE 1976 colour difference of two hex colours, as seen."""
    a = lab(seen(linear(one), condition))
    b = lab(seen(linear(other), condition))
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def separation(palette):
    """Every pair of a palette's series, under every condition.

    Returns {condition: {(series, series): difference}}. Nothing here
    says how large a difference has to be: the figures of the two
    palettes are printed side by side and compared with each other.
    """
    colour = PALETTES[palette]
    pairs = [(a, b) for i, a in enumerate(FRAMES) for b in FRAMES[i + 1:]]
    return {condition: {(a, b): apart(colour[a], colour[b], condition)
                        for a, b in pairs}
            for condition in CONDITIONS}


def on_the_page(colour):
    """Luminance contrast of a colour against white paper, as a ratio."""
    return 1.05 / (luminance(colour) + 0.05)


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


OPENING = {"as drawn": "As drawn", "protan": "Under the protan rendering",
           "deutan": "Under the deutan rendering",
           "greyscale": "In greyscale"}


def closest(palette, condition):
    """The pair of a palette that stands nearest, and how near."""
    row = separation(palette)[condition]
    pair = min(row, key=row.get)
    return pair, row[pair]


def compared(palette):
    """One palette read against the others, a sentence per condition.

    Every sentence is formed from the measured distances, so a palette
    whose values change is described as it then stands and not as it
    stood when this was written.
    """
    out = []
    for other in sorted(n for n in PALETTES if n != palette):
        nearer = []
        for condition in CONDITIONS:
            (a, b), here = closest(palette, condition)
            (c, d), there = closest(other, condition)
            side = "nearer" if here < there else "further apart"
            if here < there:
                nearer.append(condition)
            out.append(
                f"{OPENING[condition]}, the closest pair of this palette "
                f"is {a} and {b}, at {here:.1f}; the closest pair of "
                f"\"{other}\" is {c} and {d}, at {there:.1f}. This "
                f"palette's closest pair is the {side} of the two.")
        if nearer:
            out.append(
                f"So against \"{other}\" the colours of this palette "
                f"separate the series less well in "
                f"{len(nearer)} of the {len(CONDITIONS)} conditions "
                f"looked at ({', '.join(nearer)}). Where they close up, "
                f"the marker shape is what tells the series apart, and "
                f"it does so in every condition.")
        else:
            out.append(
                f"So against \"{other}\" the colours of this palette "
                f"separate the series at least as well in every "
                f"condition looked at, and the marker shape separates "
                f"them besides.")
    return out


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

    add("The paired comparison")
    add("-" * 74)
    add()
    held, extent = found["held"], found["extent"]
    para(f"Both axes are drawn on one range, "
         f"[{held[0]:+.3f}, {held[1]:+.3f}], which is what puts the line "
         f"of equality at forty-five degrees. The range is read off the "
         f"points: they span [{extent[0]:+.3f}, {extent[1]:+.3f}] across "
         f"the two readings together, and {PAIRED_MARGIN} of that extent "
         f"is left clear on each side so that no marker is cut by the "
         f"frame.")
    para("This range is far wider than the one the interval plots are "
         "drawn on, and the two are not meant to match. An interval "
         "plot shows a mean over antigens; this plot shows the antigens "
         "themselves, and an antigen moves much further than a mean of "
         "them does.")
    add(f"  antigens whose bound reading is the higher   "
        f"{found['higher']:>4}")
    add(f"  antigens whose free reading is the higher    "
        f"{found['lower']:>4}")
    add(f"  antigens drawn                               "
        f"{found['paired']:>4}")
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
    add("  band                 cases   mean loss   bar from     to")
    for band, (value, count, reach) in means.items():
        add(f"  {band:<20} {count:>5}   {value:+.4f}   "
            f"{reach[0]:>8.2f}  {reach[1]:>5.2f}")
    add()
    para("Each bar is drawn across the cases it is the mean of and no "
         "further: from the smallest displacement in its band to the "
         "largest. None is carried on to a cut or to the frame, because "
         "that stretch of the axis holds no case.")
    para("The band cuts drawn as broken vertical lines are the "
         "benchmark's own. They are not written in this script: they are "
         "read out of the band names the copied table carries, and the "
         "two open bands have to agree with the closed one or the run "
         "stops.")

    add("The colours and the marker shapes")
    add("-" * 74)
    add()
    para(f"This drawing is in the palette named \"{palette}\". "
         f"{PALETTE_NOTE[palette]}")
    add("  series       colour    luminance   against white   marker")
    for frame in FRAMES:
        colour = PALETTES[palette][frame]
        add(f"  {FRAME_NAME[frame]:<12} {colour}   "
            f"{luminance(colour):.3f}       {on_the_page(colour):>5.2f}"
            f"           {FRAME_MARKER[frame]}")
    add()
    para("The marker shape is the same in every palette, and it is what "
         "a reader can rely on: a circle, a square and a triangle are "
         "told apart with no colour at all. So what follows measures "
         "how much the colours add to that, not whether the series can "
         "be told apart.")
    para("The distance between two colours is the CIE 1976 colour "
         "difference in CIELAB, a larger figure being further apart. It "
         "is taken four times: as drawn; as the simulation of Vienot, "
         "Brettel and Mollon renders the colours for the two red-green "
         "forms of colour-vision deficiency; and in greyscale, where "
         "only luminance is left. No figure is set here for how far "
         "apart is far enough. The two palettes are printed side by "
         "side, and each is the other's scale.")
    for which in sorted(PALETTES, key=lambda n: n != palette):
        mark = "  (this drawing)" if which == palette else ""
        add(f"  {which}{mark}")
        add("    condition     bound-free   bound-predicted   "
            "free-predicted   closest")
        table_of = separation(which)
        for condition in CONDITIONS:
            row = table_of[condition]
            least = min(row.values())
            add(f"    {condition:<12}"
                f"{row[('bound', 'free')]:>11.1f}"
                f"{row[('bound', 'predicted')]:>18.1f}"
                f"{row[('free', 'predicted')]:>17.1f}"
                f"{least:>10.1f}")
        add()
    for text in compared(palette):
        bullet(text)
    para("Against white paper, the last column but one of the first "
         "table is the luminance contrast of each colour with the page, "
         "as a ratio. A light colour stands closer to the page than a "
         "dark one, and a thin interval bar in it is fainter than its "
         "marker.")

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


def draw(name, palette=DEFAULT_PALETTE):
    """The whole drawing, and everything the record has to state of it."""
    colour = PALETTES[palette]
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

    forest(top_left, frames, order, FRAMES, name, (0.26, 0.0, -0.26),
           colour)
    higher, lower, paired_rows, held = paired(top_right, pairs)
    forest(low_left, cases, order, FRAMES[:2], name, (0.18, -0.18),
           colour)
    means, span = displacement(low_right, per_case, cuts, spans,
                               correlated)
    for ax, mark in ((top_left, "a"), (top_right, "b"),
                     (low_left, "c"), (low_right, "d")):
        letter(ax, mark)

    shares = spread([float(row["irmsd"]) for row in per_case])
    built = (
        ("a", len(frames), "antigen", "three frames", "fig2a.tsv"),
        ("b", len(pairs), "antigen", "paired", "fig2b.tsv"),
        ("c", len(cases), "case", "benchmark", "fig2c.tsv"),
        ("d", len(per_case), "case", "benchmark", "fig2d.tsv"),
    )
    both = [float(row[w]) for row in pairs for w in ("bound", "free")]
    found = {"order": [name[f] for f in order], "higher": higher,
             "lower": lower, "paired": paired_rows, "span": span,
             "held": held, "extent": (min(both), max(both))}
    return fig, found, built, shares, means, correlated


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the drawing and its record go")
    ask.add_argument("--palette", choices=sorted(PALETTES),
                     default=DEFAULT_PALETTE,
                     help="the palette the series are drawn in")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    name = labels()
    fig, found, built, shares, means, correlated = draw(name, args.palette)
    written = []
    image, vector, text_name = outputs(args.palette)
    for stem in (image, vector):
        path = args.out / stem
        extra = dict(writer.file_metadata(path))
        if path.suffix.lower() == ".pdf":
            # No clock reaches a file this repository commits.
            extra["CreationDate"] = None
        fig.savefig(path, dpi=DPI, metadata=extra)
        written.append(path)
    text = record(found, built, args.palette, shares, means, correlated)
    path = args.out / text_name
    path.write_text("\n".join(text) + "\n", encoding="utf-8")
    written.append(path)
    if not args.quiet:
        for mark, rows, unit, where, source in built:
            print(f"{mark}  {rows:>4} {unit}s of the {where} set, "
                  f"from {source}")
        print(f"the paired comparison: bound higher {found['higher']}, "
              f"free higher {found['lower']}, of {found['paired']}")
        print(f"drawn in the palette named {args.palette}")
        for path in written:
            print(f"written to {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
