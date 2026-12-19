# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The three-part drawing: the complex, the frames, the result.

This is a drawing of how the work is set up and holds no result. Its
four parts say where a label comes from, what the three coordinate
frames of one antigen are, what quantity is measured on them, and where
the sets the quantity is measured on get smaller.

The first two parts draw coordinates and nothing else. The complex is
drawn from the deposited entry as it stands, and the three frames from
the files `analysis/feat/display_case.py` writes, which are already in
one orientation. No value is mapped onto either: not an increment, not
an accessibility, and not the temperature-factor column, which is a
different quantity in the predicted frame from what it is in the other
two. That difference is a finding of the work and has no place in a
drawing of its design.

The frames are drawn over the positions the mature chain holds and no
further. The predicted model also places the residues before them,
which no experimental structure of this antigen holds, and a reader
shown those would take a difference of coverage for a difference of
shape.

The superposition is not made here. It is the one the display files
were written in, and its basis and the deviation it leaves are read
from the record beside those files. This script takes the deviation
again from the coordinates and stops if the two disagree. The record
this script writes keeps that deviation apart from the interface
displacement of the same antigen, which is a different quantity taken
on different atoms.

The third part is a schematic with no data in it. The fourth draws
counts, and every count is read from the committed report that carries
it and checked against the number the part was specified with, so the
drawing stops if either moves.

The colours, the page and the lettering are read from `palette.py`,
which every drawing of this work reads.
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


shared = module_from("palette", "analysis/display/palette.py")
FRAMES = shared.FRAMES
FRAME_NAME = shared.FRAME_NAME
FRAME_MARKER = shared.FRAME_MARKER
INK = shared.INK
SMALLEST_PT, BODY_PT = shared.SMALLEST_PT, shared.BODY_PT
BAND, BAND_EDGE, NOTE_INK = shared.BAND, shared.BAND_EDGE, shared.NOTE_INK
wrap = shared.wrap

BASE = "fig1"
HEIGHT_MM = 126.0
SUFFIXES = (".png", ".pdf", ".txt")

WORK = ROOT / "work"
ACCESSION = "P61823"
CASE = ROOT / "analysis" / "feat" / "display_case"
CASE_RECORD = CASE / "display_case.txt"
CASE_VALUES = CASE / "display_case_values.tsv"
CANDIDATES = ROOT / "analysis" / "feat" / "case_candidates.tsv"
ENTRIES = WORK / "feat" / "tfcif"

#: The first position of the mature chain is not written here: it is the
#: first position the experimental frames hold, read from their files.
RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}
#: Two consecutive alpha carbons further apart than this are not joined:
#: the chain is not modelled between them.
JOINED = 4.2
STEPS = 8
#: A line's white edge is laid this far behind the line itself, so it
#: breaks a strand that passes well behind and not the line's own
#: neighbouring pieces.
BEHIND = 1.5
BAR = 10.0
#: A letter set outside the atoms stands this far clear of the nearest.
CLEAR = 1.0
TOP = 1e4

#: The counts the fourth part was specified with. Each is read again
#: from the committed report named beside it, and the run stops if the
#: report and the specification differ.
SETS = (
    ("scored", 1055, "analysis/feat/pair_sensitivity.txt",
     r"^\s+ellipsoid_pi\s+(\d+)\s"),
    ("subject", 1054, "analysis/feat/pair_sensitivity.txt",
     r"^\s+bfactor_z\s+(\d+)\s"),
    ("paired", 389, "analysis/feat/freetable.txt",
     r"^antigens comparable both ways\s+(\d+)\s*$"),
    ("three", 303, "analysis/feat/predicted_frame.txt",
     r"^\s+scorable in all three frames\s+(\d+)\s*$"),
    ("arm", 190, "analysis/db5/crosstab.txt",
     r"^\s*main\s+cases\s+(\d+)\s"),
    ("kept", 180, "analysis/db5/db5_tables.txt",
     r"^\s+ellipsoid_pi\s.*\s(\d+)\s+\d+\s+\d+\s*$"),
    ("varying", 177, "analysis/db5/db5_tables.txt",
     r"^\s+bfactor_z\s.*\s(\d+)\s+\d+\s+\d+\s*$"),
)


def outputs(palette=None):
    """The files one drawing is written to, in one palette."""
    return tuple(shared.stem_of(BASE, palette) + suffix
                 for suffix in SUFFIXES)


def rel(path):
    """A file, named as this repository's own tree names it."""
    try:
        return Path(path).relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def counts():
    """Every count of the fourth part, with the line it was read from."""
    out = {}
    for key, expected, relative, pattern in SETS:
        path = ROOT / relative
        lines = path.read_text(encoding="utf-8").splitlines()
        hit = next(((i, re.search(pattern, text))
                    for i, text in enumerate(lines, start=1)
                    if re.search(pattern, text)), None)
        if hit is None:
            raise SystemExit(f"{relative} no longer carries the line the "
                             f"count named {key} is read from")
        value = int(hit[1].group(1))
        if value != expected:
            raise SystemExit(f"{relative}:{hit[0]} holds {value} where "
                             f"the drawing was specified with {expected}")
        out[key] = (value, f"{relative}:{hit[0]}")
    return out


def case_record(path=None):
    """What the display files' own record says of them."""
    path = CASE_RECORD if path is None else path
    text = path.read_text(encoding="utf-8")

    def one(pattern, what):
        found = re.search(pattern, text, re.M)
        if not found:
            raise SystemExit(f"{rel(path)} no longer states {what}")
        return found

    bound = one(r"^\s+bound, the complex\s+(\w+) chain (\w+),",
                "the entry of the complex")
    free = one(r"^\s+free, the reference\s+(\w+) chain (\w+),",
               "the antibody-free entry")
    model = one(r"^\s+predicted, the model\s+(\S+) version (\d+)",
                "the predicted model")
    shared_n = one(r"^\s+positions all three frames hold\s+(\d+)\s*$",
                   "how many positions the frames share")
    left_free = one(r"deviation left, the free frame\s+([\d.]+) A",
                    "the deviation the free frame is left with")
    left_model = one(r"deviation left, the predicted frame\s+([\d.]+) A",
                     "the deviation the predicted frame is left with")
    return {"entry": bound.group(1), "chain": bound.group(2),
            "free_entry": free.group(1), "free_chain": free.group(2),
            "model": model.group(1), "model_version": model.group(2),
            "shared": int(shared_n.group(1)),
            "left": {"free": left_free.group(1),
                     "predicted": left_model.group(1)},
            "source": rel(path)}


def interface_displacement(path=None):
    """The interface displacement of the same antigen, as committed.

    Only that one column of that one row is read. The table holds other
    columns, and none of them has any part in this drawing.
    """
    path = CANDIDATES if path is None else path
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    at = header.index("i_rmsd")
    for i, line in enumerate(lines[1:], start=2):
        field = line.split("\t")
        if field[0] == ACCESSION:
            return field[at], f"{rel(path)}:{i}"
    raise SystemExit(f"{rel(path)} no longer carries {ACCESSION}")


def labelled(path=None):
    """The positions the representative entry's own footprint labels."""
    path = CASE_VALUES if path is None else path
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    where, mark = header.index("position"), header.index("curated")
    return sorted(int(line.split("\t")[where]) for line in lines[1:]
                  if line.split("\t")[mark] == "1")


def chain_file(frame):
    return CASE / f"{ACCESSION.lower()}_{frame}.pdb"


def atoms_of(path):
    """The atoms of a one-chain coordinate file, in file order."""
    if not Path(path).exists():
        raise SystemExit(
            f"{rel(path)} is not here. It is written by "
            f"analysis/feat/display_case.py --accession {ACCESSION}, "
            f"which needs the coordinate cache.")
    out = []
    for line in Path(path).read_text(encoding="ascii").splitlines():
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        out.append((int(line[22:26]), line[12:16].strip(), element,
                    (float(line[30:38]), float(line[38:46]),
                     float(line[46:54]))))
    return out


def trace(atoms, keep=None):
    """Position and alpha carbon of each residue, in chain order."""
    out = [(number, xyz) for number, name, _, xyz in atoms
           if name == "CA" and (keep is None or number in keep)]
    return ([number for number, _ in out],
            np.array([xyz for _, xyz in out], dtype=float))


def partners(entry, chain):
    """Every other protein chain of the complex's entry, as deposited."""
    path = ENTRIES / f"{entry}_updated.cif"
    if not path.exists():
        raise SystemExit(f"{rel(path)} is not here: the complex is drawn "
                         f"from the cached entry")
    from Bio.PDB.MMCIFParser import MMCIFParser
    model = next(iter(MMCIFParser(QUIET=True).get_structure(entry, path)))
    own, others = None, {}
    for one in model:
        placed = [residue for residue in one
                  if residue.id[0] == " " and "CA" in residue]
        if not placed:
            continue
        spine = np.array([residue["CA"].coord for residue in placed],
                         dtype=float)
        if one.id == chain:
            own = spine
        else:
            others[one.id] = spine
    if own is None or not others:
        raise SystemExit(f"{rel(path)} does not hold chain {chain} and "
                         f"a partner of it")
    return own, others


def deviation(one, other):
    """Root mean square distance between matched points, as they stand."""
    return float(np.sqrt(np.mean(np.sum((one - other) ** 2, axis=1))))


def view_of(antigen, antibody, epitope):
    """The rotation the complex is looked at through.

    The line from the antibody to the antigen is laid across the page,
    so neither partner stands in front of the other. About that line the
    complex is turned until its widest remaining extent runs up the
    page, which leaves the least depth for a reader to see through. Of
    the two ways round that leaves, the one that turns the labelled
    residues toward the reader is taken. The result is a rotation and
    not a reflection, so the hand of the molecule is kept.
    """
    everything = np.vstack([antigen, antibody])
    across = antigen.mean(axis=0) - antibody.mean(axis=0)
    across /= np.linalg.norm(across)
    rest = everything - everything.mean(axis=0)
    rest = rest - np.outer(rest @ across, across)
    _, _, axes = np.linalg.svd(rest, full_matrices=False)
    up = axes[0] - (axes[0] @ across) * across
    up /= np.linalg.norm(up)
    out = np.cross(across, up)
    if (epitope.mean(axis=0) - antigen.mean(axis=0)) @ out < 0:
        up, out = -up, -out
    turn = np.vstack([across, up, out])
    if np.linalg.det(turn) < 0:
        raise SystemExit("the view is a reflection, which it must not be")
    return turn


def smooth(points):
    """A curve through every point: the line a chain is drawn as."""
    if len(points) < 3:
        return points
    padded = np.vstack([2 * points[0] - points[1], points,
                        2 * points[-1] - points[-2]])
    out = []
    for i in range(1, len(padded) - 2):
        a, b, c, d = padded[i - 1], padded[i], padded[i + 1], padded[i + 2]
        for t in np.arange(STEPS) / STEPS:
            out.append(0.5 * ((2 * b) + (c - a) * t
                              + (2 * a - 5 * b + 4 * c - d) * t ** 2
                              + (3 * b - a - 3 * c + d) * t ** 3))
    out.append(padded[-2])
    return np.array(out)


def pieces(spine):
    """A chain's alpha carbons, cut where the model has a gap."""
    step = np.linalg.norm(np.diff(spine, axis=0), axis=1)
    cuts = [0] + [i + 1 for i, d in enumerate(step) if d > JOINED]
    cuts.append(len(spine))
    return [spine[a:b] for a, b in zip(cuts[:-1], cuts[1:]) if b - a > 1]


def traced(ax, spine, colour, width, halo=0.9):
    """A chain as a line through its alpha carbons, nearer over further."""
    for part in pieces(spine):
        curve = smooth(part)
        for a, b in zip(curve[:-1], curve[1:]):
            depth = (a[2] + b[2]) / 2.0
            ax.plot([a[0], b[0]], [a[1], b[1]], color="white",
                    linewidth=width + halo, solid_capstyle="round",
                    zorder=depth - BEHIND)
            ax.plot([a[0], b[0]], [a[1], b[1]], color=colour,
                    linewidth=width, solid_capstyle="round",
                    zorder=depth)


def shade(colour, nearness):
    """A colour, darker the further from the reader its atom is."""
    from matplotlib.colors import to_rgb
    return tuple(c * (0.78 + 0.22 * nearness) for c in to_rgb(colour))


def surface(ax, atoms, flat, epitope, colour):
    """A chain as its atoms, each a disc of its own radius."""
    from matplotlib.patches import Circle
    depth = flat[:, 2]
    low, high = float(depth.min()), float(depth.max())
    for (number, _, element, _), at in zip(atoms, flat):
        base = colour["epitope"] if number in epitope else colour["antigen"]
        face = shade(base, (at[2] - low) / (high - low))
        ax.add_patch(Circle(
            (at[0], at[1]), RADIUS.get(element, RADIUS["C"]),
            facecolor=face, edgecolor=shade(base, 0.0),
            linewidth=0.15, zorder=at[2]))


def ends(ax, spine, middle, reach=3.2):
    """N and C at a chain's two ends, set off from the chain."""
    for at, mark in ((spine[0], "N"), (spine[-1], "C")):
        away = at[:2] - middle[:2]
        away = away / (np.linalg.norm(away) or 1.0)
        ax.text(at[0] + reach * away[0], at[1] + reach * away[1], mark,
                fontsize=SMALLEST_PT, color=INK, ha="center",
                va="center", zorder=TOP)


def clear_of(at, away, discs, radii):
    """The first point along a direction that no drawn atom covers."""
    point = np.array(at[:2], dtype=float)
    while np.any(np.linalg.norm(discs - point, axis=1) < radii + CLEAR):
        point = point + 0.5 * away
    return point


def ends_outside(ax, spine, flat, radii):
    """N and C of a chain drawn as its atoms, each outside the atoms.

    A letter laid on the atoms cannot be read. Each is moved straight
    out from the middle of the chain until no atom lies under it, and a
    short line joins it to the residue it names.
    """
    middle = flat[:, :2].mean(axis=0)
    for at, mark in ((spine[0], "N"), (spine[-1], "C")):
        away = at[:2] - middle
        away = away / (np.linalg.norm(away) or 1.0)
        free = clear_of(at, away, flat[:, :2], radii)
        ax.plot([at[0], free[0]], [at[1], free[1]], color=INK,
                linewidth=0.5, zorder=TOP)
        ax.plot([at[0]], [at[1]], "o", color=INK, markersize=1.4,
                markeredgewidth=0.0, zorder=TOP)
        ax.text(free[0] + 1.6 * away[0], free[1] + 1.6 * away[1], mark,
                fontsize=SMALLEST_PT, color=INK, ha="center",
                va="center", zorder=TOP)


def scale(ax, x, y):
    """A bar of stated length, since the drawing has no axes."""
    ax.plot([x, x + BAR], [y, y], color=INK, linewidth=1.0,
            solid_capstyle="butt", zorder=TOP)
    ax.text(x + BAR / 2.0, y - 1.2, f"{BAR:.0f} Å", ha="center",
            va="top", fontsize=SMALLEST_PT, color=INK, zorder=TOP)


def bare(ax):
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)


def complex_part(ax, found, roles):
    """The complex the label is read from."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    turn, middle = found["turn"], found["middle"]
    atoms = found["bound_atoms"]
    flat = (np.array([xyz for *_, xyz in atoms]) - middle) @ turn.T
    surface(ax, atoms, flat, set(found["epitope"]), roles)
    for spine in found["partners"].values():
        drawn = (spine - middle) @ turn.T
        traced(ax, drawn, roles["antibody"], 1.6)
        ends(ax, drawn, drawn.mean(axis=0))
    own = (found["spines"]["bound"] - middle) @ turn.T
    radii = np.array([RADIUS.get(element, RADIUS["C"])
                      for _, _, element, _ in atoms])
    ends_outside(ax, own, flat, radii)
    everything = np.vstack(
        [flat] + [(s - middle) @ turn.T for s in found["partners"].values()])
    left, right = everything[:, 0].min() - 4, everything[:, 0].max() + 4
    low, high = everything[:, 1].min() - 9, everything[:, 1].max() + 4
    ax.set_xlim(left, right)
    ax.set_ylim(low, high)
    bare(ax)
    scale(ax, left + 1.0, low + 3.0)
    ax.legend(
        handles=[
            Patch(facecolor=roles["antigen"], edgecolor="none",
                  label=shared.ROLE_NAME["antigen"]),
            Patch(facecolor=roles["epitope"], edgecolor="none",
                  label=shared.ROLE_NAME["epitope"]),
            Line2D([], [], color=roles["antibody"], linewidth=1.6,
                   label=shared.ROLE_NAME["antibody"])],
        loc="upper left", frameon=False, fontsize=SMALLEST_PT,
        handlelength=1.4, handletextpad=0.5, borderaxespad=0.0,
        labelspacing=0.3)
    ax.text(1.0, 0.0,
            "the label and the features are read from the same atoms",
            transform=ax.transAxes, ha="right", va="bottom",
            fontsize=SMALLEST_PT, color=INK, style="italic")


def frames_part(ax, found, colour):
    """The three frames of the antigen, over the positions all hold."""
    from matplotlib.lines import Line2D
    turn, middle = found["turn"], found["middle"]
    drawn = {frame: (found["spines"][frame] - middle) @ turn.T
             for frame in FRAMES}
    for frame in FRAMES:
        traced(ax, drawn[frame], colour[frame], 1.0, halo=0.5)
    ends(ax, drawn["bound"], drawn["bound"].mean(axis=0), reach=3.0)
    everything = np.vstack(list(drawn.values()))
    marked = drawn["bound"][[found["positions"].index(n)
                             for n in found["epitope"]]]
    ax.plot(marked[:, 0], marked[:, 1], "o", color=INK, markersize=1.9,
            markeredgewidth=0.0, zorder=TOP)
    named = marked[np.argmin(marked[:, 0])]
    edge = everything[:, 0].min()
    ax.plot([named[0], edge - 2.0], [named[1], named[1]], color=INK,
            linewidth=0.5, zorder=TOP)
    ax.text(edge - 2.6, named[1], "epitope\npositions", ha="right",
            va="center", fontsize=SMALLEST_PT, color=INK, zorder=TOP,
            linespacing=1.1)
    left, right = edge - 15, everything[:, 0].max() + 3
    low, high = everything[:, 1].min() - 13, everything[:, 1].max() + 4
    ax.set_xlim(left, right)
    ax.set_ylim(low, high)
    bare(ax)
    scale(ax, left + 1.0, low + 3.0)
    ax.legend(
        handles=[Line2D([], [], color=colour[f], linewidth=1.4,
                        label=FRAME_NAME[f]) for f in FRAMES],
        loc="upper left", frameon=False, fontsize=SMALLEST_PT,
        handlelength=1.4, handletextpad=0.5, borderaxespad=0.0,
        labelspacing=0.3)
    ax.text(1.0, 0.0, fitted(found), transform=ax.transAxes, ha="right",
            va="bottom", fontsize=SMALLEST_PT, color=INK, linespacing=1.2)


def fitted(found):
    """What is written in the part about how the frames were laid.

    It is a property of how the part is drawn and not a result: how
    many atoms the frames were fitted on and what the fit left. The
    deviations are the ones this script takes from the coordinates it
    draws, to the hundredth.
    """
    first, last = found["span"]
    left = found["left"]
    return (f"residues {first} to {last}, superposed on "
            f"{found['shared']} Cα\n"
            f"r.m.s.d. to bound: antibody-free {left['free']:.2f} Å,\n"
            f"predicted {left['predicted']:.2f} Å")


def box(ax, x, y, width, height, text):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch(
        (x, y), width, height, boxstyle="round,pad=0.0,rounding_size=0.02",
        facecolor="white", edgecolor=INK, linewidth=0.7,
        transform=ax.transAxes, clip_on=False))
    ax.text(x + width / 2.0, y + height / 2.0, text, transform=ax.transAxes,
            ha="center", va="center", fontsize=BODY_PT, color=INK,
            linespacing=1.15)


def arrow(ax, start, end):
    ax.annotate("", xy=end, xytext=start, xycoords="axes fraction",
                textcoords="axes fraction",
                arrowprops={"arrowstyle": "-|>", "color": INK,
                            "linewidth": 0.7, "shrinkA": 0, "shrinkB": 0,
                            "mutation_scale": 7})


def quantity_part(ax):
    """What is measured: two scores, two areas, and their difference."""
    ax.set_axis_off()
    rows = ((0.68, "RSA", "RSA alone"),
            (0.34, "RSA + one\ndescriptor", "with the descriptor"))
    for y, given, which in rows:
        box(ax, 0.00, y, 0.22, 0.17, given)
        arrow(ax, (0.24, y + 0.085), (0.56, y + 0.085))
        ax.text(0.40, y + 0.105, "out of fold,\nleave-one-unit-out",
                transform=ax.transAxes, ha="center", va="bottom",
                fontsize=SMALLEST_PT, color=INK, linespacing=1.15)
        ax.text(0.585, y + 0.085, "AUC", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=BODY_PT, color=INK)
        ax.text(0.585, y + 0.07, which, transform=ax.transAxes,
                ha="left", va="top", fontsize=SMALLEST_PT, color=INK)
    ax.plot([0.815, 0.83, 0.83, 0.815],
            [0.765, 0.765, 0.425, 0.425], color=INK, linewidth=0.7,
            transform=ax.transAxes, clip_on=False)
    ax.text(0.85, 0.595, "difference:\nthe increment",
            transform=ax.transAxes, ha="left", va="center",
            fontsize=BODY_PT, color=INK, fontweight="bold",
            linespacing=1.2)
    ax.text(0.00, 0.20,
            "unit left out: the accession on the antigen path,\n"
            "the case in the benchmark",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=SMALLEST_PT, color=INK, linespacing=1.25)


#: What is said at each step of the fourth part: what the set is, and
#: where it is smaller than the one above it, why. The counts are not
#: in these lines: they are read from the committed reports. A step
#: whose last entry is true names how many it takes away, which is the
#: difference of the two counts either side of it.
STREAMS = (
    ("Antigen path, in accessions",
     (("scored", "scored on the complex", None, False),
      ("paired", "paired with a free frame",
       "antibody-free structure exists", False),
      ("three", "in all three frames",
       "scorable in every frame", False))),
    ("Benchmark, in cases",
     (("arm", "main arm, by design", None, False),
      ("kept", "deposited assemblies",
       "generated assemblies left out", True),
      ("varying", "for bfactor_z",
       "B value constant within a chain", True))),
)
LONGEST = 0.36
STEP, TALL = 0.125, 0.058


def grouped(value):
    return f"{value:,}"


def sets_part(ax, found):
    """Where each set gets smaller, and in a word why."""
    from matplotlib.patches import Rectangle
    ax.set_axis_off()
    held = found["counts"]
    for column, (title, steps) in enumerate(STREAMS):
        ceiling = 0.95 - column * 0.50
        ax.text(0.0, ceiling, title, transform=ax.transAxes, ha="left",
                va="bottom", fontsize=BODY_PT, color=INK,
                fontweight="bold")
        whole = held[steps[0][0]][0]
        before = None
        for row, (key, what, why, counted) in enumerate(steps):
            value = held[key][0]
            y = ceiling - 0.02 - row * STEP - TALL
            long = LONGEST * value / whole
            ax.add_patch(Rectangle((0.0, y), long, TALL, facecolor="0.82",
                                   edgecolor=INK, linewidth=0.6,
                                   transform=ax.transAxes, clip_on=False))
            ax.text(long + 0.015, y + TALL / 2.0, grouped(value),
                    transform=ax.transAxes, ha="left", va="center",
                    fontsize=BODY_PT, color=INK, fontweight="bold")
            if key == "scored":
                what = (f"{what}\n(bfactor_z: "
                        f"{grouped(held['subject'][0])})")
            ax.text(LONGEST + 0.19, y + TALL / 2.0, what,
                    transform=ax.transAxes, ha="left", va="center",
                    fontsize=SMALLEST_PT, color=INK, linespacing=1.15)
            if why is not None:
                if counted:
                    why = f"{why}, {grouped(before - value)}"
                ax.text(0.012, y + TALL + 0.012, why,
                        transform=ax.transAxes, ha="left", va="bottom",
                        fontsize=SMALLEST_PT, color=INK, style="italic")
            before = value


def gather():
    """Everything the drawing and its record need, read and checked."""
    said = case_record()
    atoms = {frame: atoms_of(chain_file(frame)) for frame in FRAMES}
    numbers = {frame: trace(atoms[frame])[0] for frame in FRAMES}
    common = sorted(set(numbers["bound"]) & set(numbers["free"])
                    & set(numbers["predicted"]))
    if len(common) != said["shared"]:
        raise SystemExit(f"the three files share {len(common)} positions "
                         f"where {said['source']} states {said['shared']}")
    keep = set(common)
    spines = {frame: trace(atoms[frame], keep)[1] for frame in FRAMES}
    left = {}
    for frame in FRAMES[1:]:
        left[frame] = deviation(spines[frame], spines["bound"])
        if f"{left[frame]:.3f}" != said["left"][frame]:
            raise SystemExit(
                f"the {frame} frame stands {left[frame]:.3f} A from the "
                f"complex where {said['source']} states "
                f"{said['left'][frame]} A")
    own, others = partners(said["entry"], said["chain"])
    full = trace(atoms["bound"])[1]
    if len(own) != len(full) or deviation(own, full) > 0.0015:
        raise SystemExit(f"chain {said['chain']} of {said['entry']} is "
                         f"not where the bound file has it")
    epitope = labelled()
    bound_atoms = atoms["bound"]
    everything = np.array([xyz for *_, xyz in bound_atoms], dtype=float)
    marked = np.array([xyz for number, *_, xyz in bound_atoms
                       if number in set(epitope)], dtype=float)
    antibody = np.vstack(list(others.values()))
    turn = view_of(everything, antibody, marked)
    outside = {frame: sorted(set(numbers[frame]) - keep)
               for frame in FRAMES}
    displaced, displaced_at = interface_displacement()
    return {"said": said, "spines": spines, "left": left,
            "partners": others, "epitope": epitope,
            "bound_atoms": bound_atoms, "turn": turn,
            "middle": everything.mean(axis=0),
            "span": (common[0], common[-1]), "shared": len(common),
            "positions": common,
            "outside": outside, "counts": counts(),
            "displaced": displaced, "displaced_at": displaced_at,
            "residues": {name: len(s) for name, s in others.items()}}


LIMITS = (
    "Nothing in this drawing is a result. The first two parts are "
    "coordinates, the third is a schematic, and the fourth is counts the "
    "committed reports already carry.",
    "One complex is drawn. It was chosen because it reads, and it stands "
    "for no other: the antigens of this work differ in size, in how many "
    "antibodies have been solved against them, and in how far the "
    "labelled residues are spread.",
    "The three frames of one antigen are drawn, and how alike they look "
    "here says nothing of how alike the frames of another are. The "
    "deviations above belong to this antigen.",
    "The antigen is drawn as discs of van der Waals radius, nearer over "
    "further, shaded by depth. It is not a computed molecular surface, "
    "and no accessibility can be read from it.",
    "The fourth part draws each stream against its own first count, so "
    "a length in one stream cannot be compared with a length in the "
    "other.",
)


def record(found, palette):
    """The record beside the drawing: what was drawn, and what was chosen."""
    out = []
    said = found["said"]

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

    add("The four-part drawing of the design")
    add("=" * 74)
    add()
    para("This file records what was drawn, from where, and the choices "
         "that are not forced. The drawing shows how the work is set up "
         "and carries no result: where a label comes from, what the "
         "three frames of an antigen are, what is measured, and where "
         "the sets get smaller.")

    add("(a) The complex the label is read from")
    add("-" * 74)
    add()
    chains = ", ".join(f"chain {name} ({count} residues placed)"
                       for name, count in found["residues"].items())
    add(f"  entry                      {said['entry']}")
    add(f"  antigen                    chain {said['chain']}, "
        f"{ACCESSION}, {len(found['bound_atoms'])} atoms drawn")
    add(f"  antibody                   {chains}")
    add(f"  labelled residues drawn    {len(found['epitope'])}, the "
        f"footprint of this entry alone")
    add("  read from                  column curated of")
    add(f"                             {rel(CASE_VALUES)}")
    add()
    para("Why this complex. The only condition was that it reads: the "
         "labelled residues are seen as one patch, neither partner hides "
         "the other, and the whole fits its part of the page. This entry "
         "meets it for reasons of shape. The antibody is a single "
         "domain, so one line stands beside the antigen and not two "
         "chains folded over each other; the antigen is one small "
         "domain, so its atoms can be drawn one by one at this size; "
         "and it is the antigen whose three frames the second part "
         "draws, so a reader sees one molecule in both parts and in one "
         "orientation.")
    para("No increment, rank or other outcome was read in choosing it, "
         "and none is read by this script. Whether another entry would "
         "have looked more or less favourable to the work was not asked.")
    para("The view is set by rule and not by eye. The line from the "
         "antibody to the antigen lies across the page, so neither "
         "stands in front of the other. About that line the complex is "
         "turned until its widest remaining extent runs up the page, "
         "and of the two ways round that leaves, the one that turns the "
         "labelled residues toward the reader is taken. The same "
         "rotation is used in the second part. It is a rotation and not "
         "a reflection.")
    para("The labelled residues are those of the antigen in contact "
         "with the antibody or buried by it, which is the label used "
         "throughout this work. The ones drawn are the footprint of "
         "this entry alone; the analysis runs on the union over every "
         "entry of an antigen. That is the point of the part: the label "
         "exists only because the complex was solved, so the label and "
         "any feature read from this file are read from the same atoms.")
    para("The antigen is drawn as its atoms and the antibody as a line "
         "through its alpha carbons. The key names the three parts and "
         "not how each is drawn, which is for the text beside the "
         "drawing to say.")
    para("N and C mark the first and the last residue each chain "
         "places. On the antigen a letter laid on the atoms could not "
         "be read, so each is moved straight out from the middle of the "
         "chain until no atom lies under it, and a line joins it to the "
         "alpha carbon of the residue it names.")

    add("(b) Three frames of one antigen")
    add("-" * 74)
    add()
    first, last = found["span"]
    add(f"  bound       {said['entry']} chain {said['chain']}, as "
        f"deposited")
    add(f"  free        {said['free_entry']} chain "
        f"{said['free_chain']}, superposed on the bound frame")
    add(f"  predicted   {said['model']} version "
        f"{said['model_version']}, superposed on the bound frame")
    add()
    add(f"  positions drawn, each frame        {found['shared']}, "
        f"residues {first} to {last}")
    for frame in FRAMES:
        skipped = found["outside"][frame]
        note = ("none" if not skipped else
                f"{len(skipped)}, residues {skipped[0]} to {skipped[-1]}")
        add(f"  left out of the {frame + ' frame':<17}  {note}")
    add()
    para(f"Only the positions all three frames hold are drawn. The "
         f"predicted model places the residues before position {first} "
         f"as well; they are the signal peptide of the precursor, which "
         f"the mature protein of the experimental entries does not "
         f"have. Drawn, they would show as a difference between the "
         f"frames that is a difference of what was modelled and not of "
         f"where the shared residues are.")
    add("  The superposition")
    add()
    add(f"    fitted on                          the alpha carbons of "
        f"the {found['shared']}")
    add("                                       positions all three "
        "frames hold")
    add(f"    deviation left, free on bound      "
        f"{said['left']['free']} A")
    add(f"    deviation left, predicted on bound "
        f"{said['left']['predicted']} A")
    add("    as recorded in")
    add(f"      {said['source']}")
    add()
    para("The superposition is the one the display files were written "
         "in; this script moves nothing. It takes the two deviations "
         "again from the coordinates it draws and stops if they differ "
         "from the recorded ones at the precision recorded.")
    para(f"These are deviations of a whole-chain superposition. They "
         f"are not the interface displacement of this antigen, which is "
         f"{found['displaced']} A ({found['displaced_at']}) and is a "
         f"different quantity: it is taken between the bound and the "
         f"free frame on the alpha carbons of the residues near the "
         f"binding partner alone, after a fit on those atoms. The two "
         f"kinds of figure answer different questions and neither "
         f"stands in for the other.")
    para(f"The part itself states how the frames were laid: the "
         f"count of atoms fitted and the two deviations to the "
         f"hundredth, {found['left']['free']:.2f} A and "
         f"{found['left']['predicted']:.2f} A. They describe how the "
         f"part is drawn and are not a result. The interface "
         f"displacement is a result, and it is written nowhere in the "
         f"drawing.")
    para(f"The {len(found['epitope'])} labelled positions of the first "
         f"part are marked on the bound line, a dot at each alpha "
         f"carbon, and named once. Dots were kept in preference to a "
         f"bracket outside the lines: at this size they leave the three "
         f"lines readable beneath them, and a bracket would have to "
         f"span stretches of chain that are not labelled. The dots and "
         f"their name are in the ink of the lettering and not in the "
         f"colour the first part gives the labelled residues, so the "
         f"part holds the three colours of the frames and no fourth.")
    para("The lines are coloured by frame and by nothing else. The "
         "temperature-factor column of the three files is not drawn. It "
         "is not one quantity across the frames, and saying so is a "
         "finding of the work, not part of its design.")

    add("(c) The quantity")
    add("-" * 74)
    add()
    para("A schematic with no data in it. Accessibility alone gives a "
         "score and the score an area under the curve; accessibility "
         "with one descriptor added gives a second; the increment is "
         "the second less the first. Each score is out of fold: the "
         "combination that scores a unit is fitted on every other unit. "
         "The unit left out is the accession on the antigen path and "
         "the case in the benchmark.")

    add("(d) Where the sets get smaller")
    add("-" * 74)
    add()
    held = found["counts"]
    names = {"scored": "antigens scored on the complex",
             "subject": "of those, with a value of bfactor_z",
             "paired": "with an antibody-free structure",
             "three": "scorable in all three frames",
             "arm": "benchmark cases, main arm by design",
             "kept": "less the generated assemblies",
             "varying": "less chains with one B value"}
    add("  set                                   count  read from")
    for key, *_ in SETS:
        value, where = held[key]
        add(f"  {names[key]:<36} {value:>6}  "
            f"{where.split('/', 1)[1]}")
    add()
    add("  Each file is named from `analysis/`.")
    add()
    para("Each count is read from the line named and compared with the "
         "number the drawing was specified with; the run stops if they "
         "differ. The counts taken away at each step are the "
         "differences of the counts above and are not read separately.")
    para("Two of the counts belong to one descriptor and not to the "
         "set. On the antigen path, bfactor_z has a value on one antigen "
         "fewer than the other descriptors. In the benchmark, the last "
         "step removes the cases in which a chain's B column holds one "
         "value throughout, which yields no within-chain z score; the "
         "other descriptors are measured on the count before it. The "
         "drawing says so beside both.")
    para("Each stream is drawn against its own first count. The bars of "
         "the benchmark are close in length because the counts are.")

    out.extend(shared.section(palette))
    out.extend(shared.roles())
    out.extend(shared.sizes(HEIGHT_MM))

    add("Limits")
    add("-" * 74)
    add()
    for text in LIMITS + (shared.lettering(),):
        bullet(text)
    return out


def headline():
    """The three readings of the subject, and the band the controls hold.

    The values are read from `fig2a.tsv`, the table Fig. 2a is drawn from,
    which carries the report and the line each of its own values was copied
    from. Nothing is measured here.
    """
    here = Path(__file__).resolve().parent
    lines = [l for l in (here / "fig2a.tsv").read_text(encoding="utf-8")
             .splitlines() if l.strip() and not l.startswith("#")]
    head = lines[0].split("\t")
    rows = [dict(zip(head, l.split("\t"))) for l in lines[1:]]
    subject, controls, counts = {}, [], set()
    for row in rows:
        value = (float(row["increment"]), float(row["ci_low"]),
                 float(row["ci_high"]))
        if row["feature"] == "bfactor_z":
            subject[row["frame"]] = value
            counts.add(int(row["n_antigens"]))
        else:
            controls.append(value[0])
    if sorted(subject) != ["bound", "free", "predicted"]:
        raise SystemExit(f"fig2a.tsv holds frames {sorted(subject)}")
    if len(counts) != 1:
        raise SystemExit(f"the subject is read on {counts} antigens")
    return subject, (min(controls), max(controls)), counts.pop()


def result_part(ax, colour):
    """What the comparison returns: one descriptor, three frames."""
    subject, band, antigens = headline()
    ax.set_aspect("auto")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_linewidth(0.6)
        ax.spines[side].set_color(INK)
    ax.tick_params(direction="out", length=2.0, width=0.6, color=INK,
                   labelsize=SMALLEST_PT, labelcolor=INK,
                   left=False, labelleft=True, bottom=True, labelbottom=True)

    order = ("bound", "free", "predicted")
    place = {"bound": 2, "free": 1, "predicted": 0}
    ax.axvspan(band[0], band[1], facecolor=BAND, edgecolor=BAND_EDGE,
               linewidth=0.4, zorder=1)
    ax.axvline(0.0, color=INK, linewidth=0.5, alpha=0.5, zorder=2)
    for frame in order:
        value, low, high = subject[frame]
        y = place[frame]
        ax.plot([low, high], [y, y], color=colour[frame], linewidth=1.3,
                solid_capstyle="butt", zorder=4)
        ax.plot([value], [y], FRAME_MARKER[frame], markersize=4.0,
                markerfacecolor=colour[frame], markeredgecolor=colour[frame],
                zorder=5)
        ax.text(max(high, band[1]) + 0.005, y, f"{value:+.4f}", va="center",
                ha="left", fontsize=BODY_PT, color=INK, zorder=5)
    ax.annotate(f"the ten control descriptors,\nevery frame "
                f"({band[0]:+.4f} to {band[1]:+.4f})",
                xy=(band[1], 2.52), xytext=(0.030, 2.70),
                textcoords="data", ha="left", va="center",
                fontsize=SMALLEST_PT, color=NOTE_INK, linespacing=1.25,
                arrowprops=dict(arrowstyle="-", linewidth=0.5,
                                color=BAND_EDGE, shrinkA=1.0, shrinkB=1.0),
                zorder=3)
    ax.set_yticks([place[f] for f in order])
    ax.set_yticklabels([FRAME_NAME[f] for f in order],
                       fontsize=BODY_PT)
    ax.set_ylim(-0.55, 3.10)
    ax.set_xlim(-0.020, 0.150)
    ax.set_xticks([0.00, 0.03, 0.06, 0.09, 0.12, 0.15])
    ax.set_xlabel("normalized B factor: incremental AUC over relative solvent "
                  f"accessibility ({antigens} antigens read in all three "
                  "frames)", fontsize=BODY_PT, color=INK)


def draw(found, palette=None):
    """The whole drawing."""
    colour = shared.colours(palette)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(shared.style())
    fig = plt.figure(figsize=shared.page(HEIGHT_MM))
    top = fig.add_gridspec(1, 2, left=0.035, right=0.985, bottom=0.325,
                           top=0.980, wspace=0.10, width_ratios=(1.35, 1.0))
    low = fig.add_gridspec(1, 1, left=0.135, right=0.905, bottom=0.095,
                           top=0.272)
    parts = [fig.add_subplot(top[0, 0]), fig.add_subplot(top[0, 1]),
             fig.add_subplot(low[0, 0])]
    complex_part(parts[0], found, shared.ROLE_COLOUR)
    frames_part(parts[1], found, colour)
    result_part(parts[2], colour)
    for ax, mark in zip(parts, "abc"):
        shared.letter(ax, mark, x=0.0)
    return fig


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the drawing and its record go")
    ask.add_argument("--palette", choices=sorted(shared.PALETTES),
                     default=shared.DEFAULT_PALETTE,
                     help="the palette the frames are drawn in")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    found = gather()
    fig = draw(found, args.palette)
    image, vector, text_name = outputs(args.palette)
    written = [shared.save(fig, args.out / stem, writer.file_metadata)
               for stem in (image, vector)]
    path = args.out / text_name
    path.write_text("\n".join(record(found, args.palette)) + "\n",
                    encoding="utf-8")
    written.append(path)
    if not args.quiet:
        said = found["said"]
        print(f"the complex: {said['entry']}, {len(found['epitope'])} "
              f"labelled residues")
        print(f"the frames: {found['shared']} positions each, "
              f"{said['left']['free']} A and "
              f"{said['left']['predicted']} A left")
        print(f"drawn in the palette named {args.palette}")
        for one in written:
            print(f"written to {one}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
