# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The six supplementary drawings.

Nothing is measured here. Every value drawn is read from one of the
tables `supp_tables.py` writes, and each of those carries the committed
report and the words it was copied from, so a reader who doubts a mark
can walk from the drawing to the report in two steps.

The colours, the marker shapes, the width and the type sizes are the
ones `palette.py` holds, which every drawing of this work reads, so a
frame is the same colour and the same shape in the supplement as it is
in the main figures.

Each figure answers one question a reader of the main text is likely to
put, and each is cited from the place that raises it.
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from analysis.display import palette as shared
from analysis.display.palette import BODY_PT, LETTER_PT, MM, SMALLEST_PT
from analysis.display.palette import TICK_PT, WIDTH_MM
from episieve import report as writer

HERE = pathlib.Path(__file__).resolve().parent
INK = "#000000"
RULE = 0.6


def table(stem):
    """One of the tables, as a list of dictionaries."""
    path = HERE / f"{stem}.tsv"
    if not path.exists():
        raise SystemExit(f"{path.name} is missing; run supp_tables.py first")
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


def start(height_mm, **kw):
    fig = plt.figure(figsize=(WIDTH_MM / MM, height_mm / MM))
    return fig


def letter(ax, mark, dx=-0.16, dy=1.04):
    ax.text(dx, dy, mark, transform=ax.transAxes, fontsize=LETTER_PT,
            fontweight="bold", va="bottom", ha="left", color=INK)


def frame(ax):
    """The frame every panel of this work carries: left and bottom only."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(RULE)
        ax.spines[side].set_color(INK)
    ax.tick_params(direction="out", length=2.0, width=RULE, color=INK,
                   labelsize=TICK_PT, labelcolor=INK)
    ax.set_axisbelow(True)


def save(fig, stem):
    """Write a drawing with its author in it and no clock.

    The main drawings are written through `palette.save`, which takes the
    author from the package and tells the portable document format not to
    record the moment of writing. A supplementary drawing is written the
    same way, so that the two carry the same thing. The raster writer
    would name its own version, which belongs in a file no more than the
    clock does.
    """
    for suffix in (".pdf", ".png"):
        path = HERE / f"{stem}{suffix}"
        extra = dict(writer.file_metadata(path))
        extra["CreationDate" if suffix == ".pdf" else "Software"] = None
        fig.savefig(path, dpi=400, metadata=extra,
                    bbox_inches="tight", pad_inches=0.01)
    plt.close(fig)
    print(f"  {stem}.pdf and {stem}.png")


# ---------------------------------------------------------------- figs1

def figure_one(colour):
    """What method solved each side, and the reading restricted to one."""
    pairs = table("figs1c")
    sets = table("figs1b")
    fig = start(78.0)
    grid = fig.add_gridspec(1, 2, left=0.30, right=0.97, bottom=0.17,
                            top=0.90, wspace=0.95, width_ratios=(1.0, 1.0))

    ax = fig.add_subplot(grid[0, 0])
    frame(ax)
    names = [f"{r['bound method']}\nwith {r['free method']}" for r in pairs]
    counts = [int(r["antigens"]) for r in pairs]
    place = np.arange(len(counts))[::-1]
    ax.barh(place, counts, height=0.62, color="#D9D9D9",
            edgecolor=INK, linewidth=RULE)
    for p, n in zip(place, counts):
        ax.text(n + 6, p, f"{n:,}", va="center", ha="left",
                fontsize=SMALLEST_PT, color=INK)
    ax.set_yticks(place)
    ax.set_yticklabels([n.replace("X-ray diffraction", "X-ray")
                        .replace("Electron Microscopy", "cryo-EM")
                        .replace("Solution NMR", "NMR") for n in names],
                       fontsize=SMALLEST_PT)
    ax.set_xlim(0, max(counts) * 1.22)
    ax.set_xlabel("antigens", fontsize=BODY_PT, color=INK)
    ax.set_title("how each pair was solved", fontsize=BODY_PT, color=INK,
                 loc="left", pad=4.0)
    letter(ax, "a", dx=-0.62)

    ax = fig.add_subplot(grid[0, 1])
    frame(ax)
    rows = list(sets)
    place = np.arange(len(rows))[::-1]
    for p, row in zip(place, rows):
        ax.plot([float(row["free"]), float(row["bound"])], [p, p],
                color=INK, linewidth=RULE, zorder=2)
        ax.plot([float(row["bound"])], [p], shared.FRAME_MARKER["bound"],
                markersize=3.2, markerfacecolor=colour["bound"],
                markeredgecolor=colour["bound"], zorder=3)
        ax.plot([float(row["free"])], [p], shared.FRAME_MARKER["free"],
                markersize=3.0, markerfacecolor=colour["free"],
                markeredgecolor=colour["free"], zorder=3)
    ax.axvline(0.0, color=INK, linewidth=0.4, alpha=0.4, zorder=1)
    ax.set_yticks(place)
    ax.set_yticklabels([f"{r['set']}\nn = {r['antigens']}" for r in rows],
                       fontsize=SMALLEST_PT)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlim(-0.012, 0.165)
    ax.set_xlabel("incremental AUC over RSA", fontsize=BODY_PT, color=INK)
    ax.set_title("the normalized B factor, by restriction", fontsize=BODY_PT,
                 color=INK, loc="left", pad=4.0)
    ax.plot([], [], shared.FRAME_MARKER["bound"], color=colour["bound"],
            markersize=3.2, label="bound")
    ax.plot([], [], shared.FRAME_MARKER["free"], color=colour["free"],
            markersize=3.0, label="antibody-free")
    ax.legend(frameon=False, fontsize=SMALLEST_PT, loc="lower right",
              handletextpad=0.5, borderaxespad=0.2)
    letter(ax, "b", dx=-0.42)
    save(fig, "figs1")


# ---------------------------------------------------------------- figs2

def figure_two(colour):
    """The column the descriptor reads, over the residues all three share."""
    rows = table("figs2")
    fig = start(66.0)
    grid = fig.add_gridspec(1, 2, left=0.14, right=0.97, bottom=0.26,
                            top=0.88, wspace=0.52)
    held = {"bound": colour["bound"], "free": colour["free"],
            "predicted": colour["predicted"]}
    name = {"bound": "bound", "free": "antibody-free", "predicted": "predicted"}

    ax = fig.add_subplot(grid[0, 0])
    frame(ax)
    place = np.arange(len(rows))[::-1]
    for p, row in zip(place, rows):
        lo = max(float(row["minimum"]), 0.5)
        ax.plot([lo, float(row["maximum"])], [p, p],
                color=held[row["frame"]], linewidth=1.6,
                solid_capstyle="butt", zorder=2)
        ax.plot([float(row["median"])], [p], shared.FRAME_MARKER[row["frame"]],
                markersize=3.4, markerfacecolor="white",
                markeredgecolor=held[row["frame"]], markeredgewidth=0.8,
                zorder=3)
        if float(row["minimum"]) == 0.0:
            ax.plot([lo], [p], "|", markersize=4.0,
                    markeredgecolor=held[row["frame"]], markeredgewidth=0.8,
                    zorder=3)
    ax.axvline(100.0, color=INK, linewidth=0.5, linestyle=(0, (2, 2)),
               zorder=1)
    ax.text(100.0, len(rows) - 0.42, " 100", fontsize=SMALLEST_PT, color=INK,
            ha="left", va="top")
    ax.set_xscale("log")
    ax.set_yticks(place)
    ax.set_yticklabels([name[r["frame"]] for r in rows], fontsize=SMALLEST_PT)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlabel("value in the column that follows the occupancy",
                  fontsize=BODY_PT, color=INK)
    ax.set_title("the span of the column", fontsize=BODY_PT, color=INK,
                 loc="left", pad=4.0)
    ax.text(0.0, -0.26, "a stroke at the axis floor stands for 0, which a "
            "logarithmic axis cannot hold", transform=ax.transAxes,
            ha="left", va="top", fontsize=SMALLEST_PT, color=INK)
    letter(ax, "a", dx=-0.34)

    ax = fig.add_subplot(grid[0, 1])
    frame(ax)
    counts = [int(r["above 100"]) for r in rows]
    total = int(rows[0]["residues"])
    ax.barh(place, counts, height=0.58, color="#D9D9D9", edgecolor=INK,
            linewidth=RULE)
    for p, n in zip(place, counts):
        shown = f"{n:,}" if n else "0"
        ax.text(max(n, 0) + total * 0.012, p, shown, va="center", ha="left",
                fontsize=SMALLEST_PT, color=INK)
        if not n:
            ax.plot([0], [p], "|", markersize=5.0, markeredgecolor=INK,
                    markeredgewidth=0.9, zorder=3)
    ax.set_yticks(place)
    ax.set_yticklabels([name[r["frame"]] for r in rows], fontsize=SMALLEST_PT)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlim(0, max(counts) * 1.45)
    ax.set_xticks([0, 5000, 10000, 15000])
    ax.set_xticklabels(["0", "5k", "10k", "15k"])
    ax.set_xlabel(f"residues above 100, of {total:,}", fontsize=BODY_PT,
                  color=INK)
    ax.set_title("how far the column runs", fontsize=BODY_PT, color=INK,
                 loc="left", pad=4.0)
    letter(ax, "b", dx=-0.12)
    save(fig, "figs2")


# ---------------------------------------------------------------- figs3

def figure_three(colour):
    """The models themselves, and what each floor leaves."""
    bands = table("figs3a")
    steps = table("figs3b")
    fig = start(60.0)
    grid = fig.add_gridspec(1, 2, left=0.08, right=0.97, bottom=0.30,
                            top=0.82, wspace=0.76, width_ratios=(1.0, 1.0))

    ax = fig.add_subplot(grid[0, 0])
    frame(ax)
    shade = {"very high": "#4D4D4D", "confident": "#9A9A9A",
             "low": "#CFCFCF", "very low": "#EDEDED"}
    left = 0.0
    for row in bands:
        share = float(row["share"])
        ax.barh([0], [share], left=left, height=0.5, color=shade[row["band"]],
                edgecolor=INK, linewidth=RULE, zorder=2)
        if share > 0.06:
            ax.text(left + share / 2, 0, f"{share * 100:.0f}%", ha="center",
                    va="center", fontsize=SMALLEST_PT,
                    color="white" if row["band"] == "very high" else INK,
                    zorder=3)
        left += share
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, 0.6)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "25", "50", "75", "100%"])
    ax.set_xlabel("residues of the 303 models", fontsize=BODY_PT, color=INK)
    ax.set_title("the confidence the database reports", fontsize=BODY_PT,
                 color=INK, loc="left", pad=4.0)
    for k, row in enumerate(bands):
        ax.plot([], [], "s", markersize=3.4, markerfacecolor=shade[row["band"]],
                markeredgecolor=INK, markeredgewidth=RULE, label=row["band"])
    ax.legend(frameon=False, fontsize=SMALLEST_PT, ncol=4, loc="upper center",
              bbox_to_anchor=(0.5, -0.42), handletextpad=0.4,
              columnspacing=0.9)
    letter(ax, "a", dx=-0.10)

    ax = fig.add_subplot(grid[0, 1])
    frame(ax)
    counts = [int(r["antigens"]) for r in steps]
    place = np.arange(len(counts))[::-1]
    ax.barh(place, counts, height=0.58, color="#D9D9D9", edgecolor=INK,
            linewidth=RULE)
    for p, n in zip(place, counts):
        ax.text(n + max(counts) * 0.02, p, f"{n:,}", va="center", ha="left",
                fontsize=SMALLEST_PT, color=INK)
    ax.set_yticks(place)
    ax.set_yticklabels([r["step"].replace("above the confidence floor",
                                          "over the confidence floor")
                        for r in steps], fontsize=SMALLEST_PT)
    ax.set_ylim(-0.7, len(counts) - 0.3)
    ax.set_xlim(0, max(counts) * 1.22)
    ax.set_xlabel("antigens", fontsize=BODY_PT, color=INK)
    ax.set_title("what each floor leaves", fontsize=BODY_PT, color=INK,
                 loc="left", pad=4.0)
    letter(ax, "b", dx=-0.44)
    save(fig, "figs3")


# ---------------------------------------------------------------- figs4

def figure_four(colour):
    """How the first predictor's loss is spread, and what it costs at a mark."""
    spread = table("figs4a")
    marks = table("figs4b")
    over = table("figs4c")
    fig = start(66.0)
    grid = fig.add_gridspec(1, 2, left=0.11, right=0.97, bottom=0.36,
                            top=0.86, wspace=0.42, width_ratios=(1.3, 1.0))

    ax = fig.add_subplot(grid[0, 0])
    frame(ax)
    value = {r["quantile"]: float(r["drop"]) for r in spread}
    ax.plot([value["5%"], value["95%"]], [0, 0], color=INK, linewidth=RULE,
            solid_capstyle="butt", zorder=2)
    ax.plot([value["25%"], value["75%"]], [0, 0], color=INK, linewidth=4.0,
            solid_capstyle="butt", zorder=3)
    ax.plot([value["median"]], [0], "|", markersize=11.0, markeredgecolor="white",
            markeredgewidth=1.6, zorder=4)
    #: The quarters sit close together, so their labels are staggered on
    #: two rows rather than set at one height, where they would collide.
    high = {"5%": 0.62, "25%": 0.26, "median": 0.62, "75%": 0.26, "95%": 0.62}
    for name in ("5%", "25%", "median", "75%", "95%"):
        ax.text(value[name], high[name], f"{name}\n{value[name]:+.4f}",
                ha="center", va="bottom", fontsize=SMALLEST_PT, color=INK,
                linespacing=1.25)
        ax.plot([value[name], value[name]], [0.08, high[name] - 0.02],
                color=INK, linewidth=0.4, alpha=0.45, zorder=1)
    ax.axvline(0.0, color=INK, linewidth=0.4, alpha=0.4, zorder=1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.30, 1.45)
    ax.set_xlim(-0.21, 0.34)
    ax.set_xlabel("drop in AUC within an antigen, bound less antibody-free",
                  fontsize=BODY_PT, color=INK)
    note = " and ".join(f"{r['antigens']} lose more than {r['threshold'][5:]}"
                        for r in over)
    ax.set_title("the drop over 389 antigens", fontsize=BODY_PT, color=INK,
                 loc="left", pad=4.0)
    ax.text(0.0, -0.33, f"Of the 389, {note}.", transform=ax.transAxes,
            ha="left", va="top", fontsize=SMALLEST_PT, color=INK)
    letter(ax, "a", dx=-0.13)

    ax = fig.add_subplot(grid[0, 1])
    frame(ax)
    wide = 0.34
    spots = np.arange(len(marks))
    for k, row in enumerate(marks):
        for shift, key, col in ((-wide / 2, "bound", colour["bound"]),
                                (+wide / 2, "free", colour["free"])):
            n = int(row[key])
            ax.bar([spots[k] + shift], [n], width=wide, color=col,
                   edgecolor=INK, linewidth=RULE, zorder=2)
            ax.text(spots[k] + shift, n + 4, f"{n}", ha="center", va="bottom",
                    fontsize=SMALLEST_PT, color=INK)
        ax.text(spots[k], -0.17,
                f"{row['fall below']} of {row['bound']} fall below\n"
                f"{row['rise above']} rise above",
                transform=ax.get_xaxis_transform(), ha="center", va="top",
                linespacing=1.35, fontsize=SMALLEST_PT, color=INK)
    ax.set_xticks(spots)
    ax.set_xticklabels([f"{float(r['mark']):.2f}" for r in marks],
                       fontsize=SMALLEST_PT)
    ax.set_xlabel("the mark an antigen is counted against", fontsize=BODY_PT,
                  color=INK, labelpad=34.0)
    ax.set_ylim(0, max(int(r["bound"]) for r in marks) * 1.34)
    ax.set_xlim(-0.6, len(marks) - 0.4)
    ax.set_ylabel("antigens", fontsize=BODY_PT, color=INK)
    ax.set_title("antigens that clear a round mark", fontsize=BODY_PT,
                 color=INK, loc="left", pad=4.0)
    keys = [matplotlib.patches.Patch(facecolor=colour["bound"],
                                     edgecolor=INK, linewidth=RULE,
                                     label="bound"),
            matplotlib.patches.Patch(facecolor=colour["free"],
                                     edgecolor=INK, linewidth=RULE,
                                     label="antibody-free")]
    ax.legend(handles=keys, frameon=False, fontsize=SMALLEST_PT,
              loc="upper right", handlelength=1.0, handletextpad=0.5,
              borderaxespad=0.2)
    letter(ax, "b", dx=-0.22)
    save(fig, "figs4")


# ---------------------------------------------------------------- figs5

def figure_five(colour):
    """The gap read against which side of a pair is the better resolved."""
    rows = table("figs5")
    fig = start(72.0)
    grid = fig.add_gridspec(1, 2, left=0.33, right=0.97, bottom=0.19,
                            top=0.88, wspace=0.12)
    arms = ("every pair", "both by X-ray")
    titles = {"every pair": "every pair with both resolutions",
              "both by X-ray": "both sides solved by X-ray"}
    short = {"bound better by more than 0.5 A": "bound better, over 0.5 \u00c5",
             "bound better by up to 0.5 A": "bound better, up to 0.5 \u00c5",
             "equal": "equal",
             "free better by up to 0.5 A": "antibody-free better, up to 0.5 \u00c5",
             "free better by more than 0.5 A":
                 "antibody-free better, over 0.5 \u00c5"}
    span = [min(float(r["low"]) for r in rows) - 0.02,
            max(float(r["high"]) for r in rows) + 0.06]

    for k, arm in enumerate(arms):
        ax = fig.add_subplot(grid[0, k])
        frame(ax)
        pick = [r for r in rows if r["arm"] == arm]
        place = np.arange(len(pick))[::-1]
        for p, row in zip(place, pick):
            ax.plot([float(row["low"]), float(row["high"])], [p, p],
                    color=INK, linewidth=1.0, solid_capstyle="butt", zorder=3)
            ax.plot([float(row["gap"])], [p], "o", markersize=3.2,
                    markerfacecolor=INK, markeredgecolor=INK, zorder=4)
            ax.text(float(row["high"]) + 0.012, p, f"n = {row['units']}",
                    va="center", ha="left", fontsize=SMALLEST_PT, color=INK)
        ax.axvline(0.0, color=INK, linewidth=0.4, alpha=0.4, zorder=1)
        ax.set_yticks(place)
        ax.set_yticklabels([short[r["group"]] for r in pick]
                           if k == 0 else [], fontsize=SMALLEST_PT)
        ax.set_ylim(-0.7, len(pick) - 0.3)
        ax.set_xlim(*span)
        ax.set_xlabel("gap in AUC, antibody-free less bound",
                      fontsize=BODY_PT, color=INK)
        ax.set_title(titles[arm], fontsize=BODY_PT, color=INK, loc="left",
                     pad=4.0)
        letter(ax, "ab"[k], dx=-0.70 if k == 0 else -0.06)
    save(fig, "figs5")


# ---------------------------------------------------------------- figs6

def figure_six(colour):
    """Each descriptor read under the two definitions of the label."""
    rows = table("figs6")
    order = [r["feature"] for r in rows if r["labels"] == "completed"]
    held = {(r["labels"], r["feature"]): r for r in rows}
    nice = dict(zip(
        ("rsa", "cx", "hse_discotope2", "hse_up", "hse_down", "ellipsoid_pi",
         "bfactor_z", "bfactor", "emini", "parker", "flexibility",
         "kolaskar_tongaonkar", "chou_fasman_turn"),
        ("RSA", "CX", "HSE combination\n(DiscoTope-2.0)", "HSE up", "HSE down",
         "PI (ellipsoid)", "B-factor z", "B factor", "Emini", "Parker",
         "Flexibility\n(Vihinen)", "Kolaskar-Tongaonkar",
         "Chou-Fasman turn")))

    fig = start(96.0)
    ax = fig.add_subplot(111)
    fig.subplots_adjust(left=0.27, right=0.97, bottom=0.17, top=0.93)
    frame(ax)
    place = np.arange(len(order))[::-1]
    for p, feature in zip(place, order):
        a = held[("curated", feature)]
        b = held[("completed", feature)]
        ax.plot([float(a["difference"]), float(b["difference"])], [p, p],
                color=INK, linewidth=RULE, alpha=0.6, zorder=2)
        ax.plot([float(a["difference"])], [p], "o", markersize=3.0,
                markerfacecolor="none", markeredgecolor=INK,
                markeredgewidth=0.7, zorder=3)
        ax.plot([float(b["difference"])], [p], "o", markersize=3.0,
                markerfacecolor=INK, markeredgecolor=INK, zorder=3)
    ax.axvline(0.0, color=INK, linewidth=0.5, zorder=1)
    ax.set_yticks(place)
    ax.set_yticklabels([nice[f] for f in order], fontsize=SMALLEST_PT)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel("AUC on bound coordinates less AUC on antibody-free "
                  "coordinates", fontsize=BODY_PT, color=INK)
    ax.set_title("the definition of the label changes the size, not the "
                 "ranking", fontsize=BODY_PT, color=INK, loc="left", pad=5.0)
    ax.plot([], [], "o", markersize=3.0, markerfacecolor="none",
            markeredgecolor=INK, markeredgewidth=0.7,
            label="the footprint of one entry")
    ax.plot([], [], "o", markersize=3.0, markerfacecolor=INK,
            markeredgecolor=INK, label="the union over every entry")
    ax.legend(frameon=False, fontsize=SMALLEST_PT, loc="upper center",
              bbox_to_anchor=(0.5, -0.125), ncol=2, handletextpad=0.5,
              columnspacing=2.0)
    save(fig, "figs6")


# ---------------------------------------------------------------- figs8

def figure_eight(colour):
    """The gap read within one refinement protocol."""
    rows = table("figs8")
    fig = start(84.0)
    grid = fig.add_gridspec(1, 1, left=0.37, right=0.90, bottom=0.14,
                            top=0.95)
    ax = fig.add_subplot(grid[0, 0])
    frame(ax)

    #: The strata in reading order, each under the heading it falls below.
    heads = (("whole", None),
             ("program", "the refinement program"),
             ("model", "the displacement model"),
             ("matched", "matched on protocol"))
    place, labels, drawn, rules = [], [], [], []
    y = 0
    for group, head in heads:
        pick = [r for r in rows if r["group"] == group]
        if head is not None:
            rules.append((y, head))
            y -= 1
        for row in pick:
            place.append(y)
            labels.append(row["stratum"])
            drawn.append(row)
            y -= 1
    span = [min(float(r["low"]) for r in rows) - 0.015,
            max(float(r["high"]) for r in rows) + 0.075]

    whole = next(r for r in rows if r["group"] == "whole")
    ax.axvspan(float(whole["low"]), float(whole["high"]),
               facecolor="#E8E8E8", edgecolor="none", zorder=0)
    ax.axvline(float(whole["gap"]), color="#9A9A9A", linewidth=0.5,
               linestyle=(0, (3, 2)), zorder=1)
    for p, row in zip(place, drawn):
        heavy = row["group"] in ("whole", "matched")
        ax.plot([float(row["low"]), float(row["high"])], [p, p], color=INK,
                linewidth=1.2 if heavy else 0.9, solid_capstyle="butt",
                zorder=3)
        ax.plot([float(row["gap"])], [p], "o",
                markersize=3.6 if heavy else 2.8, markerfacecolor=INK,
                markeredgecolor=INK, zorder=4)
        ax.text(float(row["high"]) + 0.010, p, f"n = {row['pairs']}",
                va="center", ha="left", fontsize=SMALLEST_PT, color=INK)
    for p, head in rules:
        ax.text(span[0], p, head, va="center", ha="left",
                fontsize=SMALLEST_PT, color="#4D4D4D", style="italic",
                zorder=4)
    ax.set_yticks(place)
    ax.set_yticklabels(labels, fontsize=SMALLEST_PT)
    ax.set_ylim(min(place) - 0.7, 0.7)
    ax.set_xlim(*span)
    ax.set_xlabel("gap in AUC, antibody-free less bound",
                  fontsize=BODY_PT, color=INK)
    save(fig, "figs8")


def main(argv):
    name = argv[1] if len(argv) > 1 else "okabe-ito"
    colour = shared.colours(name)
    print(f"the supplementary drawings, palette {name}")
    for build in (figure_one, figure_two, figure_three, figure_four,
                  figure_five, figure_six, figure_eight):
        build(colour)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
