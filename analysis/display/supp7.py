# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The quantity that is measured, and the sets it is measured over.

These two panels set out the design of the comparison. They stood beside the
example complex in an earlier arrangement of `fig1`, which now ends with the
result; they are kept here, where a reader who wants the design rather than
the finding will look for them.

Both are drawn by `fig1.py`, from the same case record and the same set sizes,
so nothing here is measured again.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import fig1                                                   # noqa: E402
import palette as shared                                      # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from episieve import report as writer                         # noqa: E402

HEIGHT_MM = 78.0


def draw(found):
    """The two design panels, side by side."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(shared.style())
    fig = plt.figure(figsize=shared.page(HEIGHT_MM))
    grid = fig.add_gridspec(1, 2, left=0.035, right=0.985, bottom=0.04,
                            top=0.94, wspace=0.12,
                            width_ratios=(1.0, 1.15))
    parts = [fig.add_subplot(grid[0, j]) for j in (0, 1)]
    fig1.quantity_part(parts[0])
    fig1.sets_part(parts[1], found)
    for ax, mark in zip(parts, "ab"):
        shared.letter(ax, mark, x=0.0)
    return fig


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=Path("."),
                     help="the folder the drawing is written to")
    ask.add_argument("--quiet", action="store_true")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    #: Neither panel reads coordinates, so only the set sizes are gathered.
    found = {"counts": fig1.counts()}
    fig = draw(found)
    written = [shared.save(fig, args.out / stem, writer.file_metadata)
               for stem in ("figs7.png", "figs7.pdf")]
    if not args.quiet:
        for one in written:
            print(f"written to {one}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
