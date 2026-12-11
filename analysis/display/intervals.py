# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""An interval on each single reading's increment, measured after the fact.

This is a post-hoc measurement and says so in its own output. The
quantity the two designs fix is the difference between two readings,
paired inside the unit of analysis, and that difference is what carries
an interval in every committed table. A single reading's increment is
printed there as a mean with no interval beside it. A drawing wants one,
so it is measured here, after the primary analysis, for the drawing.

Nothing is re-derived. The estimator is `featscore.cluster_mean`, the
one every committed interval in this work is formed with, and the
clustering is the one each design fixes: the antigen in the
antibody-antigen path, the case in the benchmark. On the benchmark side
the interval was computed all along and simply not printed: the
function that builds those tables returns it beside the mean.

The guard is the mean. Each reading's mean is recomputed here and
compared, as a string at the precision the committed report prints,
against what that report printed. If one of them differs, nothing is
written and the run stops, naming the row: a figure for a drawing is
not worth a moved estimate.
"""
import argparse
import importlib.util
import sys
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT))

from episieve import featscore                                  # noqa: E402

_LOADED = {}


def module_from(name, relative):
    """Load a sibling script as a module, so its code is reused."""
    if name not in _LOADED:
        spec = importlib.util.spec_from_file_location(
            f"_intervals_{name}", ROOT / relative)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        _LOADED[name] = module
    return _LOADED[name]


#: The parser that reads the two committed reports, taken from the script
#: that assembles the drawing tables, so one piece of code reads those
#: tables and a heading that moves is caught in one place.
copied = module_from("copied", "analysis/display/fig2_tables.py")
#: The two measurements, each imported rather than written again.
frames = module_from("frames", "analysis/feat/predicted_frame.py")
bench = module_from("bench", "analysis/db5/score.py")

INCREMENTS = ROOT / "analysis" / "db5" / "db5_increments.tsv.gz"
#: The benchmark's main reading: both sides on the isolated chain.
READING = ("bound_single", "free_single")

#: What the computed figures are written at, and what the committed
#: reports print. The check is at the printed precision, because that is
#: the precision at which the committed figure exists.
PLACES = 6
PRINTED = 4

COLUMNS = ("table", "feature", "frame", "n", "clusters", "increment",
           "ci_low", "ci_high", "se", "committed", "source")


def rel(path):
    """A file, named as this repository's own tree names it."""
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def committed_frames():
    """Each row of the side-by-side table: counts, figures and its line."""
    _, body = copied.section(copied.FRAME_REPORT, copied.FRAME_HEADING,
                             copied.FRAME_HEADER)
    out = []
    for number, text in body:
        field = text.split()
        if len(field) != copied.FRAME_FIELDS:
            raise SystemExit(f"{rel(copied.FRAME_REPORT)}:{number} is not "
                             f"a row this script can read")
        out.append((field[copied.FRAME_AT["feature"]],
                    field[copied.FRAME_AT["n"]],
                    field[copied.FRAME_AT["n"]],
                    {w: field[copied.FRAME_AT[w]] for w in copied.FRAMES},
                    copied.where(copied.FRAME_REPORT, number)))
    return out


def committed_cases():
    """Each row of the benchmark's main arm: counts, figures and its line."""
    _, body = copied.section(copied.DB5_REPORT, copied.DB5_HEADING,
                             copied.DB5_HEADER_OPENS,
                             copied.DB5_HEADER_ENDS)
    out = []
    for number, text in body:
        if "]" not in text:
            break
        head, tail = text.split("]", 1)
        field, count = head.split(), tail.split()
        out.append((field[copied.DB5_AT["feature"]],
                    count[copied.DB5_TAIL["n_cases"]],
                    count[copied.DB5_TAIL["n_sides"]],
                    {w: field[copied.DB5_AT[w]] for w in copied.READINGS},
                    copied.where(copied.DB5_REPORT, number)))
    return out


def checked(table, feature, frame, got, clusters, units, printed, source):
    """One row, with the recomputed mean checked against the printed one."""
    here = f"{got['mean']:+.{PRINTED}f}"
    if here != printed:
        raise SystemExit(
            f"{table} {feature} {frame}: the committed figure is "
            f"{printed} and this run gives {here}. No committed estimate "
            f"is replaced here, so nothing was written.")
    if str(got["clusters"]) != str(clusters) or str(got["n"]) != str(units):
        raise SystemExit(
            f"{table} {feature} {frame}: the committed counts are "
            f"{clusters} and {units} and this run has "
            f"{got['clusters']} and {got['n']}. Nothing was written.")
    return (table, feature, frame, str(got["n"]), str(got["clusters"]),
            f"{got['mean']:+.{PLACES}f}", f"{got['lo']:+.{PLACES}f}",
            f"{got['hi']:+.{PLACES}f}", f"{got['se']:.{PLACES}f}",
            printed, source)


def frame_rows():
    """The three frames of the antibody-antigen path, clustered on antigen."""
    if not frames.IN.exists():
        raise SystemExit(
            f"{rel(frames.IN)} is not here. It is not committed, and it is "
            f"rebuilt by `python3 analysis/feat/three_frames.py`, which "
            f"needs the network and the structure cache.")
    records, _ = frames.records(frames.IN)
    out = []
    for feature, clusters, units, printed, source in committed_frames():
        data = frames.together(records, frames.FRAMES, feature)
        gain, _ = frames.read_frames(data, feature)
        antigens, _ = frames.difference(gain[frames.FRAMES[0]],
                                        gain[frames.FRAMES[1]])
        for frame in frames.FRAMES:
            got = featscore.cluster_mean(
                [gain[frame][x] for x in antigens], antigens)
            out.append(checked("fig2a", feature, frame, got, clusters,
                               units, printed[frame], source))
    return out


def case_rows():
    """The benchmark's two readings, clustered on the case."""
    index = bench.by(bench.read_table(INCREMENTS))
    out = []
    for feature, clusters, units, printed, source in committed_cases():
        got = bench.compare(index, feature, READING)
        for frame in copied.READINGS:
            out.append(checked("fig2c", feature, frame, got[frame],
                               clusters, units, printed[frame], source))
    return out


def moved(rows):
    """The worst distance between a recomputed mean and the printed one."""
    worst, where = Decimal(0), ""
    for row in rows:
        got = dict(zip(COLUMNS, row))
        gap = abs(Decimal(got["increment"]) - Decimal(got["committed"]))
        if gap > worst:
            worst, where = gap, f"{got['feature']} {got['frame']}"
    return worst, where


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


def report(rows):
    """The record: what was measured, when, and what did not move."""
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

    add("An interval on each single reading, measured after the fact")
    add("=" * 74)
    add()
    para("READ THIS BEFORE THE FIGURES. What the two designs fix, and "
         "what every committed table carries an interval for, is the "
         "difference between two readings, paired inside the unit of "
         "analysis. A single reading's increment is printed in those "
         "tables as a mean with nothing beside it. The intervals below "
         "are on those single readings, and they were computed after the "
         "primary analysis was committed, because a drawing of the means "
         "wants them. They are an addition to the record and not a "
         "revision of it: no interval below bears on any claim the "
         "designs fix.")
    para("The estimator is not new either. It is "
         "`featscore.cluster_mean`, the one every committed interval in "
         "this work is formed with: the sandwich for an intercept-only "
         "weighted regression, which under that weighting is the sample "
         "variance of the cluster means with the usual small-sample "
         "factor. The clustering is each design's own, the antigen in "
         "one path and the case in the other. No resampling is used "
         "anywhere here, and no test is formed.")

    add("What was measured")
    add("-" * 74)
    add()
    tables = {}
    for row in rows:
        got = dict(zip(COLUMNS, row))
        tables.setdefault(got["table"], []).append(got)
    add(f"  {'table':<8}{'rows':>6}{'unit':>10}   read from")
    for name, got in sorted(tables.items()):
        source = got[0]["source"].rsplit(":", 1)[0]
        unit = "antigen" if name == "fig2a" else "case"
        add(f"  {name:<8}{len(got):>6}{unit:>10}   {source}")
    add()

    add("What did not move")
    add("-" * 74)
    add()
    worst, where = moved(rows)
    para(f"Every mean below was recomputed and compared, as a string at "
         f"the precision the committed report prints, against what that "
         f"report printed. All of them agree, and the counts agree too. "
         f"The largest distance between a recomputed mean and its "
         f"printed figure is {worst}, at {where}, which is inside the "
         f"last place the report carries.")
    para("The run stops and writes nothing if a mean or a count differs, "
         "so a reader who holds this file knows that the figures beside "
         "these intervals are the committed ones and not a second "
         "reading of them.")

    add("The intervals")
    add("-" * 74)
    add()
    for name, got in sorted(tables.items()):
        add(f"  == {name} ==")
        add(f"  {'feature':<22}{'frame':<11}{'increment':>11}"
            f"{'95% CI':>24}{'n':>7}{'clusters':>10}")
        for row in got:
            span = f"[{row['ci_low']}, {row['ci_high']}]"
            add(f"  {row['feature']:<22}{row['frame']:<11}"
                f"{row['increment']:>11}{span:>24}"
                f"{row['n']:>7}{row['clusters']:>10}")
        add()

    add("Limits")
    add("-" * 74)
    add()
    for text in LIMITS:
        bullet(text)
    return out


LIMITS = (
    "An interval on one reading and an interval on the difference of two "
    "readings answer different questions. The readings of a row are "
    "paired inside the unit, so the two intervals below do not combine "
    "into the interval on their difference, and that difference's own "
    "interval is the one the committed tables carry.",
    "The two halves of this file stand on two populations, as the tables "
    "they are drawn beside do. An interval of one is not comparable with "
    "an interval of the other.",
    "The antibody-antigen half reads a file the repository does not "
    "commit, because it holds coordinates for every frame. The benchmark "
    "half reads a committed archive and needs nothing else.",
    "Nothing here is corrected for having been measured eleven or "
    "twenty-two times. The committed tables carry a Holm correction "
    "across the features of a comparison, and that correction is on the "
    "difference, which is the quantity tested. These are intervals, no "
    "test is formed from them, and a correction is not applied to them.",
)


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the table and the record go")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    rows = case_rows() + frame_rows()
    rows.sort(key=lambda r: (r[0],))
    lines = ["\t".join(COLUMNS)]
    lines.extend("\t".join(row) for row in rows)
    table = args.out / "intervals.tsv"
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")
    record = args.out / "intervals.txt"
    record.write_text("\n".join(report(rows)) + "\n", encoding="utf-8")
    if not args.quiet:
        print(f"{len(rows)} intervals measured")
        print(f"written to {table}")
        print(f"written to {record}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
