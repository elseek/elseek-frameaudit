# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Four tables for a drawing, assembled out of committed output.

Nothing here measures anything. Every value is copied as the token it
was written as, out of a file this repository already holds, and every
row names the file and the line it was copied from. A cell that no
committed output holds a value for is left empty, and the record
written beside these tables says which cells those are and what is
missing from them.

The four tables, and where each is read from:

  fig2a  the eleven features in three coordinate frames, from the
         side-by-side table of `../feat/predicted_frame.txt`
  fig2b  one line per antigen: the subject feature in the bound frame
         and in the free frame, from `paired_gains.tsv`
  fig2c  the eleven features in the benchmark's two readings, from the
         isolated-chain table of `../db5/db5_tables.txt`
  fig2d  one line per benchmark case: the subject feature's loss and
         the displacement of the interface, from
         `../db5/irmsd_per_case.tsv`

Three populations stand in these four tables and they are not one.
fig2a is the antigens of the antibody-antigen study that all three
frames can be scored on; fig2b is the antigens of that study with an
antibody-free reference, which is a larger set and the one the paired
comparison stands on; fig2c and fig2d are the cases of the docking
benchmark. Inside each, the denominator moves from feature to feature,
so every row carries its own count instead of taking one from a
heading.

The interval columns of fig2a and fig2c are copied too, from
`intervals.tsv`, where they are measured. That file says what they are:
intervals on a single reading, measured after the primary analysis, for
a drawing. The increment and the interval of a row are checked against
each other here, so a row cannot carry an interval measured on a
different figure.

A table is found by its heading and read from the column header under
it. If a source file no longer carries the heading or the header quoted
below, this script stops rather than read a table it cannot recognise.
"""
import argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

FRAME_REPORT = ROOT / "analysis" / "feat" / "predicted_frame.txt"
FRAME_ROWS = ROOT / "analysis" / "feat" / "predicted_frame.tsv"
PAIRED = HERE / "paired_gains.tsv"
INTERVALS = HERE / "intervals.tsv"
DB5_REPORT = ROOT / "analysis" / "db5" / "db5_tables.txt"
CASE_ROWS = ROOT / "analysis" / "db5" / "irmsd_per_case.tsv"

#: The heading of the one table in the three-frame report that reads
#: all three frames on a single residue set, and the column header
#: under it. The header is quoted whole, because the other two tables
#: of that report carry different ones and a row of the wrong table
#: would otherwise be unnoticed.
FRAME_HEADING = ("The three frames side by side, on the residues all "
                 "three value")
FRAME_HEADER = ("feature antigens AUROC bound AUROC free AUROC pred "
                "gain bound gain free gain pred")
#: Where in a row of that table each field stands.
FRAME_FIELDS = 8
FRAME_AT = {"feature": 0, "n": 1,
            "bound": 5, "free": 6, "predicted": 7}

#: The heading of the benchmark's main reading, both sides taken on the
#: isolated chain, and the two ends of the column header under it. The
#: three arms of that report share one header, so the heading is what
#: tells them apart and the header is only a check of the shape. It is
#: quoted at its two ends because the column between them divides by a
#: standard the ledger at `../corrections.txt` withdrew, and that
#: column is not carried out of this repository, its name included.
DB5_HEADING = "== bound_single against free_single =="
DB5_HEADER_OPENS = "feature bound free drop 95% CI of drop"
DB5_HEADER_ENDS = "+/-/tie p p Holm cases sides residues"
#: Where in a row of that table each field stands, counted from the
#: start for the figures and from the end for the three counts.
DB5_AT = {"feature": 0, "bound": 1, "free": 2, "drop": 3}
DB5_TAIL = {"n_cases": -3, "n_sides": -2, "n_residues": -1}

#: The frames of the antigen study, in the order its own table prints
#: them, and the benchmark's two readings in the order its table prints
#: them. Nothing here re-sorts a source table: a drawing may order the
#: rows as it likes, and a table that came out of a committed file in
#: one order and left in another would be hard to check against it.
FRAMES = ("bound", "free", "predicted")
READINGS = ("bound", "free")

#: The one feature the two per-unit tables are about, and the label the
#: three-frame file gives the comparison that holds its bound and free
#: columns side by side.
SUBJECT = "bfactor_z"
SIDE_BY_SIDE = "all three frames side by side"

#: The two headings the record sends a reader to for the intervals the
#: three-frame report does carry. They are quoted rather than described,
#: so a report that renamed them stops this script instead of leaving a
#: pointer that goes nowhere.
ELSEWHERE = ("The difference, predicted against bound",
             "The difference, predicted against free")

#: The column header of each table read row by row, checked before it is
#: read.
FRAME_ROWS_HEADER = ("comparison", "feature", "antigen", "gain_first",
                     "gain_second", "drop", "sign")
CASE_ROWS_HEADER = ("case", "i_rmsd", "difficulty", "band", "auc_bound",
                    "auc_free", "gain_bound", "gain_free", "drop")
PAIRED_HEADER = ("accession", "bound", "free", "source")
INTERVALS_HEADER = ("table", "feature", "frame", "n", "clusters",
                    "increment", "ci_low", "ci_high", "se", "committed",
                    "source")

#: The columns of each table written, in the order asked for, with the
#: provenance column last so that the asked-for columns come first.
FIG2A = ("feature", "frame", "n_antigens", "increment", "ci_low",
         "ci_high", "source", "ci_source")
FIG2B = ("accession", "bound", "free", "source")
FIG2C = ("feature", "frame", "n_cases", "n_sides", "increment",
         "ci_low", "ci_high", "source", "ci_source")
FIG2D = ("case", "irmsd", "loss", "band", "source")


def rel(path):
    """A source file, named as this repository's own tree names it.

    A path from outside the tree is given whole. Nothing this script
    reads is outside it, so that is for a message about a file passed
    in from somewhere else, which is where it would otherwise fail.
    """
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def where(path, line):
    """The file and line a value was copied from, as a row carries it."""
    return f"{rel(path)}:{line}"


def section(path, heading, opens, ends=None):
    """The rows of one table of a report, each with its line number.

    The heading is matched on a line of its own and the column header
    is the first line after it that the quotation fits, so a report
    whose arms share a header is read at the arm its heading names.
    Reading stops at the first blank line under the header, which is
    where every table in these reports ends.
    """
    lines = path.read_text(encoding="utf-8").splitlines()
    start = next((i for i, text in enumerate(lines)
                  if text.strip() == heading), None)
    if start is None:
        raise SystemExit(f"{path} no longer carries the heading "
                         f"\"{heading}\"")
    head = None
    for i in range(start + 1, len(lines)):
        flat = " ".join(lines[i].split())
        if flat.startswith(opens) and (ends is None or flat.endswith(ends)):
            head = i
            break
    if head is None:
        raise SystemExit(f"{path} no longer carries the column header "
                         f"this script reads under \"{heading}\"")
    out = []
    for i in range(head + 1, len(lines)):
        if not lines[i].strip():
            break
        out.append((i + 1, lines[i]))
    if not out:
        raise SystemExit(f"{path} holds no row under \"{heading}\"")
    return head + 1, out


def rows_of(path, header):
    """The lines of a committed table, each with its line number.

    A provenance block of lines opening with a hash may stand above the
    header, as the tables this script writes carry one, so the header is
    the first line that is not one of those.
    """
    lines = path.read_text(encoding="utf-8").splitlines()
    at = next((i for i, line in enumerate(lines)
               if not line.startswith("#")), None)
    if at is None or tuple(lines[at].split("\t")) != tuple(header):
        raise SystemExit(f"{path} no longer carries the column header "
                         f"this script reads")
    return [(i + 1, line.split("\t"))
            for i, line in enumerate(lines[at + 1:], start=at + 1)
            if line.strip()]


def intervals(table):
    """The measured interval of each row of one table, by feature and frame.

    Keyed the way the row it belongs to is keyed, and carrying the
    figure it was measured beside, so the row and the interval can be
    checked against each other rather than merely joined.
    """
    out = {}
    for line, field in rows_of(INTERVALS, INTERVALS_HEADER):
        got = dict(zip(INTERVALS_HEADER, field))
        if got["table"] != table:
            continue
        out[(got["feature"], got["frame"])] = (
            got["ci_low"], got["ci_high"], got["committed"], got["n"],
            got["clusters"], where(INTERVALS, line))
    if not out:
        raise SystemExit(f"{rel(INTERVALS)} holds no interval for "
                         f"{table}")
    return out


def matched(table, feature, frame, increment, units, held):
    """One row's interval, refused unless it was measured on that row.

    The interval file carries the figure each interval was measured
    beside and the counts it was measured on. If either differs from
    the row being written, the two are not about the same measurement
    and nothing is written.
    """
    if (feature, frame) not in held:
        raise SystemExit(f"{rel(INTERVALS)} holds no interval for "
                         f"{table} {feature} {frame}")
    low, high, committed, n, clusters, source = held[(feature, frame)]
    if committed != increment:
        raise SystemExit(
            f"{table} {feature} {frame}: the interval was measured "
            f"beside {committed} and this row carries {increment}. "
            f"Nothing was written.")
    if units not in (n, clusters):
        raise SystemExit(
            f"{table} {feature} {frame}: the interval was measured on "
            f"{n} units in {clusters} clusters and this row carries "
            f"{units}. Nothing was written.")
    return low, high, source


def three_frames():
    """fig2a: each feature's increment in each of the three frames.

    The increment comes from the committed report and the interval from
    the file that measures one, and the two are checked against each
    other: the interval file carries the figure it was measured beside.
    """
    _, body = section(FRAME_REPORT, FRAME_HEADING, FRAME_HEADER)
    held = intervals("fig2a")
    out = []
    for line, text in body:
        field = text.split()
        if len(field) != FRAME_FIELDS:
            raise SystemExit(f"{FRAME_REPORT}:{line} is not a row of "
                             f"{FRAME_FIELDS} fields")
        for frame in FRAMES:
            feature, units = field[FRAME_AT["feature"]], field[FRAME_AT["n"]]
            increment = field[FRAME_AT[frame]]
            low, high, at = matched("fig2a", feature, frame, increment,
                                    units, held)
            out.append((feature, frame, units, increment, low, high,
                        where(FRAME_REPORT, line), at))
    return out


def per_antigen():
    """fig2b: the subject feature per antigen, bound beside free.

    The set is the paired one, the antigens with an antibody-free
    reference, and not the three-frame set. The three-frame set's own
    bound and free columns stand on the residues all three frames
    value, and the report they come from says that their difference is
    not the committed estimate; a drawing of two axes invites a reader
    to take that difference, so the pair drawn here is the one the
    committed comparison is about.
    """
    out = []
    for line, field in rows_of(PAIRED, PAIRED_HEADER):
        got = dict(zip(PAIRED_HEADER, field))
        out.append((got["accession"], got["bound"], got["free"],
                    where(PAIRED, line)))
    if not out:
        raise SystemExit(f"{rel(PAIRED)} holds no antigen")
    return out


def benchmark():
    """fig2c: each feature's increment in each of the two readings.

    The increment comes from the committed table and the interval from
    the file that measures one. The interval the committed table
    carries is on the paired difference and stands on the same line
    this row's source names, which is not the same quantity.
    """
    _, body = section(DB5_REPORT, DB5_HEADING, DB5_HEADER_OPENS,
                      DB5_HEADER_ENDS)
    held = intervals("fig2c")
    out = []
    for line, text in body:
        if "]" not in text:
            break
        head, tail = text.split("]", 1)
        field, count = head.split(), tail.split()
        feature = field[DB5_AT["feature"]]
        cases, sides = (count[DB5_TAIL["n_cases"]],
                        count[DB5_TAIL["n_sides"]])
        for reading in READINGS:
            increment = field[DB5_AT[reading]]
            low, high, at = matched("fig2c", feature, reading, increment,
                                    cases, held)
            out.append((feature, reading, cases, sides, increment, low,
                        high, where(DB5_REPORT, line), at))
    if not out:
        raise SystemExit(f"{DB5_REPORT} holds no row under "
                         f"\"{DB5_HEADING}\"")
    return out


def per_case():
    """fig2d: the subject feature's loss per case, and the displacement.

    The loss is the committed per-case difference, the bound reading's
    increment less the free reading's, and the band is the one the
    committed file puts the case in. Neither is recomputed here and the
    band's two cuts are not restated: they are the benchmark's own, and
    the file that carries the band quotes the sentence they come from.
    """
    out = []
    for line, field in rows_of(CASE_ROWS, CASE_ROWS_HEADER):
        got = dict(zip(CASE_ROWS_HEADER, field))
        out.append((got["case"], got["i_rmsd"], got["drop"], got["band"],
                    where(CASE_ROWS, line)))
    return out


def quotations(path=None, quoted=ELSEWHERE):
    """Check that the headings the record points at are still there."""
    path = FRAME_REPORT if path is None else path
    text = path.read_text(encoding="utf-8").splitlines()
    standing = {line.strip() for line in text}
    missing = [heading for heading in quoted if heading not in standing]
    if missing:
        for heading in missing:
            print(f"not in {rel(path)}: \"{heading}\"")
        raise SystemExit("this record points at a heading its file no "
                         "longer carries")
    return len(quoted)


def write_table(path, columns, rows, note):
    """One table, its provenance above it and its rows under it.

    The provenance stands in lines opening with a hash, which the
    readers a drawing is built on skip, so the file is still a table of
    the columns asked for.
    """
    lines = [f"# {text}" for text in note]
    lines.append("\t".join(columns))
    lines.extend("\t".join(row) for row in rows)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return len(rows)


def notes():
    """The provenance block each table carries, column by column."""
    frame, rows = rel(FRAME_REPORT), rel(PAIRED)
    db5, case, span = rel(DB5_REPORT), rel(CASE_ROWS), rel(INTERVALS)
    return {
        "fig2a": (
            f"read from {frame}, the table headed",
            f"\"{FRAME_HEADING}\"",
            "feature, n_antigens: that table's 'feature' and 'antigens'",
            "frame: which of the three gain columns the row was taken"
            " from",
            "increment: that frame's 'gain' column, copied as written",
            f"ci_low, ci_high: copied from {span}, which measures an",
            "  interval on a single frame's increment. That report"
            " carries an",
            "  interval only for the difference between two frames,"
            " paired inside",
            "  the antigen, which is a different quantity. The measured"
            " interval",
            "  is post hoc and the file that holds it says so.",
            "source: the line of the report the row was copied from",
            "ci_source: the line of the interval file the interval was"
            " copied from",
            "the counts are not all equal: a feature is measured on the"
            " antigens",
            "it values, and the three half-sphere features value fewer"
            " of them",
        ),
        "fig2b": (
            f"read from {rows}, every line of it",
            "the set is the paired one: the antigens of the"
            " antibody-antigen study",
            "that have an antibody-free reference both readings can be"
            " scored on.",
            "It is not the three-frame set of fig2a and its figures are"
            " not fig2a's.",
            "accession: that file's 'accession'",
            "bound: its 'bound', the increment read from the complex",
            "free: its 'free', the increment read from an"
            " antibody-free structure",
            "  of the same protein, on the same labels and the same"
            " shared residues",
            "source: the line of the file the row was copied from. That"
            " file measures",
            "  these two columns rather than copying them, and names"
            " what it checked",
            "  them against before writing them.",
        ),
        "fig2c": (
            f"read from {db5}, the arm headed",
            f"\"{DB5_HEADING}\", which is the main reading: both sides",
            "taken on the isolated chain",
            "feature, n_cases, n_sides: that table's 'feature', 'cases'"
            " and",
            "  'sides'",
            "frame: which of the two reading columns the row was taken"
            " from",
            "increment: that reading's column, copied as written",
            f"ci_low, ci_high: copied from {span}, as in fig2a. The"
            f" interval that",
            "  table does carry is the interval of the paired"
            " difference, on the",
            "  same line this row's source names, which is a different"
            " quantity.",
            "source: the line of the report the row was copied from",
            "ci_source: the line of the interval file the interval was"
            " copied from",
            "the subject feature stands on fewer cases than the other"
            " ten: a chain",
            "whose displacement column holds one value throughout yields"
            " no",
            "within-chain z score. Every row carries its own count for"
            " that reason.",
        ),
        "fig2d": (
            f"read from {case}, every line of it",
            "case: that file's 'case'",
            "irmsd: its 'i_rmsd', the displacement of the interface",
            "loss: its 'drop', the bound reading's increment less the"
            " free",
            "  reading's, for the subject feature",
            "band: its 'band', the band that file puts the case in, on"
            " the",
            "  benchmark's own two cuts",
            "source: the line of the file the row was copied from",
            "the benchmark's own difficulty class is in the source file"
            " beside the",
            "band and is not the same grouping: the class carries a"
            " second",
            "condition the committed tables do not hold",
        ),
    }


def wrap(text, indent="  ", width=74):
    """One paragraph, broken to the width the other reports use."""
    out, line = [], indent
    for word in text.split():
        if line.strip() and len(line) + len(word) + 1 > width:
            out.append(line.rstrip())
            line = indent
        line += word + " "
    if line.strip():
        out.append(line.rstrip())
    return out


def report(built):
    """The record of what was assembled, and of what is not in it."""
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

    add("Four tables assembled for a drawing, out of committed output")
    add("=" * 74)
    add()
    para("Not one figure below was measured here. Each was copied, as "
         "the token it was written as, out of a file this repository "
         "already holds, and each row of each table names the file and "
         "the line it came from. No value was rounded, reformatted, "
         "averaged or re-sorted on the way, so a row can be checked "
         "against its source by reading the line the row names.")

    add("What was written")
    add("-" * 74)
    add()
    add(f"  {'table':<8}{'rows':>6}{'columns':>9}   read from")
    for name, rows, columns, source in built:
        add(f"  {name:<8}{rows:>6}{len(columns):>9}   {source}")
    add()
    para("The columns are the ones asked for, in the order asked for, "
         "with one column added at the end of each table: the file and "
         "line the row was copied from. Above the header of each table "
         "stands a block of lines opening with a hash, naming the source "
         "of every column one by one.")

    add("The intervals, and which quantity they are on")
    add("-" * 74)
    add()
    para("READ THIS BEFORE DRAWING AN ERROR BAR. The interval in fig2a "
         "and in fig2c is on a single reading's increment. That is not "
         "the quantity either design fixes: what both designs fix, and "
         "what every committed table carries an interval for, is the "
         "difference between two readings, paired inside the unit of "
         "analysis. The single-reading intervals were measured after the "
         "primary analysis, for a drawing of the means, by the estimator "
         "every committed interval in this work uses and clustered as "
         "each design clusters. They are an addition to the record and "
         "not a revision of it. `intervals.txt` is their record and "
         "states the same.")
    para("No cell of either table is empty. The increment of a row comes "
         "from the committed report and its interval from the file that "
         "measured one, and the two are checked against each other "
         "before the row is written: that file carries the figure each "
         "interval was measured beside and the counts it was measured "
         "on, and a row whose increment or count differs stops the run.")
    para("Where the intervals on the difference stand, which is the "
         "pre-registered quantity:")
    bullet("For the benchmark, on the same line of the same table each "
           "fig2c row already names in its source column. That line "
           "holds the difference of the two readings and its interval, "
           "beside the two increments the row carries.")
    bullet("For the three frames, in the two tables above the one fig2a "
           "is read from, headed \"The difference, predicted against "
           "bound\" and \"The difference, predicted against free\". "
           "Each holds a difference and its interval for the pair its "
           "heading names. There is no such pair for the bound frame "
           "against the free frame in that report: its own closing "
           "paragraph says that this set's bound-against-free "
           "difference is not the committed estimate, and it prints "
           "neither the difference nor an interval for it.")
    para("Neither interval column was formed here. This script copies; "
         "the measurement is in `intervals.py`, whose output these two "
         "columns are read from, and the per-antigen columns of fig2b "
         "are read from `paired_gains.py`'s output in the same way. Each "
         "of those scripts checks its figures against the committed "
         "table it belongs to and writes nothing if one has moved.")

    add("The two populations, and the counts inside them")
    add("-" * 74)
    add()
    para("fig2a stands on the antigens of the antibody-antigen study "
         "that every one of the three frames can be scored on. That is "
         "a smaller set than the study's own, and the figures in it are "
         "not the study's committed estimates: the report they come "
         "from says so in its own limits.")
    para("fig2b stands on a different and larger set: the antigens of "
         "that study with an antibody-free reference, which is the set "
         "the committed paired comparison is about. Its two columns are "
         "therefore not fig2a's bound and free columns, and the "
         "difference a reader takes between its two axes is the "
         "committed one. The three-frame set's own bound and free "
         "columns are still in the report fig2a is read from and are "
         "not carried here, because that set's bound-against-free "
         "difference is not a committed estimate and a scatter of two "
         "axes invites exactly that subtraction.")
    para("fig2c and fig2d stand on the cases of the docking benchmark, "
         "in its main reading. Inside it the subject feature is "
         "measured on fewer cases than the other ten, for the reason "
         "the source table gives, so the count is carried on the row "
         "and not in a heading.")
    add(f"  {'table':<8}{'unit':<10}{'set':<14}counts carried")
    for name, unit, which, counts in POPULATION:
        add(f"  {name:<8}{unit:<10}{which:<14}{counts}")
    add()

    add("What was not carried")
    add("-" * 74)
    add()
    para("The source tables hold more columns than these four tables "
         "do: both absolute areas under the curve, the sign test and "
         "its counts, the correction across features, and a column "
         "formed by dividing by a standard the ledger at "
         "`../corrections.txt` withdrew. None of them was asked for "
         "here and none is carried. The withdrawn one is named in that "
         "ledger and is not for a table outside this repository.")
    para("The benchmark's own difficulty class is also not carried into "
         "fig2d, although it stands in the source file beside the band. "
         "The class and the band are not the same grouping: the class "
         "carries a second condition, on the fraction of non-native "
         "contacts, that the committed tables do not hold, and the "
         "source file counts the cases the two place differently rather "
         "than reconciling them.")

    add("Limits")
    add("-" * 74)
    add()
    for text in LIMITS:
        bullet(text)
    return out


#: The file each table is read from, for the record's own summary.
SOURCE = {"fig2a": FRAME_REPORT, "fig2b": PAIRED,
          "fig2c": DB5_REPORT, "fig2d": CASE_ROWS}

#: The unit each table counts in, the set it stands on, and where its
#: count is to be read.
POPULATION = (
    ("fig2a", "antigen", "three frames", "n_antigens, per row"),
    ("fig2b", "antigen", "paired", "one row per antigen"),
    ("fig2c", "case", "benchmark", "n_cases and n_sides, per row"),
    ("fig2d", "case", "benchmark", "one row per case"),
)

LIMITS = (
    "A table here is only as current as the output it was copied from. "
    "Nothing in it is recomputed, so a source that is regenerated and "
    "moves leaves these tables behind until this script is run again. "
    "The test beside it reads both and fails if they have parted.",
    "The increment in a frame of the antigen study and the increment in "
    "a reading of the benchmark are the same quantity computed by the "
    "same code on two different populations. They are not comparable as "
    "numbers, and putting them in one drawing does not make them so.",
    "The subject feature's column in the predicted frame is the z score "
    "of a model confidence estimate and not of a crystallographic "
    "displacement parameter. fig2a carries it because it was asked for, "
    "under the name the source gives it; what it is a figure about is "
    "in the source report.",
    "fig2b carries the accession of each antigen, which the drawing "
    "does not use. It is there so that a point can be found again.",
    "The interval of a single reading and the interval of the paired "
    "difference do not combine into one another, because the readings of "
    "a row are paired inside the unit. A drawing that shows both says "
    "which is which.",
)


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the four tables and the record go")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    quotations()
    note = notes()
    built = []
    for name, columns, rows in (("fig2a", FIG2A, three_frames()),
                                ("fig2b", FIG2B, per_antigen()),
                                ("fig2c", FIG2C, benchmark()),
                                ("fig2d", FIG2D, per_case())):
        path = args.out / f"{name}.tsv"
        count = write_table(path, columns, rows, note[name])
        built.append((name, count, columns, rel(SOURCE[name])))
    record = args.out / "fig2_tables.txt"
    record.write_text("\n".join(report(built)) + "\n", encoding="utf-8")
    if not args.quiet:
        for name, count, _, _ in built:
            print(f"{name}.tsv  {count} rows")
        print(f"written to {record}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
