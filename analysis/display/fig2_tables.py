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
         and in the free frame, from `../feat/predicted_frame.tsv`
  fig2c  the eleven features in the benchmark's two readings, from the
         isolated-chain table of `../db5/db5_tables.txt`
  fig2d  one line per benchmark case: the subject feature's loss and
         the displacement of the interface, from
         `../db5/irmsd_per_case.tsv`

Two populations stand in these four tables and they are not one. The
first two are the antigens of the antibody-antigen study that all three
frames can be scored on; the last two are the cases of the docking
benchmark. Inside each, the denominator moves from feature to feature,
so every row carries its own count instead of taking one from a
heading.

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

#: The column header of the per-antigen file and of the per-case file,
#: checked before either is read.
FRAME_ROWS_HEADER = ("comparison", "feature", "antigen", "gain_first",
                     "gain_second", "drop", "sign")
CASE_ROWS_HEADER = ("case", "i_rmsd", "difficulty", "band", "auc_bound",
                    "auc_free", "gain_bound", "gain_free", "drop")

#: The columns of each table written, in the order asked for, with the
#: provenance column last so that the asked-for columns come first.
FIG2A = ("feature", "frame", "n_antigens", "increment", "ci_low",
         "ci_high", "source")
FIG2B = ("accession", "bound", "free", "source")
FIG2C = ("feature", "frame", "n_cases", "n_sides", "increment",
         "ci_low", "ci_high", "source")
FIG2D = ("case", "irmsd", "loss", "band", "source")

#: What stands in a cell no committed output holds a figure for. An
#: empty field, and not a zero and not a dash: a reader who splits on
#: the tab gets nothing there, which is what is true.
EMPTY = ""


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
    """The lines of a committed table, each with its line number."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or tuple(lines[0].split("\t")) != tuple(header):
        raise SystemExit(f"{path} no longer carries the column header "
                         f"this script reads")
    return [(i + 1, line.split("\t"))
            for i, line in enumerate(lines[1:], start=1) if line.strip()]


def three_frames():
    """fig2a: each feature's increment in each of the three frames.

    The interval is left empty. The committed report carries an
    interval for the difference between two frames, paired inside the
    antigen, and none for a single frame's increment on its own, so
    there is nothing to copy into those two cells.
    """
    _, body = section(FRAME_REPORT, FRAME_HEADING, FRAME_HEADER)
    out = []
    for line, text in body:
        field = text.split()
        if len(field) != FRAME_FIELDS:
            raise SystemExit(f"{FRAME_REPORT}:{line} is not a row of "
                             f"{FRAME_FIELDS} fields")
        for frame in FRAMES:
            out.append((field[FRAME_AT["feature"]], frame,
                        field[FRAME_AT["n"]], field[FRAME_AT[frame]],
                        EMPTY, EMPTY, where(FRAME_REPORT, line)))
    return out


def per_antigen():
    """fig2b: the subject feature per antigen, bound beside free.

    The two columns are the first and second gain of the comparison
    that holds all three frames on one residue set, which are the bound
    and the free frame in that order. The third frame is not in this
    table: what was asked for is the pair.
    """
    out = []
    for line, field in rows_of(FRAME_ROWS, FRAME_ROWS_HEADER):
        got = dict(zip(FRAME_ROWS_HEADER, field))
        if got["comparison"] != SIDE_BY_SIDE or got["feature"] != SUBJECT:
            continue
        out.append((got["antigen"], got["gain_first"], got["gain_second"],
                    where(FRAME_ROWS, line)))
    if not out:
        raise SystemExit(f"{FRAME_ROWS} holds no row of {SUBJECT} under "
                         f"\"{SIDE_BY_SIDE}\"")
    return out


def benchmark():
    """fig2c: each feature's increment in each of the two readings.

    The interval is left empty for the reason it is left empty in
    fig2a: the committed table's interval is the interval of the
    paired difference, which stands on the same line this row's source
    names, and not an interval on either reading alone.
    """
    _, body = section(DB5_REPORT, DB5_HEADING, DB5_HEADER_OPENS,
                      DB5_HEADER_ENDS)
    out = []
    for line, text in body:
        if "]" not in text:
            break
        head, tail = text.split("]", 1)
        field, count = head.split(), tail.split()
        for reading in READINGS:
            out.append((field[DB5_AT["feature"]], reading,
                        count[DB5_TAIL["n_cases"]],
                        count[DB5_TAIL["n_sides"]],
                        field[DB5_AT[reading]], EMPTY, EMPTY,
                        where(DB5_REPORT, line)))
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
    frame, rows = rel(FRAME_REPORT), rel(FRAME_ROWS)
    db5, case = rel(DB5_REPORT), rel(CASE_ROWS)
    return {
        "fig2a": (
            f"read from {frame}, the table headed",
            f"\"{FRAME_HEADING}\"",
            "feature, n_antigens: that table's 'feature' and 'antigens'",
            "frame: which of the three gain columns the row was taken"
            " from",
            "increment: that frame's 'gain' column, copied as written",
            "ci_low, ci_high: empty. That report carries an interval for"
            " the",
            "  difference between two frames, paired inside the antigen,"
            " and no",
            "  interval for one frame's increment alone. Nothing was"
            " computed to",
            "  fill them.",
            "source: the line of the report the row was copied from",
            "the counts are not all equal: a feature is measured on the"
            " antigens",
            "it values, and the three half-sphere features value fewer"
            " of them",
        ),
        "fig2b": (
            f"read from {rows}, the rows whose comparison is",
            f"\"{SIDE_BY_SIDE}\" and whose feature is {SUBJECT}",
            "accession: that file's 'antigen'",
            "bound: its 'gain_first', the bound frame of that comparison",
            "free: its 'gain_second', the free frame of that comparison",
            "source: the line of the file the row was copied from",
            "one line per antigen, in the order the committed file"
            " carries them",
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
            "ci_low, ci_high: empty, for the reason given in fig2a. The"
            " interval",
            "  that table does carry is the interval of the paired"
            " difference, on",
            "  the same line this row's source names.",
            "source: the line of the report the row was copied from",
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

    add("The cells left empty, and why")
    add("-" * 74)
    add()
    para("The interval of a single frame's increment is not in any "
         "committed output of this repository. What the two reports "
         "carry is the interval of a difference between two readings, "
         "paired inside the unit of analysis. So in fig2a and in fig2c "
         "the two interval columns are written empty, and nothing was "
         "computed to fill them.")
    para("Where the intervals that do exist stand:")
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
    para("An interval for one frame's increment could be formed from "
         "the per-unit files, since fig2b and fig2d are two of them, "
         "but forming one is a measurement and not an assembly, and "
         "nothing here measures.")

    add("The two populations, and the counts inside them")
    add("-" * 74)
    add()
    para("fig2a and fig2b stand on the antigens of the "
         "antibody-antigen study that every one of the three frames can "
         "be scored on. That is a smaller set than the study's own, and "
         "the figures in it are not the study's committed estimates: "
         "the report they come from says so in its own limits.")
    para("fig2c and fig2d stand on the cases of the docking benchmark, "
         "in its main reading. Inside it the subject feature is "
         "measured on fewer cases than the other ten, for the reason "
         "the source table gives, so the count is carried on the row "
         "and not in a heading.")
    add(f"  {'table':<8}{'unit':<12}counts carried")
    for name, unit, counts in POPULATION:
        add(f"  {name:<8}{unit:<12}{counts}")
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
SOURCE = {"fig2a": FRAME_REPORT, "fig2b": FRAME_ROWS,
          "fig2c": DB5_REPORT, "fig2d": CASE_ROWS}

#: The unit each table counts in, and where its count is to be read.
POPULATION = (
    ("fig2a", "antigen", "n_antigens, per row"),
    ("fig2b", "antigen", "one row per antigen"),
    ("fig2c", "case", "n_cases and n_sides, per row"),
    ("fig2d", "case", "one row per case"),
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
