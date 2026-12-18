# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Four tables for the drawing of what the frame does to a published predictor.

Nothing here measures anything. Every value is copied as the token it
was written as, out of the re-scoring report and the per-antigen table
this repository already holds, and the record written beside these
tables names the file and the heading each was read from.

The four tables, and where each is read from:

  fig3a  the reproduction checks, one row per published measure, from
         the table headed by `CHECKS` in `../rescore/rescore_tables.txt`
  fig3b  one line per antigen: ScanNet's AUC in each frame, from
         `../rescore/rescore_per_antigen.tsv`
  fig3c  the same for GraphPPIS, from the same file
  fig3d  one line per method: the drop, its interval and its test, from
         the table headed by `FRAMES` in the same report

A table is found by its heading and read from the column header under
it. If the report no longer carries the heading or the header quoted
below, this script stops rather than read a table it cannot recognise.
"""
import argparse
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
REPORT = ROOT / "analysis" / "rescore" / "rescore_tables.txt"
ROWS = ROOT / "analysis" / "rescore" / "rescore_per_antigen.tsv"

#: The headings of the two tables read out of the report, and the
#: column header under each. The header is quoted whole: the report
#: carries four tables and a row of the wrong one would otherwise go
#: unnoticed.
CHECKS = "== the reproduction checks =="
CHECKS_HEADER = ("method measure published here difference band outcome")
FRAMES = "== the training overlap =="
FRAMES_HEADER = ("method set n bound free drop 95% CI of drop +/-/tie p")
#: The second predictor was measured by another run and its rows stand
#: under their own heading, in a table of a different shape: no method
#: column, because every row is that one predictor, and no tie column.
SECOND = "== the second predictor, from the run that measured it =="
SECOND_HEADER = ("set n bound free drop 95% CI of drop +/- p")

#: The rows the drawing carries, in the order it draws them: the three
#: sets of the first predictor, which the overlap splits, then the three
#: of the second. A set of one or two units is not drawn, because an
#: interval cannot be taken on it.
DRAWN = (("scannet", "every antigen"),
         ("scannet", "antigens it was fitted on"),
         ("scannet", "those antigens removed"),
         ("graphppis", "the antigens, every unit"),
         ("graphppis", "the benchmark, every case"),
         ("graphppis", "the benchmark, fitted-on cases out"))

#: What one row of each set counts. The two predictors are not read on
#: one set of units, and the drawing says so rather than letting a
#: reader take them for one.
UNIT_OF = {"every antigen": "antigen",
           "antigens it was fitted on": "antigen",
           "those antigens removed": "antigen",
           "the antigens, every unit": "antigen",
           "the benchmark, every case": "case",
           "the benchmark, fitted-on cases out": "case"}

#: What labels each set was read against.
LABEL_OF = {"the benchmark, every case": "interface",
            "the benchmark, fitted-on cases out": "interface"}

METHOD_OF = {"ScanNet": "scannet", "GraphPPIS": "graphppis",
             "GraphPPIS*": "graphppis"}

#: The per-antigen table of each predictor. The first was measured by the
#: run this report belongs to; the second by the run named beside it, whose
#: table is committed under the feature study.
PER_ANTIGEN = {
    "scannet": ROOT / "analysis" / "rescore" / "rescore_per_antigen.tsv",
    "graphppis": ROOT / "analysis" / "feat" / "graphppis_per_antigen.tsv",
}


def table(heading, header):
    """The rows under one heading of the report, as tokens.

    The heading is found, the column header under it is checked whole,
    and the rows are taken until a line that is not a row. A line that
    begins with two spaces and then a letter is a footnote, not a row,
    and ends the table.
    """
    if not REPORT.exists():
        raise SystemExit(f"{REPORT} is not there; "
                         f"`analysis/rescore/rescore_tables.py` writes it")
    lines = REPORT.read_text().splitlines()
    try:
        at = lines.index(heading)
    except ValueError:
        raise SystemExit(f"{REPORT.name} carries no line {heading!r}; the "
                         f"report has moved and this script will not guess "
                         f"which table it meant")
    found = " ".join(lines[at + 1].split())
    if found != " ".join(header.split()):
        raise SystemExit(
            f"under {heading!r} the column header is\n  {found}\nand this "
            f"script was written against\n  {' '.join(header.split())}\n"
            f"so the table has changed shape and is not read")
    out = []
    for line in lines[at + 2:]:
        if not line.strip():
            break
        fields = line.split()
        if fields[0] not in METHOD_OF:
            break
        out.append(line)
    return out


#: An interval and a sign count are written with brackets and slashes
#: that a split on whitespace would break apart, so each is taken off
#: the line whole.
INTERVAL = re.compile(r"\[\s*([-+][\d.]+)\s*,\s*([-+][\d.]+)\s*\]")
COUNTS = re.compile(r"(\d+)\s*/\s*(\d+)\s*/\s*(\d+)")
NUMBER = re.compile(r"[-+]?\d+\.\d+(?:e[-+]\d+)?")


def checks():
    """One row per published measure: what it is, and what was got."""
    rows = []
    for line in table(CHECKS, CHECKS_HEADER):
        fields = line.split()
        band = INTERVAL.search(line.replace("[", "[+").replace(", ", ", +"))
        low, high = (fields[5] + fields[6]).strip("[]").split(",")
        rows.append({"method": METHOD_OF[fields[0]], "method_name": fields[0],
                     "measure": fields[1], "published": fields[2],
                     "here": fields[3], "difference": fields[4],
                     "low": low.strip(), "high": high.strip(),
                     "outcome": fields[-1],
                     "source": f"{REPORT.name}, {CHECKS}"})
    return rows


#: A row of the overlap table: the method, the set it names in words,
#: then the counts and figures.
OVERLAP_ROW = re.compile(
    r"^\s*(\S+)\s+(.+?)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([-+][\d.]+)\s+"
    r"\[\s*([-+][\d.]+)\s*,\s*([-+][\d.]+)\s*\]\s+"
    r"(\d+)\s*/\s*(\d+)\s*/\s*(\d+)\s+([\d.e+-]+)\s*$")


SECOND_ROW = re.compile(
    r"^\s{2}(\S.*?)\s{2,}(\d+)\s+([\d.]+)\s+([\d.]+)\s+([-+][\d.]+)\s+"
    r"\[\s*([-+][\d.]+),\s*([-+][\d.]+)\]\s+"
    r"(\d+)\s*/\s*(\d+)\s+([\d.e+-]+)\s*$")


def second_table():
    """The rows the other run measured, under their own heading."""
    lines = REPORT.read_text().splitlines()
    try:
        at = lines.index(SECOND)
    except ValueError:
        raise SystemExit(f"{REPORT.name} carries no line {SECOND!r}")
    found = " ".join(lines[at + 1].split())
    if found != " ".join(SECOND_HEADER.split()):
        raise SystemExit(
            f"under {SECOND!r} the column header is\n  {found}\nand this "
            f"script was written against\n  {' '.join(SECOND_HEADER.split())}")
    out = {}
    for line in lines[at + 2:]:
        if not line.strip():
            break
        got = SECOND_ROW.match(line)
        if got is None:
            break
        out[("graphppis", got.group(1).strip())] = {
            "method": "graphppis", "method_name": "GraphPPIS",
            "set": got.group(1).strip(), "antigens": got.group(2),
            "bound": got.group(3), "free": got.group(4), "drop": got.group(5),
            "low": got.group(6), "high": got.group(7),
            "dropped": got.group(8), "rose": got.group(9), "tied": "0",
            "p": got.group(10), "source": f"{REPORT.name}, {SECOND}"}
    return out


def frames():
    """One row per set drawn: the drop, its interval, its test."""
    found = {}
    for line in table(FRAMES, FRAMES_HEADER):
        got = OVERLAP_ROW.match(line)
        if got is None:
            continue                      # a set an interval cannot be taken on
        name, said = got.group(1), got.group(2).strip()
        found[(METHOD_OF[name], said)] = {
            "method": METHOD_OF[name], "method_name": name, "set": said,
            "antigens": got.group(3), "bound": got.group(4),
            "free": got.group(5), "drop": got.group(6),
            "low": got.group(7), "high": got.group(8),
            "dropped": got.group(9), "rose": got.group(10),
            "tied": got.group(11), "p": got.group(12),
            "source": f"{REPORT.name}, {FRAMES}"}
    found.update(second_table())
    rows = []
    for key in DRAWN:
        if key not in found:
            raise SystemExit(
                f"{REPORT.name} carries no row for {key[0]} and the set "
                f"{key[1]!r} under {FRAMES}; the sets it carries are "
                + "; ".join(f"{a} {b!r}" for a, b in sorted(found)))
        row = dict(found[key])
        row["unit"] = UNIT_OF[key[1]]
        row["labels"] = LABEL_OF.get(key[1], "epitope")
        rows.append(row)
    return rows


def per_antigen(method):
    """One line per antigen of one method, as its committed table holds it."""
    path = PER_ANTIGEN[method]
    if not path.exists():
        raise SystemExit(f"{path} is not there")
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if "method" in (rows[0] if rows else {}):
        rows = [r for r in rows if r["method"] == method]
    if not rows:
        raise SystemExit(f"{path.name} carries no row for {method!r}")
    out = []
    for r in rows:
        drop = r.get("drop")
        if drop is None:                      # the other run names it so
            drop = "%+.4f" % float(r["difference"])
        # Both columns are bound minus free. The name differs between the
        # two runs and the sign does not, so neither is negated here. The
        # check below is what keeps that true: a row whose drop does not
        # equal its two areas subtracted, to the places the areas carry,
        # stops the table rather than shipping a sign a reader would have
        # to guess at.
        gap = abs((float(r["auc_bound"]) - float(r["auc_free"]))
                  - float(drop))
        if gap > 0.0011:
            raise SystemExit(
                f"{path.name}: {r['accession']} has bound {r['auc_bound']} "
                f"and free {r['auc_free']}, which subtract to "
                f"{float(r['auc_bound']) - float(r['auc_free']):+.4f}, but "
                f"its drop is {drop}")
        mapped = r.get("n_mapped")
        if mapped is None:                    # and counts the sides instead
            mapped = str(int(r["n_positive_bound"]) + int(r["n_negative_bound"]))
        out.append({"accession": r["accession"], "bound": r["auc_bound"],
                    "free": r["auc_free"], "drop": drop,
                    "n_mapped": mapped, "source": path.name})
    return out


def write(path, rows):
    columns = list(rows[0])
    with Path(path).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=str(HERE))
    args = parser.parse_args()
    out = Path(args.out)
    for name, rows in (("fig3a", checks()),
                       ("fig3b", per_antigen("scannet")),
                       ("fig3c", per_antigen("graphppis")),
                       ("fig3d", frames())):
        n = write(out / f"{name}.tsv", rows)
        print(f"{name}.tsv  {n} rows")


if __name__ == "__main__":
    main()
