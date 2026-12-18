# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""An interval on each descriptor's increment over the antigen path.

`increment.py` reports a mean increment per descriptor and the spread of the
per-antigen gains behind it, but no interval. The Results quote one of those
means, so the interval belongs with it, and it is formed here from the
per-antigen gains that run already wrote.

Nothing is re-derived. The estimator is `featscore.cluster_mean`, the one
every interval in this work is formed with, and the clustering is the one the
design fixes, the accession on the antigen path. Each mean is recomputed here
and compared, as a string at the precision `increment.txt` prints, against
what that report printed; the run stops and writes nothing if one of them
differs or a count differs, so a reader who holds this file knows the
intervals stand beside the committed figures and not beside a second reading
of them.

An interval on one reading and an interval on a difference of two readings
answer different questions, and nothing here is corrected for having been
measured eleven times: these are intervals, and no test is formed from them.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from episieve import featscore                                 # noqa: E402

PLACES = 6
#: The precision `increment.txt` carries, which the guard compares at.
PRINTED = 4

COLUMNS = ("feature", "n", "clusters", "increment", "ci_low", "ci_high",
           "se", "committed", "source")

SAID = re.compile(r"\s*rsa \+ (\S+)\s+base \S+\s+with \S+\s+gain (\S+)"
                  r".*?antigens (\d+)")


def committed(report):
    """What `increment.txt` prints for each descriptor, and where."""
    out = {}
    for n, line in enumerate(report.read_text(encoding="utf-8").splitlines(),
                             1):
        found = SAID.match(line)
        if found:
            out[found.group(1)] = (found.group(2), int(found.group(3)),
                                   f"analysis/feat/increment.txt:{n}")
    if not out:
        raise SystemExit(f"{report} names no descriptor")
    return out


def gains(table):
    """The per-antigen gains, by descriptor."""
    out = {}
    with table.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(row["feature"], []).append(
                (row["antigen"], float(row["gain"])))
    return out


def checked(feature, got, units, printed, source):
    """One row, with the recomputed mean checked against the printed one."""
    if f"{got['mean']:+.{PRINTED}f}" != printed:
        raise SystemExit(
            f"{feature}: {source} prints {printed} and this run has "
            f"{got['mean']:+.{PRINTED}f}. Nothing was written.")
    if got["n"] != units or got["clusters"] != units:
        raise SystemExit(
            f"{feature}: {source} prints {units} antigens and this run has "
            f"{got['n']} gains over {got['clusters']} accessions. "
            f"Nothing was written.")
    return (feature, str(got["n"]), str(got["clusters"]),
            f"{got['mean']:+.{PLACES}f}", f"{got['lo']:+.{PLACES}f}",
            f"{got['hi']:+.{PLACES}f}", f"{got['se']:.{PLACES}f}",
            printed, source)


def rows(report, table):
    held = gains(table)
    out = []
    for feature, (printed, units, source) in sorted(committed(report).items()):
        if feature not in held:
            raise SystemExit(
                f"{table.name} holds no gains for {feature}, which {source} "
                f"prints. Nothing was written.")
        part = held[feature]
        got = featscore.cluster_mean([g for _, g in part],
                                     [a for a, _ in part])
        out.append(checked(feature, got, units, printed, source))
    return out


def report_lines(found):
    out = ["The increment of each descriptor over relative solvent",
           "accessibility, read on the complex, with a cluster-robust",
           "interval on the accession.", "",
           f"  {'descriptor':<22}{'increment':>11}{'95% CI':>24}"
           f"{'n':>7}{'accessions':>12}"]
    for row in found:
        got = dict(zip(COLUMNS, row))
        span = f"[{got['ci_low']}, {got['ci_high']}]"
        out.append(f"  {got['feature']:<22}{got['increment']:>11}{span:>24}"
                   f"{got['n']:>7}{got['clusters']:>12}")
    out += ["",
            "Every mean above was recomputed from the per-antigen gains and",
            "compared, as a string at the precision the committed report",
            "prints, against what that report printed. All of them agree,",
            "and the counts agree too."]
    return out


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--report", type=Path, default=HERE / "increment.txt")
    ask.add_argument("--gains", type=Path,
                     default=HERE / "increment_gains.tsv")
    ask.add_argument("--out", type=Path, default=HERE)
    ask.add_argument("--quiet", action="store_true")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    found = rows(args.report, args.gains)
    table = args.out / "increment_interval.tsv"
    table.write_text("\n".join(["\t".join(COLUMNS)]
                               + ["\t".join(row) for row in found]) + "\n",
                     encoding="utf-8")
    record = args.out / "increment_interval.txt"
    record.write_text("\n".join(report_lines(found)) + "\n", encoding="utf-8")
    if not args.quiet:
        print(f"{len(found)} intervals measured")
        print(f"written to {table}")
        print(f"written to {record}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
