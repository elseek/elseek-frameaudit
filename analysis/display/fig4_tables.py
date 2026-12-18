# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The four tables the benchmark drawing is made from, copied from the report.

Nothing is measured here. Three of the four tables are copied out of
`analysis/db5/db5_tables.txt`, each from a heading of its own, and every row
carries the heading it came from so that a reader walks from a mark on the
page to the line that made it in one step.

  fig4a  one line per case for the subject descriptor, the only table of
         the two that is not a copy
  fig4b  the drop on each part of the benchmark, from three headings: the
         difficulty classes, the strata of the unbound reference, and the
         antibody arm scored on its own

The eleven descriptors' two readings on this benchmark are NOT written here.
They are already drawn, in the third part of the second figure, out of a
table read from the same heading of the same report. A figure that drew them
again would put one measurement on the page twice, so this one carries what
that part cannot: the spread over cases behind the mean, and the mean on
each part of the benchmark.

The fourth table, `fig4c`, is a mean over the two sides of each case taken
from the committed per-side table, because the report prints no per-case
line. That mean is not trusted on its own: this script recomputes the
report's own bound, free and drop from it and stops if any of the three
misses the printed figure by more than a unit in the fourth decimal. So the
aggregation is checked against the committed report before it is written.
"""
import argparse
import csv
import importlib.util
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
REPORT = ROOT / "analysis" / "db5" / "db5_tables.txt"
PER_SIDE = ROOT / "analysis" / "db5" / "db5_increments.tsv.gz"

#: The headings read, with the column header under each quoted whole. The
#: report carries thirteen tables and a row of the wrong one would otherwise
#: go unnoticed.
MAIN = "== bound_single against free_single =="
MAIN_HEADER = ("feature bound free drop 95% CI of drop of gap +/-/tie p "
               "p Holm cases sides residues")
HARD = "== by difficulty class, main arm (dose-response) =="
HARD_HEADER = "feature Rigid-body Medium Difficulty Difficult"
STRAT = "== by stratum of the unbound reference, main arm =="
STRAT_HEADER = "feature drop 95% CI of drop cases sides residues"
ARM = "== antibody arm, for comparison with the antibody-antigen study =="
ARM_HEADER = "feature bound free drop 95% CI of drop cases sides residues"

#: The subject of this work, and the ten it is read against.
SUBJECT = "bfactor_z"
#: How each descriptor is named on the page. The report names them as the
#: code does; a drawing names them as the writing does.
SHOWN = {
    "bfactor_z": "normalized B factor",
    "ellipsoid_pi": "ellipsoid protrusion",
    "cx": "contact index",
    "hse_up": "half-sphere, up",
    "hse_down": "half-sphere, down",
    "hse_discotope2": "half-sphere, weighted",
    "parker": "hydrophilicity",
    "emini": "accessibility",
    "flexibility": "flexibility",
    "kolaskar_tongaonkar": "antigenicity",
    "chou_fasman_turn": "turn propensity",
}

#: The reading each frame is taken from. Both are the isolated chain, which
#: is what the antigen path reads too.
BOUND, FREE = "bound_single", "free_single"
#: The module that produced the report. Its own `read_table`, `by`, `pick`
#: and `per_case` are called here rather than rewritten, so that the subset
#: this table is built on is the subset the report was built on and cannot
#: drift from it.
SCORE = ROOT / "analysis" / "db5" / "score.py"


def scoring():
    spec = importlib.util.spec_from_file_location("db5score", SCORE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

#: What a row of the fourth table stands for, in the order it is drawn.
PARTS = (("all", "every case"),
         ("difficulty", "Rigid-body"), ("difficulty", "Medium"),
         ("difficulty", "Difficult"),
         ("interface", "apo"), ("interface", "homo_oligomer"),
         ("interface", "hetero"),
         ("antibody", "the antibody arm"))

NUMBER = re.compile(r"[-+]\d+\.\d+")
BRACKET = re.compile(r"\[\s*([-+][\d.]+),\s*([-+][\d.]+)\s*\]")
#: `+0.0934 [112] +0.076,+0.110`, which a split on whitespace would break.
DOSE = re.compile(r"([-+][\d.]+)\s*\[\s*(\d+)\]\s*([-+][\d.]+),([-+][\d.]+)")


def lines_under(heading, header=None, indent=2):
    """The rows under one heading, with the column header checked whole."""
    if not REPORT.exists():
        raise SystemExit(f"{REPORT} is not there; "
                         f"`analysis/db5/score.py` writes it")
    text = REPORT.read_text().splitlines()
    try:
        at = text.index(heading)
    except ValueError:
        raise SystemExit(f"{REPORT.name} carries no line {heading!r}; the "
                         f"report has moved and this script will not guess "
                         f"which table it meant")
    out, checked = [], header is None
    for line in text[at + 1:]:
        if line.startswith("== "):
            break
        if not line.strip():
            continue
        if re.match(r"\s*--\s*\S+\s*--\s*$", line):
            out.append(line)             # a section of its own inside a table
            continue
        if not checked:
            found = " ".join(line.split())
            if found != " ".join(header.split()):
                raise SystemExit(
                    f"under {heading!r} the column header is\n  {found}\n"
                    f"and this script was written against\n  "
                    f"{' '.join(header.split())}\nso the table has changed "
                    f"shape and is not read")
            checked = True
            continue
        out.append(line)
    return out


def main_rows():
    """The eleven descriptors, each frame and the drop between them."""
    both, drop = [], []
    for line in lines_under(MAIN, MAIN_HEADER):
        name = line.split()[0]
        if name not in SHOWN:
            continue
        low, high = BRACKET.search(line).groups()
        rest = BRACKET.sub(" ", line).split()
        counts = re.search(r"(\d+)/\s*(\d+)/\s*(\d+)", line).groups()
        tail = line.split("]", 1)[1].split()
        p, p_holm = tail[4], tail[5]
        both.append({"feature": name, "shown": SHOWN[name],
                     "bound": rest[1], "free": rest[2],
                     "subject": "yes" if name == SUBJECT else "no",
                     "source": f"{REPORT.name}, {MAIN}"})
        drop.append({"feature": name, "shown": SHOWN[name], "drop": rest[3],
                     "low": low, "high": high,
                     "dropped": counts[0], "rose": counts[1],
                     "tied": counts[2], "p": p, "p_holm": p_holm,
                     "cases": tail[-3], "sides": tail[-2],
                     "subject": "yes" if name == SUBJECT else "no",
                     "source": f"{REPORT.name}, {MAIN}"})
    order = {row["feature"]: float(row["drop"]) for row in drop}
    both.sort(key=lambda r: -order[r["feature"]])
    drop.sort(key=lambda r: -float(r["drop"]))
    return both, drop


def parts():
    """The drop on each part of the benchmark, from three headings."""
    found = {}
    for line in lines_under(HARD, HARD_HEADER):
        if line.split()[0] != SUBJECT:
            continue
        for (said, _), got in zip((("difficulty", n) for n in
                                   ("Rigid-body", "Medium", "Difficult")),
                                  DOSE.finditer(line)):
            drop, n, low, high = got.groups()
            name = ("Rigid-body", "Medium", "Difficult")[
                len([k for k in found if k[0] == "difficulty"])]
            found[("difficulty", name)] = (n, drop, low, high,
                                           f"{REPORT.name}, {HARD}")
    stratum = None
    for line in lines_under(STRAT, STRAT_HEADER, indent=5):
        said = re.match(r"\s*--\s*(\S+)\s*--", line)
        if said:
            stratum = said.group(1)
            continue
        fields = line.split()
        if not fields or fields[0] != SUBJECT:
            continue
        low, high = BRACKET.search(line).groups()
        rest = BRACKET.sub(" ", line).split()
        found[("interface", stratum)] = (rest[2], rest[1], low, high,
                                         f"{REPORT.name}, {STRAT}")
    for line in lines_under(ARM, ARM_HEADER):
        if line.split()[0] != SUBJECT:
            continue
        low, high = BRACKET.search(line).groups()
        rest = BRACKET.sub(" ", line).split()
        found[("antibody", "the antibody arm")] = (
            rest[4], rest[3], low, high, f"{REPORT.name}, {ARM}")
    whole = next(r for r in main_rows()[1] if r["feature"] == SUBJECT)
    found[("all", "every case")] = (whole["cases"], whole["drop"],
                                    whole["low"], whole["high"],
                                    whole["source"])
    rows = []
    for group, name in PARTS:
        if (group, name) not in found:
            raise SystemExit(
                f"the report carries no row for {name!r} of {group!r}; "
                f"it carries " + "; ".join(f"{a}/{b}" for a, b in found))
        n, drop, low, high, source = found[(group, name)]
        rows.append({"group": group, "set": name, "cases": n, "drop": drop,
                     "low": low, "high": high, "source": source})
    return rows


def per_case(check):
    """One line per case for the subject, by the report's own code.

    The report prints no per-case line, so this is the one table of the four
    that is not a copy. It is not rebuilt here either: `analysis/db5/score.py`
    reads the committed per-side table, takes the subset the design fixes and
    averages the sides of a case, and those four calls are what runs below.
    The result is then checked against the report, on the denominators the
    report uses -- each frame over the sides, the drop over the cases.
    """
    db5 = scoring()
    index = db5.by(db5.read_table(PER_SIDE))
    rb, rf = db5.pick(index[(SUBJECT, BOUND)]), db5.pick(index[(SUBJECT, FREE)])
    cb, cf = db5.per_case(rb), db5.per_case(rf)
    shared = sorted(set(cb) & set(cf))
    rows = [{"case": case, "bound": f"{cb[case]:+.6f}",
             "free": f"{cf[case]:+.6f}",
             "drop": f"{cb[case] - cf[case]:+.6f}",
             "source": f"{PER_SIDE.name}, by {SCORE.name}'s own pick and "
                       f"per_case"} for case in shared]
    got = {"cases": len(shared), "sides": len(rb),
           "bound": db5.summarise(rb)["mean"], "free": db5.summarise(rf)["mean"],
           "drop": db5.cluster_mean([cb[c] - cf[c] for c in shared],
                                    shared)["mean"]}
    for name in ("bound", "free", "drop"):
        said = float(check[name])
        if abs(got[name] - said) > 1.1e-4:
            raise SystemExit(
                f"the per-case table does not reproduce the report: its "
                f"{name} is {got[name]:+.6f} against {said:+.4f} printed "
                f"under {MAIN}. The report has been rebuilt from other "
                f"records, and the drawing is not made from it")
    for name, said in (("cases", check["cases"]), ("sides", check["sides"])):
        if got[name] != int(said):
            raise SystemExit(f"the per-case table holds {got[name]} {name} "
                             f"and the report prints {said}")
    return rows, got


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
    both, drop = main_rows()
    subject = next(r for r in drop if r["feature"] == SUBJECT)
    bound = next(r for r in both if r["feature"] == SUBJECT)
    cases, got = per_case({"bound": bound["bound"], "free": bound["free"],
                           "drop": subject["drop"], "cases": subject["cases"],
                           "sides": subject["sides"]})
    for name, rows in (("fig4a", cases), ("fig4b", parts())):
        print(f"{name}.tsv  {write(out / f'{name}.tsv', rows)} rows")
    print(f"the per-case table reproduces the report: bound {got['bound']:+.4f},"
          f" free {got['free']:+.4f}, drop {got['drop']:+.4f}, "
          f"{got['cases']} cases")


if __name__ == "__main__":
    raise SystemExit(main())
