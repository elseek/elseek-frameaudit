# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The frame audit: what a residue-level predictor loses when the antibody goes.

A structure-based epitope predictor is normally read on coordinates that
were solved with an antibody bound, because that is what defines the
label. The audit reads the same predictor on the same antigens in a
second frame, one in which no antibody is present, and reports the
difference taken inside each antigen.

It takes a table of per-antigen areas, one row per antigen, with the
area in each frame. It computes nothing a reader cannot check:

  the two means       the predictor's area in each frame
  the difference      bound less free, taken inside each antigen, so
                      that an antigen that is easy in both frames
                      cannot carry the mean
  its interval        the 95% interval of the cluster-robust mean,
                      clustered on the antigen
  its test            the exact two-sided sign test over antigens,
                      ties set aside

No step draws a random number, so the interval and the P value are the
same on every run.

The audit does not fit anything and does not touch the predictor. It
answers one question: of the area a predictor reports, how much is
present only while the antibody is there.

Two preconditions belong to the measurement and not to this file. The
predictor must first return a figure its own authors published, within
a band fixed before either value is computed; and between the two
readings of an antigen the only thing that may change is the coordinate
file, so the predictor is handed the antigen chain alone in both.

    python3 analysis/frameaudit.py TABLE.tsv
    python3 analysis/frameaudit.py TABLE.tsv --where method=scannet
    python3 analysis/frameaudit.py TABLE.tsv --remove accessions.txt

The table needs a column naming the antigen and a column for each
frame's area; the names are read from the header and can be given on
the command line when they differ. Rows whose area is missing in either
frame are dropped, and the count of those dropped is reported, because
a predictor that fails on one frame more than the other would otherwise
leave no trace.
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from episieve import featscore                                   # noqa: E402

#: The scorer that the rest of this work uses. Loaded rather than
#: reimplemented, so that the audit and the measurement cannot drift.
SCORE = ROOT / "analysis" / "db5" / "score.py"

#: Column names the audit will accept without being told. The first
#: match in each group wins.
ANTIGEN = ("accession", "antigen", "case", "cluster")
BOUND = ("auc_bound", "bound", "area_bound")
FREE = ("auc_free", "free", "area_free")
#: The measured difference, where the table carries it. Preferred over
#: subtracting the two areas, which a table often rounds for printing.
DIFF = ("drop", "difference", "delta")


def scoring():
    """The committed scorer, as a module."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("db5score", SCORE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def column(header, names, given, what):
    """The column to read, from the command line or from the header."""
    if given:
        if given not in header:
            raise SystemExit(f"frameaudit: no column {given!r}; "
                             f"the table has {', '.join(header)}")
        return given
    for name in names:
        if name in header:
            return name
    raise SystemExit(f"frameaudit: no column for the {what}; tried "
                     f"{', '.join(names)}, and the table has "
                     f"{', '.join(header)}")


def fold(rows, *, key, state, bound_value, free_value, area):
    """One row per unit, from a table that holds one row per frame.

    A table scored frame by frame carries a column saying which frame a
    row is, and more than one row for a unit where a unit has several
    parts. The parts of a unit are averaged inside each frame first, so
    that a unit with two parts does not count twice, which is what the
    scorer does and what the clustering below assumes.
    """
    sides = {}
    for row in rows:
        which = row.get(state)
        if which not in (bound_value, free_value):
            continue
        try:
            value = float(row[area])
        except (TypeError, ValueError):
            continue
        sides.setdefault(row[key], {bound_value: [], free_value: []})
        sides[row[key]][which].append(value)
    out = []
    for unit, got in sides.items():
        if not got[bound_value] or not got[free_value]:
            continue
        b = sum(got[bound_value]) / len(got[bound_value])
        f = sum(got[free_value]) / len(got[free_value])
        out.append({key: unit, "__bound": f"{b!r}", "__free": f"{f!r}"})
    return out, len(sides) - len(out)


def read(path, *, antigen=None, bound=None, free=None, where=None,
         remove_by=None, state=None, bound_value="bound",
         free_value="free", area="auc"):
    """The antigen, the two areas, one row each, missing values dropped."""
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit(f"frameaudit: {path} holds no rows")
    header = list(rows[0])
    if where:
        key, _, value = where.partition("=")
        if key not in header:
            raise SystemExit(f"frameaudit: no column {key!r}; "
                             f"the table has {', '.join(header)}")
        rows = [r for r in rows if r[key] == value]
        if not rows:
            raise SystemExit(f"frameaudit: no row has {where}")
    folded = 0
    if state:
        ka = column(header, ANTIGEN, antigen, "antigen")
        if state not in header:
            raise SystemExit(f"frameaudit: no column {state!r}; "
                             f"the table has {', '.join(header)}")
        if area not in header:
            raise SystemExit(f"frameaudit: no column {area!r} to read "
                             f"the area from")
        rows, folded = fold(rows, key=ka, state=state,
                            bound_value=bound_value, free_value=free_value,
                            area=area)
        if not rows:
            raise SystemExit("frameaudit: no unit has a row in both frames")
        header = list(rows[0])
        bound, free, remove_by = "__bound", "__free", None
    ka = column(header, ANTIGEN, antigen, "antigen")
    kb = column(header, BOUND, bound, "bound area")
    kf = column(header, FREE, free, "antibody-free area")
    kr = ka if remove_by is None else column(header, (remove_by,), remove_by,
                                             "removal key")
    kd = next((n for n in DIFF if n in header), None)
    kept, dropped = [], 0
    for row in rows:
        try:
            b, f = float(row[kb]), float(row[kf])
        except (TypeError, ValueError):
            dropped += 1
            continue
        try:
            d = float(row[kd]) if kd else b - f
        except (TypeError, ValueError):
            d = b - f
        kept.append((row[ka], b, f, row[kr], d))
    return kept, dropped + folded, (ka, kb, kf, kd)


def audit(rows):
    """The two means, the within-antigen difference, its interval and test."""
    db5 = scoring()
    antigens = [r[0] for r in rows]
    bound = [r[1] for r in rows]
    free = [r[2] for r in rows]
    diffs = [r[4] for r in rows]
    est = featscore.cluster_mean(diffs, antigens)
    pos, neg, tie, p = db5.sign_test(diffs)
    return {
        "antigens": len(rows),
        "bound": sum(bound) / len(bound),
        "free": sum(free) / len(free),
        "drop": est["mean"], "lo": est["lo"], "hi": est["hi"],
        "down": pos, "up": neg, "tie": tie, "p": p,
    }


def report(got, *, name, dropped, removed=None):
    """The audit, as the lines a reader checks against the table."""
    out = [f"== {name} ==", ""]
    out.append(f"antigens                 {got['antigens']}")
    if dropped:
        out.append(f"rows dropped, no area    {dropped}")
    if removed is not None:
        out.append(f"antigens removed         {removed}")
    out.append("")
    out.append(f"area, bound coordinates  {got['bound']:.4f}")
    out.append(f"area, antibody-free      {got['free']:.4f}")
    out.append("")
    out.append(f"drop, within antigen     {got['drop']:+.4f}")
    out.append(f"  95% interval           {got['lo']:+.4f} to {got['hi']:+.4f}")
    out.append(f"  antigens down / up     {got['down']} / {got['up']}"
               + (f"  ({got['tie']} tied)" if got["tie"] else ""))
    out.append(f"  sign test, two-sided   {got['p']:.2e}   (uncorrected; "
               f"correct it where\n{' ':25}several audits form a family)")
    return "\n".join(out)


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="What a predictor loses when the antibody goes.")
    ap.add_argument("table", type=Path,
                    help="per-antigen areas, tab-separated, one row per antigen")
    ap.add_argument("--name", default=None,
                    help="what to call this audit in the report")
    ap.add_argument("--remove", type=Path, default=None,
                    help="a file of antigen names, one per line, to leave out; "
                         "use it to drop a predictor's own training antigens")
    ap.add_argument("--antigen", default=None, help="the antigen column")
    ap.add_argument("--bound", default=None, help="the bound area column")
    ap.add_argument("--free", default=None, help="the antibody-free area column")
    ap.add_argument("--remove-by", default=None, metavar="COLUMN",
                    help="the column --remove matches on; the antigen column "
                         "by default, but a training list usually names the "
                         "structure, so give that column instead")
    ap.add_argument("--state", default=None, metavar="COLUMN",
                    help="for a table that holds one row per frame: the "
                         "column saying which frame a row is. The parts of "
                         "a unit are averaged inside each frame first")
    ap.add_argument("--bound-value", default="bound", metavar="VALUE",
                    help="what that column holds for the bound frame")
    ap.add_argument("--free-value", default="free", metavar="VALUE",
                    help="what it holds for the antibody-free frame")
    ap.add_argument("--area", default="auc", metavar="COLUMN",
                    help="the area column, with --state")
    ap.add_argument("--where", default=None, metavar="COLUMN=VALUE",
                    help="keep only the rows whose COLUMN holds VALUE; use it "
                         "when one table carries more than one predictor")
    ap.add_argument("--out", type=Path, default=None,
                    help="write the report here as well as to the screen")
    args = ap.parse_args(argv)

    rows, dropped, cols = read(args.table, antigen=args.antigen,
                               bound=args.bound, free=args.free,
                               where=args.where, remove_by=args.remove_by,
                               state=args.state, bound_value=args.bound_value,
                               free_value=args.free_value, area=args.area)
    removed = None
    if args.remove:
        names = {line.strip().lower() for line in
                 args.remove.read_text(encoding="utf-8").splitlines()
                 if line.strip()}
        before = len(rows)
        rows = [r for r in rows if str(r[3]).lower() not in names]
        removed = before - len(rows)
    if len(rows) < 2:
        raise SystemExit("frameaudit: fewer than two antigens are left")

    name = args.name or args.table.stem
    text = report(audit(rows), name=name, dropped=dropped, removed=removed)
    named = ", ".join(c for c in cols if c)
    text += (f"\n\nread from {args.table.name}, columns {named}\n")
    if cols[3] is None:
        text += ("the table carries no difference column, so the difference "
                 "is the two areas subtracted\n")
    print(text)
    if args.out:
        args.out.write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
