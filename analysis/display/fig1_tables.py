# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The table the result panel of the first drawing is drawn from.

Nothing here measures anything. Panel **c** of the first drawing reads the same values
the three-frame panel reads, so this table is `fig2a.tsv` with one column added: which of
its rows the three markers are drawn from, and which of them the grey band is
taken over. Every row keeps the file and the line it was copied from, which
`fig2_tables.py` put there.

The panel draws the subject descriptor once in each of the three frames, with
its interval, and a band spanning every value the ten controls take in any of
the three. A reader who holds this file can recompute both: the markers are
the three rows marked `subject`, and the band is the smallest and largest
`increment` over the rows marked `control`.

Panels **a** and **b** of the first drawing draw coordinates and no measured value, so
they have no source data; the entries they draw are named in the legend.
"""
import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent

#: The descriptor the work is about. Every other row of the table is a
#: control, and the band is taken over those.
SUBJECT = "bfactor_z"

READ = HERE / "fig2a.tsv"

COLUMNS = ("role", "feature", "frame", "n_antigens", "increment", "ci_low",
           "ci_high", "source", "ci_source")


def rows(path):
    """`fig2a.tsv`'s rows, each told apart as the subject or a control."""
    lines = [l for l in path.read_text(encoding="utf-8").splitlines()
             if l.strip() and not l.startswith("#")]
    head = lines[0].split("\t")
    for want in COLUMNS[1:]:
        if want not in head:
            raise SystemExit(f"{path.name} has no column {want!r}")
    out = []
    for line in lines[1:]:
        got = dict(zip(head, line.split("\t")))
        role = "subject" if got["feature"] == SUBJECT else "control"
        out.append([role] + [got[c] for c in COLUMNS[1:]])
    marked = sum(1 for r in out if r[0] == "subject")
    if marked != 3:
        raise SystemExit(f"{path.name} holds {marked} rows for {SUBJECT}, "
                         f"where the panel draws three")
    return out


def band(out):
    """The smallest and largest value the controls take, in any frame."""
    held = [float(r[4]) for r in out if r[0] == "control"]
    return min(held), max(held)


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE)
    ask.add_argument("--quiet", action="store_true")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    out = rows(READ)
    path = args.out / "fig1c.tsv"
    with path.open("w", encoding="utf-8", newline="") as fh:
        write = csv.writer(fh, delimiter="\t", lineterminator="\n")
        write.writerow(COLUMNS)
        write.writerows(out)
    if not args.quiet:
        low, high = band(out)
        print(f"fig1c.tsv  {len(out)} rows "
              f"({sum(1 for r in out if r[0] == 'subject')} subject, "
              f"{sum(1 for r in out if r[0] == 'control')} control)")
        print(f"  the band the controls span: {low:+.4f} to {high:+.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
