# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What the per-residue identity rule costs, counted from the two label tables.

The figure this prints was in `../data/footprints/README.md` with no output
behind it. It is not the surface gate's situation, and the difference is the
whole point of the distinction: the gate's arm reads a work directory no
committed script can build, while this is a pair of row counts over two
tables the repository holds. Nothing here needs a coordinate cache, a
network or the work directory, so a reviewer can rerun it in a second and
get the digits in the document.

It had passed the claims audit all the same, because that audit matches a
number in a document against a number written in an output file, and a count
of rows is not written anywhere in the file it counts. A measurement whose
inputs are committed and whose script is not is traceable in principle and
untraceable in practice; committing the script and its output is what closes
the gap, rather than deleting the measurement.
"""
import csv
import sys
from pathlib import Path

SET = Path(__file__).resolve().parents[1] / "data" / "footprints"
SETS = ("sensitivity", "primary")


def rows(name):
    table = SET / f"footprints_{name}.tsv"
    with table.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def residues(row):
    return [r for r in row["residues"].split(",") if r]


def transferred(row):
    """A footprint read through a relative's accession, not the antigen's.

    The per-residue rule only ever applies to these: a footprint read in the
    antigen's own frame has every residue identical to itself, so the two
    sets hold it unchanged and it cannot contribute to the cost.
    """
    return row["from"] != row["accession"]


def counts(name):
    table = rows(name)
    moved = [r for r in table if transferred(r)]
    return {
        "footprints": len(table),
        "transferred footprints": len(moved),
        "residue positions of transferred footprints":
            sum(len(residues(r)) for r in moved),
        "distinct positive residues":
            len({(r["antigen"], x) for r in table for x in residues(r)}),
    }


def main():
    measured = {name: counts(name) for name in SETS}
    width = max(len(k) for k in measured["primary"])
    print("what the per-residue identity rule costs, from "
          "data/footprints/footprints_{sensitivity,primary}.tsv")
    print(f"{'':{width}}  {'sensitivity':>12}  {'primary':>9}  {'kept':>7}")
    for key in measured["primary"]:
        a, b = measured["sensitivity"][key], measured["primary"][key]
        print(f"{key:{width}}  {a:12}  {b:9}  {100 * b / a:6.1f}%")

    sens, prim = rows("sensitivity"), rows("primary")
    moved = [r for r in sens if transferred(r)]
    print()
    print(f"footprints read in the antigen's own frame: "
          f"{len(sens) - len(moved)}")
    print(f"transferred footprints losing every position: "
          f"{sum(1 for r in prim if transferred(r) and not residues(r))}")

    # Where the loss sits. "Identical in both sets" is a property of the
    # antigen's residue set, not of whether it was transferred into: an
    # antigen whose transferred footprints are fully conserved is identical
    # in both as surely as one with no transferred footprint at all, and
    # counting only the latter understates it.
    def per_antigen(table):
        out = {}
        for row in table:
            out.setdefault(row["antigen"], set()).update(residues(row))
        return out

    before, after = per_antigen(sens), per_antigen(prim)
    same = sorted(k for k in before if before[k] == after[k])
    touched = {r["antigen"] for r in moved}
    print(f"antigens in the set: {len(before)}, "
          f"with a transferred footprint: {len(touched)}")
    print(f"antigens whose residue set is identical in both: {len(same)} "
          f"({len([k for k in same if k in touched])} of them transferred "
          f"into, wholly conserved)")
    print("  " + ", ".join(same))

    print()
    print("the transferred footprints the rule cuts hardest:")
    for row in sorted(prim, key=lambda r: len(residues(r)))[:40]:
        if not transferred(row) or len(residues(row)) > 3:
            continue
        was = next(r for r in sens if r["antigen"] == row["antigen"]
                   and r["footprint"] == row["footprint"])
        print(f"  {row['antigen']:22} {row['footprint']:>12}  "
              f"{len(residues(was)):4} -> {len(residues(row)):3} residues"
              f"   agreement {row['agreement']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
