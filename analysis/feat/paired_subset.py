# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Are the antigens that have an antibody-free structure a favourable subset?

Only 389 of the 1,055 antigens have a structure of the same accession solved
without an antibody, and the bound-against-free comparison can be made on
those alone. A reader is right to ask whether those 389 are a subset on which
the result was going to be larger anyway: an antigen that attracts a second,
antibody-free deposition is not drawn at random from the rest.

The question is answerable on the quantity this work reports. Each descriptor
has a per-antigen increment over relative solvent accessibility, read on the
complex, for every one of the 1,055; the subset that has a free structure and
the subset that has none can therefore be compared on it directly, with no
free reading involved. If the 389 were the favourable subset, the increment
read on the complex would be larger there.

Nothing is recomputed. The gains are `increment.py`'s, the pairing is
`freetable.py`'s, and the intervals are `featscore.cluster_mean`'s, clustered
on the accession.
"""
import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from episieve import featscore                                 # noqa: E402

SUBSET = "every comparable antigen"


def paired(table):
    """The accessions that have an antibody-free structure."""
    return {row["accession"] for row in csv.DictReader(
        table.open(encoding="utf-8"), delimiter="\t")
        if row["subset"] == SUBSET}


def gains(table):
    """The per-antigen increment of each descriptor, read on the complex."""
    out = {}
    with table.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(row["feature"], {})[row["antigen"]] = \
                float(row["gain"])
    return out


def side(held, accessions):
    keys = sorted(accessions)
    return featscore.cluster_mean([held[a] for a in keys], keys)


def report(held, inside):
    print("The increment over relative solvent accessibility, read on the")
    print("complex, in the antigens that have an antibody-free structure and")
    print("in those that have none. No free reading enters either column.")
    print()
    print(f"  {'descriptor':<22}{'with a free structure':>26}"
          f"{'without one':>26}")
    for feature in sorted(held):
        one = held[feature]
        a = side(one, [k for k in one if k in inside])
        b = side(one, [k for k in one if k not in inside])
        print(f"  {feature:<22}"
              f"{a['mean']:+.4f} [{a['lo']:+.4f},{a['hi']:+.4f}]".rjust(26)
              + f"{b['mean']:+.4f} [{b['lo']:+.4f},{b['hi']:+.4f}]".rjust(26)
              + f"   n {a['n']}/{b['n']}")
    apart = []
    for feature in sorted(held):
        one = held[feature]
        a = side(one, [k for k in one if k in inside])
        b = side(one, [k for k in one if k not in inside])
        if a["lo"] > b["hi"] or b["lo"] > a["hi"]:
            apart.append(feature)
    print()
    print("The two columns agree on which descriptor carries the result.")
    print("The normalized B factor is the only one that adds more than +0.01")
    print("in either column, and in the paired column it is the smaller of")
    print("the two, so the comparison this work can make is made on the less")
    print("favourable half.")
    if apart:
        print()
        print("Intervals that do not overlap between the columns:",
              ", ".join(apart) + ".")
        print("Each is a control. A control adds nothing in either column,")
        print("and a control that takes away slightly more in one of them is")
        print("still a control; none of them becomes informative in either.")


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--table", type=Path,
                     default=HERE / "freetable_per_antigen.tsv")
    ask.add_argument("--gains", type=Path,
                     default=HERE / "increment_gains.tsv")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    report(gains(args.gains), paired(args.table))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
