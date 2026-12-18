# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The three tables the mechanism drawing is made from.

Nothing is measured here. Every row is copied out of a committed output of
the mechanism arm and carries the file and the row it came from, so that a
reader walks from a mark on the page to the line that made it in one step.

  fig5a  what the group compared against holds: the residues of the
         comparison, split by contact, and the part of the non-contact
         group that is not exposed
  fig5b  one line per side, the contrast between the interface and the
         rest of the chain, in each of the two frames
  fig5c  the contrast under each comparison group, with its interval:
         the group as registered, and the exposed group at the published
         threshold, gating the comparison group alone and gating both

The split between the first table and the third is the point of the
drawing. The registered comparison takes the interface against every
residue that carries no contact label, and a third of that group is
buried, so part of what it reports is the difference between a surface
and a core. The first table is that count and the third is what the
comparison says once the group is cut to the exposed residues.

The aggregate rows of the per-side table are not trusted on their own:
this script recomputes the pooled contrast from the sides it writes and
stops if either frame misses the committed figure by more than a unit in
the third decimal.
"""
import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT))

from episieve import featscore                                  # noqa: E402
PER_SIDE = ROOT / "analysis" / "db5" / "db5_mechanism.tsv"
EXPOSED = ROOT / "analysis" / "db5" / "db5_mechanism_exposed.tsv"
RECORD = ROOT / "analysis" / "db5" / "db5_mechanism_exposed.txt"

#: The two readings, and how each is named on the page.
FRAMES = (("bound_single", "bound"), ("free_single", "unbound"))

#: The rows of the exposed table this figure draws, in the order they are
#: drawn, with the name each carries on the page. The threshold is the one
#: Swapna and colleagues take a residue to be exposed at, and the exposure
#: is read in the unbound frame so that one rule cuts both readings.
SHOWN_SETS = (
    ("as committed", "", "", "", "every residue not in contact"),
    ("exposed in the unbound frame", "0.10", "unbound",
     "the comparison group", "exposed residues only"),
    ("exposed in the unbound frame", "0.10", "unbound", "both groups",
     "exposed on both sides"),
)

#: How far the pooled contrast rebuilt from the sides may sit from the
#: committed figure before this script refuses to write the table. The
#: rebuild uses the scoring module's own mean rather than a second copy
#: of it, so what is checked is the table and not the arithmetic.
TOLERANCE = 0.0001


def rows_of(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def comparison_counts():
    """What the registered comparison group holds, from the record."""
    wanted = {
        "residues in the committed comparison": "residues compared",
        "in contact": "in contact",
        "not in contact": "not in contact",
        "not in contact, unbound accessibility 0": "not exposed at all",
    }
    found = {}
    for line in RECORD.read_text(encoding="utf-8").splitlines():
        text = line.strip()
        for cue, name in wanted.items():
            if text.startswith(cue) and text[len(cue):].strip().isdigit():
                found.setdefault(name, int(text[len(cue):].strip()))
    below = None
    for line in RECORD.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0] == "0.10" and parts[1] == "unbound":
            below = int(parts[3])
            break
    if len(found) != 4 or below is None:
        raise SystemExit(f"{RECORD.name}: the counts block did not read")
    kept = found["not in contact"] - below
    return [
        {"group": "in contact", "residues": found["in contact"],
         "note": "the labelled interface", "source": f"{RECORD.name}"},
        {"group": "not in contact", "residues": found["not in contact"],
         "note": "the group as registered", "source": f"{RECORD.name}"},
        {"group": "below the exposure cut", "residues": below,
         "note": f"of which {found['not exposed at all']} carry no "
                 f"accessibility at all", "source": f"{RECORD.name}"},
        {"group": "exposed and not in contact", "residues": kept,
         "note": "the group once the cut is applied",
         "source": f"{RECORD.name}, by subtraction"},
    ]


def per_side():
    """One line per side, the contrast in each frame.

    A side is the row the table carries; a case is the unit the mean is
    clustered on, and both are kept so that the drawing can rebuild the
    committed figure from what it plots.
    """
    held = {}
    for row in rows_of(PER_SIDE):
        if row["unit"] != "side" or not row["diff_mean"]:
            continue
        key = (row["case"], row["side"])
        name = dict(FRAMES).get(row["reading"])
        if name is None:
            continue
        held.setdefault(key, {})[name] = float(row["diff_mean"])
    out = []
    for (case, side), pair in sorted(held.items()):
        if len(pair) != len(FRAMES):
            continue
        out.append({"case": case, "side": side,
                    "bound": f"{pair['bound']:+.4f}",
                    "free": f"{pair['unbound']:+.4f}",
                    "source": f"{PER_SIDE.name}, unit=side"})
    return out


def pooled():
    """The committed pooled contrast, for the check and the third table."""
    out = {}
    for row in rows_of(PER_SIDE):
        if row["unit"] == "all":
            out[dict(FRAMES)[row["reading"]]] = float(row["diff_mean"])
    return out


def sets():
    """The contrast under each comparison group, with its interval."""
    index = {(r["set"], r["threshold"], r["exposure_frame"],
              r["gated_group"], r["reading"]): r for r in rows_of(EXPOSED)}
    out = []
    for name, threshold, frame, gated, shown in SHOWN_SETS:
        for reading, said in FRAMES:
            row = index.get((name, threshold, frame, gated, reading))
            if row is None:
                raise SystemExit(f"{EXPOSED.name}: no row for {shown}, {said}")
            out.append({
                "group": shown, "frame": said,
                "difference": f"{float(row['diff_mean']):+.4f}",
                "low": f"{float(row['ci_lo']):+.4f}",
                "high": f"{float(row['ci_hi']):+.4f}",
                "residues_other": row["n_other"],
                "source": f"{EXPOSED.name}, set={name or 'as committed'}, "
                          f"gated={gated or 'none'}"})
    return out


def check(sides, committed):
    """Refuse to write a table the committed figures do not bear out.

    The committed contrast is the mean over sides clustered on the case,
    not a plain mean over sides: a case contributes two sides and the two
    are not independent. The rebuild is taken with the scoring module's
    own mean so that this check tests the table rather than a second
    implementation of the statistic.
    """
    cases = [row["case"] for row in sides]
    for column, said in (("bound", "bound"), ("free", "unbound")):
        values = [float(row[column]) for row in sides]
        rebuilt = featscore.cluster_mean(values, cases)["mean"]
        want = committed[said]
        if abs(rebuilt - want) > TOLERANCE:
            raise SystemExit(
                f"the sides rebuild {column} as {rebuilt:+.4f} against the "
                f"committed {want:+.4f}; the table was not written")
    return len(sides)


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the tables are written")
    ask.add_argument("--quiet", action="store_true")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    counts, sides, groups = comparison_counts(), per_side(), sets()
    kept = check(sides, pooled())
    written = [write(args.out / "fig5a.tsv", counts),
               write(args.out / "fig5b.tsv", sides),
               write(args.out / "fig5c.tsv", groups)]
    if not args.quiet:
        print(f"a  {len(counts):>4} groups of the comparison")
        print(f"b  {kept:>4} sides, both frames")
        print(f"c  {len(groups):>4} readings over {len(SHOWN_SETS)} groups")
        for path in written:
            print(f"written to {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
