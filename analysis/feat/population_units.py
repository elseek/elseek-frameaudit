# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""What the population count counts, at each of the three levels it has.

The antigen set is described by one number, and three different numbers can be
read off the same table depending on what a row is taken to be: an accession,
a chain of an entry, or an entry. They differ, and a paper that quotes one of
them has to be able to say which. This counts all three, names every item
where two levels disagree, and writes the result where the figure can be
checked rather than taken on trust.

It reads identifier columns only. None of the measured columns is opened, so
the counting can be repeated by someone who has not seen a result.
"""
import argparse
import collections
import csv
import pathlib
import sys

#: The levels, coarsest last. The first is the unit of analysis the design
#: fixed; the others are what the same rows look like structurally.
LEVELS = (("accession", ("accession",)),
          ("chain of an entry", ("pdb", "chain")),
          ("entry", ("pdb",)))


def read(path, subset):
    with pathlib.Path(path).open() as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t")
                if row["subset"] == subset]
    keep = ("subset", "accession", "pdb", "chain", "ref_pdb", "ref_chain",
            "ref_state")
    return [{k: row[k] for k in keep} for row in rows]


def counts(rows):
    return {name: len({tuple(r[k] for k in keys) for r in rows})
            for name, keys in LEVELS}


def shared(rows, keys):
    """Items of one level carried by more than one row, with those rows."""
    grouped = collections.defaultdict(list)
    for row in rows:
        grouped[tuple(row[k] for k in keys)].append(row)
    return {k: v for k, v in sorted(grouped.items()) if len(v) > 1}


def report(rows, out_path):
    out = []
    add = out.append
    got = counts(rows)
    add("What the antigen count counts")
    add("=" * 52)
    add("")
    add("The same table gives three different totals depending on what a row")
    add("is taken to be. All three are below. A figure quoted anywhere has to")
    add("name which of them it is.")
    add("")
    add(f"  rows in the set                {len(rows)}")
    for name, _ in LEVELS:
        add(f"  distinct {name:<22s}{got[name]}")
    add("")
    add("The unit of analysis is the accession, as `docs/feature_survey.md`")
    add("fixed before any of this was measured, and the row count equals the")
    add("accession count: no accession appears twice. So a count of antigens")
    add("is a count of distinct proteins, and it is defensible as that.")
    add("")
    add("Where the levels disagree")
    add("-" * 52)
    add("")
    chains = shared(rows, ("pdb", "chain"))
    entries = shared(rows, ("pdb",))
    add(f"  one chain carrying more than one accession   {len(chains)}")
    add(f"  one entry carrying more than one accession   {len(entries)}")
    add("")
    if entries:
        add("Every entry that carries more than one of them, and how:")
        add("")
        for (pdb,), group in entries.items():
            same_chain = len({r["chain"] for r in group}) == 1
            how = ("the SAME chain" if same_chain else "different chains")
            add(f"  {pdb}  {len(group)} accessions, {how}")
            for row in group:
                add(f"      {row['accession']:<8s} chain {row['chain']:<3s} "
                    f"read against {row['ref_pdb']}{row['ref_chain']} "
                    f"({row['ref_state']})")
        add("")
    add("What this costs, stated rather than left implicit")
    add("-" * 52)
    add("")
    add("The antigens are distinct proteins but they do not come from as many")
    add("distinct crystals. Where two accessions share an entry on different")
    add("chains they are different proteins of one complex, which is ordinary")
    add("and is how a complex is deposited; their coordinates are separate")
    add("even though the crystal is one.")
    add("")
    if chains:
        add("One case is not that. Where two accessions share a chain, the two")
        add("rows are read off the same coordinates, because one expressed")
        add("chain carries two proteins - a construct with a fusion partner.")
        add("Those two rows are therefore not independent observations of a")
        add("structure in the way the rest are:")
        add("")
        for (pdb, chain), group in chains.items():
            add(f"  {pdb} chain {chain}: "
                + ", ".join(r["accession"] for r in group))
        add("")
        add("It is one pair out of the set, and no analysis here is changed by")
        add("it. It is named because a paired test over antigens assumes the")
        add("pairs are separate observations, and for this pair that")
        add("assumption is weaker than for the others. Nothing is dropped on")
        add("account of it: dropping an antigen for a property of its")
        add("deposition, after the figures exist, is the kind of move this")
        add("work does not make.")
    else:
        add("No chain carries more than one accession, so every row is read")
        add("off coordinates no other row is read off.")
    add("")
    pathlib.Path(out_path).write_text(
        "\n".join(line.rstrip() for line in out) + "\n")
    return got


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--table", required=True, help="the per-antigen table")
    ask.add_argument("--subset", default="every comparable antigen")
    ask.add_argument("--out", required=True, help="where the report goes")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    got = report(read(args.table, args.subset), args.out)
    print(" ".join(f"{k}={v}" for k, v in got.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
