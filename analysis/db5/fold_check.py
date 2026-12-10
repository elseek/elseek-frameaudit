# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Whether the held-out unit of each incremental fit is big enough.

Both incremental statistics in this work are fitted with something held out
and evaluated on it. The statistic is only out of sample if the thing held out
takes all of itself with it. If a protein appears in the held-out unit and
also, through some other unit, in the pool the fit is made on, then the fit
has seen the held-out protein's coordinates and its feature values, and the
figure is not what it is reported to be.

This checks that condition on both paths, by identifier alone, and changes
nothing. No scoring code is touched and no figure is recomputed.

By identifier alone is a real limit and it cuts one way. Two entries of the
same protein under different codes are not matched here, and neither are
homologues, so what this finds is a floor. It cannot find less leakage than
there is.
"""
import argparse
import collections
import csv
import pathlib
import sys


def read(path, delimiter="\t"):
    with pathlib.Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def antigen_path(table, subset):
    """The fold key of the antigen fit, and whether it is ever repeated."""
    rows = [r for r in read(table) if r["subset"] == subset]
    keyed = collections.Counter(r["accession"] for r in rows)
    chains = collections.defaultdict(set)
    entries = collections.defaultdict(set)
    for row in rows:
        chains[(row["pdb"].lower(), row["chain"])].add(row["accession"])
        entries[row["pdb"].lower()].add(row["accession"])
    return {
        "units": len(rows),
        "repeated_units": [k for k, v in keyed.items() if v > 1],
        "shared_chain": {k: sorted(v) for k, v in chains.items()
                         if len(v) > 1},
        "shared_entry": {k: sorted(v) for k, v in entries.items()
                         if len(v) > 1},
        "distinct_reference": len({(r["ref_pdb"].lower(), r["ref_chain"])
                                   for r in rows}),
    }


def benchmark_path(table, arm):
    """The fold key of the benchmark fit, and every protein that outlives it."""
    rows = [r for r in read(table) if r["arm"] == arm]
    cases = {r["case"] for r in rows}
    touched = collections.defaultdict(set)
    for row in rows:
        for entry, chains, side in (
                (row["bound_pdb"], row["bound_chains"], "bound"),
                (row["unbound_pdb"], row["unbound_chains"], "unbound")):
            if not entry:
                continue
            for letter in chains:
                touched[(side, entry.lower(), letter)].add(row["case"])
    recurring = {k: sorted(v) for k, v in touched.items() if len(v) > 1}
    affected = sorted({c for v in recurring.values() for c in v})

    #: Cases linked into one set when they share a chain. A set larger than
    #: one is a group the fold should not have split.
    parent = {c: c for c in cases}

    def find(item):
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    for members in recurring.values():
        first = members[0]
        for other in members[1:]:
            a, b = find(first), find(other)
            if a != b:
                parent[a] = b
    grouped = collections.defaultdict(list)
    for case in cases:
        grouped[find(case)].append(case)
    sets = sorted((sorted(v) for v in grouped.values()),
                  key=lambda v: (-len(v), v))
    return {
        "cases": len(cases), "sides": len(rows),
        "recurring": recurring, "affected": affected,
        "linked": [s for s in sets if len(s) > 1],
        "alone": sum(1 for s in sets if len(s) == 1),
        "flagged_sides": sum(1 for r in rows
                             if r.get("scop_redundant") == "1"),
    }


def report(antigen, bench, out_path):
    out = []
    add = out.append
    add("Is the held-out unit of each incremental fit big enough?")
    add("=" * 58)
    add("")
    add("A leave-one-out figure is out of sample only if the unit held out")
    add("takes all of itself with it. If the held-out protein's coordinates")
    add("also sit in the pool the fit is made on, under some other unit, the")
    add("fit has already seen them.")
    add("")
    add("Counted by identifier alone, so it is a floor: a second entry of the")
    add("same protein under another code is not matched, and neither is a")
    add("homologue. This cannot find less leakage than there is.")
    add("")
    add("The antigen fit")
    add("-" * 58)
    add("")
    add("Fold key: the accession. The fit for an antigen pools the residues")
    add("of every other antigen, one frame each, and features come from one")
    add("representative entry per antigen - the entry showing the most of the")
    add("antigen, resolution breaking the tie.")
    add("")
    add(f"  units, one a fold                      {antigen['units']}")
    add(f"  units appearing more than once         "
        f"{len(antigen['repeated_units'])}")
    add(f"  distinct references across the set     "
        f"{antigen['distinct_reference']}")
    add("")
    if not antigen["repeated_units"]:
        add("No accession appears twice, so no antigen is split across the")
        add("fold boundary. One representative entry a unit means there is no")
        add("second entry of the same antigen left in the pool. AT THE UNIT")
        add("THE DESIGN FIXED, THIS PATH IS CLEAN.")
    else:
        add("An accession appears more than once, so the same antigen is on")
        add("both sides of a fold boundary. THIS IS LEAKAGE:")
        for unit in antigen["repeated_units"]:
            add(f"  {unit}")
    add("")
    add("Two weaker forms are reported because they are real and small.")
    add("")
    add(f"  one entry carrying two accessions      "
        f"{len(antigen['shared_entry'])}")
    add(f"  one chain carrying two accessions      "
        f"{len(antigen['shared_chain'])}")
    add("")
    for (entry, chain), accessions in sorted(antigen["shared_chain"].items()):
        add(f"  {entry} chain {chain}: {', '.join(accessions)}")
    if antigen["shared_chain"]:
        add("")
        add("For that pair the two units are read off the SAME coordinates.")
        add("Hold one out and the other is still in the pool, carrying")
        add("identical feature values on identical residues, with labels of")
        add("its own. It is one pair in the set and it is named, not dropped.")
        add("The entries sharing a crystal on different chains are weaker")
        add("still: one crystal, but two separate sets of coordinates.")
    add("")
    add("The benchmark fit")
    add("-" * 58)
    add("")
    add("Fold key: the case. Both sides of a case are held out together,")
    add("because the two sides share a bound complex and a label set.")
    add("")
    add(f"  cases, one a fold                      {bench['cases']}")
    add(f"  sides                                  {bench['sides']}")
    add(f"  chains recurring in more than one case {len(bench['recurring'])}")
    add(f"  cases touched by a recurring chain     {len(bench['affected'])}")
    add(f"  cases sharing no chain with another    {bench['alone']}")
    add("")
    if bench["recurring"]:
        add("THIS IS LEAKAGE, AND IT IS NOT MARGINAL. The fold holds out a")
        add("case. Proteins outlive the case: the same chain of the same")
        add("entry is a member of several cases, so holding out one of them")
        add("leaves that chain's coordinates and feature values in the pool")
        add("through the others.")
        add("")
        add("Every chain that recurs, with the cases it belongs to:")
        add("")
        for (side, entry, chain), members in sorted(
                bench["recurring"].items(), key=lambda kv: (-len(kv[1]),
                                                            kv[0])):
            add(f"  {side:<8s} {entry}{chain}  in {len(members)} cases: "
                + ", ".join(members))
        add("")
        add("Cases linked into one group by a shared chain. A group larger")
        add("than one is a group the fold had no business splitting:")
        add("")
        for group in bench["linked"]:
            add(f"  {len(group)}: " + ", ".join(group))
        add("")
        add(f"The benchmark's own redundancy flag marks "
            f"{bench['flagged_sides']} sides. It is a different notion and")
        add("does not capture this: a flag for family-level redundancy is not")
        add("a record of which chains are literally the same file.")
        add("")
        add("WHAT THIS IS AND IS NOT. The code does what the design")
        add("pre-registered: it says the scored case is held out, and the")
        add("scored case is held out. So this is not a departure from the")
        add("design - it is the design's unit being smaller than the thing it")
        add("needed to be. Enlarging the unit now, with the figures already")
        add("computed, would be a change made after seeing results, which")
        add("this work does not do on its own initiative.")
        add("")
        add("What bears on how much it matters, stated without being used as")
        add("an excuse: the fitted object is a logistic over two or three")
        add("columns pooled across every other case, so its capacity to carry")
        add("one protein's identity is small, and the recurring chains enter")
        add("that pool with labels from a different partner. That makes the")
        add("leakage mild in kind. It does not make the figure out of sample,")
        add("and the size of the effect has not been measured here.")
    else:
        add("No chain recurs across cases, so no protein outlives its fold.")
    add("")
    add("What this check does not cover")
    add("-" * 58)
    add("")
    add("Sequence similarity. Two different entries of one protein, and any")
    add("pair of homologues, are invisible to identifier matching. No")
    add("identity threshold was applied, because choosing one now, with the")
    add("figures in hand, would be a new free parameter. The consequence is")
    add("that every count above is a lower bound.")
    add("")
    pathlib.Path(out_path).write_text(
        "\n".join(line.rstrip() for line in out) + "\n")
    return bool(antigen["repeated_units"]) or bool(bench["recurring"])


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--antigens", required=True)
    ask.add_argument("--subset", default="every comparable antigen")
    ask.add_argument("--components", required=True)
    ask.add_argument("--arm", default="main")
    ask.add_argument("--out", required=True)
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    antigen = antigen_path(args.antigens, args.subset)
    bench = benchmark_path(args.components, args.arm)
    leaks = report(antigen, bench, args.out)
    print("LEAKAGE FOUND" if leaks else "no leakage found at this resolution")
    return 1 if leaks else 0


if __name__ == "__main__":
    sys.exit(main())
