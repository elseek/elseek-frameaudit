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
import gzip
import pathlib
import sys

#: The strata the unbound-reference classification resolved, as
#: `../../docs/db5_design.md` fixes them. A side outside these three is not in
#: any reported table, so it is not in any count taken here either.
KNOWN = ("apo", "homo_oligomer", "hetero")
#: The two reading pairs the tables print, in the design's order.
READINGS = (("bound_single", "free_single"),
            ("bound_component", "free_assembly"))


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


def reported_cases(path):
    """The case set each feature is reported on, rebuilt from the committed table.

    The per-side increments carry the columns the design filters on, so the
    denominator of every printed table can be recovered here without touching
    the scoring code or recomputing a figure: the main arm, no generated
    assembly, a resolved stratum, and a case counted only where both readings
    of a pair give it a value. That intersection is the one `score.compare`
    takes, which is why these counts are the ones in the tables.
    """
    with gzip.open(path, "rt") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    keep = [r for r in rows if r["arm"] == "main" and r["generated"] == "0"
            and r["stratum"] in KNOWN]
    seen = collections.defaultdict(set)
    for row in keep:
        seen[(row["feature"], row["reading"])].add(row["case"])
    out = {}
    for feature in sorted({r["feature"] for r in keep}):
        for bound, free in READINGS:
            out[(feature, bound)] = sorted(seen[(feature, bound)]
                                           & seen[(feature, free)])
    return out


def benchmark_path(table, arm, keep_cases=None):
    """The fold key of the benchmark fit, and every protein that outlives it.

    `keep_cases`, when given, restricts the audit to one reported set, so that
    the counts are taken on the cases a table is actually computed on rather
    than on the whole arm.
    """
    rows = [r for r in read(table) if r["arm"] == arm
            and (keep_cases is None or r["case"] in keep_cases)]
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
    linked = [s for s in sets if len(s) > 1]

    #: Which side of the case the recurrence sits on. A chain of the bound
    #: complex is read as the bound reading; a chain of the unbound reference
    #: is read as the free one. This records that assignment and nothing
    #: beyond it.
    chains_by_side = collections.defaultdict(list)
    cases_by_side = collections.defaultdict(set)
    for key, members in recurring.items():
        chains_by_side[key[0]].append(key)
        cases_by_side[key[0]].update(members)
    groups = []
    for group in linked:
        held = set(group)
        chains = sorted(k for k, v in recurring.items()
                        if held & set(v))
        groups.append({
            "cases": group,
            "sides": sorted({k[0] for k in chains}),
            "chains": chains,
        })
    return {
        "cases": len(cases), "sides": len(rows),
        "recurring": recurring, "affected": affected,
        "linked": linked,
        "alone": sum(1 for s in sets if len(s) == 1),
        "flagged_sides": sum(1 for r in rows
                             if r.get("scop_redundant") == "1"),
        "chains_by_side": {k: sorted(v) for k, v in chains_by_side.items()},
        "cases_by_side": {k: sorted(v) for k, v in cases_by_side.items()},
        "both_sides": sorted(set(cases_by_side.get("bound", ()))
                             & set(cases_by_side.get("unbound", ()))),
        "groups": groups,
    }


def side_block(bench):
    """Which side of the case each recurrence sits on, counted and no more."""
    out = []
    add = out.append
    bound = bench["chains_by_side"].get("bound", [])
    unbound = bench["chains_by_side"].get("unbound", [])
    cases_bound = bench["cases_by_side"].get("bound", [])
    cases_unbound = bench["cases_by_side"].get("unbound", [])
    add("Which side the recurrence sits on")
    add("")
    add("Each case holds two structures: the bound complex, which the bound")
    add("reading is taken from, and the unbound reference, which the free")
    add("reading is taken from. A recurring chain belongs to one of the two,")
    add("so it belongs to one of the two readings. That assignment is")
    add("recorded here and nothing is concluded from it: which way a")
    add("one-sided recurrence would move a bound-minus-free difference is")
    add("not inferred, and no figure was read to write this section.")
    add("")
    add(f"  recurring chains on the bound side     {len(bound)}")
    add(f"  recurring chains on the unbound side   {len(unbound)}")
    add(f"  cases touched on the bound side        {len(cases_bound)}")
    add(f"  cases touched on the unbound side      {len(cases_unbound)}")
    add(f"  cases touched on both sides            {len(bench['both_sides'])}")
    add("")
    add("  the reading each of them belongs to:")
    add("")
    for side, reading in (("bound", "the bound reading"),
                          ("unbound", "the free reading")):
        keys = bench["chains_by_side"].get(side, [])
        if not keys:
            add(f"  {side:<9s}{'none':<12s}-> {reading}")
            continue
        add(f"  {side:<9s}{str(len(keys)) + ' chains':<12s}-> {reading}")
        for _, entry, chain in keys:
            add(f"           {entry}{chain}")
    add("")
    add("Which side linked each group of cases:")
    add("")
    for group in bench["groups"]:
        many = len(group["chains"])
        add(f"  {len(group['cases'])}: " + ", ".join(group["cases"]))
        add(f"     linked by: {', '.join(group['sides'])}"
            f"  ({many} chain{'s' if many != 1 else ''})")
    add("")
    both = [g for g in bench["groups"] if len(g["sides"]) > 1]
    only = {}
    for side in ("bound", "unbound"):
        only[side] = [g for g in bench["groups"] if g["sides"] == [side]]
    add(f"  groups linked by an unbound chain alone  {len(only['unbound'])}")
    add(f"  groups linked by a bound chain alone     {len(only['bound'])}")
    add(f"  groups linked on both sides              {len(both)}")
    add("")
    return out


def set_block(per_set):
    """The same audit taken on the case sets the tables are computed on."""
    out = []
    add = out.append
    add("The same audit on the sets the tables report")
    add("-" * 58)
    add("")
    add("The counts above are over the whole main arm. The printed tables")
    add("are not: a feature is reported on the cases where both readings")
    add("give it a value, and a chain whose B column holds one value")
    add("throughout yields no within-chain z score, so `bfactor_z` has a")
    add("smaller set than the other ten. The audit is therefore taken again")
    add("on each reported set. The whole-arm figure stays above as context,")
    add("because it is the arm the sets are drawn from, not a set any table")
    add("is computed on.")
    add("")
    add(f"  {'set':<34}{'cases':>7}{'chains':>8}{'touched':>9}"
        f"{'groups':>8}  group sizes")
    for label, audit in per_set:
        sizes = ",".join(str(len(g)) for g in audit["linked"])
        add(f"  {label:<34}{audit['cases']:7d}"
            f"{len(audit['recurring']):8d}{len(audit['affected']):9d}"
            f"{len(audit['linked']):8d}  {sizes or '-'}")
    add("")
    add("  chains:  chains appearing in more than one case of the set")
    add("  touched: cases those chains belong to")
    add("  groups:  cases linked into one set by a shared chain, counting")
    add("           only sets of more than one case")
    add("")
    for label, audit in per_set:
        add(f"  -- {label} --")
        for key, members in sorted(audit["recurring"].items(),
                                   key=lambda kv: (-len(kv[1]), kv[0])):
            add(f"     {key[0]:<8s} {key[1]}{key[2]}  "
                f"in {len(members)} cases: " + ", ".join(members))
        if not audit["recurring"]:
            add("     no chain recurs in this set")
        add("")
        add(f"     bound-side chains {len(audit['chains_by_side'].get('bound', []))}"
            f"   unbound-side chains "
            f"{len(audit['chains_by_side'].get('unbound', []))}")
        add(f"     cases touched on the bound side "
            f"{len(audit['cases_by_side'].get('bound', []))}"
            f"   on the unbound side "
            f"{len(audit['cases_by_side'].get('unbound', []))}")
        add("")
    return out


def report(antigen, bench, out_path, per_set=()):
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
        out.extend(side_block(bench))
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
    if per_set:
        out.extend(set_block(per_set))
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
    ask.add_argument("--increments",
                     help="the committed per-side increments, so that the "
                          "audit can be taken again on the case set each "
                          "table is actually computed on")
    ask.add_argument("--out", required=True)
    return ask


def named_sets(increments, reading="bound_single"):
    """The reported sets, labelled, with the features sharing one set merged."""
    cases = reported_cases(increments)
    grouped = collections.defaultdict(list)
    for (feature, which), members in cases.items():
        if which != reading:
            continue
        grouped[tuple(members)].append(feature)
    out = []
    for members, features in grouped.items():
        if len(features) == 1:
            label = f"{features[0]}, {len(members)} cases"
        else:
            label = f"the other {len(features)}, {len(members)} cases"
        out.append((label, sorted(features), sorted(members)))
    return sorted(out, key=lambda item: (len(item[1]), item[0]))


def main(argv=None):
    args = parser().parse_args(argv)
    antigen = antigen_path(args.antigens, args.subset)
    bench = benchmark_path(args.components, args.arm)
    per_set = []
    if args.increments:
        for label, _, members in named_sets(args.increments):
            per_set.append((label, benchmark_path(args.components, args.arm,
                                                  keep_cases=set(members))))
    leaks = report(antigen, bench, args.out, per_set=per_set)
    print("LEAKAGE FOUND" if leaks else "no leakage found at this resolution")
    return 1 if leaks else 0


if __name__ == "__main__":
    sys.exit(main())
