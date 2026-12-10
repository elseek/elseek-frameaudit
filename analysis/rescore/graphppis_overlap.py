# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Counting how much of GraphPPIS's training set we are about to score on.

`docs/rescore_design.md` requires training-set membership to be checkable
before a published predictor's scores are used, because a predictor that was
fitted on an entry has seen that entry's interface and will look better on it
for a reason that has nothing to do with what we are measuring.

The count here is by identifier only: an entry matches when the four-character
entry code matches, and a chain matches when the code and the chain letter
both match. No sequence-identity threshold is applied, deliberately. A
threshold would be a new free parameter chosen after the sets were in hand,
and the design forbids introducing one; it would also be the kind of choice
that quietly moves a result. The cost of refusing it is stated plainly in the
report: a relative of a training protein under a different entry code is not
counted, so every number here is a floor and not an estimate.

Three sets are compared against the training set. Our own antigens, each with
the reference structure it is compared against, because both are structures we
score. The docking benchmark's main arm, as the second comparison the design
adds, counting bound and unbound structures separately since they are
different entries. And the method's own held-out sets, which are not a
training-set question at all but are reported alongside so that a reader can
see the whole intersection rather than the part that happens to be awkward.

Run it with the directory holding the method's distributed dataset files. It
needs nothing but the standard library.
"""
import argparse
import collections
import pathlib
import pickle
import sys

#: The method's own splits. The first is what it was fitted on, including
#: whatever it held back fold by fold; the rest it reports on.
FITTED = "Train_335"
HELD_OUT = ("Test_60", "Test_315", "UBtest_31")


def chains_of(path):
    """Entry-and-chain identifiers from one distributed dataset file."""
    with open(path, "rb") as handle:
        return sorted(pickle.load(handle))


def split(identifier):
    """An identifier like an entry code followed by one chain letter."""
    return identifier[:4].lower(), identifier[4:]


def read_table(path, columns):
    """Rows of a tab-separated table, as dictionaries, for named columns."""
    lines = pathlib.Path(path).read_text().splitlines()
    head = lines[0].split("\t")
    index = {name: head.index(name) for name in columns}
    out = []
    for line in lines[1:]:
        if not line.strip():
            continue
        cells = line.split("\t")
        out.append({name: cells[i] for name, i in index.items()})
    return out


def our_antigens(path, subset):
    """The antigen structures we score, and the references we score them against.

    Only identifier columns are read. The table also carries measured figures
    and this does not touch them: the overlap has to be countable without
    anyone having seen a result.
    """
    rows = read_table(path, ("subset", "pdb", "chain", "ref_pdb", "ref_chain"))
    antigen, reference = set(), set()
    for row in rows:
        if row["subset"] != subset:
            continue
        antigen.add((row["pdb"].lower(), row["chain"]))
        if row["ref_pdb"]:
            reference.add((row["ref_pdb"].lower(), row["ref_chain"]))
    return antigen, reference


def benchmark(path, arm):
    """Bound and unbound structures of one arm of the docking benchmark."""
    rows = read_table(path, ("case", "arm", "bound_pdb", "bound_chains",
                             "unbound_pdb", "unbound_chains"))
    bound, unbound, cases = set(), set(), set()
    for row in rows:
        if row["arm"] != arm:
            continue
        cases.add(row["case"])
        for letter in row["bound_chains"]:
            bound.add((row["bound_pdb"].lower(), letter))
        if row["unbound_pdb"]:
            for letter in row["unbound_chains"]:
                unbound.add((row["unbound_pdb"].lower(), letter))
    return cases, bound, unbound


def partners(held, fitted):
    """Chains of the fitted set sharing an entry with a held-out chain.

    Two chains of one crystal are usually unrelated in sequence, so a split
    made on sequence identity can put one in training and the other in a test
    set without breaking its own rule. They are still the two sides of one
    interface, which is worth being able to see.
    """
    by_entry = collections.defaultdict(list)
    for identifier in fitted:
        entry, chain = split(identifier)
        by_entry[entry].append(chain)
    out = []
    for identifier in sorted(held):
        entry, chain = split(identifier)
        if entry in by_entry and chain not in by_entry[entry]:
            out.append((identifier, [f"{entry}{c}" for c in
                                     sorted(by_entry[entry])]))
    return out


def compare(ours, fitted):
    """Chain-level and entry-level intersections, and what they consist of."""
    fitted_chains = {split(i) for i in fitted}
    fitted_entries = {entry for entry, _ in fitted_chains}
    chain_hits = sorted(ours & fitted_chains)
    entry_hits = sorted({e for e, _ in ours} & fitted_entries)
    #: An entry both sides hold, but on a chain only one of them holds. This is
    #: the interesting middle case: the same crystal, a different chain of it.
    other_chain = sorted(e for e in entry_hits
                         if not any(h == e for h, _ in chain_hits))
    return {"chains": chain_hits, "entries": entry_hits,
            "other_chain": other_chain}


def report(found, out_path):
    out = []
    add = out.append
    add("How much of GraphPPIS's training set we are about to score on")
    add("=" * 62)
    add("")
    add("The design will not let a published predictor's scores be used here")
    add("until this is on the record. A predictor fitted on an entry has")
    add("already seen that entry's interface, and will do better on it for a")
    add("reason that is not the one being measured.")
    add("")
    add("HOW THIS COUNTS, AND WHAT THAT COSTS. Identifiers only. An entry")
    add("matches when the four-character code matches; a chain matches when")
    add("the code and the chain letter both match. No sequence-identity")
    add("threshold is applied, because a threshold would be a new free")
    add("parameter chosen with the sets already in hand, and the design")
    add("forbids adding one after the fact. The price is that a close")
    add("relative of a training protein, deposited under a different code, is")
    add("not counted here at all. SO EVERY COUNT BELOW IS A FLOOR, NOT AN")
    add("ESTIMATE, and the true overlap at the level of sequence similarity")
    add("is larger by an unknown amount. Nothing in this work treats these")
    add("counts as the whole of the overlap.")
    add("")
    add("The sets")
    add("-" * 62)
    add("")
    add(f"  the method was fitted on          "
        f"{found['fitted_chains']} chains in "
        f"{found['fitted_entries']} entries")
    add(f"  our antigens                      "
        f"{found['antigen_chains']} chains in "
        f"{found['antigen_entries']} entries")
    add(f"  the references we compare against  "
        f"{found['reference_chains']} chains in "
        f"{found['reference_entries']} entries")
    add(f"  benchmark main arm                "
        f"{found['cases']} cases; "
        f"{found['bound_chains']} bound chains, "
        f"{found['unbound_chains']} unbound chains")
    add("")
    add("The fitted set is the method's training file, which is also what its")
    add("cross-validation folds were cut from, so it covers both training and")
    add("validation. The benchmark arm is the one the design adds as a second")
    add("comparison; its bound and unbound structures are different entries")
    add("and are counted separately.")
    add("")
    add("The overlap")
    add("-" * 62)
    add("")
    add(f"  {'set compared with the fitted set':<36s} {'chain':>6s}  "
        f"{'entry':>6s}  {'entry, other chain':>18s}")
    for label, key in found["order"]:
        hit = found["overlap"][key]
        add(f"  {label:<36s} {len(hit['chains']):>6d}  "
            f"{len(hit['entries']):>6d}  {len(hit['other_chain']):>18d}")
    add("")
    add("The last column is an entry both sets hold, on a chain only one of")
    add("them holds: the same crystal, a different chain. It is reported")
    add("apart because it is neither clean nor plainly contaminated, and")
    add("because whoever reads this should decide about it rather than have")
    add("it folded into one of the other two columns.")
    add("")
    for label, key in found["order"]:
        hit = found["overlap"][key]
        if not hit["entries"]:
            add(f"{label}: no entry in common.")
            add("")
            continue
        add(f"{label}:")
        if hit["chains"]:
            add("  same entry and chain: "
                + ", ".join(f"{e}{c}" for e, c in hit["chains"]))
        else:
            add("  same entry and chain: none")
        if hit["other_chain"]:
            add("  same entry, other chain: " + ", ".join(hit["other_chain"]))
        add("")
    add("An asymmetry in the benchmark arm")
    add("-" * 62)
    add("")
    bound = found["overlap"]["bound"]
    unbound = found["overlap"]["unbound"]
    add(f"  bound structures sharing an entry with the fitted set    "
        f"{len(bound['entries'])}")
    add(f"  unbound structures sharing an entry with the fitted set  "
        f"{len(unbound['entries'])}")
    add("")
    if bound["entries"] and not unbound["entries"]:
        add("THIS MATTERS AND IS NOT A DETAIL. The measurement this arm is")
        add("for is a difference within each case, one structure against the")
        add("other. The overlap falls entirely on one side of that")
        add("difference. If being in the fitted set helps a structure's")
        add("score, it helps only the side it lands on, and the difference")
        add("inherits the help with a sign. An overlap spread evenly across")
        add("both sides would largely cancel in a within-case difference;")
        add("this one cannot.")
        add("")
        add("So for this arm the overlap-removed analysis is not a formality.")
        add("It is reported beside the full-set result, as the design")
        add("requires, and the direction above is stated with it so that a")
        add("reader can see which way the full-set figure would be pushed.")
    else:
        add("The overlap does not fall on one side of the within-case")
        add("difference only, so it is not biased by side in the way a")
        add("one-sided overlap would be.")
    add("")
    add("How the method's own split was made")
    add("-" * 62)
    add("")
    pairs = found["partners"]
    add(f"For {len(pairs)} of the method's first held-out set, a chain of the")
    add("SAME crystal is in the file it was fitted on, under a different")
    add("chain letter. The first few, held-out chain first:")
    add("")
    for identifier, others in pairs[:6]:
        add(f"  {identifier:<8s} held out,  fitted on {', '.join(others)}")
    add("")
    add("This does not break the rule such splits are usually made on. Two")
    add("chains of one crystal are normally unrelated in sequence, so a")
    add("split by sequence identity can separate them and still call itself")
    add("non-redundant. What it does mean is narrower and worth saying: the")
    add("two chains of a complex are the two faces of one interface, so for")
    add("most of that set the model had already seen the other side of the")
    add("very contact it was asked about.")
    add("")
    add("Recorded here because it bears on one thing only - whether an")
    add("absolute figure of theirs is the right yardstick for an absolute")
    add("figure of ours. It is a reason to keep the primary measurement a")
    add("difference measured within one antigen, which is what the design")
    add("already makes it, and not a reason to discount their work or to")
    add("change anything about how it was reproduced.")
    add("")
    add("What follows from it")
    add("-" * 62)
    add("")
    total = sum(len(found["overlap"][k]["entries"]) for _, k in found["order"]
                if k in ("antigen", "reference", "bound", "unbound"))
    if total == 0:
        add("Not one entry of the fitted set appears in our antigens, in the")
        add("references they are compared against, or in either side of the")
        add("benchmark arm. At the level this can check, there is no")
        add("training-set membership to correct for, and the design's")
        add("overlap-removed sensitivity analysis has nothing to remove.")
        add("")
        add("That is a weaker statement than it sounds and the reason is the")
        add("one given above: identifier matching cannot see a relative under")
        add("another code. The design's record of that limit stands, and this")
        add("result does not retire it.")
    else:
        add("Entries of the fitted set do appear in what we score. Under the")
        add("design the primary analysis stays on the full set and an")
        add("overlap-removed analysis is reported beside it as a sensitivity,")
        add("with the entries above named. Neither replaces the other and the")
        add("full-set result is not quietly dropped in favour of the cleaner")
        add("one.")
    add("")
    add("The method's own held-out sets are in the table for completeness.")
    add("An overlap there is not a training-set problem; it would matter only")
    add("if a published figure of theirs were being reused as though it were")
    add("a measurement of ours, which it is not.")
    add("")
    pathlib.Path(out_path).write_text(
        "\n".join(line.rstrip() for line in out) + "\n")


def run(args):
    datasets = pathlib.Path(args.datasets)
    fitted = chains_of(datasets / f"{FITTED}.pkl")
    antigen, reference = our_antigens(args.antigens, args.subset)
    cases, bound, unbound = benchmark(args.benchmark, args.arm)
    overlap = {"antigen": compare(antigen, fitted),
               "reference": compare(reference, fitted),
               "bound": compare(bound, fitted),
               "unbound": compare(unbound, fitted)}
    order = [("our antigens", "antigen"),
             ("the references we compare against", "reference"),
             ("benchmark main arm, bound", "bound"),
             ("benchmark main arm, unbound", "unbound")]
    for name in HELD_OUT:
        held = {split(i) for i in chains_of(datasets / f"{name}.pkl")}
        overlap[name] = compare(held, fitted)
        order.append((f"the method's own {name}", name))
    fitted_chains = {split(i) for i in fitted}
    return {
        "overlap": overlap, "order": order,
        "partners": partners(chains_of(datasets / f"{HELD_OUT[0]}.pkl"), fitted),
        "fitted_chains": len(fitted), "cases": len(cases),
        "fitted_entries": len({e for e, _ in fitted_chains}),
        "antigen_chains": len(antigen),
        "antigen_entries": len({e for e, _ in antigen}),
        "reference_chains": len(reference),
        "reference_entries": len({e for e, _ in reference}),
        "bound_chains": len(bound), "unbound_chains": len(unbound),
    }


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--datasets", required=True,
                     help="directory holding the method's dataset files")
    ask.add_argument("--antigens", required=True,
                     help="our per-antigen table")
    ask.add_argument("--subset", default="every comparable antigen",
                     help="which subset of that table to count")
    ask.add_argument("--benchmark", required=True,
                     help="the docking benchmark's component table")
    ask.add_argument("--arm", default="main", help="which arm to count")
    ask.add_argument("--out", required=True, help="where the report goes")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    found = run(args)
    report(found, args.out)
    counted = collections.Counter(
        {k: len(v["entries"]) for k, v in found["overlap"].items()})
    print(" ".join(f"{k}={n}" for k, n in sorted(counted.items())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
