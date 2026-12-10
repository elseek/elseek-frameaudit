# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The antigen set with its one doubly-mapped chain dropped as a pair.

`../db5/fold_check.py` found the antigen path clean at the unit the design
fixed - no accession appears twice - and found one weaker thing that is real:
a single chain of a single entry carries two of the accessions, so two units
of the set are read off one chain's coordinates. `../../docs/rescore_design.md`
specifies the sensitivity for it, added after that audit and marked there as
added after it: drop those two units, keep the set at its full size, report
both figures.

The pair is found here rather than named, so that a second such pair would be
caught instead of ignored.

Two kinds of figure are affected and they are not affected equally, which is
why they are reported apart. A per-antigen AUC is computed on its own antigen
and nothing else, so dropping a unit removes it completely. An incremental
gain is fitted with the scored antigen held out and the rest pooled, so
dropping a unit from the average still leaves it in every other antigen's
training pool; that half of the sensitivity cannot be run from the committed
tables, and the report says so rather than implying a completeness it has not.
"""
import argparse
import collections
import csv
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

from episieve.featscore import binom_two_sided, cluster_mean    # noqa: E402

SUBSET = "every comparable antigen"
#: Corrections to this report, each quoting the line it answers. The wording
#: is not overwritten: it stays where it was published and is answered at the
#: end, which is what a correction is. `report` checks that every quotation
#: still occurs in the text it has just built.
CORRECTIONS = (
    ("where the residue-level records are",
     "needs a refit from the residue-level records, which are not in this "
     "container",
     "True of this repository's own work tree, which holds the per-antigen "
     "tables and not the records they were built from, and wrong about the "
     "machine: the records were found in the scratch directory of the "
     "session that built them, under the same name and layout "
     "`build_features.py` writes and whose root `EPISIEVE_WORK` selects. "
     "The refit has since been run from them and is reported in "
     "`pair_refit.txt`: the two units are taken out of the pool as well as "
     "out of the average, and the same fit is run again with the held-out "
     "set widened to every unit sharing an entry. The half this report "
     "called not run is run there, and this table is left as it was."),
    ("what is still not held",
     "Settling it needs the entry's residue-level mapping, which this "
     "container does not hold",
     "Not corrected, and not the same thing as the line above. That "
     "sentence is about the entry-numbered mapping that would say whether "
     "the two accessions' residue ranges touch. The records the refit used "
     "carry each unit's positions in its own accession's numbering, which "
     "is the frame that cannot answer it, so that question is still open."),
)
#: The paired figures the per-antigen table carries, bound against free.
PAIRED = (("AUC (stratified)", "auc_bound", "auc_free"),
          ("conditional AUC within RSA", "cond_bound", "cond_free"),
          ("partial rho given RSA", "rho_bound", "rho_free"))


def read(path, delimiter="\t"):
    with pathlib.Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def doubled(rows):
    """Chains of the set that carry more than one accession."""
    held = collections.defaultdict(list)
    for row in rows:
        held[(row["pdb"].lower(), row["chain"])].append(row["accession"])
    return {k: sorted(v) for k, v in held.items() if len(v) > 1}


def paired(rows, label, bound, free):
    """One figure's bound mean, free mean, difference, interval and sign test."""
    use = [r for r in rows if r[bound] and r[free]]
    units = [r["accession"] for r in use]
    b = [float(r[bound]) for r in use]
    f = [float(r[free]) for r in use]
    d = [x - y for x, y in zip(b, f)]
    pos = sum(1 for v in d if v > 0)
    neg = sum(1 for v in d if v < 0)
    return {
        "label": label, "n": len(use),
        "bound": cluster_mean(b, units), "free": cluster_mean(f, units),
        "difference": cluster_mean(d, units),
        "pos": pos, "neg": neg, "tie": len(d) - pos - neg,
        "p": binom_two_sided(min(pos, neg), pos + neg)}


def gains(rows, dropped=()):
    """Per-feature mean incremental gain, with the named units left out."""
    held = collections.defaultdict(list)
    for row in rows:
        if row["antigen"] in dropped:
            continue
        held[row["feature"]].append((row["antigen"], float(row["gain"])))
    out = {}
    for feature, items in held.items():
        out[feature] = cluster_mean([v for _, v in items],
                                    [a for a, _ in items])
    return out


def fmt(cell, width=9, places=4):
    value = cell["mean"] if isinstance(cell, dict) else cell
    return f"{value:+{width}.{places}f}"


def report(rows, gain_rows, pair, out_path):
    out = []
    add = out.append
    units = sorted({a for accessions in pair.values() for a in accessions})
    add("The antigen set with its one doubly-mapped chain dropped as a pair")
    add("=" * 70)
    add("")
    add("The audit in `../db5/fold_check.txt` found no accession of this set")
    add("appearing twice, and found one chain of one entry carrying two of")
    add("the accessions. This is the sensitivity for that one pair, as")
    add("`../../docs/rescore_design.md` specifies it. The set is not reduced:")
    add(f"  units in the set                       {len(rows)}")
    add(f"  chains carrying more than one unit     {len(pair)}")
    add(f"  units dropped by the sensitivity       {len(units)}")
    add("")
    add("What the pair actually is")
    add("-" * 70)
    add("")
    for (entry, chain), accessions in sorted(pair.items()):
        add(f"  {entry} chain {chain}")
        for accession in accessions:
            row = next(r for r in rows if r["accession"] == accession)
            add(f"    {accession}  reference {row['ref_pdb']}"
                f"{row['ref_chain']}  state {row['ref_state']}  "
                f"shared residues {row['n_shared']}")
    add("")
    add("READ THAT BEFORE THE FIGURES. The two units share a chain, but they")
    add("are not one measurement entered twice: each has its own reference")
    add("entry, its own unbound coordinates and its own set of shared")
    add("residues. A chain mapping to two accessions over two sequence ranges")
    add("is what a fusion or tagged construct looks like in the mapping, and")
    add("the one thing the two units certainly share is the bound entry.")
    add("")
    add("Whether their residue ranges touch cannot be settled from the")
    add("committed tables: the positions recorded for each unit are numbered")
    add("in that unit's own accession, not in the entry, so the two lists are")
    add("in different frames and comparing them would produce a number that")
    add("means nothing. Settling it needs the entry's residue-level mapping,")
    add("which this container does not hold.")
    add("")
    add("Figures computed on the antigen alone")
    add("-" * 70)
    add("")
    add("Each of these is computed on one antigen's residues, so dropping a")
    add("unit removes it completely and the sensitivity is exact.")
    add("")
    add(f"  {'figure':<30}{'set':>7}{'bound':>9}{'free':>9}"
        f"{'difference':>11}{'95% CI':>22}{'+/-/tie':>16}{'p':>11}")
    kept = [r for r in rows if r["accession"] not in units]
    for label, bound, free in PAIRED:
        for name, use in (("full", rows), ("pair dropped", kept)):
            cell = paired(use, label, bound, free)
            md = cell["difference"]
            add(f"  {label if name == 'full' else '':<30}{cell['n']:7d}"
                f"{fmt(cell['bound'])}{fmt(cell['free'])}"
                f"{fmt(md, 11)}  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
                f"{cell['pos']:6d}/{cell['neg']:4d}/{cell['tie']:4d}"
                f"{cell['p']:11.2e}")
        add("")
    add("  Absolute bound and free values stand beside every difference. The")
    add("  interval is cluster-robust on the unit and the test is the exact")
    add("  two-sided sign test over units, both as the design fixes them; no")
    add("  tolerance and no threshold is introduced here.")
    add("")
    add("Figures fitted across antigens")
    add("-" * 70)
    add("")
    add("The incremental gain of each feature over accessibility is fitted")
    add("with the scored antigen held out and every other antigen pooled.")
    add("Dropping the pair from the average is therefore HALF of the")
    add("sensitivity: it removes the two units from the figure, and leaves")
    add("them in the pool every remaining antigen was fitted on. Removing")
    add("them from the pool as well needs a refit from the residue-level")
    add("records, which are not in this container, so that half is not run")
    add("and is not reported as though it were.")
    add("")
    full, less = gains(gain_rows), gains(gain_rows, dropped=set(units))
    add(f"  {'feature':<24}{'n':>6}{'mean gain':>11}"
        f"{'n':>6}{'mean gain':>11}{'moved by':>11}")
    add(f"  {'':<24}{'full':>6}{'full':>11}{'less':>6}{'less':>11}")
    for feature in sorted(full, key=lambda f: -full[f]["mean"]):
        a, b = full[feature], less[feature]
        add(f"  {feature:<24}{a['n']:6d}{fmt(a, 11)}"
            f"{b['n']:6d}{fmt(b, 11)}{b['mean'] - a['mean']:+11.6f}")
    add("")
    add("  The two units are among the antigens of this larger survey set,")
    add("  not only of the paired set above, which is why the denominators")
    add("  here are not those of the table before it.")
    add("")
    add("Corrections to this report")
    add("-" * 70)
    add("")
    for i, (what, quoted, correction) in enumerate(CORRECTIONS, start=1):
        add(f"  {i}. {what}")
        add(f"     the line as published: \"{quoted}\"")
        for chunk in wrapped(correction, 5):
            add(chunk)
        add("")
    add("  Neither line is removed. Both stand where they were written, and")
    add("  no figure of this report changes: the corrections are about where")
    add("  a file is and what a frame can answer, not about a measurement.")
    add("")
    flat = " ".join(" ".join(out).split())
    for _, quoted, _ in CORRECTIONS:
        if " ".join(quoted.split()) not in flat:
            raise SystemExit("a correction answers a line this report no "
                             "longer carries: " + quoted)
    pathlib.Path(out_path).write_text("\n".join(l.rstrip() for l in out)
                                      + "\n")


def wrapped(text, indent, width=70):
    """Fill to `width`, every line indented by `indent` spaces."""
    lines, line = [], ""
    for word in text.split():
        if line and len(line) + 1 + len(word) > width - indent:
            lines.append(" " * indent + line)
            line = word
        else:
            line = (line + " " + word) if line else word
    if line:
        lines.append(" " * indent + line)
    return lines


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    here = pathlib.Path(__file__).resolve().parent
    ask.add_argument("--table", default=here / "freetable_per_antigen.tsv")
    ask.add_argument("--gains", default=here / "increment_gains.tsv")
    ask.add_argument("--subset", default=SUBSET)
    ask.add_argument("--out", default=here / "pair_sensitivity.txt")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    rows = [r for r in read(args.table) if r["subset"] == args.subset]
    pair = doubled(rows)
    report(rows, read(args.gains), pair, args.out)
    print(f"{len(pair)} chain carrying more than one unit -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
