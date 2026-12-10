# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The half of the pair sensitivity that needs the residue-level records.

`pair_sensitivity.py` could drop the two units of the doubly-mapped chain
from the average of the incremental gains, because the committed per-antigen
table holds one gain per antigen. It could not drop them from the pool each
remaining antigen was fitted on, because that needs a refit from the
residue-level records, and it said so rather than implying a completeness it
had not. This file is that refit.

ONE THING CHANGES, in each of the two runs below. The corpus, the mask, the
labels, the feature orientations, the ridge, the held-out-antigen rule and
the cluster-robust mean are `increment2.py`'s and are used by calling its own
builder, so the set fitted here is the set that produced the committed table
by construction rather than by resemblance.

  the pair run        the two units of the doubly-mapped chain are out of the
                      pool as well as out of the average
  the component run   each antigen is scored by a fit that excludes every
                      unit sharing its entry, not only itself

NEITHER IS A CORRECTION OF THE COMMITTED FIGURE. The pre-registered unit is
the accession and the pre-registered pool is every other accession; both
stay as they are, are read back from the committed table rather than
recomputed, and are printed beside the sensitivity in every row.

The component run is the antigen path's counterpart of the sensitivity
`../db5/fold_sensitivity.py` runs on the benchmark arm. The audit found the
antigen path clean at the unit the design fixed - no accession appears twice
- so what it removes is a weaker kind of sharing: two accessions read off one
entry, which on the larger survey set this fit runs over is commoner than on
the comparable set the audit counted.

*Into* `pair_refit.tsv` and `pair_refit.txt`.
"""
import argparse
import collections
import importlib.util
import json
import os
import pathlib
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from episieve import featscore                                  # noqa: E402
from episieve.featscore import (_finite, cluster_mean,           # noqa: E402
                                logistic_fit, logistic_score, roc_auc)

WORK = pathlib.Path(os.environ.get("EPISIEVE_WORK") or ROOT / "work")
BASE = "rsa"
WORKERS = int(os.environ.get("REFIT_WORKERS", "4"))

DATA = []
GROUPS = {}
DROPPED = ()


def module_from(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def frames_of(data, extra):
    """The per-antigen design matrices, exactly as `incremental_auc` builds
    them: same mask, same orientation, same finiteness rule."""
    names = [BASE, extra]
    out = []
    for d in data:
        if any(n not in d.values for n in names):
            continue
        sel = d.mask(stratified=True)
        cols = np.column_stack([d.oriented(n) for n in names])
        keep = sel & _finite(*[cols[:, i] for i in range(cols.shape[1])])
        y = np.asarray(d.epitope, bool)[keep]
        if not y.sum() or not (~y).sum():
            continue
        out.append((d.antigen, cols[keep], y))
    return out


def grouped_auc(frames, group_of, ridge=1.0):
    """`incremental_auc` with the held-out set widened from the antigen to
    its group. Identical in every other respect, including the ridge."""
    if len(frames) < 3:
        return []
    out = []
    for i, (name, cols, y) in enumerate(frames):
        mine = group_of.get(name, name)
        others = [f for j, f in enumerate(frames)
                  if j != i and group_of.get(f[0], f[0]) != mine]
        if len(others) < 2:
            continue
        tx = np.vstack([f[1] for f in others])
        ty = np.concatenate([f[2] for f in others]).astype(float)
        w_base = logistic_fit(tx[:, :1], ty, ridge=ridge)
        w_full = logistic_fit(tx, ty, ridge=ridge)
        out.append((name, roc_auc(logistic_score(cols[:, :1], w_base), y),
                    roc_auc(logistic_score(cols, w_full), y)))
    return out


def one(job):
    """One feature, one run. Returns the per-antigen rows."""
    extra, run = job
    t0 = time.time()
    if run == "pair":
        kept = [d for d in DATA if d.antigen not in DROPPED]
        rows = featscore.incremental_auc(kept, [BASE], extra, stratified=True)
    else:
        rows = grouped_auc(frames_of(DATA, extra), GROUPS)
    return extra, run, rows, round(time.time() - t0, 1)


def components(data):
    """Units sharing an entry, as one group each. A chain carrying two units
    is inside such a group already, since one chain is one entry."""
    by_entry = collections.defaultdict(set)
    for d in data:
        by_entry[d.pdb_id.lower()].add(d.antigen)
    group_of, size = {}, {}
    for entry, units in by_entry.items():
        if len(units) < 2:
            continue
        for unit in units:
            group_of[unit] = entry
        size[entry] = len(units)
    return group_of, size


def doubled_chains(data):
    by_chain = collections.defaultdict(set)
    for d in data:
        by_chain[(d.pdb_id.lower(), d.chain)].add(d.antigen)
    return {k: sorted(v) for k, v in by_chain.items() if len(v) > 1}


def committed_gains(path, dropped=()):
    """Mean gain per feature from the committed table, cluster-robust on the
    antigen, with the named units left out of the average."""
    held = collections.defaultdict(list)
    with pathlib.Path(path).open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if row["antigen"] in dropped:
                continue
            held[row["feature"]].append((row["antigen"], float(row["gain"])))
    return {f: (len(v), cluster_mean([g for _, g in v], [a for a, _ in v]))
            for f, v in held.items()}


def measured(rows):
    """Mean gain of one run, cluster-robust on the antigen."""
    gains = [(name, full - base) for name, base, full in rows]
    if not gains:
        return 0, None
    return len(gains), cluster_mean([g for _, g in gains],
                                    [a for a, _ in gains])


def mean_of(cell):
    return cell["mean"] if isinstance(cell, dict) else cell


def wrapped(text, indent, width=72):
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


def report(results, full, less, pair_chains, sizes, records, size_bytes):
    out = []
    add = out.append
    add("The pair sensitivity refitted, and the same fit by component")
    add("=" * 70)
    add("")
    out.extend(wrapped(
        "`pair_sensitivity.txt` reported the incremental gains with the two "
        "units of the doubly-mapped chain out of the average and said that "
        "taking them out of the pool as well needed a refit from the "
        "residue-level records. This is that refit, and beside it the same "
        "fit with the held-out set widened from the antigen to every unit "
        "sharing its entry.", 0))
    add("")
    out.extend(wrapped(
        "The pre-registered figure is unchanged and is not recomputed here: "
        "its column below is read from the committed table. Neither "
        "sensitivity replaces it.", 0))
    add("")
    add("The records the fit ran on")
    add("-" * 70)
    add("")
    add(f"  records in the residue-level file     {records}")
    add(f"  bytes                                 {size_bytes}")
    add(f"  antigens the corpus builder keeps     {len(DATA)}")
    add(f"  antigens in the committed gains table {full['n_antigens']}")
    add(f"  residues in the stratified mask       {full['residues']}")
    add("")
    out.extend(wrapped(
        "The corpus is built by calling `increment2.py`'s own builder, so "
        "the two counts above agree by construction where they agree at "
        "all; they are printed because a disagreement would mean the file "
        "is not the one the committed table came from.", 2))
    add("")
    add("  chains of the corpus carrying more than one unit:")
    for (entry, chain), units in sorted(pair_chains.items()):
        mark = "  <- the audited pair" if set(units) == set(DROPPED) else ""
        add(f"    {entry} chain {chain}  {', '.join(units)}{mark}")
    add("")
    out.extend(wrapped(
        "The audit in `../db5/fold_check.txt` was taken on the comparable "
        "set of the bound-free study and found one such chain there. This "
        "fit runs over the larger survey set, where there are more; only "
        "the audited pair is dropped by the pair run, because widening it "
        "would be a new decision rather than the sensitivity that was "
        "specified. The component run below covers all of them.", 2))
    add("")
    add(f"  entries carrying more than one unit   {len(sizes)}")
    add(f"  units in such entries                 "
        f"{sum(sizes.values())}")
    add(f"  component sizes                       "
        f"{', '.join(str(n) for n in sorted(sizes.values(), reverse=True))}")
    add("")

    add("The pair out of the pool as well as out of the average")
    add("-" * 70)
    add("")
    add(f"  {'feature':<22}{'n':>6}{'mean gain':>11}"
        f"{'n':>6}{'mean gain':>11}{'n':>6}{'mean gain':>11}"
        f"{'refit moved by':>16}")
    add(f"  {'':<22}{'full':>6}{'full':>11}"
        f"{'less':>6}{'less':>11}{'refit':>6}{'refit':>11}"
        f"{'from less':>16}")
    order = sorted(full["gain"], key=lambda f: -mean_of(full["gain"][f][1]))
    for feature in order:
        fn, fg = full["gain"][feature]
        ln, lg = less["gain"][feature]
        rn, rg = results[(feature, "pair")]
        add(f"  {feature:<22}{fn:>6}{mean_of(fg):>+11.4f}"
            f"{ln:>6}{mean_of(lg):>+11.4f}{rn:>6}{mean_of(rg):>+11.4f}"
            f"{mean_of(rg) - mean_of(lg):>+16.6f}")
    add("")
    out.extend(wrapped(
        "full: the committed figure, every unit in the average and in the "
        "pool. less: the committed per-antigen gains with the two units out "
        "of the average alone, which is what `pair_sensitivity.txt` could "
        "compute. refit: the two units out of the pool as well. The last "
        "column is what the pool contributed, which is the half that was "
        "missing.", 2))
    add("")

    add("Each antigen scored by a fit that excludes its whole entry")
    add("-" * 70)
    add("")
    add(f"  {'feature':<22}{'n':>6}{'mean gain':>11}"
        f"{'n':>6}{'mean gain':>11}{'moved by':>14}")
    add(f"  {'':<22}{'unit':>6}{'unit':>11}"
        f"{'comp':>6}{'comp':>11}{'':>14}")
    for feature in order:
        fn, fg = full["gain"][feature]
        cn, cg = results[(feature, "component")]
        add(f"  {feature:<22}{fn:>6}{mean_of(fg):>+11.4f}"
            f"{cn:>6}{mean_of(cg):>+11.4f}"
            f"{mean_of(cg) - mean_of(fg):>+14.6f}")
    add("")
    out.extend(wrapped(
        "unit: the committed figure, the scored antigen held out and every "
        "other antigen pooled. comp: the scored antigen and every unit "
        "sharing its entry held out. The evaluation set is the same in both, "
        "so the counts move only where a component leaves too little to fit "
        "on.", 2))
    add("")

    add("What these two runs do not do")
    add("-" * 70)
    add("")
    out.extend(wrapped(
        "They do not touch the primary estimate, which stays the figure the "
        "design fixed, on the unit the design fixed. They do not widen the "
        "pair run beyond the audited pair. They remove only the sharing "
        "identifier matching can see: two entries of one protein under "
        "different codes, and homologues of any kind, are invisible to both "
        "groupings, so each is a floor. No identity threshold was "
        "introduced, because choosing one with the figures in hand would be "
        "a new free parameter.", 2))
    add("")
    out.extend(wrapped(
        "The per-antigen gains of both runs are written to "
        "`pair_refit.tsv`, so any test over them can be computed without "
        "refitting.", 2))
    return out


def main(argv=None):
    global DATA, GROUPS, DROPPED
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--gains", default=HERE / "increment_gains.tsv")
    ask.add_argument("--per-antigen", default=HERE
                     / "freetable_per_antigen.tsv")
    ask.add_argument("--out", default=HERE / "pair_refit.txt")
    ask.add_argument("--table", default=HERE / "pair_refit.tsv")
    args = ask.parse_args(argv)

    increment2 = module_from("inc2_for_refit", "analysis/feat/increment2.py")
    pair = module_from("pair_sens_for_refit",
                       "analysis/feat/pair_sensitivity.py")

    records = sum(1 for _ in (WORK / "feat" / "antigens.jsonl").open())
    size_bytes = (WORK / "feat" / "antigens.jsonl").stat().st_size
    DATA = increment2.build()
    print(f"corpus {len(DATA)} antigens, {records} records in the file",
          flush=True)

    rows = [r for r in pair.read(args.per_antigen)
            if r["subset"] == pair.SUBSET]
    audited = pair.doubled(rows)
    DROPPED = tuple(sorted(a for units in audited.values() for a in units))
    if len(DROPPED) != 2:
        raise SystemExit("expected one audited pair, found: %r" % (DROPPED,))
    print("dropping", DROPPED, flush=True)

    GROUPS, sizes = components(DATA)
    chains = doubled_chains(DATA)

    full = {"gain": committed_gains(args.gains),
            "n_antigens": len({line.split("\t")[1]
                               for line in
                               pathlib.Path(args.gains).read_text()
                               .splitlines()[1:]}),
            "residues": sum(int(d.mask(stratified=True).sum())
                            for d in DATA)}
    less = {"gain": committed_gains(args.gains, DROPPED)}

    jobs = [(f, run) for run in ("pair", "component")
            for f in increment2.EXTRAS]
    results, per_antigen = {}, []
    with Pool(WORKERS) as pool:
        for extra, run, rows_out, secs in pool.imap_unordered(one, jobs):
            results[(extra, run)] = measured(rows_out)
            for name, base, value in rows_out:
                per_antigen.append((run, extra, name, base, value))
            n, mean = results[(extra, run)]
            print(f"  {run:10} {extra:22} n {n:5} "
                  f"mean {mean_of(mean):+.4f}  [{secs}s]", flush=True)

    with pathlib.Path(args.table).open("w") as fh:
        fh.write("run\tfeature\tantigen\tauc_base\tauc_full\tgain\n")
        for run, extra, name, base, value in sorted(per_antigen):
            fh.write(f"{run}\t{extra}\t{name}\t{base:.6f}\t{value:.6f}\t"
                     f"{value - base:.6f}\n")

    text = report(results, full, less, chains, sizes, records, size_bytes)
    pathlib.Path(args.out).write_text("\n".join(text).rstrip() + "\n",
                                      encoding="utf-8")
    print("wrote", args.out, flush=True)
    print("wrote", args.table, flush=True)


if __name__ == "__main__":
    main()
