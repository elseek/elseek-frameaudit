# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""What each feature is worth on Docking Benchmark 5.5, read twice.

`features.py` has already computed every feature on the bound coordinates and
on the unbound coordinates of the same protein, over the same residues, against
labels that come from the bound complex and do not move. This script asks the
one question that arrangement makes answerable: how much of a feature's
apparent skill at finding an interface is there before the interface forms.

The design is `../../docs/db5_design.md`, committed before any of these numbers
existed, and nothing here departs from it. The primary statistic is the
out-of-fold incremental AUC of `rsa + feature` over `rsa` alone, fitted with
the scored case held out, one value per side, averaged over cases, with a
cluster-robust interval clustered on the case. The secondary statistics are the
partial Spearman given RSA and the conditional AUC within deciles of RSA. The
test is an exact two-sided sign test over cases with a Holm correction across
the twelve features, and it comes after the effect size, never instead of it.

Each reading is scored in its own world: the bound increment controls for RSA
read on the bound coordinates, and the free increment controls for RSA read on
the free ones. Controlling the free features with bound accessibility would
import the very information under test.
"""
import argparse
import csv
import gzip
import io
import json
import os
import sys
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from episieve.benchmark import roc_auc, stratified_roc_auc     # noqa: E402
from episieve.calibrate import spearman                        # noqa: E402
from episieve.featscore import (DIRECTION, binom_two_sided,    # noqa: E402
                                cluster_mean, deciles, holm,
                                logistic_fit, logistic_score,
                                partial_spearman)

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
HERE = Path(__file__).resolve().parent

FEATURES = ("rsa", "ellipsoid_pi", "cx", "hse_up", "hse_down",
            "hse_discotope2", "bfactor_z", "parker", "emini", "flexibility",
            "kolaskar_tongaonkar", "chou_fasman_turn")
#: The eleven tested against accessibility. `rsa` is the base, so it has no
#: increment over itself and is reported on its own terms.
TESTED = tuple(f for f in FEATURES if f != "rsa")
PAIRS = (("bound_single", "free_single"),
         ("bound_component", "free_assembly"))
BASE = "rsa"
#: The measured distance between the best-discriminating algorithm and the
#: next best in Rahman et al. 2016 (doi:10.1074/jbc.M116.729020), 0.75 for
#: IUPred-L against 0.70 for BepiPred. An external scale, not a threshold of
#: ours.
#:
#: Withdrawn as a standard of the field, with its source unverified,
#: and kept at the value it was published at: the column it produces
#: is a committed figure divided by it, and that division is what the
#: table carried. `analysis/corrections.txt` holds the withdrawal.
YARDSTICK = 0.05

#: What the 'of gap' column may not be used for. The column is each
#: committed figure divided by the withdrawn standard, so it cannot be
#: read without the meaning that was withdrawn; it stays in the
#: repository as published, and this is printed where it is defined so
#: that the next regeneration carries the mark with it.
NOT_OUT = "not for a table outside this repository"
ALPHA = 0.05
DIFFICULTY = ("Rigid-body", "Medium Difficulty", "Difficult")
#: The three states the classification resolved. A reference entry PDBe no
#: longer serves cannot be placed in one, and `docs/db5_design.md` excludes
#: that side rather than guessing.
KNOWN = ("apo", "homo_oligomer", "hetero")

#: Set once in the parent before the pool is created, so that the forked
#: workers inherit the residue tables instead of being sent them.
_SIDES = []


class Side:
    """One side of one case: the residues, the labels and the four readings."""

    __slots__ = ("case", "side", "arm", "difficulty", "stratum", "generated",
                 "scop_redundant", "irmsd", "dasa", "label", "values",
                 "n_bound", "n_mapped", "chains")

    def __init__(self, **kw):
        for k, v in kw.items():
            setattr(self, k, v)

    @property
    def loss(self):
        return 1.0 - (self.n_mapped / self.n_bound) if self.n_bound else 1.0


def oriented(feature, values):
    """The feature in the direction its source paper claimed for it.

    The constants are `episieve.featscore.DIRECTION`, fixed before this
    measurement. A feature that scores below 0.5 is reported below 0.5.
    """
    sign = DIRECTION.get(feature, 1)
    return values if sign >= 0 else -values


def load_states(path):
    """The unbound state of each reference entry, by entry and chain set."""
    out = {}
    with open(path) as fh:
        for line in fh:
            rec = json.loads(line)
            key = (rec["unbound_pdb"], rec["unbound_chains"])
            out[key] = rec["state"] if not rec.get("error") else "unresolved"
    return out


def load_sides(paths, states):
    """Flatten the per-case records into one object per side."""
    sides, errors = [], []
    for path in paths:
        with open(path) as fh:
            for line in fh:
                rec = json.loads(line)
                if "error" in rec:
                    errors.append((rec["case"], rec["error"]))
                    continue
                for which in ("receptor", "ligand"):
                    block = rec[which]
                    state = states.get(
                        (block["unbound_pdb"], block["unbound_chains"]),
                        "unknown")
                    label, values = [], defaultdict(list)
                    n_bound = n_mapped = 0
                    for chain in block["chains"]:
                        label.extend(chain["label"])
                        n_bound += chain["n_bound"]
                        n_mapped += chain["n_mapped"]
                        for reading, table in chain["readings"].items():
                            for feature in FEATURES:
                                values[(reading, feature)].extend(
                                    table[feature])
                    sides.append(Side(
                        case=rec["case"], side=which, arm=rec["arm"],
                        difficulty=rec["difficulty"], stratum=state,
                        generated=bool(rec.get(which, {}).get("multimer")
                                       or rec.get("multimer")),
                        scop_redundant=rec["scop_redundant"] == "1",
                        irmsd=float(rec["irmsd"]) if rec["irmsd"] else None,
                        dasa=float(rec["dasa"]) if rec["dasa"] else None,
                        label=np.asarray(label, dtype=bool),
                        n_bound=n_bound, n_mapped=n_mapped,
                        chains=len(block["chains"]),
                        values={k: np.asarray(
                            [np.nan if x is None else x for x in v],
                            dtype=float) for k, v in values.items()}))
    return sides, errors


def frames(sides, feature, pair):
    """Per side, the two design matrices on one shared residue set.

    The residues kept are those where accessibility and the feature are finite
    in both readings, so the bound and the free figure are computed on the same
    residues of the same protein and the only difference between them is the
    coordinates. A side with no contact, or with every residue in contact,
    gives no AUC and is left out; the count is reported.
    """
    out = []
    for s in sides:
        cols = {}
        keep = np.ones(len(s.label), dtype=bool)
        for reading in pair:
            for name in (BASE, feature):
                keep &= np.isfinite(s.values[(reading, name)])
        y = s.label[keep]
        if not y.any() or y.all() or keep.sum() < 10:
            continue
        for reading in pair:
            cols[reading] = np.column_stack([
                oriented(BASE, s.values[(reading, BASE)][keep]),
                oriented(feature, s.values[(reading, feature)][keep])])
        out.append((s, cols, y))
    return out


def increments(task):
    """Out-of-fold AUC of the base and of base-plus-feature, per side.

    The held-out unit is the case, not the side: the two sides of one case
    share a bound complex and a label set, so holding out only the scored side
    would fit on the other half of the same interface. The fit pools the
    residues of every other case, and the evaluation is per side.
    """
    feature, reading, pair = task
    built = frames(_SIDES, feature, pair)
    if len(built) < 10:
        return []
    X = np.vstack([c[1][reading] for c in built])
    Y = np.concatenate([c[2] for c in built]).astype(float)
    bound = np.cumsum([0] + [len(c[2]) for c in built])
    by_case = defaultdict(list)
    for i, (s, _, _) in enumerate(built):
        by_case[s.case].append(i)
    rows = []
    for case, members in by_case.items():
        held = np.zeros(len(Y), dtype=bool)
        for i in members:
            held[bound[i]:bound[i + 1]] = True
        if (~held).sum() < 100:
            continue
        tx, ty = X[~held], Y[~held]
        w_base = logistic_fit(tx[:, :1], ty)
        w_full = logistic_fit(tx, ty)
        for i in members:
            s, cols, y = built[i]
            x = cols[reading]
            a_base = roc_auc(logistic_score(x[:, :1], w_base), y)
            a_full = roc_auc(logistic_score(x, w_full), y)
            rows.append({
                "feature": feature, "reading": reading, "case": s.case,
                "side": s.side, "arm": s.arm, "difficulty": s.difficulty,
                "stratum": s.stratum,
                "generated": int(s.generated),
                "scop_redundant": int(s.scop_redundant),
                "irmsd": s.irmsd, "loss": round(s.loss, 4),
                "n_residues": int(len(y)), "n_contact": int(y.sum()),
                "auc_base": round(float(a_base), 6),
                "auc_full": round(float(a_full), 6),
                "gain": round(float(a_full - a_base), 6),
            })
    return rows


def secondary(task):
    """Partial Spearman given RSA and conditional AUC within RSA deciles.

    Neither needs a fit or a fold: each is computed on the side it describes.
    They are the design's secondary statistics, reported for every feature so
    that these figures and the antibody-antigen study's sit in one frame.
    """
    feature, reading = task
    rows = []
    for s in _SIDES:
        keep = (np.isfinite(s.values[(reading, BASE)])
                & np.isfinite(s.values[(reading, feature)]))
        y = s.label[keep]
        if not y.any() or y.all() or keep.sum() < 10:
            continue
        x = oriented(feature, s.values[(reading, feature)][keep])
        z = s.values[(reading, BASE)][keep]
        cond, used = stratified_roc_auc(x, y, deciles(z))
        rows.append({
            "feature": feature, "reading": reading, "case": s.case,
            "side": s.side, "arm": s.arm, "difficulty": s.difficulty,
            "stratum": s.stratum, "generated": int(s.generated),
            "scop_redundant": int(s.scop_redundant), "loss": round(s.loss, 4),
            "auc": round(float(roc_auc(x, y)), 6),
            "conditional_auc": round(float(cond), 6),
            "strata": used,
            "partial_rho": round(float(partial_spearman(
                x, y.astype(float), z)), 6)})
    return rows


NUMERIC = ("loss", "gain", "auc_base", "auc_full", "auc",
           "conditional_auc", "partial_rho", "irmsd")
INTEGER = ("generated", "scop_redundant", "n_residues", "n_contact", "strata")


def read_table(path):
    """A per-side table back from disk, with its numbers as numbers."""
    if str(path).endswith(".gz"):
        fh = io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8",
                              newline="")
    else:
        fh = open(path, newline="")
    with fh:
        rows = []
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in NUMERIC:
                if k in r:
                    r[k] = float(r[k]) if r[k] else float("nan")
            for k in INTEGER:
                if k in r:
                    r[k] = int(r[k]) if r[k] else 0
            rows.append(r)
    return rows


def pick(rows, *, arm="main", drop_generated=True, only_generated=False,
         strata=KNOWN, difficulty=None, max_loss=None, exclude_cases=()):
    """The subset of per-side rows an analysis is defined on.

    The defaults are the main analysis of `docs/db5_design.md`: the main arm,
    without the cases whose unbound coordinates the benchmark generated, and
    without the two sides whose reference entry PDBe no longer serves.
    """
    out = []
    for r in rows:
        if arm and r["arm"] != arm:
            continue
        if drop_generated and r["generated"]:
            continue
        if only_generated and not r["generated"]:
            continue
        if strata is not None and r["stratum"] not in strata:
            continue
        if difficulty is not None and r["difficulty"] != difficulty:
            continue
        if max_loss is not None and r["loss"] > max_loss:
            continue
        if r["case"] in exclude_cases:
            continue
        out.append(r)
    return out


def summarise(rows, key="gain"):
    """Cluster-robust mean of a per-side column, clustered on the case."""
    return cluster_mean([r[key] for r in rows], [r["case"] for r in rows])


def per_case(rows, key="gain"):
    """One value per case: the mean over the sides the case contributes."""
    acc = defaultdict(list)
    for r in rows:
        acc[r["case"]].append(r[key])
    return {case: float(np.mean(v)) for case, v in acc.items()}


def compare(index, feature, pair, **kw):
    """The bound, the free and the drop for one feature on one subset.

    One place where a subset is turned into figures, so that every table
    below reports the same quantities on the same denominators and a reader
    comparing two of them is comparing like with like.
    """
    bound, free = pair
    rb = pick(index[(feature, bound)], **kw)
    rf = pick(index[(feature, free)], **kw)
    mb, mf = summarise(rb), summarise(rf)
    cb, cf = per_case(rb), per_case(rf)
    shared = sorted(set(cb) & set(cf))
    drop = [cb[c] - cf[c] for c in shared]
    pos, neg, tie, p = sign_test(drop)
    return {"bound": mb, "free": mf, "drop": cluster_mean(drop, shared),
            "pos": pos, "neg": neg, "tie": tie, "p": p,
            "cases": len(shared), "sides": mb["n"],
            "residues": sum(r["n_residues"] for r in rb)}


def sign_test(values):
    """Exact two-sided sign test over cases, ties set aside."""
    pos = sum(1 for v in values if v > 0)
    neg = sum(1 for v in values if v < 0)
    tie = sum(1 for v in values if v == 0)
    return pos, neg, tie, binom_two_sided(min(pos, neg), pos + neg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", type=Path, nargs="*",
                    default=sorted((ROOT / "db5").glob("features.*.jsonl")))
    ap.add_argument("--states", type=Path,
                    default=HERE / "unbound_states.jsonl")
    ap.add_argument("--increments", type=Path,
                    default=HERE / "db5_increments.tsv.gz")
    ap.add_argument("--secondary", type=Path,
                    default=HERE / "db5_secondary.tsv.gz")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--reuse", action="store_true",
                    help="read the per-side tables instead of recomputing")
    args = ap.parse_args()

    if not args.features:
        raise SystemExit(
            f"no feature records under {ROOT / 'db5'}; build them with "
            f"db5/features.py --shards 4 --shard 0..3 as analysis/README.md "
            f"describes. --reuse does not remove the need: the two committed "
            f"per-side tables carry the increments, and every table printed "
            f"here also prints the side, residue and mapping-loss counts, "
            f"which are read from the records themselves.")
    states = load_states(args.states)
    sides, errors = load_sides(args.features, states)
    if not sides:
        raise SystemExit(
            f"{len(args.features)} feature files under {ROOT / 'db5'} and not "
            f"one readable side in them, {len(errors)} cases carrying an "
            f"error. A table built from this would be empty rather than "
            f"wrong, which is harder to notice, so none is printed.")
    print(f"{len(sides)} sides from {len(sides) // 2} cases; "
          f"{len(errors)} cases unmeasurable", file=sys.stderr)
    for case, err in errors:
        print("  ", case, err, file=sys.stderr)

    global _SIDES
    _SIDES = sides

    if not (args.reuse and args.increments.exists()):
        tasks = [(f, reading, pair)
                 for pair in PAIRS for reading in pair for f in TESTED]
        with Pool(args.workers) as pool:
            rows = [r for part in pool.imap_unordered(increments, tasks)
                    for r in part]
        rows.sort(key=lambda r: (r["feature"], r["reading"], r["case"],
                                 r["side"]))
        write_table(args.increments, rows)
        print(f"{len(rows)} per-side increments -> {args.increments}",
              file=sys.stderr)

    if not (args.reuse and args.secondary.exists()):
        tasks = [(f, reading) for pair in PAIRS for reading in pair
                 for f in TESTED]
        with Pool(args.workers) as pool:
            srows = [r for part in pool.imap_unordered(secondary, tasks)
                     for r in part]
        srows.sort(key=lambda r: (r["feature"], r["reading"], r["case"],
                                  r["side"]))
        write_table(args.secondary, srows)
        print(f"{len(srows)} per-side secondary rows -> {args.secondary}",
              file=sys.stderr)

    report(read_table(args.increments), read_table(args.secondary), sides)


def write_table(path, rows):
    """One per-side table to disk, gzipped when its name says so.

    Both tables are committed, because the coordinate caches do not survive a
    container and the figures have to be recomputable without them. The gzip
    header is written with no file name and no modification time, so the
    archive carries nothing but its contents.
    """
    buf = io.StringIO()
    w = csv.DictWriter(buf, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
    data = buf.getvalue().encode("utf-8")
    if not str(path).endswith(".gz"):
        Path(path).write_bytes(data)
        return
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", compresslevel=9,
                           fileobj=raw, mtime=0) as gz:
            gz.write(data)


def by(rows):
    """Index per-side rows by feature and reading."""
    out = defaultdict(list)
    for r in rows:
        out[(r["feature"], r["reading"])].append(r)
    return out


def fmt(x, width=8, places=4, sign=True):
    if x is None or not np.isfinite(x):
        return " " * (width - 1) + "-"
    return f"{x:+{width}.{places}f}" if sign else f"{x:{width}.{places}f}"


def report(rows, srows, sides):
    """Every table the design asks for, to stdout."""
    index = by(rows)
    sindex = by(srows)
    print("Docking Benchmark 5.5: the same features read off bound and "
          "unbound coordinates")
    print("labels: a heavy atom within 4.5 A of the other partner in the "
          "bound complex, in both readings")
    print("main arm, generated-assembly cases excluded; one value per side, "
          "averaged over cases")
    print("intervals: cluster-robust on the case; "
          "sign test exact and two-sided over cases, ties excluded")
    print()

    for pair in PAIRS:
        bound, free = pair
        print(f"== {bound} against {free} ==")
        head = (f"  {'feature':<22}{'bound':>9}{'free':>9}{'drop':>9}"
                f"{'95% CI of drop':>22}{'of gap':>9}"
                f"{'+/-/tie':>16}{'p':>11}{'p Holm':>11}"
                f"{'cases':>7}{'sides':>7}{'residues':>10}")
        print(head)
        table = [compare(index, f, pair) for f in TESTED]
        adj = holm([(f, c["p"]) for f, c in zip(TESTED, table)])
        order = sorted(range(len(table)),
                       key=lambda i: -table[i]["drop"]["mean"])
        for i in order:
            f, c = TESTED[i], table[i]
            md = c["drop"]
            star = " *" if adj[i] <= ALPHA else ""
            print(f"  {f:<22}{fmt(c['bound']['mean'], 9)}"
                  f"{fmt(c['free']['mean'], 9)}{fmt(md['mean'], 9)}"
                  f"  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
                  f"{md['mean'] / YARDSTICK * 100:+8.1f}%"
                  f"{c['pos']:6d}/{c['neg']:4d}/{c['tie']:4d}"
                  f"{c['p']:11.2e}{adj[i]:11.2e}{star}"
                  f"{c['cases']:7d}{c['sides']:7d}{c['residues']:10d}")
        print("  'of gap' is the drop as a percentage of 0.05 of AUC, the "
              "measured distance between the")
        print("  best-discriminating algorithm and the next best in "
              "Rahman et al. 2016. Their scale,")
        print("  not a threshold of ours. * survives the Holm correction "
              f"at alpha {ALPHA}.")
        print("  SOURCE UNVERIFIED, AND WITHDRAWN AS A STANDARD. The two "
              "lines above are kept as")
        print("  published; `analysis/corrections.txt` carries the "
              "withdrawal and the internal")
        print("  scale read in its place. The drops and the tests are "
              "untouched by it.")
        print("  KEPT HERE AND NOT CARRIED OUTWARD: the column is "
              + NOT_OUT + ",")
        print("  because each entry is a drop divided by the withdrawn "
              "standard and")
        print("  cannot be read without the meaning that was withdrawn. The "
              "drop, its")
        print("  interval and its test are what is carried instead.")
        print("  Denominators differ by feature: a chain whose B column holds "
              "one value throughout")
        print("  yields no within-chain z score, so `bfactor_z` is measured "
              "on fewer cases than the rest.")
        print()

    bound, free = PAIRS[0]

    print("== the rigid-body class alone ==")
    print("  The benchmark defines this class by the smallest change between")
    print("  bound and unbound backbone, so here the two structures are most")
    print("  nearly the same protein in the same shape. A statement about "
          "this")
    print("  one class, not a trend across classes.")
    head = (f"  {'feature':<22}{'bound':>9}{'free':>9}{'drop':>9}"
            f"{'95% CI of drop':>22}{'of gap':>9}"
            f"{'+/-/tie':>16}{'p':>11}{'p Holm':>11}"
            f"{'cases':>7}{'sides':>7}{'residues':>10}")
    print(head)
    table = [compare(index, f, PAIRS[0], difficulty=DIFFICULTY[0])
             for f in TESTED]
    adj = holm([(f, c["p"]) for f, c in zip(TESTED, table)])
    order = sorted(range(len(table)),
                   key=lambda i: -table[i]["drop"]["mean"])
    for i in order:
        f, c = TESTED[i], table[i]
        md = c["drop"]
        star = " *" if adj[i] <= ALPHA else ""
        print(f"  {f:<22}{fmt(c['bound']['mean'], 9)}"
              f"{fmt(c['free']['mean'], 9)}{fmt(md['mean'], 9)}"
              f"  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
              f"{md['mean'] / YARDSTICK * 100:+8.1f}%"
              f"{c['pos']:6d}/{c['neg']:4d}/{c['tie']:4d}"
              f"{c['p']:11.2e}{adj[i]:11.2e}{star}"
              f"{c['cases']:7d}{c['sides']:7d}{c['residues']:10d}")
    print("  Columns and the 'of gap' scale are those of the first table.")
    print()

    print("== secondary statistics, main arm: the feature given "
          "accessibility ==")
    print(f"  {'feature':<22}{'AUC bound':>11}{'AUC free':>11}"
          f"{'cond bound':>12}{'cond free':>11}"
          f"{'rho|rsa bound':>15}{'rho|rsa free':>14}{'cases':>7}")
    for f in TESTED:
        rb, rf = pick(sindex[(f, bound)]), pick(sindex[(f, free)])
        cells = []
        for key in ("auc", "conditional_auc", "partial_rho"):
            for side_rows in (rb, rf):
                cells.append(summarise(side_rows, key=key)["mean"])
        print(f"  {f:<22}{fmt(cells[0], 11, 4, False)}"
              f"{fmt(cells[1], 11, 4, False)}"
              f"{fmt(cells[2], 12, 4, False)}{fmt(cells[3], 11, 4, False)}"
              f"{fmt(cells[4], 15)}{fmt(cells[5], 14)}"
              f"{len({r['case'] for r in rb}):7d}")
    print("  AUC and the conditional AUC are not centred on zero: 0.5 is "
          "chance for both.")
    print("  Each reading is averaged over the cases that reading has, so "
          "the two columns of")
    print("  one row can be on different denominators; the count printed is "
          "the bound one.")
    print("  Where an absolute AUC is set beside a drop, the paired figures "
          "in")
    print("  `analysis/db5/irmsd_confound.txt` are the ones to carry: both "
          "readings there are")
    print("  averaged over the cases that carry an increment in both. This "
          "table stays what")
    print("  the design declares it, a secondary statistic read on its own.")
    print()

    print("== by difficulty class, main arm (dose-response) ==")
    print(f"  {'feature':<22}" + "".join(f"{d:>24}" for d in DIFFICULTY))
    for f in TESTED:
        cells = []
        for d in DIFFICULTY:
            rb = pick(index[(f, bound)], difficulty=d)
            rf = pick(index[(f, free)], difficulty=d)
            cb, cf = per_case(rb), per_case(rf)
            shared = sorted(set(cb) & set(cf))
            md = cluster_mean([cb[c] - cf[c] for c in shared], shared)
            cells.append(f"{fmt(md['mean'], 9)} [{md['clusters']:3d}]"
                         f" {fmt(md['lo'], 0, 3)},{fmt(md['hi'], 0, 3)}")
        print(f"  {f:<22}" + "".join(f"{c:>24}" for c in cells))
    print()

    print("== by stratum of the unbound reference, main arm ==")
    for name, keys in (("apo", ("apo",)),
                       ("homo_oligomer", ("homo_oligomer",)),
                       ("hetero", ("hetero",))):
        print(f"  -- {name} --")
        print(f"     {'feature':<22}{'drop':>9}{'95% CI of drop':>22}"
              f"{'cases':>7}{'sides':>7}{'residues':>10}")
        for f in TESTED:
            c = compare(index, f, PAIRS[0], strata=keys)
            if not c["cases"]:
                continue
            md = c["drop"]
            print(f"     {f:<22}{fmt(md['mean'], 9)}"
                  f"  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
                  f"{c['cases']:7d}{c['sides']:7d}{c['residues']:10d}")
    print()

    print("== antibody arm, for comparison with the antibody-antigen study ==")
    print(f"  {'feature':<22}{'bound':>9}{'free':>9}{'drop':>9}"
          f"{'95% CI of drop':>22}{'cases':>7}{'sides':>7}{'residues':>10}")
    for f in TESTED:
        c = compare(index, f, PAIRS[0], arm="antibody")
        if not c["cases"]:
            continue
        md = c["drop"]
        print(f"  {f:<22}{fmt(c['bound']['mean'], 9)}"
              f"{fmt(c['free']['mean'], 9)}{fmt(md['mean'], 9)}"
              f"  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
              f"{c['cases']:7d}{c['sides']:7d}{c['residues']:10d}")
    print()

    print("== sensitivity: the generated-assembly cases on their own ==")
    print(f"  {'feature':<22}{'drop':>9}{'95% CI of drop':>22}"
          f"{'cases':>7}{'sides':>7}{'residues':>10}")
    for f in TESTED:
        c = compare(index, f, PAIRS[0], drop_generated=False,
                    only_generated=True, strata=None)
        if not c["cases"]:
            continue
        md = c["drop"]
        print(f"  {f:<22}{fmt(md['mean'], 9)}"
              f"  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
              f"{c['cases']:7d}{c['sides']:7d}{c['residues']:10d}")
    print()

    print("== sensitivity: hetero sides excluded, dose-response ==")
    print(f"  {'feature':<22}" + "".join(f"{d:>18}" for d in DIFFICULTY))
    for f in TESTED:
        cells = []
        for d in DIFFICULTY:
            c = compare(index, f, PAIRS[0], difficulty=d,
                        strata=("apo", "homo_oligomer"))
            cells.append(f"{fmt(c['drop']['mean'], 9)} [{c['cases']:3d}]")
        print(f"  {f:<22}" + "".join(f"{c:>18}" for c in cells))
    print()

    case_loss = per_case(pick(index[(TESTED[0], bound)]), key="loss")
    cut = (float(np.quantile(list(case_loss.values()), 0.9))
           if case_loss else 1.0)
    worst = {c for c, v in case_loss.items() if v > cut}
    print(f"== sensitivity: the decile of cases with the greatest mapping "
          f"loss excluded ({len(worst)} cases, loss > {cut:.4f}) ==")
    print(f"  {'feature':<22}{'drop':>9}{'95% CI of drop':>22}"
          f"{'cases':>7}{'sides':>7}{'residues':>10}")
    for f in TESTED:
        c = compare(index, f, PAIRS[0], exclude_cases=worst)
        md = c["drop"]
        print(f"  {f:<22}{fmt(md['mean'], 9)}"
              f"  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
              f"{c['cases']:7d}{c['sides']:7d}{c['residues']:10d}")
    print()

    print("== a check on the labels against the benchmark's own figure ==")
    print("  The benchmark publishes a buried-surface area per case, computed")
    print("  by its authors from the bound complex by a different method. The")
    print("  contact count derived here is not that quantity and should track")
    print("  it; if it did not, the labels would be wrong.")
    area, count = {}, defaultdict(int)
    for s_ in sides:
        if s_.dasa:
            area[s_.case] = s_.dasa
            count[s_.case] += int(s_.label.sum())
    both = sorted(area)
    x = [count[c] for c in both]
    y = [area[c] for c in both]
    ratio = np.array([count[c] / area[c] * 100 for c in both])
    print(f"  cases {len(both)};  Spearman {spearman(x, y):+.4f}")
    print(f"  contact residues per 100 A^2 of buried area: median "
          f"{np.median(ratio):.3f}, 5th to 95th percentile "
          f"{np.quantile(ratio, 0.05):.3f} to {np.quantile(ratio, 0.95):.3f}")
    print()

    print("== the hetero sides, listed rather than made a stratum ==")
    print("  fourteen sides of the main arm whose unbound reference is itself")
    print("  bound to a protein of another sequence. Too few to carry a "
          "stratum; named")
    print("  so that a reader can see which cases they are.")
    seen = set()
    for s_ in sorted(sides, key=lambda s: (s.arm, s.case, s.side)):
        if s_.stratum != "hetero" or (s_.case, s_.side) in seen:
            continue
        seen.add((s_.case, s_.side))
        print(f"  {s_.arm:<9}{s_.case:<16}{s_.side:<9}"
              f"{s_.difficulty:<18}chains {s_.chains}")
    print()

    print("== the sides whose label transfer loses most ==")
    worst = sorted(sides, key=lambda s: -s.loss)[:8]
    for s_ in worst:
        print(f"  {s_.case:<16}{s_.side:<9}{s_.arm:<9}"
              f"loss {s_.loss:6.3f}   bound residues {s_.n_bound:5d}"
              f"   mapped {s_.n_mapped:5d}")
    print()

    print("== coverage ==")
    counts = defaultdict(int)
    for s in sides:
        counts[(s.arm, s.stratum)] += 1
    for key in sorted(counts):
        print(f"  {key[0]:<10}{key[1]:<16}{counts[key]:5d}")
    loss = [s.loss for s in sides]
    print(f"  mapping loss over sides: median {np.median(loss):.4f}, "
          f"mean {np.mean(loss):.4f}, max {np.max(loss):.4f}")


if __name__ == "__main__":
    main()
