# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The half-sphere feature at the radius its own source reports.

`hse_discotope2` combines the two half-sphere neighbour counts as DiscoTope
2.0's Table S2 does, HSE = -0.5*UHS - 0.25*DHS. The radius used everywhere in
this package, 13 A, is the midpoint of the per-fold optimum that paper's
Table S3 reports for the upper count alone, k = 12 to 14 A. For the
combination itself the same table reports k = 16 to 18 A. The feature as
computed is therefore not the feature as published, and what that costs has
to be measured.

What this script can and cannot re-derive. The published increment of
+0.0037 is over 1,055 antigens, with the completed label set and the
`surface_rep` stratum, and both of those live in `feat/antigens.jsonl`, which
is built from a 9 GB coordinate cache of 7,270 entries that does not outlive
a container. What the repository does hold is `freestrat.jsonl.gz`: for every
antigen with an unbound reference, the shared positions in the antigen's own
UniProt numbering, both label sets, and the bound and free accessibility, all
frozen. From those positions and the two entry identifiers the coordinates
can be fetched again and any feature recomputed, which is what happens here.

So the comparison below is on the antigens that have a free reference, on
their shared positions, with the frozen labels, and with the surface stratum
taken as accessibility at or above 0.10 of the residue's maximum, which is
`surface_particle_only` of `build_features.py`. The 13 A row is computed by
the same code as the other two and is the row the others are read against.
It is not the published +0.0037 and is not offered as it.

The control is exact rather than approximate: the accessibility this script
recomputes from the refetched coordinates has to equal the frozen
accessibility residue by residue, in both readings. Where it does, the model
this script built is the model the published run built, and a difference
between radii is a difference of radius.
"""
import argparse
import gzip
import json
import math
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from episieve import featscore, featurise, structure          # noqa: E402
from episieve.featscore import AntigenFeatures                # noqa: E402
from episieve.featscore import binom_two_sided                # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK") or HERE.parents[1] / "work")
FROZEN = HERE / "freestrat.jsonl.gz"
CIF = ROOT / "hse" / "cif"
OUT = ROOT / "hse" / "columns.jsonl"

#: The feature under test and the two counts it is built from.
FEATURES = ("hse_discotope2", "hse_up", "hse_down")
#: The accessibility floor of `surface_particle_only`.
SURFACE = 0.10
#: increment.py's floors, so the antigen set is the one that script would use.
MIN_POSITIVE = 5
MIN_NEGATIVE = 20
#: The gap between the best and the next-best algorithm in Rahman et al.
#: 2016, in AUC. An external yardstick, not a threshold of ours.
YARDSTICK = 0.05
WORKERS = int(os.environ.get("HSE_WORKERS", "4"))


def frozen_rows():
    """The per-antigen rows the repository holds, free reference and all."""
    out = []
    with gzip.open(FROZEN, "rt") as fh:
        for line in fh:
            rec = json.loads(line)
            if "error" in rec:
                continue
            out.append(rec)
    return out


def one(job):
    """Every radius of one antigen, both readings, on the frozen positions."""
    rec, radii = job
    start = time.time()
    acc = rec["accession"]
    out = {"accession": acc, "radii": list(radii),
           "n_shared": rec["n_shared"]}
    for tag, pdb, chain, keep in (
            ("bound", rec["pdb"], rec["chain"], rec["siblings"]),
            ("free", rec["ref_pdb"], rec["ref_chain"], rec["ref_siblings"])):
        try:
            text = structure.fetch_cif(pdb, CIF, require_sifts=False)
            frame = structure.sifts_entity_map(text).get(acc, {})
        except Exception as exc:                               # noqa: BLE001
            return {"accession": acc,
                    "error": f"{tag}: {type(exc).__name__}: {exc}"[:160]}
        if not frame:
            return {"accession": acc, "error": f"{tag}: maps no residue"}
        taken = {}
        for radius in radii:
            try:
                feats = featurise.chain_features(
                    text, chain, pdb_id=pdb, keep=keep, hse_radius=radius)
            except Exception as exc:                           # noqa: BLE001
                return {"accession": acc,
                        "error": f"{tag} {radius}: "
                                 f"{type(exc).__name__}: {exc}"[:160]}
            at = {}
            for i, p in enumerate(feats.positions):
                u = frame.get((chain, p))
                if u is not None:
                    at.setdefault(u, i)
            idx = [at.get(u) for u in rec["positions"]]
            for name in FEATURES:
                column = np.asarray(feats.values[name], dtype=float)
                taken[f"{name}_{radius:g}"] = [
                    None if i is None or not np.isfinite(column[i])
                    else round(float(column[i]), 4) for i in idx]
            if radius == radii[0]:
                rsa = np.asarray(feats.values["rsa"], dtype=float)
                got = [None if i is None or not np.isfinite(rsa[i])
                       else round(float(rsa[i]), 4) for i in idx]
                was = rec[tag]["rsa"]
                out[f"{tag}_rsa_checked"] = len(idx)
                out[f"{tag}_rsa_same"] = sum(
                    1 for a, b in zip(got, was) if a == b)
                out[f"{tag}_unmapped"] = sum(1 for i in idx if i is None)
        out[tag] = taken
    out["seconds"] = round(time.time() - start, 2)
    return out


def build(radii, limit=0):
    """Fetch what is needed and write one record per antigen, resumably."""
    rows = frozen_rows()
    if limit:
        rows = rows[:limit]
    done = set()
    if OUT.exists():
        with OUT.open() as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                except ValueError:
                    continue
                if rec.get("radii") == list(radii):
                    done.add(rec["accession"])
    jobs = [(r, tuple(radii)) for r in rows if r["accession"] not in done]
    print(f"{len(rows)} antigens with a free reference; "
          f"{len(done)} already written, {len(jobs)} to do", flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    CIF.mkdir(parents=True, exist_ok=True)
    if not jobs:
        return
    t0 = time.time()
    with OUT.open("a") as fh, Pool(WORKERS) as pool:
        for i, rec in enumerate(pool.imap_unordered(one, jobs, chunksize=1),
                                1):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            if i % 25 == 0 or i == len(jobs):
                el = time.time() - t0
                print(f"  {i}/{len(jobs)}  {el / 60:.1f} min  "
                      f"eta {(len(jobs) - i) * el / i / 60:.0f} min",
                      flush=True)


def built(radii):
    """The records of the run that used these radii, by accession."""
    out, errors = {}, []
    with OUT.open() as fh:
        for line in fh:
            rec = json.loads(line)
            if "error" in rec:
                errors.append((rec["accession"], rec["error"]))
                continue
            if rec.get("radii") == list(radii):
                out[rec["accession"]] = rec
    return out, errors


def dataset(rows, columns, radius, reading, feature, label):
    """One AntigenFeatures per antigen, in the world of one reading."""
    out = []
    for rec in rows:
        got = columns.get(rec["accession"])
        if got is None:
            continue
        rsa = np.asarray([np.nan if v is None else v
                          for v in rec[reading]["rsa"]], dtype=float)
        column = np.asarray(
            [np.nan if v is None else v
             for v in got[reading][f"{feature}_{radius:g}"]], dtype=float)
        epitope = np.asarray(rec[label], dtype=bool)
        surface = np.isfinite(rsa) & (rsa >= SURFACE)
        keep = surface & np.isfinite(rsa) & np.isfinite(column)
        if int(epitope[keep].sum()) < MIN_POSITIVE:
            continue
        if int((~epitope[keep]).sum()) < MIN_NEGATIVE:
            continue
        out.append(AntigenFeatures(
            antigen=rec["accession"], pdb_id=rec["pdb"], chain=rec["chain"],
            values={"rsa": rsa, feature: column},
            epitope=epitope, surface=surface))
    return out


def gains(data, feature):
    """Per-antigen out-of-sample increment of the feature over rsa."""
    rows = featscore.incremental_auc(data, ["rsa"], feature, stratified=True)
    return {name: full - base for name, base, full in rows}


def describe(values):
    """signtest.py's statistics on a set of per-antigen values."""
    a = np.asarray(values, dtype=float)
    n = len(a)
    pos = int((a > 0).sum())
    neg = int((a < 0).sum())
    tie = int((a == 0).sum())
    eff = pos + neg
    se = a.std(ddof=1) / math.sqrt(n) if n > 1 else float("nan")
    return {"n": n, "mean": float(a.mean()), "lo": float(a.mean() - 1.96 * se),
            "hi": float(a.mean() + 1.96 * se),
            "median": float(np.median(a)), "pos": pos, "neg": neg, "tie": tie,
            "p": binom_two_sided(pos, eff) if eff else float("nan")}


def line(label, d):
    return (f"  {label:<26}{d['mean']:+9.4f} "
            f"[{d['lo']:+.4f},{d['hi']:+.4f}]{d['median']:+10.4f}"
            f"{100.0 * d['mean'] / YARDSTICK:+8.1f}%"
            f"{d['pos']:6d}/{d['neg']:4d}/{d['tie']:4d}"
            f"{d['p']:11.2e}{d['n']:7d}")


def report(radii, label):
    rows = frozen_rows()
    columns, errors = built(radii)
    print("hse_discotope2 at three neighbour radii, on the antigens of the "
          "four-paper set")
    print("that have an unbound reference. Out-of-sample incremental AUC "
          "over accessibility,")
    print(f"{label} labels, surface stratum at rsa >= {SURFACE:.2f}, one "
          "value per antigen.")
    print("Each reading is scored in its own world: the free increment "
          "controls for the free")
    print("accessibility, because controlling it with the bound one would "
          "import what is")
    print("under test. The sign test is exact and two-sided over antigens; "
          "p is unadjusted.")
    print()

    print("== control: the model this script rebuilt ==")
    checked = same = unmapped = 0
    for rec in columns.values():
        for tag in ("bound", "free"):
            checked += rec[f"{tag}_rsa_checked"]
            same += rec[f"{tag}_rsa_same"]
            unmapped += rec[f"{tag}_unmapped"]
    print(f"  antigens rebuilt            {len(columns)} of {len(rows)}")
    print(f"  positions checked           {checked}")
    print(f"  accessibility identical     {same}"
          f"  ({100.0 * same / checked:.2f}% of them)")
    print(f"  positions the entry no longer maps  {unmapped}")
    if errors:
        print(f"  antigens that failed        {len(errors)}")
        for acc, err in errors[:10]:
            print(f"    {acc}  {err}")
    print("  An identical accessibility column means the chain, its "
          "assembly copies and the")
    print("  numbering are what the published run used, so what changes "
          "below is the radius.")
    print()

    sets = {}
    for feature in FEATURES:
        for radius in radii:
            for reading in ("bound", "free"):
                data = dataset(rows, columns, radius, reading, feature, label)
                sets[(feature, radius, reading)] = gains(data, feature)

    print("== the increment over accessibility, by reading ==")
    print(f"  {'feature, radius, reading':<26}{'mean gain':>9}"
          f"{'95% CI':>20}{'median':>10}{'of gap':>9}{'+/-/tie':>16}"
          f"{'p':>11}{'antigens':>7}")
    for feature in FEATURES:
        for radius in radii:
            for reading in ("bound", "free"):
                g = sets[(feature, radius, reading)]
                if not g:
                    print(f"  {feature} {radius:g} A {reading}: not scorable")
                    continue
                print(line(f"{feature} {radius:g} A {reading}",
                           describe(list(g.values()))))
        print()

    print("== the drop, bound minus free, per antigen ==")
    print(f"  {'feature, radius':<26}{'mean drop':>9}"
          f"{'95% CI':>20}{'median':>10}{'of gap':>9}{'+/-/tie':>16}"
          f"{'p':>11}{'antigens':>7}")
    for feature in FEATURES:
        for radius in radii:
            gb = sets[(feature, radius, "bound")]
            gf = sets[(feature, radius, "free")]
            shared = sorted(set(gb) & set(gf))
            if len(shared) < 3:
                print(f"  {feature} {radius:g} A: {len(shared)} shared "
                      "antigens, not scorable")
                continue
            print(line(f"{feature} {radius:g} A",
                       describe([gb[a] - gf[a] for a in shared])))
        print()
    print("  A drop that keeps its sign and its size at every radius means "
          "the radius is not")
    print("  what produced it. A drop that moves with the radius would mean "
          "the published")
    print("  radius has to be the main analysis.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--radii", type=float, nargs="*",
                    default=[13.0, 16.0, 18.0])
    ap.add_argument("--label", default="completed",
                    choices=("completed", "curated"))
    ap.add_argument("--limit", type=int, default=0,
                    help="build only this many antigens, for a trial run")
    ap.add_argument("--stage", default="all",
                    choices=("build", "report", "all"))
    args = ap.parse_args()
    if args.stage in ("build", "all"):
        build(args.radii, args.limit)
    if args.stage in ("report", "all"):
        report(args.radii, args.label)


if __name__ == "__main__":
    main()
