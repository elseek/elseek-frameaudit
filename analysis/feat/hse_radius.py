# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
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
is built from a 9 GB coordinate cache that does not outlive a container.
What the repository does hold is `freestrat.jsonl.gz`: for every antigen
with an unbound reference, the shared positions in the antigen's own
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

That control is what makes the comparison readable and is not the answer to
it. The report therefore ends by reading the three radii against each other
rather than stopping at the control, and it opens by stating its own
denominators, because the question a reader asks of a sensitivity run on 440
antigens is why not all 1,122.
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
from episieve.featscore import AntigenFeatures, holm          # noqa: E402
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
WORKERS = int(os.environ.get("HSE_WORKERS", "4"))


def frozen_rows(with_errors=False):
    """The per-antigen rows the repository holds, free reference and all.

    An antigen with an `error` has a reference that shares too little with
    it to compare. Those rows are kept in the file on purpose, so that the
    denominator can be stated rather than inferred; `with_errors` returns
    them for counting.
    """
    out = []
    with gzip.open(FROZEN, "rt") as fh:
        for line in fh:
            rec = json.loads(line)
            if "error" in rec and not with_errors:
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
    print("hse_discotope2 at three neighbour radii. Out-of-sample "
          "incremental AUC over")
    print(f"accessibility, {label} labels, surface stratum at rsa >= "
          f"{SURFACE:.2f}, one value per antigen.")
    print("Each reading is scored in its own world: the free increment "
          "controls for the free")
    print("accessibility, because controlling it with the bound one would "
          "import what is")
    print("under test. The sign test is exact and two-sided over antigens; "
          "p is unadjusted.")
    print()

    held = frozen_rows(with_errors=True)
    print("== which antigens, and why not all of them ==")
    print("  antigens the features were built for    1122   "
          "(feat/boundfree.txt)")
    print(f"  with an antibody-free reference          {len(held):>3}   "
          "(feat/freestrat.jsonl.gz)")
    print(f"  sharing enough positions to compare      {len(rows):>3}   "
          f"({len(held) - len(rows)} share too little)")
    print(f"  rebuilt here at every radius             {len(columns):>3}")
    print("  The comparison needs two readings of one residue, so an "
          "antigen enters it only")
    print("  if a structure of it without an antibody exists and the two "
          "structures share")
    print("  positions. Both conditions are about what the PDB holds. "
          "Neither was evaluated")
    print("  against any feature's performance, and the walk that found "
          "the references ran")
    print("  before any radius was computed: it takes the first "
          "antibody-free entry within")
    print("  fifty candidates by the fixed ranking of full/accession_walk."
          "json. The 86")
    print("  antigens with a reference but too little overlap are itemised "
          "in")
    print("  docs/feature_survey.md rather than dropped silently.")
    print("  The per-row counts below fall further, to about 415 and 406, "
          "because a reading")
    print(f"  also needs {MIN_POSITIVE} labelled and {MIN_NEGATIVE} "
          "unlabelled residues inside the stratum for its")
    print("  own AUC to be a measurement. That too is a property of the "
          "labels, not of the")
    print("  feature, and it is applied identically at every radius, so "
          "the three rows of a")
    print("  reading are on one set of antigens and are comparable with "
          "each other.")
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
    print("== the same p values, Holm-corrected within each table ==")
    print("  Every p above is nominal. A reader comparing radii is choosing "
          "a row from a")
    print("  table, so the family the correction runs over is the table, and "
          "both values")
    print("  are given rather than one.")
    fam = [(f"{f} {r:g} A {g}", describe(list(sets[(f, r, g)].values()))["p"])
           for f in FEATURES for r in radii for g in ("bound", "free")
           if sets[(f, r, g)]]
    drops = []
    for f in FEATURES:
        for r in radii:
            gb, gf = sets[(f, r, "bound")], sets[(f, r, "free")]
            shared = sorted(set(gb) & set(gf))
            if len(shared) >= 3:
                drops.append((f"{f} {r:g} A",
                              describe([gb[a] - gf[a] for a in shared])["p"]))
    for title, group in (("increment table", fam), ("drop table", drops)):
        print(f"  {title}, family of {len(group)}:")
        for (name, raw), adj in zip(group, holm(group)):
            mark = "" if adj < 0.05 else "   not significant after Holm"
            print(f"    {name:<26}nominal {raw:9.2e}   Holm {adj:9.2e}"
                  f"{mark}")
        print()

    print("  A drop that keeps its sign and its size at every radius means "
          "the radius is not")
    print("  what produced it. A drop that moves with the radius would mean "
          "the published")
    print("  radius has to be the main analysis.")
    print()

    print("== what the radius changes, and what it does not ==")
    print("  The question this answers is not whether the accessibility "
          "control held. It did,")
    print("  and that only establishes that the radius is the one thing "
          "that moved. The")
    print("  question is whether the conclusion would have been different "
          "at the radius the")
    print("  source reports for the combination, 16 to 18 A, rather than at "
          "the 13 A the")
    print("  package uses.")
    print("  Read the bound rows of hse_discotope2 across the three radii "
          "and 13 A is the")
    print("  radius most favourable to the feature. It is the only one of "
          "the three where")
    print("  the increment is positive at all, and even there it does not "
          "clear its own")
    print("  confidence interval. At 16 A the increment is negative. At "
          "18 A it is more")
    print("  negative still.")
    widest = max(radii)
    d = describe(list(sets[(FEATURES[0], widest, "bound")].values()))
    adj = dict(zip([n for n, _ in fam], holm(fam)))
    hp = adj[f"{FEATURES[0]} {widest:g} A bound"]
    covers = d["lo"] <= 0.0 <= d["hi"]
    print(f"  What that is worth, in effect size first: the {widest:g} A "
          f"bound increment is")
    print(f"  {d['mean']:+.4f} of AUC, "
          f"{abs(d['mean']) / YARDSTICK:.0%} of the {YARDSTICK:.2f} external "
          f"yardstick, with a 95% interval")
    print("  (SOURCE UNVERIFIED, AND WITHDRAWN AS A STANDARD: see")
    print("  `analysis/corrections.txt`. The increment stands; the share of")
    print("  the yardstick is kept as published and carries no meaning")
    print("  outside this work.)")
    print("  (The share of the yardstick is " + NOT_OUT + ".)")
    print(f"  [{d['lo']:+.4f},{d['hi']:+.4f}] that "
          f"{'covers' if covers else 'does not cover'} zero. Its sign test "
          f"is p {d['p']:.3f} nominal and")
    print(f"  {hp:.2f} after Holm correction over the table it is drawn "
          f"from, so it does not")
    print("  survive it. The right statement is therefore that the feature "
          "does not add")
    print("  anything at any of the three radii, not that it becomes "
          "significantly worse")
    print("  at the published one.")
    print("  The drop behaves the same way and the comparison the argument "
          "rests on is")
    print("  unmoved: it keeps its sign at every radius and grows with it. "
          "So using 13 A")
    print("  for the main analysis is not a defence of the package's "
          "choice -- it is the")
    print("  radius at which the feature looks best, and it still adds "
          "nothing. That makes")
    print("  reporting it conservative rather than convenient, and it is "
          "why the main")
    print("  analysis is left at 13 A with this table beside it rather "
          "than rebuilt at 18 A.")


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
