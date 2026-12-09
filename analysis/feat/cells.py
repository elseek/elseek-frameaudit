# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The four cells of the 2x2 in full, with every denominator stated.

score.py printed the means. This prints what they are means over: for each
cell and each of the twelve features, the antigens that could be scored, the
residues inside the cell's mask, the labelled residues among them, and the
unlabelled ones. A mean without its denominator is not a measurement, and the
features do not all cover the same antigens, so the counts are per feature
rather than per cell.

It also measures the mask itself. Four masks were built because the published
definition never had to say whether the antigen's own copies belong in the
surface, and which residues count as 'the rest of the surface' is the
denominator of every stratified figure here. How much the answer moves when
that denominator is rebuilt was not knowable before measuring it.
"""
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np

from episieve import featscore
from episieve.featscore import AntigenFeatures

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
IN = ROOT / "feat" / "antigens.jsonl"
MIN_POSITIVE = int(os.environ.get("FEAT_MIN_POSITIVE", "5"))
MIN_NEGATIVE = int(os.environ.get("FEAT_MIN_NEGATIVE", "20"))

FEATURES = ("rsa", "ellipsoid_pi", "cx", "hse_up", "hse_down",
            "hse_discotope2", "bfactor_z",
            "parker", "emini", "flexibility",
            "kolaskar_tongaonkar", "chou_fasman_turn")

MASKS = ("surface_rep", "surface_any",
         "surface_particle", "surface_particle_only")


def read_once():
    """Every record, parsed once, as the arrays the scorer needs.

    The table is 134 MB of JSON and the cells below are nine views of it, so
    parsing it once and holding float32 is the difference between a minute and
    a quarter of an hour.
    """
    recs = []
    for line in IN.open():
        rec = json.loads(line)
        if "error" in rec:
            continue
        recs.append({
            "accession": rec["accession"],
            "pdb": rec["pdb"],
            "chain": rec["chain"],
            "method": rec.get("method") or "?",
            "values": {k: np.asarray(v, dtype=np.float32)
                       for k, v in rec["values"].items() if k in FEATURES},
            "curated": np.asarray(rec["curated"], dtype=bool),
            "completed": np.asarray(rec["completed"], dtype=bool),
            **{m: np.asarray(rec[m], dtype=bool) for m in MASKS},
        })
    return recs


def frame(recs, label, mask, *, method=""):
    out, dropped = [], []
    for rec in recs:
        if method and rec["method"] != method:
            continue
        ep, sf = rec[label], rec[mask]
        out.append(AntigenFeatures(
            antigen=rec["accession"], pdb_id=rec["pdb"], chain=rec["chain"],
            values={k: v.astype(float) for k, v in rec["values"].items()},
            epitope=ep, surface=sf))
        n = int((ep & ~sf).sum())
        if n:
            dropped.append((rec["accession"], n, int(ep.sum())))
    return out, dropped


def enough(data, *, stratified):
    sel = data.mask(stratified=stratified)
    y = np.asarray(data.epitope, bool)[sel]
    return int(y.sum()) >= MIN_POSITIVE and int((~y).sum()) >= MIN_NEGATIVE


def cell(recs, label, mask, stratified, *, name, method=""):
    data, dropped = frame(recs, label, mask, method=method)
    usable = [d for d in data if enough(d, stratified=stratified)]
    print(f"\n=== {name} ===")
    print(f"antigens with a table {len(data)}   scorable {len(usable)}")
    if dropped and stratified:
        total = sum(d[1] for d in dropped)
        print(f"labelled residues outside the mask, dropped by the stratum: "
              f"{total} over {len(dropped)} antigens")
    if not usable:
        return {}
    scored = {f: [featscore.score_feature(d, f, stratified=stratified,
                                          control=featscore.CONTROL)
                  for d in usable] for f in FEATURES if f in usable[0].values}
    table = {f: featscore.summarise(v)[f] for f, v in scored.items()}
    print(f"  {'feature':20} {'AUC':>6} {'sd':>6} {'AUC-PR':>7} "
          f"{'cond':>6} {'rho|rsa':>8} {'n_ag':>6} {'n_res':>8} "
          f"{'pos':>7} {'neg':>8} {'pos%':>6}")
    for f, row in sorted(table.items(), key=lambda kv: -kv[1]["auc"]):
        neg = row["n_residues"] - row["n_positive"]
        pct = 100.0 * row["n_positive"] / max(row["n_residues"], 1)
        print(f"  {f:20} {row['auc']:6.3f} {row['auc_sd']:6.3f} "
              f"{row['auc_pr']:7.3f} {row['conditional_auc']:6.3f} "
              f"{row['partial_rho']:8.3f} {row['n_antigens']:6.0f} "
              f"{row['n_residues']:8.0f} {row['n_positive']:7.0f} "
              f"{neg:8.0f} {pct:6.2f}")
    return {"usable": usable, "table": table}


def mask_sizes(recs):
    """What the four masks disagree about, in residues.

    The stratified AUC is computed inside a mask, so the mask is the
    denominator. Two figures are needed: how big each mask is, and how much of
    it is not the published mask's, because a mask of the same size built from
    different residues is still a different denominator.
    """
    print("\n\n=== what the four masks disagree about ===")
    tot = {m: 0 for m in MASKS}
    pos = {m: 0 for m in MASKS}
    only_a = {m: 0 for m in MASKS}        # in this mask, not in surface_rep
    only_b = {m: 0 for m in MASKS}        # in surface_rep, not in this mask
    union = {m: 0 for m in MASKS}
    residues = 0
    for rec in recs:
        ref = rec["surface_rep"]
        residues += len(ref)
        for m in MASKS:
            cur = rec[m]
            tot[m] += int(cur.sum())
            pos[m] += int((cur & rec["completed"]).sum())
            only_a[m] += int((cur & ~ref).sum())
            only_b[m] += int((ref & ~cur).sum())
            union[m] += int((cur | ref).sum())
    print(f"residues in the build: {residues}")
    print(f"  {'mask':24} {'in mask':>9} {'of all':>7} {'labelled':>9} "
          f"{'added':>8} {'removed':>8} {'changed':>8} {'/published':>11}")
    ref_n = tot["surface_rep"]
    for m in MASKS:
        changed = only_a[m] + only_b[m]
        print(f"  {m:24} {tot[m]:9d} {100.0*tot[m]/residues:6.2f}% "
              f"{pos[m]:9d} {only_a[m]:8d} {only_b[m]:8d} {changed:8d} "
              f"{100.0*changed/ref_n:10.2f}%")
    widest = max(tot, key=lambda m: tot[m])
    narrowest = min(tot, key=lambda m: tot[m])
    print(f"  widest {widest} {tot[widest]}, narrowest {narrowest} "
          f"{tot[narrowest]}, spread "
          f"{100.0*(tot[widest]-tot[narrowest])/tot[narrowest]:.2f}% of the "
          f"narrower")
    sym = only_a[widest] + only_b[widest]
    print(f"  residues the widest and the published mask disagree on: {sym} "
          f"({100.0*sym/union[widest]:.2f}% of their union)")


def main():
    recs = read_once()
    print(f"records parsed {len(recs)}")
    cells = {}
    for label in ("curated", "completed"):
        for stratified in (False, True):
            key = (f"{label} / "
                   f"{'surface stratum' if stratified else 'all residues'}")
            cells[(label, stratified)] = cell(
                recs, label, "surface_rep", stratified, name=key)

    print("\n\n=== the stratified cell under each of the four masks ===")
    for m in MASKS:
        cell(recs, "completed", m, True, name=f"completed / {m}")

    cell(recs, "completed", "surface_rep", True, method="X-ray diffraction",
         name="completed / surface stratum / X-ray only")
    mask_sizes(recs)


if __name__ == "__main__":
    main()
