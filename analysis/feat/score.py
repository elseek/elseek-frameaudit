# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Score the features on the 2x2 design: label definition x position stratum.

Blythe and Flower scored 484 amino-acid propensity scales against epitope
annotation and found none of them useful (doi:10.1110/ps.041059505). This is
the same kind of question asked of the materials the structural predictors are
actually built from, on labels that have been completed rather than taken from
one entry at a time, and with the position stratum separated out.

Every figure is computed per antigen and then averaged over antigens, so an
antigen with 686 solved complexes counts once. The direction of each feature
is fixed in advance in episieve.featscore, so a feature pointing the wrong way
is reported below half rather than flipped.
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


def load(label: str, surface: str, *, method: str = "", source: str = "values"):
    """One AntigenFeatures per antigen, for one cell's label and mask.

    ``method`` restricts to one experimental method. The B column is the one
    feature for which that is not optional: in a reconstruction the atomic
    displacement parameter is not a crystallographic temperature factor and
    the two are not on one scale, so a figure pooled over both methods is a
    figure for no quantity. ``source`` chooses the particle calculation or the
    isolated-chain one, both of which the build carries.
    """
    out = []
    dropped = []
    for line in IN.open():
        rec = json.loads(line)
        if "error" in rec:
            continue
        if method and rec.get("method") != method:
            continue
        values = {k: np.asarray(v, dtype=float)
                  for k, v in rec[source].items() if k in FEATURES}
        ep = np.asarray(rec[label], dtype=bool)
        sf = np.asarray(rec[surface], dtype=bool)
        data = AntigenFeatures(antigen=rec["accession"], pdb_id=rec["pdb"],
                               chain=rec["chain"], values=values,
                               epitope=ep, surface=sf)
        out.append(data)
        if int((ep & ~sf).sum()):
            dropped.append((rec["accession"], int((ep & ~sf).sum()),
                            int(ep.sum())))
    return out, dropped


def enough(data, *, stratified):
    sel = data.mask(stratified=stratified)
    y = np.asarray(data.epitope, bool)[sel]
    return int(y.sum()) >= MIN_POSITIVE and int((~y).sum()) >= MIN_NEGATIVE


def cell(label, surface, stratified, *, name, method="", source="values"):
    data, dropped = load(label, surface, method=method, source=source)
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
    table = {f: featscore.summarise(v) for f, v in scored.items()}
    print(f"  {'feature':20} {'AUC':>6} {'sd':>6} {'AUC-PR':>7} "
          f"{'cond':>6} {'rho|rsa':>8} {'n_ag':>5} {'pos':>7}")
    for f, s in sorted(table.items(), key=lambda kv: -kv[1][kv[0]]["auc"]):
        row = s[f]
        print(f"  {f:20} {row['auc']:6.3f} {row['auc_sd']:6.3f} "
              f"{row['auc_pr']:7.3f} {row['conditional_auc']:6.3f} "
              f"{row['partial_rho']:8.3f} {row['n_antigens']:5.0f} "
              f"{row['n_positive']:7.0f}")
    return {"usable": usable, "table": table}


#: The four surface masks the build carries, with what each one is. The
#: published definition's own mask is the first; the others say how much the
#: 2x2 turns on a choice the published definition never had to make, because
#: it never asked whether the antigen's own copies belong in the surface.
MASKS = (
    ("surface_rep", "published: 0.10 gate on the isolated chain"),
    ("surface_any", "the same, union over every entry of the antigen"),
    ("surface_particle", "published mask and the 0.10 gate on the particle"),
    ("surface_particle_only", "0.10 gate on the declared particle alone"),
)


def main():
    cells = {}
    for label in ("curated", "completed"):
        for stratified in (False, True):
            key = f"{label} / {'surface stratum' if stratified else 'all residues'}"
            cells[(label, stratified)] = cell(
                label, "surface_rep", stratified, name=key)

    print("\n\n=== the stratified cell under each of the four masks ===")
    print("The mask decides which residues are 'the rest of the surface', so a")
    print("figure that moves between masks is a figure about the mask.")
    for mask, what in MASKS:
        cell("completed", mask, True, name=f"completed / {mask}  ({what})")

    print("\n\n=== the B column, on the method it is a B column for ===")
    print("Pooling a crystallographic temperature factor with a")
    print("reconstruction's displacement parameter gives a figure for neither.")
    xray = cell("completed", "surface_rep", True,
                name="completed / surface stratum / X-ray only",
                method="X-ray diffraction")
    usable_x = xray.get("usable") or []
    if usable_x:
        rows = featscore.incremental_auc(usable_x, ["rsa"], "bfactor_z",
                                         stratified=True)
        if rows:
            base = np.mean([r[1] for r in rows])
            full = np.mean([r[2] for r in rows])
            gains = np.array([r[2] - r[1] for r in rows])
            print(f"  rsa + bfactor_z (X-ray)  base {base:.3f}  "
                  f"with {full:.3f}  gain {full - base:+.4f}  "
                  f"sd {gains.std():.4f}  antigens {len(rows)}  "
                  f"improved {int((gains > 0).sum())}/{len(rows)}")
            print("  This gain is measured on coordinates refined with the")
            print("  antibody in place, where the interface is ordered by the")
            print("  thing being predicted. feat/boundfree.py scores the same")
            print("  labels from antibody-free coordinates; until that table")
            print("  exists this number is an upper bound and not a result.")

    print("\n=== how much a new surface measure adds to RSA ===")
    # Correlation cannot settle redundancy: a measure can correlate with RSA
    # and still carry signal RSA does not. The gain is fitted without the
    # antigen it is scored on, so a gain is out of sample or it is nothing.
    usable = cells[("completed", True)].get("usable") or []
    if usable:
        for extra in ("ellipsoid_pi", "cx", "hse_discotope2", "bfactor_z"):
            rows = featscore.incremental_auc(usable, ["rsa"], extra,
                                             stratified=True)
            if not rows:
                continue
            base = np.mean([r[1] for r in rows])
            full = np.mean([r[2] for r in rows])
            gains = np.array([r[2] - r[1] for r in rows])
            print(f"  rsa + {extra:16} base {base:.3f}  with {full:.3f}  "
                  f"gain {full - base:+.4f}  "
                  f"sd {gains.std():.4f}  antigens {len(rows)}  "
                  f"improved {int((gains > 0).sum())}/{len(rows)}")

        print("\n=== correlation between the surface measures ===")
        mean, sd = featscore.correlation_matrix(usable, stratified=True)
        names = featscore.SURFACE_FEATURES
        print("        " + "".join(f"{n:>16}" for n in names))
        for i, n in enumerate(names):
            cellstr = "".join(f"{mean[i, j]:7.3f}+-{sd[i, j]:<6.3f}"
                              for j in range(len(names)))
            print(f"  {n:14}{cellstr}")


if __name__ == "__main__":
    main()
