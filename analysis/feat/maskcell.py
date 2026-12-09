# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The mask sensitivity measured where the mask actually differs.

Comparing the four masks over every antigen understates the test, because
most representative entries have no second copy of their own entity and
their particle mask is their isolated mask: the denominator those antigens
contribute is identical under both, and averaging them in dilutes the
comparison towards no difference by construction.

So the comparison is run twice: over every scorable antigen, which is the
figure that belongs in the results, and over the antigens whose mask the
choice changes at all, which is the figure that says whether the conclusion
would survive if every antigen were oligomeric. The second is the real test
of the choice and the first is the real size of its effect.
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
MASKS = ("surface_rep", "surface_any", "surface_particle")
PAIRS = (("surface_rep", "surface_particle"),
         ("surface_rep", "surface_any"))


def read_once():
    recs = []
    for line in IN.open():
        rec = json.loads(line)
        if "error" in rec:
            continue
        recs.append({
            "accession": rec["accession"], "pdb": rec["pdb"],
            "chain": rec["chain"],
            "values": {k: np.asarray(v, dtype=np.float32)
                       for k, v in rec["values"].items() if k in FEATURES},
            "completed": np.asarray(rec["completed"], dtype=bool),
            **{m: np.asarray(rec[m], dtype=bool) for m in MASKS},
        })
    return recs


def af(rec, mask):
    return AntigenFeatures(
        antigen=rec["accession"], pdb_id=rec["pdb"], chain=rec["chain"],
        values={k: v.astype(float) for k, v in rec["values"].items()},
        epitope=rec["completed"], surface=rec[mask])


def enough(d):
    sel = d.mask(stratified=True)
    y = np.asarray(d.epitope, bool)[sel]
    return int(y.sum()) >= MIN_POSITIVE and int((~y).sum()) >= MIN_NEGATIVE


def table(recs, mask):
    usable = [d for d in (af(r, mask) for r in recs) if enough(d)]
    if not usable:
        return {}, 0
    scored = {f: [featscore.score_feature(d, f, stratified=True,
                                          control=featscore.CONTROL)
                  for d in usable] for f in FEATURES if f in usable[0].values}
    return {f: featscore.summarise(v)[f] for f, v in scored.items()}, len(usable)


def compare(recs, a, b, *, name):
    ta, na = table(recs, a)
    tb, nb = table(recs, b)
    if not ta or not tb:
        print(f"\n=== {name}: not scorable ===")
        return
    size_a = sum(int(r[a].sum()) for r in recs)
    size_b = sum(int(r[b].sum()) for r in recs)
    lost = sum(int((r[a] & ~r[b]).sum()) for r in recs)
    gained = sum(int((r[b] & ~r[a]).sum()) for r in recs)
    print(f"\n=== {name} ===")
    print(f"antigens {len(recs)}  scorable under {a} {na}, under {b} {nb}")
    print(f"mask size {a} {size_a}, {b} {size_b}; "
          f"{b} drops {lost} and adds {gained}, "
          f"so {100.0*(lost+gained)/max(size_a,1):.2f}% of the "
          f"{a} denominator is a different residue")
    print(f"  {'feature':20} {'AUC a':>7} {'AUC b':>7} {'dAUC':>7} "
          f"{'cond a':>7} {'cond b':>7} {'rho a':>7} {'rho b':>7}")
    for f in sorted(ta, key=lambda k: -ta[k]["auc"]):
        if f not in tb:
            continue
        print(f"  {f:20} {ta[f]['auc']:7.3f} {tb[f]['auc']:7.3f} "
              f"{tb[f]['auc']-ta[f]['auc']:+7.3f} "
              f"{ta[f]['conditional_auc']:7.3f} {tb[f]['conditional_auc']:7.3f} "
              f"{ta[f]['partial_rho']:7.3f} {tb[f]['partial_rho']:7.3f}")
    d = np.array([tb[f]["auc"] - ta[f]["auc"] for f in ta if f in tb])
    dc = np.array([tb[f]["conditional_auc"] - ta[f]["conditional_auc"]
                   for f in ta if f in tb])
    dr = np.array([tb[f]["partial_rho"] - ta[f]["partial_rho"]
                   for f in ta if f in tb])
    print(f"  largest move: AUC {np.nanmax(np.abs(d)):.4f}, "
          f"conditional AUC {np.nanmax(np.abs(dc)):.4f}, "
          f"partial rho {np.nanmax(np.abs(dr)):.4f}")


def main():
    recs = read_once()
    print(f"records parsed {len(recs)}")
    for a, b in PAIRS:
        compare(recs, a, b, name=f"{a} vs {b}, every antigen")
        sub = [r for r in recs if int((r[a] ^ r[b]).sum())]
        print(f"\n  antigens whose mask the choice changes: {len(sub)} of "
              f"{len(recs)} ({100.0*len(sub)/len(recs):.1f}%)")
        if sub:
            compare(sub, a, b,
                    name=f"{a} vs {b}, only the antigens it changes")


if __name__ == "__main__":
    main()
