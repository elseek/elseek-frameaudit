# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What pooling residues across antigens costs, as a number.

Three of the four controls in this design already have a measured cost: the
position stratification moves RSA from 0.671 to 0.577, the assembly rule
mislabels 17.04% of diffraction contacts, and the bound coordinates inflate
the displacement parameter's incremental AUC from +0.0031 to +0.0997. The
fourth, averaging per antigen rather than pooling residues, did not, so it is
measured here: the pooled AUC over every residue of every antigen against the
mean of the per-antigen AUCs, on the same residues.

Pooling is not a smaller version of averaging. One antigen with 686 solved
complexes contributes as many residues as hundreds of small ones, so a pooled
figure is partly a statement about which proteins have been crystallised
often, and the between-antigen spread, which is what says whether a feature
can be relied on for an antigen nobody has scored, disappears entirely.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import benchmark, featscore                      # noqa: E402
from episieve.featscore import AntigenFeatures                 # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
IN = ROOT / "feat" / "antigens.jsonl"
LABEL = os.environ.get("PK_LABEL", "completed")
MASK = os.environ.get("PK_MASK", "surface_rep")
MIN_POSITIVE = int(os.environ.get("FEAT_MIN_POSITIVE", "5"))
MIN_NEGATIVE = int(os.environ.get("FEAT_MIN_NEGATIVE", "20"))

FEATURES = ("rsa", "cx", "hse_discotope2", "ellipsoid_pi", "hse_up",
            "emini", "parker", "flexibility", "chou_fasman_turn",
            "kolaskar_tongaonkar", "hse_down", "bfactor_z")


def main():
    data, chains = [], {}
    for line in IN.open():
        rec = json.loads(line)
        if "error" in rec:
            continue
        values = {k: np.asarray(v, dtype=float)
                  for k, v in rec["values"].items() if k in FEATURES}
        ep = np.asarray(rec[LABEL], dtype=bool)
        sf = np.asarray(rec[MASK], dtype=bool)
        d = AntigenFeatures(antigen=rec["accession"], pdb_id=rec["pdb"],
                            chain=rec["chain"], values=values,
                            epitope=ep, surface=sf)
        y = ep[sf]
        if int(y.sum()) < MIN_POSITIVE or int((~y).sum()) < MIN_NEGATIVE:
            continue
        data.append(d)
        chains[rec["accession"]] = rec.get("n_chain_records") or 0
    print(f"antigens {len(data)}   label {LABEL}   mask {MASK}")

    sizes = sorted(((int(d.surface.sum()), d.antigen) for d in data),
                   reverse=True)
    total = sum(n for n, _ in sizes)
    top5 = sum(n for n, _ in sizes[:5])
    print(f"residues in the mask {total}")
    print(f"  the five largest antigens hold {top5} of them "
          f"({100.0*top5/total:.1f}%): "
          + ", ".join(f"{a} {n}" for n, a in sizes[:5]))
    ent = np.array([n / total for n, _ in sizes])
    eff = 1.0 / float((ent ** 2).sum())
    print(f"  effective number of antigens if residues are pooled: "
          f"{eff:.1f} of {len(data)} "
          f"(inverse Simpson index of the residue shares)")

    print(f"\n  {'feature':20} {'per-antigen':>12} {'pooled':>8} "
          f"{'difference':>11} {'spread sd':>10}")
    for f in FEATURES:
        per, xs, ys = [], [], []
        for d in data:
            if f not in d.values:
                continue
            sel = d.mask(stratified=True)
            x = d.oriented(f)[sel]
            y = np.asarray(d.epitope, bool)[sel]
            ok = np.isfinite(x)
            x, y = x[ok], y[ok]
            if not y.sum() or not (~y).sum():
                continue
            per.append(benchmark.roc_auc(x, y))
            xs.append(x)
            ys.append(y)
        if not per:
            continue
        pooled = benchmark.roc_auc(np.concatenate(xs), np.concatenate(ys))
        mean = float(np.mean(per))
        print(f"  {f:20} {mean:12.4f} {pooled:8.4f} {pooled-mean:+11.4f} "
              f"{float(np.std(per)):10.4f}")


if __name__ == "__main__":
    main()
