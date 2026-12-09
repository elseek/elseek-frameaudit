# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Out-of-sample incremental AUC over RSA, for every feature, not only the
geometric ones.

Four of the twelve features were put through this in score.py and came back
near zero. That is an answer about those four. The sequence propensity scales
are what the same predictors use for their non-structural term, and whether
they add anything over exposure is the same question asked of different
material, so the same statistic has to be computed for them before anything
is said about the set as a whole.

Each antigen is scored by a combination fitted on every other antigen. The
leave-one-out fit is exact, not an influence approximation: the base fit is
recomputed for every held-out antigen, and the only economy taken is that the
base is computed once and reused across the extra features, since it does not
depend on which extra feature is being tested.
"""
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np

from episieve import featscore
from episieve.featscore import AntigenFeatures

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
IN = ROOT / "feat" / "antigens.jsonl"
OUT = ROOT / "feat" / "increment.json"
WORKERS = int(os.environ.get("INC_WORKERS", "2"))
LABEL = os.environ.get("INC_LABEL", "completed")
MASK = os.environ.get("INC_MASK", "surface_rep")
METHOD = os.environ.get("INC_METHOD", "")

BASE = "rsa"
EXTRAS = ("cx", "hse_discotope2", "hse_up", "hse_down", "ellipsoid_pi",
          "bfactor_z", "emini", "parker", "flexibility",
          "chou_fasman_turn", "kolaskar_tongaonkar")
FEATURES = (BASE,) + EXTRAS

MIN_POSITIVE = int(os.environ.get("FEAT_MIN_POSITIVE", "5"))
MIN_NEGATIVE = int(os.environ.get("FEAT_MIN_NEGATIVE", "20"))

DATA = []


def build():
    out = []
    for line in IN.open():
        rec = json.loads(line)
        if "error" in rec:
            continue
        if METHOD and (rec.get("method") or "?") != METHOD:
            continue
        values = {k: np.asarray(v, dtype=float)
                  for k, v in rec["values"].items() if k in FEATURES}
        ep = np.asarray(rec[LABEL], dtype=bool)
        sf = np.asarray(rec[MASK], dtype=bool)
        d = AntigenFeatures(antigen=rec["accession"], pdb_id=rec["pdb"],
                            chain=rec["chain"], values=values,
                            epitope=ep, surface=sf)
        sel = d.mask(stratified=True)
        y = ep[sel]
        if int(y.sum()) < MIN_POSITIVE or int((~y).sum()) < MIN_NEGATIVE:
            continue
        out.append(d)
    return out


def one(extra):
    t0 = time.time()
    rows = featscore.incremental_auc(DATA, [BASE], extra, stratified=True)
    if not rows:
        return extra, None
    base = np.array([r[1] for r in rows])
    full = np.array([r[2] for r in rows])
    gains = full - base
    # Sign test on the per-antigen gain: the mean gain can be carried by a few
    # antigens, so the share it holds for is reported beside it.
    up = int((gains > 0).sum())
    return extra, {
        "antigens": len(rows),
        "base": float(base.mean()),
        "with": float(full.mean()),
        "gain": float(gains.mean()),
        "gain_sd": float(gains.std()),
        "gain_median": float(np.median(gains)),
        "improved": up,
        "seconds": round(time.time() - t0, 1),
    }


def main():
    global DATA
    DATA = build()
    print(f"antigens scorable {len(DATA)}  label {LABEL}  mask {MASK}"
          f"{'  method ' + METHOD if METHOD else ''}", flush=True)
    results = {}
    with Pool(WORKERS) as pool:
        for extra, row in pool.imap_unordered(one, EXTRAS):
            results[extra] = row
            if row:
                print(f"  rsa + {extra:20} base {row['base']:.3f}  "
                      f"with {row['with']:.3f}  gain {row['gain']:+.4f}  "
                      f"sd {row['gain_sd']:.4f}  median {row['gain_median']:+.4f}  "
                      f"antigens {row['antigens']}  "
                      f"improved {row['improved']}/{row['antigens']} "
                      f"({100.0*row['improved']/row['antigens']:.1f}%)  "
                      f"[{row['seconds']}s]", flush=True)
            else:
                print(f"  rsa + {extra:20} not scorable", flush=True)
            OUT.write_text(json.dumps(results, indent=1))
    print("\n=== ordered by gain ===", flush=True)
    for extra, row in sorted(results.items(),
                             key=lambda kv: -(kv[1] or {}).get("gain", -9)):
        if not row:
            continue
        print(f"  {extra:20} {row['gain']:+.4f}  "
              f"improved {100.0*row['improved']/row['antigens']:5.1f}%")


if __name__ == "__main__":
    main()
