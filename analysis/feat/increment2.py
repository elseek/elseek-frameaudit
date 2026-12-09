# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Out-of-sample incremental AUC over RSA, with the per-antigen gains kept.

increment.py reported the mean gain and how many antigens it held for, which
is not enough to test anything: a sign test has to put ties aside, and a
count of antigens where the gain was positive does not say how many were
exactly zero. The gains themselves are therefore written out, one row per
antigen per feature, and every statistic is computed from them afterwards.

An effect size and a test answer different questions here and the difference
matters: with a thousand antigens a mean gain of a thousandth of an AUC can
be separated from zero, so the test says whether the gain is real and only
the effect size says whether it is worth anything.
"""
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import featscore                                 # noqa: E402
from episieve.featscore import AntigenFeatures                 # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
IN = ROOT / "feat" / "antigens.jsonl"
OUT = ROOT / "feat" / "increment_gains.tsv"
WORKERS = int(os.environ.get("INC_WORKERS", "3"))
LABEL = os.environ.get("INC_LABEL", "completed")
MASK = os.environ.get("INC_MASK", "surface_rep")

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
    return extra, rows, round(time.time() - t0, 1)


def main():
    global DATA
    DATA = build()
    print(f"antigens scorable {len(DATA)}  label {LABEL}  mask {MASK}",
          flush=True)
    with OUT.open("w") as fh, Pool(WORKERS) as pool:
        fh.write("feature\tantigen\tauc_base\tauc_full\tgain\n")
        for extra, rows, secs in pool.imap_unordered(one, EXTRAS):
            for name, base, full in rows:
                fh.write(f"{extra}\t{name}\t{base:.6f}\t{full:.6f}\t"
                         f"{full - base:.6f}\n")
            fh.flush()
            g = np.array([r[2] - r[1] for r in rows])
            print(f"  {extra:20} n {len(rows)}  mean {g.mean():+.4f}  "
                  f"pos {int((g > 0).sum())}  neg {int((g < 0).sum())}  "
                  f"tie {int((g == 0).sum())}  [{secs}s]", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
