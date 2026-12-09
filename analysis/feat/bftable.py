# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Per-feature table of the bound value against the free value.

Two questions, and they are not the same one. Whether a feature means the same
thing on a structure solved without an antibody is a question about agreement,
answered by the per-residue rank correlation and the mean shift. Whether a
score built on it would have worked prospectively is a question about
discrimination, answered by scoring the same labels twice, once from the bound
coordinates and once from the free ones, and taking the paired difference.

Both are averaged over antigens, since the antigen is the unit of every
average in this design. The paired difference is reported with the share of
antigens it holds for and a sign test, because a mean difference of a few
thousandths over six hundred antigens and a mean difference that holds in
nine antigens out of ten are different claims.
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
IN = ROOT / "feat" / "boundfree.jsonl"
FEATURES = ("rsa", "ellipsoid_pi", "cx", "hse_up", "hse_down",
            "hse_discotope2", "bfactor_z", "bfactor",
            "parker", "emini", "flexibility",
            "kolaskar_tongaonkar", "chou_fasman_turn")
#: Features whose source claims epitope residues score lower, so that an AUC
#: is read the same way for every row. Taken from episieve.featscore.DIRECTION.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve.featscore import DIRECTION                          # noqa: E402


def sign_test(wins, n):
    """Two-sided exact binomial p for ``wins`` of ``n`` at even odds."""
    if n == 0:
        return float("nan")
    k = min(wins, n - wins)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * tail)


rows = [json.loads(l) for l in IN.open()]
errs = [r for r in rows if "error" in r]
ok = [r for r in rows if "error" not in r]
print(f"antigens compared {len(ok)}   not compared {len(errs)}")
from collections import Counter                                   # noqa: E402
for k, n in Counter(r["error"] for r in errs).most_common(6):
    print(f"  {n:4}  {k}")
if not ok:
    raise SystemExit
print(f"reference state: "
      + "  ".join(f"{k} {n}" for k, n in
                  Counter(r["ref_state"] for r in ok).most_common()))
print(f"shared residues per antigen: median "
      f"{int(np.median([r['n_shared'] for r in ok]))}   "
      f"total {sum(r['n_shared'] for r in ok)}")
print(f"reference rank: median "
      f"{int(np.median([r['ref_rank'] for r in ok]))}   "
      f"at rank 1: {sum(1 for r in ok if r['ref_rank'] == 1)}")

print()
print("## Does the feature mean the same thing without the antibody\n")
print(f"| {'feature':<20} | {'antigens':>8} | {'rho':>6} | {'median':>7} | "
      f"{'mean shift':>10} | {'shift/sd':>8} |")
print(f"|{'-'*22}|{'-'*10}|{'-'*8}|{'-'*9}|{'-'*12}|{'-'*10}|")
agree = {}
for f in FEATURES:
    rho = [r["features"][f]["rho"] for r in ok if f in r["features"]
           and np.isfinite(r["features"][f]["rho"])]
    if not rho:
        continue
    shift = [r["features"][f]["mean_delta"] for r in ok if f in r["features"]]
    norm = [r["features"][f]["mean_delta"] / r["features"][f]["sd_bound"]
            for r in ok if f in r["features"]
            and r["features"][f]["sd_bound"] > 1e-9]
    agree[f] = (len(rho), float(np.mean(rho)), float(np.median(rho)))
    print(f"| {f:<20} | {len(rho):8} | {np.mean(rho):6.3f} | "
          f"{np.median(rho):7.3f} | {np.mean(shift):+10.4f} | "
          f"{np.mean(norm):+8.3f} |")

for label in ("curated", "completed"):
    print()
    print(f"## What the bound coordinates appear to add: {label} labels\n")
    print(f"| {'feature':<20} | {'antigens':>8} | {'AUC bound':>9} | "
          f"{'AUC free':>8} | {'difference':>10} | {'bound wins':>10} | "
          f"{'p':>8} |")
    print(f"|{'-'*22}|{'-'*10}|{'-'*11}|{'-'*10}|{'-'*12}|{'-'*12}|{'-'*10}|")
    table = []
    for f in FEATURES:
        sign = DIRECTION.get(f, 0) or 1
        pairs = [(r["features"][f][f"auc_bound_{label}"],
                  r["features"][f][f"auc_free_{label}"])
                 for r in ok if f in r["features"]
                 and f"auc_bound_{label}" in r["features"][f]]
        pairs = [(sign * (b - 0.5) + 0.5, sign * (q - 0.5) + 0.5)
                 for b, q in pairs if np.isfinite(b) and np.isfinite(q)]
        if len(pairs) < 10:
            continue
        b = np.array([x for x, _ in pairs])
        q = np.array([y for _, y in pairs])
        d = b - q
        wins = int((d > 0).sum())
        table.append((f, len(pairs), b.mean(), q.mean(), d.mean(), wins,
                      sign_test(wins, int((d != 0).sum()))))
    for f, n, mb, mq, md, wins, p in sorted(table, key=lambda t: -t[2]):
        print(f"| {f:<20} | {n:8} | {mb:9.3f} | {mq:8.3f} | {md:+10.4f} | "
              f"{wins:5}/{n:<4} | {p:8.2g} |")
