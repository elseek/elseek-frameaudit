# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""How concentrated each feature's incremental gain is across antigens.

A mean gain whose confidence interval excludes zero and whose sign test does
not survive correction is not a contradiction: it is what happens when a
small number of antigens carry the whole mean and the median antigen gains
nothing. The two statistics answer different questions, so both are reported
and this measures the thing that reconciles them.

The share is the total gain of the top decile of antigens as a percentage of
the total gain of all of them. Above 100% means the rest of the set, taken
together, loses ground.
"""
import argparse
import csv
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gains", help="increment_gains.tsv")
    args = ap.parse_args()

    by_feature = defaultdict(list)
    with open(args.gains) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            by_feature[rec["feature"]].append(float(rec["gain"]))

    rows = []
    for feature, gains in by_feature.items():
        gains.sort(reverse=True)
        n = len(gains)
        k = max(1, round(n * 0.10))
        top, rest = gains[:k], gains[k:]
        total = sum(gains)
        mid = sorted(gains)
        median = (mid[n // 2] if n % 2 else
                  (mid[n // 2 - 1] + mid[n // 2]) / 2)
        rows.append({
            "feature": feature, "antigens": n, "mean": total / n,
            "median": median, "top_decile": k,
            "top_mean": sum(top) / len(top),
            "rest_mean": sum(rest) / len(rest) if rest else float("nan"),
            # A share of a negative total would come out negative and read
            # as the opposite of what it is, so it is left out where the
            # feature loses ground overall.
            "share": (100.0 * sum(top) / total if total > 0
                      else float("nan")),
            "positive": sum(1 for g in gains if g > 0),
        })

    rows.sort(key=lambda r: -r["mean"])
    print("concentration of the out-of-sample incremental gain over RSA")
    print("completed labels, surface stratum; top decile by gain\n")
    print(f"  {'feature':<21}{'mean':>9}{'median':>9}"
          f"{'top 10% mean':>14}{'rest mean':>11}{'top 10% share':>15}"
          f"{'improved':>10}")
    for r in rows:
        share = (f"{r['share']:>14.1f}%" if r["share"] == r["share"]
                 else f"{'-':>15}")
        print(f"  {r['feature']:<21}{r['mean']:>+9.4f}{r['median']:>+9.4f}"
              f"{r['top_mean']:>+14.4f}{r['rest_mean']:>+11.4f}" + share
              + f"{r['positive'] / r['antigens'] * 100:>9.1f}%")


if __name__ == "__main__":
    main()
