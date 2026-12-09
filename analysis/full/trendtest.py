# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Is the diffraction refusal rate flat, as a number rather than as a look.

The claim the method table rests on is that the pooled refusal rate falls
while the diffraction rate does not. Reading that off a column of percentages
is not a test, and "no significant trend" would not be one either: a null
result with wide bounds is consistent with a steep decline. So the slope is
estimated with an interval, in both strata, and the two intervals are set
beside each other. If the diffraction interval excludes a decline of the size
the pooled series shows, the defect is a property of crystallography and not of
a change in deposition practice.

The unit is the antigen-antibody contact pair, and pairs are clustered inside
entries: one entry can contribute thirty of them, refused or kept together.
A binomial standard error ignores that and overstates every significance here,
so the slope carries a cluster-robust interval and a permutation p in which
whole entries, not pairs, are relabelled.

Deposition years come from PDBe's search index: the updated coordinate files
are stripped of _pdbx_database_status.
"""
import json
import math
import os
import random
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
XRAY = "X-ray diffraction"
EM = "Electron Microscopy"
#: Release lags deposition, so the most recent deposition year is not yet a
#: complete sample of its own depositions and is kept out of every estimate.
INCOMPLETE_FROM = "2026"
PERMUTATIONS = 2000
SEED = 20260103

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
ok = [r for r in rows if "error" not in r]
meta = json.loads((ROOT / "full" / "method.json").read_text())
dates = json.loads((ROOT / "full" / "dates.json").read_text())


def method(r):
    return (meta.get(r["pdb"], {}).get("method") or "?").strip()


#: One row per entry: year, method, pairs kept, pairs refused.
entries = []
for r in ok:
    if r["pdb"] not in dates:
        continue
    kept = len(r.get("antigens") or [])
    refused = len(r.get("crossings") or [])
    if kept + refused == 0:
        continue
    entries.append({"pdb": r["pdb"], "year": int(dates[r["pdb"]][:4]),
                    "method": method(r), "kept": kept, "refused": refused,
                    "assemblies": len(r.get("assemblies") or [])})

total_pairs = sum(e["kept"] + e["refused"] for e in entries)
print(f"entries with at least one contact pair : {len(entries)}")
print(f"contact pairs                          : {total_pairs}")
print(f"refused                                : "
      f"{sum(e['refused'] for e in entries)}")
print(f"years                                  : "
      f"{min(e['year'] for e in entries)}-{max(e['year'] for e in entries)}")


# --- the table, with the early depositions in it -------------------------
#: Four-year bins before 2012 and two-year bins after, so that no bin rests on
#: a handful of pairs. The published benchmarks drew on the early depositions,
#: so leaving them out of the table would be leaving out the period the
#: comparison is against.
BINS = [("1986-1999", 1900, 1999), ("2000-2003", 2000, 2003),
        ("2004-2007", 2004, 2007), ("2008-2011", 2008, 2011)]
BINS += [(f"{y}-{y+1}", y, y + 1) for y in range(2012, 2026, 2)]
BINS += [("2026 (partial)", 2026, 2100)]


def bin_rates(sub):
    kept = sum(e["kept"] for e in sub)
    ref = sum(e["refused"] for e in sub)
    n = kept + ref
    return (ref / n if n else float("nan")), n, ref


print()
print("## Refusal rate by deposition period\n")
print(f"| {'deposited':<14} | {'entries':>7} | {'pairs':>6} | "
      f"{'X-ray pairs':>11} | {'pooled':>8} | {'X-ray':>8} | {'EM':>7} | "
      f"{'w x r':>8} |")
print(f"|{'-'*16}|{'-'*9}|{'-'*8}|{'-'*13}|{'-'*10}|{'-'*10}|{'-'*9}"
      f"|{'-'*10}|")
for name, lo, hi in BINS:
    sub = [e for e in entries if lo <= e["year"] <= hi]
    if not sub:
        continue
    pooled, pairs, _ = bin_rates(sub)
    xr, nxp, _ = bin_rates([e for e in sub if e["method"] == XRAY])
    em, nem, _ = bin_rates([e for e in sub if e["method"] == EM])
    # The weight that actually enters the pooled rate is the share of contact
    # pairs that are diffraction, not the share of entries: the pooled rate is
    # the pair-weighted mean of the two strata.
    w = nxp / pairs if pairs else float("nan")
    identity = w * xr if xr == xr else float("nan")
    print(f"| {name:<14} | {len(sub):7} | {pairs:6} | {w:11.1%} | "
          f"{pooled:8.2%} | "
          + (f"{xr:8.2%}" if xr == xr else "       -")
          + " | " + (f"{em:7.2%}" if em == em else "      -")
          + " | " + (f"{identity:8.2%}" if identity == identity else "       -")
          + " |")
print()
print("The last column is the first two multiplied. It equals the pooled rate")
print("in every period, exactly, because the reconstruction rate is exactly")
print("zero: the pooled rate IS the diffraction share times the diffraction")
print("rate. Nothing about the defect has to change for the pooled figure to")
print("fall; the share falling is sufficient, and it is what happened.")
print()
print("The last row is incomplete: release lags deposition, so entries")
print("deposited in 2026 are a biased sample of 2026's depositions. It is")
print("shown because leaving it out silently would be worse, and it is kept")
print("out of every estimate below.")


# --- a logistic slope with a cluster-robust interval ---------------------
def logistic_slope(pairs, clusters, x, *, slope_only=False, extra=None):
    """Slope of refusal on ``x``, with naive and cluster-robust covariance.

    ``pairs`` is (refused, kept) per row and ``clusters`` the entry each row
    belongs to. Rows are aggregated binomial counts, which is the same
    likelihood as one row per pair and keeps the design matrix small.

    ``extra`` holds further columns to adjust for. The one that matters here is
    how many assemblies the file declares: the refusal rate rises with that
    number by construction, so a rise over time could be a rise in copies per
    file rather than anything about the defect, and the two are separated by
    putting both in one model.
    """
    x = np.asarray(x, dtype=float)
    ref = np.asarray([p[0] for p in pairs], dtype=float)
    kept = np.asarray([p[1] for p in pairs], dtype=float)
    n = ref + kept
    cols = [np.ones(len(x)), x]
    if extra is not None:
        cols += [np.asarray(c, dtype=float) for c in extra]
    X = np.column_stack(cols)
    b = np.zeros(X.shape[1])
    for _ in range(100):
        eta = np.clip(X @ b, -30, 30)
        p = 1.0 / (1.0 + np.exp(-eta))
        w = n * p * (1.0 - p)
        grad = X.T @ (ref - n * p)
        hess = (X.T * w) @ X
        try:
            step = np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            return None
        b = b + step
        if np.max(np.abs(step)) < 1e-10:
            break
    k = X.shape[1]
    if slope_only:
        return b, None, None, 0.0
    eta = np.clip(X @ b, -30, 30)
    p = 1.0 / (1.0 + np.exp(-eta))
    w = n * p * (1.0 - p)
    bread = np.linalg.inv((X.T * w) @ X)
    naive = bread
    # Sandwich over entries: each entry's score contribution summed first, so
    # thirty pairs refused together count as one observation's worth of
    # evidence and not thirty.
    index = {c: i for i, c in enumerate(dict.fromkeys(clusters))}
    which = np.fromiter((index[c] for c in clusters), dtype=int, count=len(x))
    score = X * (ref - n * p)[:, None]
    sums = np.zeros((len(index), k))
    np.add.at(sums, which, score)
    meat = sums.T @ sums
    g = len(index)
    scale = g / max(g - 1, 1) * (len(x) - 1) / max(len(x) - k, 1)
    robust = bread @ (meat * scale) @ bread
    return b, naive, robust, float(p.mean())


def assembly_dummies(sub):
    """Indicator columns for 2, 3 and 4-or-more declared assemblies.

    Strata rather than a count, because the relation is not linear: the rate
    is exactly zero at one assembly and then 22%, 33%, 37%.
    """
    a = [e["assemblies"] for e in sub]
    return [[1.0 if x == 2 else 0.0 for x in a],
            [1.0 if x == 3 else 0.0 for x in a],
            [1.0 if x >= 4 else 0.0 for x in a]]


def report_slope(label, sub, *, adjust=False, permute=True):
    """Slope per decade, with both intervals and a permutation p."""
    if not sub:
        print(f"  {label}: nothing to fit")
        return
    base = np.mean([e["year"] for e in sub])
    pairs = [(e["refused"], e["kept"]) for e in sub]
    clusters = [e["pdb"] for e in sub]
    x = [(e["year"] - base) / 10.0 for e in sub]
    extra = assembly_dummies(sub) if adjust else None
    got = logistic_slope(pairs, clusters, x, extra=extra)
    if got is None:
        print(f"  {label}: the fit did not converge")
        return
    b, naive, robust, pbar = got
    slope = b[1]
    se_n = math.sqrt(max(naive[1, 1], 0.0))
    se_r = math.sqrt(max(robust[1, 1], 0.0))
    lo, hi = slope - 1.96 * se_r, slope + 1.96 * se_r
    z = slope / se_r if se_r > 0 else float("nan")
    pval = 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))
    # The same slope in the units a reader thinks in: percentage points of
    # refusal per decade, at the stratum's own mean rate.
    mean_ref = (sum(e["refused"] for e in sub)
                / sum(e["refused"] + e["kept"] for e in sub))
    scale = mean_ref * (1 - mean_ref)
    print(f"  {label}")
    print(f"    entries {len(sub)}   pairs "
          f"{sum(e['refused'] + e['kept'] for e in sub)}   "
          f"refusal {mean_ref:.2%}")
    print(f"    log-odds slope per decade {slope:+.4f}   "
          f"se naive {se_n:.4f}   se entry-clustered {se_r:.4f}")
    print(f"    95% CI (clustered) {lo:+.4f} to {hi:+.4f}   "
          f"odds ratio {math.exp(slope):.3f} ({math.exp(lo):.3f}-"
          f"{math.exp(hi):.3f})   Wald p {pval:.3g}")
    print(f"    in rate terms {scale*slope*100:+.2f} pp per decade "
          f"(CI {scale*lo*100:+.2f} to {scale*hi*100:+.2f})")

    if not permute:
        return slope, lo, hi
    # Permutation over entries: the year label travels with the whole entry.
    rng = random.Random(SEED)
    years = [e["year"] for e in sub]
    extreme = 0
    done = 0
    for _ in range(PERMUTATIONS):
        shuffled = years[:]
        rng.shuffle(shuffled)
        xp = [(y - base) / 10.0 for y in shuffled]
        g2 = logistic_slope(pairs, clusters, xp, slope_only=True, extra=extra)
        if g2 is None:
            continue
        done += 1
        if abs(g2[0][1]) >= abs(slope):
            extreme += 1
    if done:
        print(f"    permutation p (entries relabelled, {done} draws) "
              f"{(extreme + 1) / (done + 1):.4f}")
    return slope, lo, hi


print()
print("## Does the rate move with deposition year\n")
print("Fitted on the pairs themselves, year centred, slope per decade.")
print("Entries deposited in 2026 excluded.\n")
usable = [e for e in entries if e["year"] < int(INCOMPLETE_FROM)]
x_sub = [e for e in usable if e["method"] == XRAY]
report_slope("X-ray diffraction", x_sub)
print()
report_slope("every method pooled", usable)
print()
print("The EM stratum has no refusals at all, so it has no slope to fit: the")
print("question does not arise for a deposition that holds one particle.")

print()
print("## The same slope, adjusting for how many copies the file holds\n")
print("The refusal rate rises with the number of declared assemblies by")
print("construction: 0.00%, 22.15%, 33.24%, 37.49% at 1, 2, 3 and 4 or more.")
print("If files have come to hold more copies, a rise over time is a change in")
print("what gets crystallised and not a property of crystallography, so the")
print("year slope is refitted with assembly strata in the model.\n")
counts = defaultdict(lambda: [0, 0])
for e in x_sub:
    key = min(max(e["assemblies"], 0), 4)
    counts[key][0] += e["refused"] + e["kept"]
    counts[key][1] += 1
print("  X-ray pairs by declared assemblies: "
      + "  ".join(f"{k}{'+' if k >= 4 else ''}: {v[0]}"
                  for k, v in sorted(counts.items())))
early = [e for e in x_sub if e["year"] <= 2013]
late = [e for e in x_sub if e["year"] >= 2020]
for lab, s in (("deposited up to 2013", early), ("deposited 2020 on", late)):
    if not s:
        continue
    pw = sum((e["refused"] + e["kept"]) * min(max(e["assemblies"], 0), 6)
             for e in s) / sum(e["refused"] + e["kept"] for e in s)
    share = (sum(e["refused"] + e["kept"] for e in s if e["assemblies"] >= 2)
             / sum(e["refused"] + e["kept"] for e in s))
    print(f"    {lab:<22} mean assemblies per pair {pw:.2f}   "
          f"pairs in files with 2 or more {share:.1%}")
print()
report_slope("X-ray, year alone", x_sub, permute=False)
print()
report_slope("X-ray, year with assembly strata", x_sub, adjust=True)

print()
print("## The same question without a model: rank correlation over periods\n")
print("Periods as units, so a single large period cannot set the answer.")
for label, sub in (("X-ray", x_sub), ("pooled", usable)):
    pts = []
    for i, (name, lo, hi) in enumerate(BINS[:-1]):
        s = [e for e in sub if lo <= e["year"] <= hi]
        r, n, _ = bin_rates(s)
        if n >= 50 and r == r:
            pts.append((i, r, n))
    if len(pts) < 4:
        continue
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]

    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        out = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                out[order[k]] = 0.5 * (i + j) + 1.0
            i = j + 1
        return out

    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx)
                    * sum((b - my) ** 2 for b in ry))
    rho = num / den if den else float("nan")
    # Mann-Kendall S, exact-free normal approximation
    n = len(ys)
    S = sum(np.sign(ys[j] - ys[i]) for i in range(n) for j in range(i + 1, n))
    var = n * (n - 1) * (2 * n + 5) / 18.0
    z = (S - np.sign(S)) / math.sqrt(var) if var > 0 else 0.0
    p = 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))
    print(f"  {label:<8} periods {n}   Spearman rho {rho:+.3f}   "
          f"Mann-Kendall S {S:+.0f}  z {z:+.2f}  p {p:.3g}")
    print(f"           rates " + " ".join(f"{v:.1%}" for v in ys))

print()
print("## The population at risk, by period\n")
print("A file declaring one assembly cannot refuse anything, so a period's")
print("rate is partly a statement about how many files declare more than one.")
print("The rate among the files that can refuse is the rate of the defect")
print("itself, free of that mix.\n")
print(f"| {'deposited':<14} | {'X-ray pairs':>11} | {'in 1 assembly':>13} | "
      f"{'in 2 or more':>12} | {'rate, 2 or more':>15} |")
print(f"|{'-'*16}|{'-'*13}|{'-'*15}|{'-'*14}|{'-'*17}|")
for name, lo, hi in BINS[:-1]:
    s = [e for e in x_sub if lo <= e["year"] <= hi]
    if not s:
        continue
    n = sum(e["refused"] + e["kept"] for e in s)
    one = sum(e["refused"] + e["kept"] for e in s if e["assemblies"] <= 1)
    many = [e for e in s if e["assemblies"] >= 2]
    nm = sum(e["refused"] + e["kept"] for e in many)
    rm = (sum(e["refused"] for e in many) / nm) if nm else float("nan")
    print(f"| {name:<14} | {n:11} | {one:6} {one/n:5.1%} | "
          f"{nm:5} {nm/n:5.1%} | "
          + (f"{rm:15.2%}" if rm == rm else "              -") + " |")
print()
report_slope("X-ray, files declaring 2 or more assemblies only",
             [e for e in x_sub if e["assemblies"] >= 2])

print()
print("## Is the slope the whole span or the first bin\n")
print("The earliest bin holds 99 diffraction pairs, 34 of them in a file that")
print("could refuse at all, and sits two decades from the centre of the span,")
print("so it carries leverage out of all proportion to its weight. The same")
print("slope is therefore refitted from several start years. A slope that")
print("survives is a trend; a slope that disappears was one bin.\n")
for start in (1986, 2000, 2004, 2008, 2012):
    s = [e for e in x_sub if e["year"] >= start]
    got = report_slope(f"X-ray, deposited {start} onwards", s, permute=False)
    s2 = [e for e in s if e["assemblies"] >= 2]
    report_slope(f"  of those, files declaring 2 or more", s2, permute=False)
    print()

print()
print("## The two strata from the same start year, side by side\n")
print("The comparison the method table makes is between the pooled series and")
print("the diffraction series over the same window, so both are refitted from")
print("each start year. A window in which the diffraction slope's interval")
print("excludes the pooled slope is a window in which pooling reverses the")
print("sign of what is happening.\n")
print(f"| {'from':>5} | {'pooled, pp/decade':>26} | "
      f"{'X-ray, pp/decade':>26} |")
print(f"|{'-'*7}|{'-'*28}|{'-'*28}|")


def quiet_slope(sub):
    if not sub:
        return None
    base = np.mean([e["year"] for e in sub])
    pairs = [(e["refused"], e["kept"]) for e in sub]
    clusters = [e["pdb"] for e in sub]
    x = [(e["year"] - base) / 10.0 for e in sub]
    got = logistic_slope(pairs, clusters, x)
    if got is None:
        return None
    b, naive, robust, _ = got
    se = math.sqrt(max(robust[1, 1], 0.0))
    mean_ref = (sum(e["refused"] for e in sub)
                / sum(e["refused"] + e["kept"] for e in sub))
    k = mean_ref * (1 - mean_ref) * 100
    return (k * b[1], k * (b[1] - 1.96 * se), k * (b[1] + 1.96 * se))


for start in (1986, 2000, 2004, 2008, 2012, 2016):
    pl = quiet_slope([e for e in usable if e["year"] >= start])
    xr = quiet_slope([e for e in x_sub if e["year"] >= start])
    def fmt(t):
        if t is None:
            return " " * 26
        return f"{t[0]:+6.2f}  ({t[1]:+6.2f} to {t[2]:+6.2f})"
    print(f"| {start:5} | {fmt(pl):>26} | {fmt(xr):>26} |")
