# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Walk the published surface gate from 0.05 to 0.25 and see what it drops.

One number, 7.96% of contact residues below the 0.10 gate, cannot say whether
the gate's value is wrong or a gate is the wrong device. Two things separate
them. The first is where the dropped residues sit: just under the line, or far
below it. The second is what happens to them when the line moves: a residue
rescued from "never labelled" into "labelled non-epitope" has not been rescued,
because the published definition then counts an antibody contact as a negative
example, and the sweep has to report both bins and not only the first.

The entries are read in a shuffled order, so a partial run is an unbiased
sample of the whole set and the coverage is stated with every figure.
"""
import json
import math
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import numpy as np

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
IN = ROOT / "gate" / "contacts.jsonl"
#: The published definition: a residue is labelled at all only above this free
#: RSA, and positive only if the antibody then buries this much of it.
GATE = 0.10
BURIAL = 0.05
#: The whole-set anchor the sample has to reproduce, from every passing chain.
FULL_RATE = 11159 / 140194
FULL_RESIDUES = 140194

rows = [json.loads(l) for l in IN.open()]
errs = [r for r in rows if "error" in r]
ok = [r for r in rows if "error" not in r]
entries = len({r["pdb"] for r in rows})

rsa, drsa, aa, cx, chain_of = [], [], [], [], []
for r in ok:
    for pos, one, free, delta, c in r["rows"]:
        rsa.append(free)
        drsa.append(delta)
        aa.append(one)
        cx.append(c)
        chain_of.append((r["pdb"], r["chain"]))
rsa = np.asarray(rsa)
drsa = np.asarray(drsa)
cx = np.asarray(cx)
print(f"entries read {entries}   chains {len(ok)}   errors {len(errs)}")
print(f"contact residues {len(rsa)}  "
      f"{len(rsa)/FULL_RESIDUES:.1%} of the {FULL_RESIDUES} in the whole set")
if not len(rsa):
    raise SystemExit

below = rsa < GATE
print()
print(f"below the {GATE:.2f} gate here : {int(below.sum())}  {below.mean():.2%}")
print(f"the whole set's own figure   : {FULL_RATE:.2%}")
se = math.sqrt(below.mean() * (1 - below.mean()) / len(rsa))
print(f"  difference {below.mean()-FULL_RATE:+.2%}, "
      f"binomial se {se:.2%} (clustering by chain makes the true se larger)")

print()
print("## The whole label funnel as the gate moves\n")
print(f"| {'gate':>6} | {'never labelled':>14} | {'labelled negative':>17} | "
      f"{'labelled positive':>17} |")
print(f"|{'-'*8}|{'-'*16}|{'-'*19}|{'-'*19}|")
for t in (0.00, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.225, 0.25):
    drop = rsa < t
    keep = ~drop
    neg = keep & (drsa < BURIAL)
    pos = keep & (drsa >= BURIAL)
    print(f"| {t:6.3f} | {int(drop.sum()):7} {drop.mean():6.2%} | "
          f"{int(neg.sum()):8} {neg.mean():7.2%} | "
          f"{int(pos.sum()):8} {pos.mean():7.2%} |")
print()
print("A residue moved from the first column to the second is not recovered:")
print("the published definition then offers an antibody contact as a negative")
print("example. Only the third column is a label the contact supports.")

print()
print("## Where the dropped residues sit, which separates the two readings\n")
d = rsa[below]
print(f"free RSA of the dropped residues: median {np.median(d):.4f}  "
      f"quartiles {np.quantile(d, 0.25):.4f}-{np.quantile(d, 0.75):.4f}")
for edge in (0.0, 0.01, 0.02, 0.05):
    n = int((d <= edge).sum())
    print(f"  at or below {edge:.2f} free RSA : {n:6}  {n/len(d):6.1%} of the"
          f" dropped   {n/len(rsa):6.2%} of all contacts")
n_knife = int((d >= GATE - 0.01).sum())
print(f"  within 0.01 of the line     : {n_knife:6}  {n_knife/len(d):6.1%}")
print(f"  distance below the line, median {GATE - np.median(d):.4f}")

print()
print("## How much burial the dropped residues would have shown\n")
print("The burial test is the second half of the published definition, and a")
print("residue the gate drops never reaches it. Of the dropped residues:")
for lo, hi, lab in ((BURIAL, 9e9, f"delta RSA >= {BURIAL}"),
                    (0.01, BURIAL, f"0.01 to {BURIAL}"),
                    (-9e9, 0.01, "under 0.01")):
    sel = below & (drsa >= lo) & (drsa < hi)
    n = int(sel.sum())
    print(f"  {lab:<22} {n:6}  {n/max(int(below.sum()),1):6.1%} of the dropped")

print()
print("## What the dropped residues are\n")
all_c = Counter(aa)
drop_c = Counter(a for a, b in zip(aa, below) if b)
n_all, n_drop = sum(all_c.values()), sum(drop_c.values())
print(f"| {'aa':>2} | {'all contacts':>12} | {'dropped':>9} | "
      f"{'share dropped':>13} | {'enrichment':>10} |")
print(f"|{'-'*4}|{'-'*14}|{'-'*11}|{'-'*15}|{'-'*12}|")
for one, n in sorted(all_c.items(),
                     key=lambda kv: -(drop_c.get(kv[0], 0) / kv[1])):
    k = drop_c.get(one, 0)
    print(f"| {one:>2} | {n:7} {n/n_all:4.1%} | {k:9} | {k/n:13.2%} | "
          f"{(k/n_drop)/(n/n_all):10.2f} |")

print()
print("## Whether they sit in clefts\n")
print("CX below 1 means more protein than solvent in a 10 A sphere, so a low")
print("CX is a concave site (doi:10.1093/bioinformatics/18.7.980).")
fin = np.isfinite(cx)
for lab, sel in (("all contact residues", fin),
                 ("dropped by the gate", fin & below),
                 ("kept by the gate", fin & ~below)):
    v = cx[sel]
    if not len(v):
        continue
    print(f"  {lab:<22} n {len(v):6}  median CX {np.median(v):.3f}  "
          f"IQR {np.quantile(v,0.25):.3f}-{np.quantile(v,0.75):.3f}  "
          f"below 1.0 {float((v < 1.0).mean()):6.1%}")
