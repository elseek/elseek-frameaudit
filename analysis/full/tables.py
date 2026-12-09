# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The tables for the manuscript: refusal by method, by copy count, by era.

The pooled refusal rate is not reported as a body number. It averages two
experiments that do not share the problem: a reconstruction deposits the
particle and has no crystallographic copies to confuse with it, so its rate is
structurally zero, and pooling it with diffraction understates the diffraction
rate by the share of reconstructions in the set. That share has moved, which is
why the era cut is here: the published benchmarks were assembled from a set
with far fewer reconstructions in it than this one.
"""
import json
import os
from collections import Counter
from pathlib import Path
from statistics import mean, median

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
#: Entries deposited before this date are the set the published benchmarks
#: were drawn from. Cia et al. 2023 and its predecessors were assembled from
#: holdings of around this time.
CUT = "2020-10-01"

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
ok = [r for r in rows if "error" not in r]
meta = json.loads((ROOT / "full" / "method.json").read_text())
dates = json.loads((ROOT / "full" / "dates.json").read_text())

XRAY = "X-ray diffraction"
EM = "Electron Microscopy"


def method(r):
    return (meta.get(r["pdb"], {}).get("method") or "?").strip()


def kept(r):
    return len(r.get("antigens") or [])


def refused(r):
    return len(r.get("crossings") or [])


def line(name, sub, width=26):
    k = sum(kept(r) for r in sub)
    f = sum(refused(r) for r in sub)
    e = sum(1 for r in sub if r.get("crossings"))
    rate = f / (k + f) if k + f else 0.0
    print(f"| {name:<{width}} | {len(sub):5} | {k + f:6} | {f:5} | "
          f"{rate:6.2%} | {e / len(sub) if sub else 0:6.1%} |")


def header(width=26):
    print(f"| {'':<{width}} | {'entries':>5} | {'pairs':>6} | {'refused':>5} | "
          f"{'rate':>6} | {'entries':>6} |")
    print(f"|{'-' * (width + 2)}|{'-' * 7}|{'-' * 8}|{'-' * 7}|"
          f"{'-' * 8}|{'-' * 8}|")


print("## Table 1  Refusal by experimental method, all entries\n")
header()
for want in (XRAY, EM):
    line(want, [r for r in ok if method(r) == want])
line("other or unrecorded", [r for r in ok if method(r) not in (XRAY, EM)])
line("all entries (not a body figure)", ok, 31)

print("\n## Table 2  Refusal by copies in the asymmetric unit, X-ray only\n")
header(26)
xr = [r for r in ok if method(r) == XRAY]
for n, label in ((1, "1 assembly"), (2, "2 assemblies"), (3, "3 assemblies")):
    line(label, [r for r in xr if len(r.get("assemblies") or []) == n])
line("4 or more assemblies",
     [r for r in xr if len(r.get("assemblies") or []) >= 4])
line("none declared", [r for r in xr if not (r.get("assemblies") or [])])

print("\n   the same rows for reconstructions, to show the contrast\n")
header(26)
em = [r for r in ok if method(r) == EM]
line("1 assembly", [r for r in em if len(r.get("assemblies") or []) == 1])
line("2 or more assemblies",
     [r for r in em if len(r.get("assemblies") or []) >= 2])
line("none declared", [r for r in em if not (r.get("assemblies") or [])])

print("\n## Table 3  The share of each method, and how it has moved\n")
old = [r for r in ok if dates.get(r["pdb"], "9999") < CUT]
new = [r for r in ok if dates.get(r["pdb"], "9999") >= CUT]
print(f"| {'set':<34} | {'entries':>7} | {'X-ray':>7} | {'share':>6} | "
      f"{'EM':>6} | {'share':>6} |")
print(f"|{'-' * 36}|{'-' * 9}|{'-' * 9}|{'-' * 8}|{'-' * 8}|{'-' * 8}|")
for name, sub in (("all entries", ok),
                  (f"deposited before {CUT}", old),
                  (f"deposited {CUT} or later", new)):
    nx = sum(1 for r in sub if method(r) == XRAY)
    ne = sum(1 for r in sub if method(r) == EM)
    print(f"| {name:<34} | {len(sub):7} | {nx:7} | {nx / len(sub):6.1%} | "
          f"{ne:6} | {ne / len(sub):6.1%} |")

print("\n## Table 4  Refusal in the era the published benchmarks were drawn from\n")
header(31)
for name, sub in ((f"before {CUT}, X-ray", [r for r in old if method(r) == XRAY]),
                  (f"before {CUT}, EM", [r for r in old if method(r) == EM]),
                  (f"before {CUT}, all", old),
                  (f"{CUT} or later, X-ray", [r for r in new if method(r) == XRAY]),
                  (f"{CUT} or later, EM", [r for r in new if method(r) == EM]),
                  (f"{CUT} or later, all", new)):
    line(name, sub, 31)

print("\n## Table 5  How large the refused contacts are\n")
sizes = [n for r in ok for (_, _, n) in (r.get("crossings") or [])]
sizes.sort()
hist = Counter(sizes)
print(f"| {'antigen residues in the refused contact':<40} | {'count':>6} | "
      f"{'share':>6} | {'cumulative':>10} |")
print(f"|{'-' * 42}|{'-' * 8}|{'-' * 8}|{'-' * 12}|")
run = 0
for k in range(0, 10):
    n = hist.get(k, 0)
    run += n
    print(f"| {k:<40} | {n:6} | {n / len(sizes):6.1%} | {run / len(sizes):10.1%} |")
ten = sum(n for k, n in hist.items() if k >= 10)
run += ten
print(f"| {'10 or more':<40} | {ten:6} | {ten / len(sizes):6.1%} | "
      f"{run / len(sizes):10.1%} |")
print(f"\nrefused contacts {len(sizes)};  median {median(sizes):.0f}  "
      f"mean {mean(sizes):.1f}  max {max(sizes)}  "
      f"ten or more {ten} ({ten / len(sizes):.1%})")

print("\nfor comparison, the contacts the rule keeps\n")
keptsz = sorted(len(a.get("contact") or []) for r in ok
                for a in (r.get("antigens") or []))
hk = Counter(keptsz)
print(f"interfaces kept {len(keptsz)};  median {median(keptsz):.0f}  "
      f"mean {mean(keptsz):.1f}  max {max(keptsz)}")
one = hk.get(1, 0)
upto3 = sum(n for k, n in hk.items() if k <= 3)
print(f"single-residue interfaces kept {one} ({one / len(keptsz):.2%});  "
      f"three residues or fewer {upto3} ({upto3 / len(keptsz):.2%})")
