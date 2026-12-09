# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Every two-unit figure in the limits document, from one representative rule.

Each quantity here was already measured per solved chain. Measured again per
antigen it can change sign, because the antigens with the most solved chains
are not a random sample of antigens, so the chain-weighted figure is a
statement about how often a protein has been crystallised. The averages in the
design are taken over antigens, so the antigen figure is the one that answers
the question the design asks, and both are printed side by side rather than
one being quoted alone.

The representative of an antigen is the chain that shows the most of it, with
resolution breaking the tie: the same rule the feature build uses to pick the
coordinates a feature is read from. An antigen solved by both methods has a
representative in each column, so the two columns sum to more than the number
of antigens.
"""
import json
import os
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
XRAY = "X-ray diffraction"
EM = "Electron Microscopy"

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
ok = [r for r in rows if "error" not in r]
meta = json.loads((ROOT / "full" / "method.json").read_text())
gaps = json.loads((ROOT / "full" / "gaps.json").read_text())


def method(pdb):
    return (meta.get(pdb, {}).get("method") or "?").strip()


def resolution(pdb):
    row = meta.get(pdb, {})
    for key in ("res_refine", "res_reflns", "res_em"):
        v = row.get(key)
        if v not in (None, "", ".", "?"):
            try:
                return float(v)
            except ValueError:
                pass
    return None


span = {}
for rec in gaps:
    for c in rec.get("chains") or []:
        span[(rec["pdb"], c["chain"])] = (c["span"], c["modelled"],
                                          sum(c.get("runs") or []))

# One row per unique (entry, antigen chain). An antigen chain bound by two
# antibodies is two footprints but one piece of coordinate, and completeness
# is a property of the coordinate, so the chain is counted once here.
chains = {}
footprints = []
by_acc = defaultdict(list)
records = 0
for r in ok:
    accs = r.get("accessions") or {}
    for a in r.get("antigens") or []:
        if not a.get("passes"):
            continue
        records += 1
        ent = int(a.get("entity") or 0)
        key = (r["pdb"], a["chain"])
        if ent <= 0:
            continue
        if key in chains:
            footprints.append(chains[key])
            continue
        sp = span.get(key)
        rec = {"pdb": r["pdb"], "chain": a["chain"], "method": method(r["pdb"]),
               "res": resolution(r["pdb"]), "entity": ent,
               "modelled": int(a.get("modelled") or 0)}
        rec["missing"] = 1.0 - rec["modelled"] / ent
        if sp:
            s, mod, inside = sp
            rec["ends"] = max(ent - s, 0) / ent
            rec["inside"] = inside / ent
        chains[key] = rec
        footprints.append(rec)
for r in ok:
    accs = r.get("accessions") or {}
    seen = set()
    for a in r.get("antigens") or []:
        if not a.get("passes"):
            continue
        key = (r["pdb"], a["chain"])
        if key in seen or key not in chains:
            continue
        seen.add(key)
        for acc in accs.get(a["chain"]) or []:
            by_acc[acc].append(chains[key])

runs_by = {}
for rec in gaps:
    for c in rec.get("chains") or []:
        runs_by[(rec["pdb"], c["chain"])] = list(c.get("runs") or [])

print(f"antigen-chain footprints (chain x antibody) : {records}")
print(f"unique (entry, antigen chain)               : {len(chains)}")
print(f"antigens (declared accessions)              : {len(by_acc)}")
print()


def rep(recs, m):
    sub = [r for r in recs if r["method"] == m]
    if not sub:
        return None
    return max(sub, key=lambda d: (d["modelled"], -(d["res"] or 99.0)))


reps = {m: [r for recs in by_acc.values() if (r := rep(recs, m))]
        for m in (XRAY, EM)}
pool = {m: [r for r in chains.values() if r["method"] == m]
        for m in (XRAY, EM)}
foot = {m: [r for r in footprints if r["method"] == m] for m in (XRAY, EM)}
#: The three units the same quantity can be counted in, coarsest last. A
#: footprint is one antigen chain against one antibody, which is the row the
#: label set has; a chain is one piece of coordinate, which is what
#: completeness is a property of; an antigen is the unit the averages use.
UNITS = (("footprint", foot), ("chain", pool), ("antigen", reps))


def line(label, f, pct=True):
    out = []
    for unit, d in UNITS:
        for m in (XRAY, EM):
            v = f(d[m])
            out.append("-" if v is None else
                       (f"{v:.2%}" if pct else f"{v:.2f}"))
    print(f"| {label:<46} | " + " | ".join(f"{x:>8}" for x in out) + " |")


print("## The same quantity in three units of counting\n")
print(f"| {'':<46} | "
      + " | ".join(f"{m:>8}" for _, _d in UNITS for m in ("X-ray", "EM"))
      + " |")
print(f"| {'':<46} | "
      + " | ".join(f"{u:>8}" for u, _d in UNITS for _ in (0, 1)) + " |")
print(f"|{'-'*48}|" + "|".join("-"*10 for _ in range(2*len(UNITS))) + "|")
print(f"| {'rows':<46} | "
      + " | ".join(f"{len(d[m]):>8}" for _, d in UNITS for m in (XRAY, EM))
      + " |")
line("absent residues, median", lambda v: median(r["missing"] for r in v))
line("absent residues, mean",
     lambda v: sum(r["missing"] for r in v) / len(v))
line("resolution, median",
     lambda v: median([r["res"] for r in v if r["res"] is not None]),
     pct=False)
line("clipped from the ends, mean",
     lambda v: (sum(r["ends"] for r in v if "ends" in r)
                / max(sum(1 for r in v if "ends" in r), 1)))
line("lost inside the modelled span, mean",
     lambda v: (sum(r["inside"] for r in v if "inside" in r)
                / max(sum(1 for r in v if "inside" in r), 1)))
line("losing 5% or more of the span inside it",
     lambda v: (sum(1 for r in v if r.get("inside", 0) >= 0.05)
                / max(sum(1 for r in v if "inside" in r), 1)))
line("breaks per chain",
     lambda v: (sum(len(runs_by.get((r["pdb"], r["chain"])) or []) for r in v)
                / max(len(v), 1)), pct=False)
allruns = {}
for unit, d in UNITS:
    for m in (XRAY, EM):
        rs = [x for r in d[m] for x in (runs_by.get((r["pdb"], r["chain"]))
                                        or [])]
        allruns[(unit, m)] = rs
print(f"| {'median break length, residues':<46} | "
      + " | ".join(f"{median(allruns[(u, m)]) if allruns[(u, m)] else 0:>8.0f}"
                   for u, _d in UNITS for m in (XRAY, EM)) + " |")
print(f"| {'longest break, residues':<46} | "
      + " | ".join(f"{max(allruns[(u, m)]) if allruns[(u, m)] else 0:>8}"
                   for u, _d in UNITS for m in (XRAY, EM)) + " |")

print()
print("## Why the two units disagree: the chains are not spread evenly\n")
sizes = sorted(((len(v), a) for a, v in by_acc.items()), reverse=True)
tot = sum(n for n, _ in sizes)
# The same concentration in the two finer units, because the share depends on
# which of them is in the denominator and the figure is quoted on its own.
foot_by_acc = defaultdict(int)
for r in ok:
    accs = r.get("accessions") or {}
    for a in r.get("antigens") or []:
        if not a.get("passes"):
            continue
        for acc in accs.get(a["chain"]) or []:
            foot_by_acc[acc] += 1
fsizes = sorted(((n, a) for a, n in foot_by_acc.items()), reverse=True)
ftot = sum(n for n, _ in fsizes)
for k in (1, 5, 10, 25):
    n = sum(s for s, _ in sizes[:k])
    fn = sum(s for s, _ in fsizes[:k])
    print(f"  the {k:>2} largest antigens hold {n:5} of {tot} unique chains"
          f"  {n/tot:5.1%}"
          f"   |  {fn:5} of {ftot} footprints  {fn/ftot:5.1%}"
          f"  ({fn/records:5.1%} of all {records})")
print()
for n, acc in sizes[:5]:
    c = Counter(r["method"] for r in by_acc[acc])
    print(f"    {acc:<10} {n:4} chains    X-ray {c[XRAY]:4}  EM {c[EM]:4}")
print()
print(f"  median chains per antigen {median([n for n, _ in sizes]):.0f}"
      f"   mean {tot/len(sizes):.1f}")
print(f"  EM share of unique chains  "
      f"{len(pool[EM])/(len(pool[XRAY])+len(pool[EM])):.1%}")
print(f"  EM share of antigens       "
      f"{len(reps[EM])/len(by_acc):.1%}")
