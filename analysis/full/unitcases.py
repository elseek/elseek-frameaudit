# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The same measurement in two units, where the two units disagree.

Nothing here is a new quantity. Each block recomputes something already
reported and recomputes it again with the unit of counting changed, because in
three places the change of unit reverses the conclusion and the reversal is
the finding.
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
    return 99.0


chains = []
by_acc = defaultdict(list)
for r in ok:
    accs = r.get("accessions") or {}
    for a in r.get("antigens") or []:
        if not a.get("passes"):
            continue
        ent = a.get("entity") or 0
        mod = int(a.get("modelled") or 0)
        if not ent:
            continue
        rec = {"pdb": r["pdb"], "chain": a["chain"],
               "method": method(r["pdb"]), "res": resolution(r["pdb"]),
               "entity": ent, "modelled": mod,
               "missing": 1.0 - mod / ent}
        chains.append(rec)
        for acc in accs.get(a["chain"]) or []:
            by_acc[acc].append(rec)

print(f"passing antigen chains with an entity length : {len(chains)}")
print(f"antigens (declared accessions)               : {len(by_acc)}")
print()

print("## (b) completeness of the antigen chain, in two units\n")
print(f"| {'unit':<34} | {'method':<20} | {'n':>6} | "
      f"{'median missing':>14} | {'mean':>6} |")
print(f"|{'-'*36}|{'-'*22}|{'-'*8}|{'-'*16}|{'-'*8}|")
for name, pool in (("chain", chains),):
    for m in (XRAY, EM):
        xs = [c["missing"] for c in pool if c["method"] == m]
        print(f"| {name + ' (one row per solved chain)':<34} | {m:<20} | "
              f"{len(xs):6} | {median(xs):13.2%} | {sum(xs)/len(xs):5.2%} |")

# One representative per antigen, chosen as the design chooses it: the entry
# that shows the most of the antigen, resolution breaking the tie. The method
# is then a property of the antigen, not of each of its crystals.
reps = {}
for acc, recs in by_acc.items():
    reps[acc] = max(recs, key=lambda d: (d["modelled"], -d["res"]))
for m in (XRAY, EM):
    xs = [r["missing"] for r in reps.values() if r["method"] == m]
    print(f"| {'antigen (one row per accession)':<34} | {m:<20} | "
          f"{len(xs):6} | {median(xs):13.2%} | {sum(xs)/len(xs):5.2%} |")

print()
print("## why the two units differ: how the chains are distributed\n")
sizes = sorted(((len(v), a) for a, v in by_acc.items()), reverse=True)
tot = sum(n for n, _ in sizes)
for k in (1, 5, 10, 25, 50):
    n = sum(s for s, _ in sizes[:k])
    print(f"  the {k:>2} largest antigens carry {n:6} of {tot} "
          f"accession-chain pairs  {n/tot:.1%}")
print()
print("  the five largest, with the method of their chains:")
for n, acc in sizes[:5]:
    c = Counter(r["method"] for r in by_acc[acc])
    print(f"    {acc:<12} {n:4} chains   "
          f"X-ray {c[XRAY]:4}  EM {c[EM]:4}")
print()
print(f"  median chains per antigen: {median([n for n, _ in sizes])}"
      f"   mean {tot/len(sizes):.1f}")
em_reps = sum(1 for r in reps.values() if r["method"] == EM)
print(f"  antigens whose representative is a reconstruction: {em_reps}"
      f"  {em_reps/len(reps):.1%}")
em_chains = sum(1 for c in chains if c["method"] == EM)
print(f"  chains that are reconstructions                  : {em_chains}"
      f"  {em_chains/len(chains):.1%}")
