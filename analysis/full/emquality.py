# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What a reconstruction's zero refusal rate does not mean.

The refusal rate is zero for reconstructions because a reconstruction deposits
the particle and has no crystallographic copies to mistake for it. That is a
statement about one defect and about nothing else. On the two things that
decide how good an epitope label is - how finely the coordinates resolve the
side chains, and how much of the antigen is in them at all - reconstructions
are the weaker of the two, and this measures by how much.
"""
import json
import os
from pathlib import Path
from statistics import mean, median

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
    return None


chains = []
for r in ok:
    for a in r.get("antigens") or []:
        if not a.get("passes"):
            continue
        n_ent = int(a.get("entity") or 0)
        n_mod = int(a.get("modelled") or 0)
        if n_ent <= 0:
            continue
        chains.append({"pdb": r["pdb"], "chain": a["chain"],
                       "method": method(r["pdb"]),
                       "res": resolution(r["pdb"]),
                       "entity": n_ent, "modelled": n_mod,
                       "missing": max(n_ent - n_mod, 0) / n_ent})

print(f"passing antigen chains with an entity length: {len(chains)}\n")
print("## Resolution of the coordinates the labels are cut from\n")
print(f"| {'method':<22} | {'chains':>6} | {'median':>6} | {'IQR':>13} | "
      f"{'worse than 3 A':>14} |")
print(f"|{'-' * 24}|{'-' * 8}|{'-' * 8}|{'-' * 15}|{'-' * 16}|")
for want in (XRAY, EM):
    sub = [c for c in chains if c["method"] == want and c["res"]]
    v = sorted(c["res"] for c in sub)
    if not v:
        continue
    bad = sum(1 for x in v if x > 3.0)
    print(f"| {want:<22} | {len(v):6} | {median(v):6.2f} | "
          f"{v[len(v)//4]:5.2f}-{v[3*len(v)//4]:<7.2f} | "
          f"{bad:6} {bad/len(v):6.1%} |")

print("\n## How much of the antigen is modelled at all\n")
print(f"| {'method':<22} | {'chains':>6} | {'median missing':>14} | "
      f"{'mean':>6} | {'>=10% missing':>13} | {'>=25% missing':>13} |")
print(f"|{'-' * 24}|{'-' * 8}|{'-' * 16}|{'-' * 8}|{'-' * 15}|{'-' * 15}|")
for want in (XRAY, EM):
    sub = [c for c in chains if c["method"] == want]
    if not sub:
        continue
    m = sorted(c["missing"] for c in sub)
    t10 = sum(1 for x in m if x >= 0.10)
    t25 = sum(1 for x in m if x >= 0.25)
    print(f"| {want:<22} | {len(m):6} | {median(m):14.1%} | "
          f"{mean(m):6.1%} | {t10:5} {t10/len(m):6.1%} | "
          f"{t25:5} {t25/len(m):6.1%} |")

print("\n## The same, split by resolution, so the two effects are not confused\n")
print(f"| {'method':<22} | {'resolution':<12} | {'chains':>6} | "
      f"{'median missing':>14} |")
print(f"|{'-' * 24}|{'-' * 14}|{'-' * 8}|{'-' * 16}|")
for want in (XRAY, EM):
    for lo, hi, label in ((0.0, 2.0, "< 2.0 A"), (2.0, 2.5, "2.0-2.5 A"),
                          (2.5, 3.0, "2.5-3.0 A"), (3.0, 99.0, "> 3.0 A")):
        sub = [c for c in chains if c["method"] == want and c["res"]
               and lo <= c["res"] < hi]
        if not sub:
            continue
        m = sorted(c["missing"] for c in sub)
        print(f"| {want:<22} | {label:<12} | {len(m):6} | "
              f"{median(m):14.1%} |")

print("\n## Antigen size, because a bigger construct is harder to model whole\n")
print(f"| {'method':<22} | {'chains':>6} | {'median entity':>13} | "
      f"{'median modelled':>15} |")
print(f"|{'-' * 24}|{'-' * 8}|{'-' * 15}|{'-' * 17}|")
for want in (XRAY, EM):
    sub = [c for c in chains if c["method"] == want]
    if not sub:
        continue
    print(f"| {want:<22} | {len(sub):6} | "
          f"{median([c['entity'] for c in sub]):13.0f} | "
          f"{median([c['modelled'] for c in sub]):15.0f} |")

print("\n## Contact size among the interfaces the rule keeps\n")
from collections import Counter
print(f"| {'method':<22} | {'interfaces':>10} | {'median':>6} | "
      f"{'1 residue':>12} | {'<=3 residues':>13} |")
print(f"|{'-' * 24}|{'-' * 12}|{'-' * 8}|{'-' * 14}|{'-' * 15}|")
for want in (XRAY, EM):
    sz = sorted(len(a.get("contact") or []) for r in ok
                if method(r["pdb"]) == want
                for a in (r.get("antigens") or []))
    if not sz:
        continue
    one = sum(1 for x in sz if x == 1)
    three = sum(1 for x in sz if x <= 3)
    print(f"| {want:<22} | {len(sz):10} | {median(sz):6.0f} | "
          f"{one:5} {one/len(sz):6.2%} | {three:5} {three/len(sz):7.2%} |")

print("\n## Entry-level resolution, for contrast with the chain-level table\n")
for want in (XRAY, EM):
    v = sorted(x for x in (resolution(r["pdb"]) for r in ok
                           if method(r["pdb"]) == want) if x)
    if v:
        print(f"  {want:<22} entries {len(v):5}  median {median(v):.2f}"
              f"  IQR {v[len(v)//4]:.2f}-{v[3*len(v)//4]:.2f}")
print("  the two units differ because a reconstruction carries more antigen")
print("  chains per entry, so chain-weighting moves both medians.")
