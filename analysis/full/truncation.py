# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Why the global and the local measure of incompleteness disagree.

Counting absent residues against the entity length adds two different losses
together: residues clipped off the ends, and residues missing from the middle.
They are not equivalent for a label set. A clipped terminus removes a part of
the protein that was never in the experiment; a hole in the middle removes
surface from a region the rest of which is being scored, and no residue in it
is labelled either positive or negative. Separating the two explains why the
global figure favours reconstructions and the local one does not.
"""
import json
import os
from pathlib import Path
from statistics import mean, median

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
XRAY = "X-ray diffraction"
EM = "Electron Microscopy"

gaps = json.loads((ROOT / "full" / "gaps.json").read_text())
rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
entity = {}
for r in rows:
    if "error" in r:
        continue
    for a in r.get("antigens") or []:
        entity[(r["pdb"], a["chain"])] = int(a.get("entity") or 0)

per = {XRAY: [], EM: []}
for rec in gaps:
    if rec.get("method") not in per:
        continue
    for c in rec.get("chains") or []:
        n_ent = entity.get((rec["pdb"], c["chain"]), 0)
        if n_ent <= 0 or c["span"] <= 0:
            continue
        inside = sum(c["runs"])
        ends = max(n_ent - c["span"], 0)
        per[rec["method"]].append({
            "entity": n_ent, "span": c["span"], "modelled": c["modelled"],
            "inside": inside, "ends": ends,
            "f_inside": inside / n_ent, "f_ends": ends / n_ent,
            "f_total": (inside + ends) / n_ent})

print("## The two losses separated, as a share of the entity sequence\n")
print(f"| {'method':<22} | {'chains':>6} | {'clipped ends':>12} | "
      f"{'holes inside':>12} | {'both':>6} |")
print(f"|{'-' * 24}|{'-' * 8}|{'-' * 14}|{'-' * 14}|{'-' * 8}|")
for want in (XRAY, EM):
    v = per[want]
    if not v:
        continue
    print(f"| {want:<22} | {len(v):6} | "
          f"{mean(c['f_ends'] for c in v):12.2%} | "
          f"{mean(c['f_inside'] for c in v):12.2%} | "
          f"{mean(c['f_total'] for c in v):6.2%} |")
print()
print("medians, which the means above hide\n")
for want in (XRAY, EM):
    v = per[want]
    if not v:
        continue
    print(f"  {want:<22} ends {median(c['f_ends'] for c in v):6.2%}"
          f"   inside {median(c['f_inside'] for c in v):6.2%}")

print("\n## Which loss dominates each method\n")
for want in (XRAY, EM):
    v = per[want]
    if not v:
        continue
    ends_bigger = sum(1 for c in v if c["ends"] > c["inside"])
    inside_bigger = sum(1 for c in v if c["inside"] > c["ends"])
    neither = sum(1 for c in v if c["inside"] == c["ends"] == 0)
    print(f"  {want:<22} ends dominate {ends_bigger:4} "
          f"({ends_bigger/len(v):5.1%})   holes dominate {inside_bigger:4} "
          f"({inside_bigger/len(v):5.1%})   neither {neither:4} "
          f"({neither/len(v):5.1%})")

print("\n## The quantity that matters for a label set\n")
print("A residue inside a hole is labelled neither epitope nor non-epitope,")
print("so the hole shrinks the surface the comparison runs over without")
print("appearing anywhere in the counts. Chains losing that much inside:\n")
print(f"| {'method':<22} | {'>=2% inside':>12} | {'>=5% inside':>12} | "
      f"{'>=10% inside':>13} |")
print(f"|{'-' * 24}|{'-' * 14}|{'-' * 14}|{'-' * 15}|")
for want in (XRAY, EM):
    v = per[want]
    if not v:
        continue
    def share(t):
        n = sum(1 for c in v if c["f_inside"] >= t)
        return f"{n:4} {n/len(v):6.1%}"
    print(f"| {want:<22} | {share(0.02):>12} | {share(0.05):>12} | "
          f"{share(0.10):>13} |")
