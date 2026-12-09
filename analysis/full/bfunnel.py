# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""How much of the set the B-factor can be scored on, stage by stage.

The B-factor is a secondary analysis because its controls remove most of the
data, and the removals are not interchangeable. Reconstructions go because
their B column is not a temperature factor. Antigens without an antibody-free
reference go because a B column read from a complex measures the complex. The
stages are reported in order and separately, since a single final percentage
hides which control did the cutting.
"""
import json
import os
from collections import defaultdict
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
XRAY = "X-ray diffraction"

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
ok = [r for r in rows if "error" not in r]
meta = json.loads((ROOT / "full" / "method.json").read_text())


def method(r):
    return (meta.get(r["pdb"], {}).get("method") or "?").strip()


chains = []
for r in ok:
    accs = r.get("accessions") or {}
    for a in r.get("antigens") or []:
        if not a.get("passes"):
            continue
        chains.append({"pdb": r["pdb"], "chain": a["chain"],
                       "method": method(r),
                       "accessions": accs.get(a["chain"]) or []})

total = len(chains)
print(f"| {'stage':<52} | {'chains':>6} | {'of all':>7} |")
print(f"|{'-' * 54}|{'-' * 8}|{'-' * 9}|")


def row(name, n):
    print(f"| {name:<52} | {n:6} | {n / total:7.1%} |")


row("passing antigen chains", total)
xray = [c for c in chains if c["method"] == XRAY]
row("after excluding reconstructions (X-ray only)", len(xray))
with_acc = [c for c in xray if c["accessions"]]
row("of those, carrying a UniProt accession", len(with_acc))

walk = ROOT / "full" / "accession_walk.json"
listed = ROOT / "full" / "accession_entries.json"
if not walk.exists():
    print("\nthe reference stage needs full/accession_walk.json; "
          "apo2.py has not finished")
    raise SystemExit

walked = json.loads(walk.read_text())
cands = json.loads(listed.read_text()) if listed.exists() else {}
usable = {a for a, v in walked.items() if v.get("rank")}
state = {a: v.get("state") for a, v in walked.items() if v.get("rank")}
tried = set(walked)

# Only the sampled accessions have been walked, so the reference stage is
# reported as a rate over the sample and then applied, never as a count
# pretending the whole set was searched.
sample = [c for c in with_acc if any(a in tried for a in c["accessions"])]
found = [c for c in sample if any(a in usable for a in c["accessions"])]
print()
print(f"accessions walked                      : {len(tried)}")
print(f"  with a usable reference              : {len(usable)}"
      f"  {len(usable)/max(len(tried),1):.1%}")
print(f"  as apo                               : "
      f"{sum(1 for v in state.values() if v == 'apo')}")
print(f"  as homo_oligomer                     : "
      f"{sum(1 for v in state.values() if v == 'homo_oligomer')}")
print()
print(f"X-ray passing chains whose accession was walked : {len(sample)}")
print(f"  with a usable reference                       : {len(found)}"
      f"  {len(found)/max(len(sample),1):.1%}")
print()
rate = len(found) / len(sample) if sample else 0.0
print(f"applying that rate to the {len(with_acc)} X-ray chains with an "
      f"accession:")
print(f"  expected measurable for the B-factor : {rate * len(with_acc):.0f}"
      f"   {rate * len(with_acc) / total:.1%} of all passing chains")
print()
print("the three limits, kept apart")
no_acc = [c for c in xray if not c["accessions"]]
unmapped = {a for a, v in cands.items() if isinstance(v, dict)}
no_map = [c for c in with_acc
          if all(a in unmapped for a in c["accessions"])]
print(f"  (1) no UniProt accession             : {len(no_acc)}"
      f"  {len(no_acc)/max(len(xray),1):.1%} of X-ray chains")
print(f"  (2) no PDBe mapping                  : {len(no_map)}"
      f"  {len(no_map)/max(len(xray),1):.1%}")
print(f"  (3) no reference within the ceiling  : rate "
      f"{1 - rate:.1%} of the walked sample")
