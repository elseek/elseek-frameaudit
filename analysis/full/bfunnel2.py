# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""How much of the benchmark the B-factor can be scored on, in antigen units.

Every figure in the design is computed per antigen and then averaged over
antigens, so the antigen is the unit of the average and therefore the unit of
coverage and of power. A chain-weighted coverage would be a different claim
about a different quantity: it answers how many solved chains survive, which
is not what the averages are taken over, and it reads higher than the antigen
figure because the antigens with the most solved chains are the ones with
references. Both are recorded, and only the antigen figure is coverage.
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


def method(pdb):
    return (meta.get(pdb, {}).get("method") or "?").strip()


# An antigen is a UniProt accession. A chain with no accession belongs to no
# antigen in this sense and is counted as its own separate limit, never folded
# into the denominator as though it were an antigen that failed a search.
antigen_chains = defaultdict(list)
no_accession = 0
antigen_xray = defaultdict(int)
for r in ok:
    accs = r.get("accessions") or {}
    for a in r.get("antigens") or []:
        if not a.get("passes"):
            continue
        got = accs.get(a["chain"]) or []
        if not got:
            no_accession += 1
            continue
        for acc in got:
            antigen_chains[acc].append((r["pdb"], a["chain"]))
            if method(r["pdb"]) == XRAY:
                antigen_xray[acc] += 1

all_antigens = set(antigen_chains)
xray_antigens = {a for a in all_antigens if antigen_xray[a]}
total_chains = sum(len(v) for v in antigen_chains.values())

print("## Coverage in antigen units, which is the unit of the averages\n")
print(f"| {'stage':<54} | {'antigens':>8} | {'of all':>7} |")
print(f"|{'-' * 56}|{'-' * 10}|{'-' * 9}|")


def row(name, n, d):
    print(f"| {name:<54} | {n:8} | {n / d:7.1%} |")


row("antigens with at least one passing chain", len(all_antigens),
    len(all_antigens))
row("with at least one X-ray chain", len(xray_antigens), len(all_antigens))

listed = ROOT / "full" / "accession_entries.json"
walk = ROOT / "full" / "accession_walk.json"
cands = json.loads(listed.read_text()) if listed.exists() else {}
unmapped = {a for a, v in cands.items() if isinstance(v, dict)}
mapped_xray = {a for a in xray_antigens if a not in unmapped}
row("of those, with a PDBe structure list", len(mapped_xray),
    len(all_antigens))

if not walk.exists():
    print("\nthe reference stage needs full/accession_walk.json")
    raise SystemExit

walked = json.loads(walk.read_text())
sample = sorted(set(walked) & mapped_xray)
found = [a for a in sample if walked[a].get("rank")]
print()
print("## The reference stage, as a rate over the walked sample\n")
print(f"accessions walked that are X-ray antigens here : {len(sample)}")
if sample:
    print(f"  with an antibody-free reference              : {len(found)}"
          f"  {len(found)/len(sample):.1%}")
    print(f"    apo                                        : "
          f"{sum(1 for a in found if walked[a]['state'] == 'apo')}")
    print(f"    homo_oligomer                              : "
          f"{sum(1 for a in found if walked[a]['state'] == 'homo_oligomer')}")
    rate = len(found) / len(sample)
    print()
    print(f"applying that rate to the {len(mapped_xray)} mapped X-ray antigens:")
    print(f"  expected measurable for the B-factor         : "
          f"{rate*len(mapped_xray):.0f}"
          f"   {rate*len(mapped_xray)/len(all_antigens):.1%} of antigens")

print()
print("## The same quantity in chain units, for Methods only\n")
ch_sample = sum(len(antigen_chains[a]) for a in sample)
ch_found = sum(len(antigen_chains[a]) for a in found)
print(f"passing chains of the walked antigens : {ch_sample}")
if ch_sample:
    print(f"  belonging to an antigen with a reference : {ch_found}"
          f"  {ch_found/ch_sample:.1%}")
print("the chain figure reads higher than the antigen figure because the")
print("antigens carrying the most solved chains are the ones with references.")
print("It is not coverage of anything the averages are taken over.")

print()
print("## The limits, kept apart\n")
print(f"passing antigen chains with no UniProt accession : {no_accession}"
      f"  (these belong to no antigen and are not in the denominator above)")
print(f"antigens with no PDBe structure list             : "
      f"{len(xray_antigens & unmapped)}"
      f"  {len(xray_antigens & unmapped)/max(len(xray_antigens),1):.1%}"
      f" of X-ray antigens")
if sample:
    print(f"antigens whose search found no reference         : rate "
          f"{1-len(found)/len(sample):.1%} of the walked sample")

print()
print("## What the power statement rests on\n")
print(f"antigens in the whole benchmark      : {len(all_antigens)}")
print(f"antigens for every other feature     : {len(all_antigens)}"
      f"   (no method or reference restriction)")
if sample:
    print(f"antigens for the B-factor            : about "
          f"{rate*len(mapped_xray):.0f}")
