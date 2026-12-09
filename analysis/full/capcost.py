# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What each candidate cap yields and what it costs, from the recorded walk.

The walk stopped at the first usable candidate and kept the whole trail, so
every cap can be evaluated without searching again: an accession that found a
reference at rank r costs min(r, cap) downloads under that cap and yields a
reference if r <= cap, and one that found none costs min(candidates, cap) and
yields nothing. Yield is reported twice, per accession and per antigen chain,
because the two differ and the choice of cap follows the chain figure.
"""
import json
import os
from collections import Counter
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
walked = json.loads((ROOT / "full" / "accession_walk.json").read_text())
listed = json.loads((ROOT / "full" / "accession_entries.json").read_text())
rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]

chains = Counter()
for r in rows:
    if "error" in r:
        continue
    accs = r.get("accessions") or {}
    for a in r.get("antigens") or []:
        if a.get("passes"):
            for acc in accs.get(a["chain"]) or []:
                chains[acc] += 1

sample = sorted(walked)
n_cand = {a: len(listed.get(a) or []) if isinstance(listed.get(a), list) else 0
          for a in sample}
rank = {a: walked[a].get("rank") for a in sample}
state = {a: walked[a].get("state") for a in sample}
total_chains = sum(chains[a] for a in sample)

print(f"accessions walked {len(sample)};  antigen chains they carry "
      f"{total_chains}")
print(f"candidates per accession: median "
      f"{sorted(n_cand.values())[len(n_cand)//2]}  max {max(n_cand.values())}")
print()
print(f"| {'cap':>4} | {'accessions':>10} | {'share':>6} | {'chains':>7} | "
      f"{'share':>6} | {'downloads':>9} | {'per acc':>7} |")
print(f"|{'-' * 6}|{'-' * 12}|{'-' * 8}|{'-' * 9}|{'-' * 8}|{'-' * 11}|"
      f"{'-' * 9}|")
for cap in (1, 2, 3, 5, 8, 10, 15, 20, 30, 50):
    hit = [a for a in sample if rank[a] and rank[a] <= cap]
    cost = sum(min(rank[a], cap) if rank[a] and rank[a] <= cap
               else min(n_cand[a], cap) for a in sample)
    ch = sum(chains[a] for a in hit)
    print(f"| {cap:4} | {len(hit):10} | {len(hit)/len(sample):6.1%} | "
          f"{ch:7} | {ch/max(total_chains,1):6.1%} | {cost:9} | "
          f"{cost/len(sample):7.1f} |")

print()
print("marginal yield of raising the cap")
prev_a = prev_c = 0
for cap in (1, 2, 3, 5, 8, 10, 15, 20, 30, 50):
    hit = [a for a in sample if rank[a] and rank[a] <= cap]
    ch = sum(chains[a] for a in hit)
    print(f"  up to {cap:>2}: +{len(hit)-prev_a:2} accessions, "
          f"+{ch-prev_c:3} chains")
    prev_a, prev_c = len(hit), ch

found = [a for a in sample if rank[a]]
print()
print(f"references found at all (ceiling 50) : {len(found)}"
      f"  {len(found)/len(sample):.1%} of accessions,"
      f" {sum(chains[a] for a in found)/max(total_chains,1):.1%} of chains")
print(f"  apo                                : "
      f"{sum(1 for a in found if state[a] == 'apo')}")
print(f"  homo_oligomer                      : "
      f"{sum(1 for a in found if state[a] == 'homo_oligomer')}")
ranks = sorted(rank[a] for a in found)
print(f"  rank: median {ranks[len(ranks)//2]}  "
      f"mean {sum(ranks)/len(ranks):.1f}  max {ranks[-1]}")
print(f"  beyond rank 5                      : "
      f"{sum(1 for r in ranks if r > 5)} of {len(ranks)}"
      f"  {sum(1 for r in ranks if r > 5)/len(ranks):.1%} of what exists")

print()
print("why usable candidates are rare: the state of every candidate examined")
states = Counter(s["state"] for a in sample for s in walked[a]["trail"])
tot = sum(states.values())
for k, n in states.most_common():
    print(f"  {n:5}  {n/tot:6.1%}  {k}")

print()
exhausted = [a for a in sample if not rank[a] and n_cand[a] <= 50]
capped = [a for a in sample if not rank[a] and n_cand[a] > 50]
print(f"accessions with no reference: {len(sample)-len(found)}")
print(f"  every candidate examined and none usable : {len(exhausted)}")
print(f"  ceiling reached with candidates left     : {len(capped)}")
print(f"  antigen chains they account for          : "
      f"{sum(chains[a] for a in sample if not rank[a])}")
