# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The coordinate-derived antigen-antibody pairing against SAbDab's, at scale.

A 60-entry sample agreed with SAbDab on 42 entries before the protein-only
restriction and on 59 after it. The question that sample could not answer is
whether the residual disagreements are a scope difference, as they were there,
or a pairing error that the sample happened to miss.

SAbDab's antigen_type is a union over an entry's rows, so a chain's type
cannot be read from it: 4fqi chains O, P and T show as PROTEIN|HAPTEN. The
comparison therefore restricts to chains our own reading sees as protein in
the coordinates and reports what falls outside that on both sides.
"""
import csv, json
import os
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
ok = [r for r in rows if "error" not in r]
ours = {}
protein_chains = {}
for r in ok:
    ags = r.get("antigens") or []
    ours[r["ext"]] = {a["chain"] for a in ags}
    # every chain our reader saw as a polymer of standard residues
    protein_chains[r["ext"]] = {a["chain"] for a in ags} | {
        c for c in (r.get("bystanders") or [])}

theirs = defaultdict(set)
types = defaultdict(set)
for row in csv.DictReader(open(ROOT / "abdb" / "sabdab_summary_all.csv",
                              newline="", encoding="utf-8")):
    # The PDB column holds the extended identifier (pdb_000010bf), which is
    # the key the build records as "ext".
    pdb = (row.get("PDB") or "").strip().lower()
    chains = (row.get("antigen_chain") or "").strip()
    if not pdb or chains in ("", "NA"):
        continue
    for c in chains.split("|"):
        c = c.strip()
        if c:
            theirs[pdb].add(c)
    t = (row.get("antigen_type") or "").strip()
    if t:
        types[pdb].add(t)

shared = sorted(set(ours) & set(theirs))
print(f"entries we read            : {len(ours)}")
print(f"entries SAbDab names an antigen chain for : {len(theirs)}")
print(f"entries in both                           : {len(shared)}")

exact = 0
jac_num = jac_den = 0
both = only_ours = only_theirs = 0
only_theirs_nonprotein = 0
diff_entries = []
for pdb in shared:
    a, b = ours[pdb], theirs[pdb]
    if a == b:
        exact += 1
    inter, union = a & b, a | b
    jac_num += len(inter); jac_den += len(union)
    both += len(inter)
    only_ours += len(a - b)
    mine = b - a
    only_theirs += len(mine)
    np_ = {c for c in mine if c not in protein_chains.get(pdb, set())}
    only_theirs_nonprotein += len(np_)
    if a != b:
        diff_entries.append((pdb, sorted(a - b), sorted(mine),
                             sorted(types.get(pdb, []))))

print()
print(f"entries agreeing exactly  : {exact}  {exact/len(shared):.2%}")
print(f"chain-level Jaccard       : {jac_num/max(jac_den,1):.4f}")
print(f"chains in both            : {both}")
print(f"chains only ours          : {only_ours}")
print(f"chains only theirs        : {only_theirs}"
      f"   of which not protein in the coordinates: {only_theirs_nonprotein}"
      f"  ({only_theirs_nonprotein/max(only_theirs,1):.1%})")

print()
print("=== restricted to chains our reader sees as protein ===")
exact2 = 0
jn = jd = 0
residual = []
for pdb in shared:
    a = ours[pdb]
    b = {c for c in theirs[pdb] if c in protein_chains.get(pdb, set())}
    if a == b:
        exact2 += 1
    else:
        residual.append((pdb, sorted(a - b), sorted(b - a)))
    jn += len(a & b); jd += len(a | b)
print(f"entries agreeing exactly  : {exact2}  {exact2/len(shared):.2%}")
print(f"chain-level Jaccard       : {jn/max(jd,1):.4f}")
print(f"entries still disagreeing : {len(residual)}")

print()
print("=== what the residual disagreements are ===")
kinds = Counter()
for pdb, mine, hers in residual:
    if mine and not hers:
        kinds["we name a chain they do not"] += 1
    elif hers and not mine:
        kinds["they name a chain we do not"] += 1
    else:
        kinds["both name a chain the other does not"] += 1
for k, n in kinds.most_common():
    print(f"  {n:5}  {k}")

print()
print("=== the smallest contacts behind 'we name a chain they do not' ===")
sizes = {}
for r in ok:
    for a in r.get("antigens") or []:
        sizes[(r["ext"], a["chain"])] = len(a.get("contact") or [])
extra = [(pdb, c, sizes.get((pdb, c), -1))
         for pdb, mine, _ in residual for c in mine]
hist = Counter(min(n, 10) if n >= 0 else -1 for _, _, n in extra)
print(f"  chains we add: {len(extra)}")
for k in sorted(hist):
    label = "unknown" if k < 0 else (">=10" if k == 10 else str(k))
    print(f"    contact residues {label:>7}: {hist[k]}")
