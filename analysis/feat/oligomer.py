# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Does it matter whether the antigen's own oligomer is present?

The footprint reader computes the free accessible area of the antigen chain in
isolation, so a subunit of a trimer is measured as a monomer. For a trimeric
glycoprotein that is not a freer state but a state that does not occur, and a
residue lying under the neighbouring subunit is not available to an antibody in
any conformation. This counts how many residues change class, and in particular
how many residues the published definitions label as epitope are buried once the
antigen's own copies are present.
"""
import json, random, sys
import os
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np
from episieve import featurise
from episieve.benchset import SURFACE_RSA

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CIF = ROOT / "bench" / "cif"
SAMPLE = int(sys.argv[1]) if len(sys.argv) > 1 else 40

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
cases = []
for r in rows:
    if "error" in r:
        continue
    ags = r.get("antigens") or []
    asm = [set(a) for a in (r.get("assemblies") or [])]
    seqs = {a["chain"]: a.get("seq") for a in ags}
    seen = set()
    for a in ags:
        if not a.get("passes") or a["chain"] in seen:
            continue
        sibs = {c for s in asm if a["chain"] in s for c in s
                if c != a["chain"] and seqs.get(c) and seqs[c] == a.get("seq")}
        if not sibs:
            continue
        if not (CIF / f"{r['pdb']}_updated.cif").exists():
            continue
        seen.add(a["chain"])
        cases.append((r["pdb"], a["chain"], sorted(sibs), a))

random.Random(20260101).shuffle(cases)
cases = cases[:SAMPLE]
print(f"chains measured {len(cases)}")

tot = changed = surf_mono = surf_olig = 0
lab_total = lab_buried = 0
per = []
for pdb, chain, sibs, a in cases:
    cif = (CIF / f"{pdb}_updated.cif").read_text()
    try:
        mono = featurise.chain_features(cif, chain, pdb_id=pdb, keep=())
        olig = featurise.chain_features(cif, chain, pdb_id=pdb, keep=sibs)
    except Exception as exc:                      # noqa: BLE001
        print(f"  {pdb} {chain}: {type(exc).__name__}: {exc}")
        continue
    pos = {p: i for i, p in enumerate(olig.positions)}
    keep = [i for i, p in enumerate(mono.positions) if p in pos]
    m = mono.values["rsa"][keep]
    o = olig.values["rsa"][[pos[mono.positions[i]] for i in keep]]
    sm, so = m >= SURFACE_RSA, o >= SURFACE_RSA
    tot += len(m); changed += int((sm != so).sum())
    surf_mono += int(sm.sum()); surf_olig += int(so.sum())

    at = {mono.positions[i]: j for j, i in enumerate(keep)}
    labels = set(a.get("contact") or []) | set(a.get("buried") or [])
    idx = [at[p] for p in labels if p in at]
    lab_total += len(idx)
    lab_buried += int((~so[idx]).sum()) if idx else 0
    per.append((pdb, chain, len(sibs), len(m), int((sm != so).sum()),
                len(idx), int((~so[idx]).sum()) if idx else 0,
                float(np.mean(m - o))))

print()
print(f"residues compared                       {tot}")
print(f"  surface by the isolated chain         {surf_mono}  {surf_mono/tot:.1%}")
print(f"  surface with the antigen's own copies {surf_olig}  {surf_olig/tot:.1%}")
print(f"  changing class                        {changed}  {changed/tot:.1%}")
print()
print(f"residues the published definitions label as epitope : {lab_total}")
print(f"  buried once the antigen's own copies are present  : {lab_buried}"
      f"  {lab_buried/lab_total if lab_total else 0:.1%}")
print()
per.sort(key=lambda t: -t[6])
print("worst chains by labelled residues buried in the oligomer")
print(f"  {'pdb':5} {'ch':3} {'sib':>3} {'res':>5} {'chg':>5} {'lab':>5} {'bur':>5} {'dRSA':>7}")
for row in per[:12]:
    print("  {:5} {:3} {:3} {:5} {:5} {:5} {:5} {:7.3f}".format(*row))
