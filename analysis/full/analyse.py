# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What fraction of asymmetric-unit antigen-antibody contacts is not an interface."""
import csv, json, statistics as st
import os
from collections import Counter
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]

# The method and the resolution come from each file's own _exptl and refinement
# records (full/method.py), not from a secondary summary table: the claim they
# support is about what a given file's B column means.
meta = json.loads((ROOT / "full" / "method.json").read_text())


def method_of(rec) -> str:
    return (meta.get(rec["pdb"], {}).get("method") or "?").strip()


def resolution_of(rec):
    row = meta.get(rec["pdb"], {})
    for key in ("res_refine", "res_reflns", "res_em"):
        value = row.get(key)
        if value not in (None, "", ".", "?"):
            try:
                return float(value)
            except ValueError:
                pass
    return None

ok = [r for r in rows if "error" not in r]
err = [r for r in rows if "error" in r]
print(f"entries read {len(ok)}   errors {len(err)}")
if err:
    for k, n in Counter(r["error"].split(":")[0] for r in err).most_common(8):
        print(f"    {n:5}  {k}")

kept = sum(len(r.get("antigens") or []) for r in ok)
refused = sum(len(r.get("crossings") or []) for r in ok)
total = kept + refused
print()
print("=== contacts inside and across declared assemblies ===")
print(f"antigen-antibody contact pairs in the asymmetric units : {total}")
print(f"  inside one declared assembly (interfaces)            : {kept}"
      f"   {kept/total:.1%}")
print(f"  across an assembly boundary (not interfaces)         : {refused}"
      f"   {refused/total:.2%}")
ent_any = sum(1 for r in ok if r.get("crossings"))
print(f"entries with at least one such contact                 : {ent_any}"
      f"   {ent_any/len(ok):.1%}")

sizes = [n for r in ok for _, _, n in (r.get("crossings") or [])]
if sizes:
    print(f"refused contact size, antigen residues: median {st.median(sizes):.0f}"
          f"  mean {st.mean(sizes):.1f}  max {max(sizes)}"
          f"  >=10 residues: {sum(1 for n in sizes if n >= 10)}"
          f" ({sum(1 for n in sizes if n >= 10)/len(sizes):.1%})")

print()
print("=== 1-residue contacts that survive ===")
small = Counter()
passing = []
for r in ok:
    for a in r.get("antigens") or []:
        small[a["n_contact"]] += 1
        if a["n_contact"] <= 3 and a["passes"]:
            passing.append((r["pdb"], a["chain"], a["n_contact"],
                            a["n_buried"], a["entity"]))
for k in sorted(small):
    if k <= 5:
        print(f"  {k} contact residue(s): {small[k]} pairs")
one = small.get(1, 0)
print(f"1-residue contacts, all           : {one}  ({one/kept:.2%} of interfaces)")
print(f"<=3 residues and passing filters  : {len(passing)}")
for p in passing[:25]:
    print(f"    {p[0]} {p[1]} contact={p[2]} buried={p[3]} entity={p[4]}")
if len(passing) > 25:
    print(f"    ... and {len(passing)-25} more")

print()
print("=== assemblies and symmetry ===")
print(f"entries declaring no assembly : {sum(1 for r in ok if not r.get('assemblies'))}")
print("assemblies per entry:",
      dict(sorted(Counter(len(r.get("assemblies") or []) for r in ok).items())[:10]))
sym = [r for r in ok if r.get("needs_symmetry")]
print(f"entries needing a symmetry operator : {len(sym)}  {len(sym)/len(ok):.1%}")
print(f"  of those, giving no antigen       : {sum(1 for r in sym if not r.get('antigens'))}")

print()
print("=== experimental method, for the stratification ===")
by = Counter()
for r in ok:
    m = method_of(r)
    by[m] += 1
for k, n in by.most_common(8):
    print(f"  {n:5}  {k}")

print()
print("=== crossing rate by method ===")
for want in sorted({method_of(r) for r in ok}):
    sub = [r for r in ok if method_of(r) == want]
    k = sum(len(r.get("antigens") or []) for r in sub)
    f = sum(len(r.get("crossings") or []) for r in sub)
    e = sum(1 for r in sub if r.get("crossings"))
    print(f"  {want:24} entries {len(sub):5}  pairs {k+f:6}  refused {f:5}"
          f"  {f/(k+f) if k+f else 0:7.2%}   entries affected {e/len(sub):6.1%}")

print()
print("=== resolution, the covariate for the B-factor control ===")
for want in sorted({method_of(r) for r in ok}):
    vals = [v for v in (resolution_of(r) for r in ok if method_of(r) == want)
            if v is not None]
    if not vals:
        print(f"  {want:24} no resolution reported")
        continue
    vals.sort()
    miss = sum(1 for r in ok if method_of(r) == want and resolution_of(r) is None)
    print(f"  {want:24} n {len(vals):5}  median {st.median(vals):5.2f}"
          f"  IQR {vals[len(vals)//4]:.2f}-{vals[3*len(vals)//4]:.2f}"
          f"  range {vals[0]:.2f}-{vals[-1]:.2f}  missing {miss}")

print()
print("=== what the B-factor exclusion costs ===")
xray = [r for r in ok if method_of(r) == "X-ray diffraction"]
other = [r for r in ok if method_of(r) != "X-ray diffraction"]
for name, sub in (("kept (X-ray)", xray), ("excluded (not X-ray)", other)):
    ags = [a for r in sub for a in (r.get("antigens") or [])]
    passing = [a for a in ags if a.get("passes")]
    print(f"  {name:22} entries {len(sub):5}  antigen chains {len(ags):6}"
          f"  passing filters {len(passing):6}")

print()
print("=== is the zero real, or is nothing being restricted? ===")
# A rate of zero means one of two different things: the file declares an
# assembly and no contact leaves it, or the file declares none and the rule
# imposes nothing. Only the first is evidence about the data.
for want in sorted({method_of(r) for r in ok}):
    sub = [r for r in ok if method_of(r) == want]
    none = sum(1 for r in sub if not (r.get("assemblies") or []))
    one = sum(1 for r in sub if len(r.get("assemblies") or []) == 1)
    many = sum(1 for r in sub if len(r.get("assemblies") or []) > 1)
    whole = sum(1 for r in sub
                if len(r.get("assemblies") or []) == 1
                and len(set(r["assemblies"][0])) >= len(
                    {c for c in (r.get("our_ag_chains") or [])}
                    | {c for c in (r.get("ig_chains") or [])}))
    print(f"  {want:24} entries {len(sub):5}  no assembly {none:5}"
          f"  one {one:5}  several {many:5}"
          f"  one covering every chain we use {whole:5}")

print()
print("=== the mechanism: copies in the asymmetric unit ===")
for want in ("X-ray diffraction", "Electron Microscopy"):
    for n in (1, 2, 3, 4):
        sub = [r for r in ok if method_of(r) == want
               and (len(r.get("assemblies") or []) == n
                    if n < 4 else len(r.get("assemblies") or []) >= 4)]
        if not sub:
            continue
        k = sum(len(r.get("antigens") or []) for r in sub)
        f = sum(len(r.get("crossings") or []) for r in sub)
        label = f"{n}" if n < 4 else ">=4"
        print(f"  {want:24} assemblies {label:>3}  entries {len(sub):5}"
              f"  pairs {k+f:6}  refused {f:5}  {f/(k+f) if k+f else 0:7.2%}")
