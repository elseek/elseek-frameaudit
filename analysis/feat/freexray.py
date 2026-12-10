# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The bound-against-free comparison split by experimental method.

`freetable.py` reports the whole comparable set and, as its last block, the
antigens whose two structures were both solved by X-ray diffraction. That
block is the sensitivity analysis a reader asks for, because the displacement
parameter of a reconstruction is not a crystallographic temperature factor and
an entry solved in solution has no temperature factor at all. It is reported
here on its own, with the method census that says how many antigens each
reading loses and which antigens carry a method the feature is not defined for.

Nothing is recomputed: the statistics, the surface gate, the residue thresholds
and the pairing rule are `freetable.py`'s own, imported rather than restated,
so a figure here cannot differ from the same figure there.
"""
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import freetable                                               # noqa: E402

XRAY = "X-ray diffraction"


def comparable(recs):
    """The records both readings can be scored on, by `freetable`'s own rule."""
    out = []
    for rec in recs:
        bd, fr = freetable.side(rec, "bound"), freetable.side(rec, "free")
        if bd is None or fr is None:
            continue
        if not (freetable.enough(bd) and freetable.enough(fr)):
            continue
        out.append(rec)
    return out


def census(recs):
    print("  bound reading")
    for method, n in Counter(r.get("method") or "?" for r in recs).most_common():
        print(f"    {method:24} {n:5}")
    print("  free reading")
    for method, n in Counter(r.get("ref_method") or "?"
                             for r in recs).most_common():
        print(f"    {method:24} {n:5}")
    print("  both readings")
    pairs = Counter((r.get("method") or "?", r.get("ref_method") or "?")
                    for r in recs)
    for (a, b), n in pairs.most_common():
        print(f"    bound {a:22} free {b:22} {n:5}")


def main():
    rows = freetable.load()
    good = [r for r in rows if "error" not in r]
    print(f"rows {len(rows)}   usable {len(good)}   not usable "
          f"{len(rows) - len(good)}")
    print(f"label {freetable.LABEL}   gate {freetable.GATE}   "
          f"feature {freetable.FEATURE}")
    print("difference is free minus bound, as in freetable.txt; the drop the "
          "text quotes is its negative")

    both = comparable(good)
    print(f"\n=== method census over the {len(both)} comparable antigens ===")
    census(both)

    other = [r for r in both
             if not (r.get("method") == XRAY
                     and XRAY.upper() in (r.get("ref_method") or "").upper())]
    print(f"\n=== the {len(other)} antigens a both-sides restriction removes ===")
    census(other)

    nmr = [r for r in both
           if "NMR" in (r.get("ref_method") or "").upper()
           or "NMR" in (r.get("method") or "").upper()]
    print(f"\n=== the {len(nmr)} antigens with a solution structure ===")
    print(f"  {'accession':10} {'bound':>6} {'chain':>5}  "
          f"{'free':>6} {'chain':>5}  {'state':14} {'bound method':20} "
          f"{'free method':14}")
    for r in sorted(nmr, key=lambda d: d["accession"]):
        print(f"  {r['accession']:10} {r['pdb']:>6} {r['chain']:>5}  "
              f"{r['ref_pdb']:>6} {r['ref_chain']:>5}  "
              f"{r['ref_state']:14} {r['method']:20} {r['ref_method']:14}")

    freetable.report("every comparable antigen", good)
    freetable.report("free reading solved by X-ray diffraction",
                     [r for r in good
                      if XRAY.upper() in (r.get("ref_method") or "").upper()])
    freetable.report("both readings solved by X-ray diffraction",
                     [r for r in good
                      if XRAY.upper() in (r.get("ref_method") or "").upper()
                      and (r.get("method") or "") == XRAY])


if __name__ == "__main__":
    main()
