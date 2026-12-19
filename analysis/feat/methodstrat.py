# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The frame difference with the experimental method of both sides held fixed.

The two sides of a pair need not have been solved the same way, and a reader
can ask whether mixing diffraction with microscopy and solution methods is what
produces the difference rather than the frame. The census of methods allows two
restrictions: pairs whose antibody-free reference was solved by diffraction,
and pairs solved by diffraction on both sides.

The committed three-frame table already reports the point estimate on each of
these sets. What it does not report is the interval, and a claim that the
difference grows as the comparison is restricted cannot rest on point estimates
alone. The interval and the test are therefore computed here on the same
statistic the main design reports, the paired difference of incremental areas
taken inside each antigen.
"""
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import featscore                                     # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import freetable                                                   # noqa: E402
from freescale import interval, sign_test                          # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
OUT = ROOT / "feat" / "methodstrat_per_antigen.tsv"

#: The three sets the method census allows, in the order the figure draws
#: them. The rules are `freetable.py`'s own, so that a set here holds the
#: antigens that set holds there.
SETS = (
    ("every paired antigen", lambda r: True),
    ("reference solved by diffraction",
     lambda r: "X-RAY" in (r.get("ref_method") or "").upper()),
    ("both sides diffraction",
     lambda r: "X-RAY" in (r.get("ref_method") or "").upper()
     and (r.get("method") or "") == "X-ray diffraction"),
)


def increments(recs):
    """Per-antigen incremental area over accessibility, in each frame."""
    ps = []
    for rec in recs:
        bd, fr = freetable.side(rec, "bound"), freetable.side(rec, "free")
        if bd is None or fr is None:
            continue
        if not (freetable.enough(bd) and freetable.enough(fr)):
            continue
        ps.append((bd, fr))
    g = {}
    for which, idx in (("bound", 0), ("free", 1)):
        rows = featscore.incremental_auc([p[idx] for p in ps], [featscore.CONTROL],
                                         freetable.FEATURE, stratified=True)
        g[which] = {name: full - base for name, base, full in rows}
    return sorted(set(g["bound"]) & set(g["free"])), g


def main():
    print(f"label {freetable.LABEL}   gate {freetable.GATE}   "
          f"feature {freetable.FEATURE}")
    recs = [r for r in freetable.load() if "bound" in r and "free" in r]
    out = {}
    for name, rule in SETS:
        shared, g = increments([r for r in recs if rule(r)])
        b = np.array([g["bound"][a] for a in shared])
        f = np.array([g["free"][a] for a in shared])
        d = b - f
        out[name] = (shared, g)
        print(f"\n=== {name} ===")
        print(f"  antigens comparable both ways {len(shared)}")
        for tag, v in (("bound", b), ("free", f)):
            m, lo, hi, _ = interval(v)
            print(f"  {tag:>5} increment {m:+.4f} ({lo:+.4f} to {hi:+.4f})")
        m, lo, hi, gg = interval(d)
        n_nz, p = sign_test(d)
        print(f"  bound minus free {m:+.4f} ({lo:+.4f} to {hi:+.4f})  n {gg}  "
              f"median {float(np.median(d)):+.4f}")
        print(f"  exact sign test on {n_nz} non-zero differences  P {p:.4g}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w") as fh:
        fh.write("accession\tset\tbound_increment\tfree_increment\n")
        for name, (shared, g) in out.items():
            for a in shared:
                fh.write(f"{a}\t{name}\t{g['bound'][a]:.6f}\t"
                         f"{g['free'][a]:.6f}\n")
    print(f"\nper-antigen rows written to analysis/feat/{OUT.name}")


if __name__ == "__main__":
    main()
