# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Where the label comes from, and what that does to the frame difference.

The label used throughout is the completed set, the union of the footprints of
every antibody-bound entry of an antigen, because that is what the antigen is
known to present. The descriptors are read from one of those entries. For the
positions that the representative entry itself contacts, the descriptor and the
label are read from the same atoms; for the rest, the label was defined by a
different antibody in a different structure of the same protein.

The leakage account predicts which way that should cut. A position labelled
only in a sibling entry carries no contact in the structure the descriptor was
read from, so it should dilute whatever advantage the bound frame holds. The
curated set, the footprint of the representative entry alone, is the label for
which the descriptor and the label do come from the same atoms throughout.
Running both labels through one procedure therefore tests the mechanism rather
than restating it: if the bound advantage comes from contact in the structure
that was read, it has to be larger on the curated set.
"""
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import featscore                                     # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import freetable                                                   # noqa: E402
from freescale import interval, sign_test                          # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
OUT = ROOT / "feat" / "labelprov_per_antigen.tsv"


def paired(label):
    """The paired records that both frames can be scored on under one label."""
    freetable.LABEL = label
    out = []
    for rec in freetable.load():
        if "bound" not in rec or "free" not in rec:
            continue
        bd, fr = freetable.side(rec, "bound"), freetable.side(rec, "free")
        if bd is None or fr is None:
            continue
        if not (freetable.enough(bd) and freetable.enough(fr)):
            continue
        out.append((bd, fr))
    return out


def increments(ps):
    """Per-antigen incremental area over accessibility, in each frame."""
    g = {}
    for which, idx in (("bound", 0), ("free", 1)):
        rows = featscore.incremental_auc([p[idx] for p in ps], [featscore.CONTROL],
                                         freetable.FEATURE, stratified=True)
        g[which] = {name: full - base for name, base, full in rows}
    shared = sorted(set(g["bound"]) & set(g["free"]))
    return shared, g


def main():
    print(f"gate {freetable.GATE}   feature {freetable.FEATURE}")

    #: How much of the completed label the representative entry itself carries.
    #: Counted on the antigens the completed-label comparison runs on, so that
    #: the share describes the set the main figures are taken over.
    keep = {p[0].antigen for p in paired("completed")}
    same = add = cur_pos = all_pos = 0
    for rec in freetable.load():
        if rec.get("accession") not in keep or "bound" not in rec:
            continue
        cur = np.asarray(rec["curated"], bool)
        com = np.asarray(rec["completed"], bool)
        cur_pos += int((cur & com).sum())
        all_pos += int(com.sum())
        if bool((cur != com).any()):
            add += 1
        else:
            same += 1
    print(f"\n=== where the completed label comes from ===")
    print(f"  antigens whose completed label is the representative footprint {same}")
    print(f"  antigens where other entries add positions                    {add}")
    print(f"  labelled positions in the completed label                  {all_pos}")
    print(f"  of them contacted in the representative entry itself       {cur_pos}"
          f"  ({100 * cur_pos / all_pos:.1f}%)")

    rows = {}
    for label in ("completed", "curated"):
        ps = paired(label)
        shared, g = increments(ps)
        d = np.array([g["bound"][a] - g["free"][a] for a in shared])
        b = np.array([g["bound"][a] for a in shared])
        f = np.array([g["free"][a] for a in shared])
        rows[label] = (shared, g)
        print(f"\n=== label: {label} ===")
        print(f"  antigens comparable both ways {len(shared)}")
        for tag, v in (("bound", b), ("free", f)):
            m, lo, hi, _ = interval(v)
            print(f"  {tag:>5} increment {m:+.4f} ({lo:+.4f} to {hi:+.4f})")
        m, lo, hi, gg = interval(d)
        n_nz, p = sign_test(d)
        print(f"  bound minus free {m:+.4f} ({lo:+.4f} to {hi:+.4f})  n {gg}  "
              f"median {float(np.median(d)):+.4f}")
        print(f"  exact sign test on {n_nz} non-zero differences  P {p:.4g}")

    freetable.LABEL = "completed"
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w") as fh:
        fh.write("accession\tlabel\tbound_increment\tfree_increment\n")
        for label, (shared, g) in rows.items():
            for a in shared:
                fh.write(f"{a}\t{label}\t{g['bound'][a]:.6f}\t"
                         f"{g['free'][a]:.6f}\n")
    print(f"\nper-antigen rows written to analysis/feat/{OUT.name}")


if __name__ == "__main__":
    main()
