# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The displacement parameter with exposure controlled for, on both coordinate sets.

bftable.py showed that the feature inverts: 0.437 read from the complex,
0.608 read from an antibody-free structure of the same protein on the same
labels. A single-feature AUC does not finish the question, because the whole
survey's finding is that a structural quantity has to beat exposure and not
merely beat chance. The three statistics the other features were held to are
therefore computed here on the free coordinates: the conditional AUC inside
RSA deciles, the partial rank correlation given RSA, and the out-of-sample
incremental AUC over RSA.

Every figure is computed twice on one antigen set and one set of residues,
once from each coordinate set, so the two columns differ in the coordinates
and in nothing else. The bound figures already published were taken over all
1,054 scorable antigens and all their residues; the matched bound column here
is the comparable one and both are reported, because a difference between
them is a difference of population and not of coordinates.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import featscore                                 # noqa: E402
from episieve.featscore import AntigenFeatures                 # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
IN = ROOT / "feat" / "freestrat.jsonl"
PER = ROOT / "feat" / "freetable_per_antigen.tsv"
LABEL = os.environ.get("FS_LABEL", "completed")
GATE = float(os.environ.get("FS_GATE", "0.10"))
MIN_POSITIVE = int(os.environ.get("FEAT_MIN_POSITIVE", "5"))
MIN_NEGATIVE = int(os.environ.get("FEAT_MIN_NEGATIVE", "20"))
FEATURE = "bfactor_z"


def load():
    rows = []
    for line in IN.open():
        d = json.loads(line)
        if "error" in d:
            rows.append(d)
            continue
        rows.append(d)
    return rows


def columns(rec):
    """Both readings' control and feature columns, or None where either is absent.

    Split out of `side` so that an analysis which puts a different column on
    these residues - a published predictor's score, say - can take the residue
    set from exactly here instead of rebuilding it and hoping the two agree.
    """
    b, f = rec["bound"], rec["free"]
    if "rsa" not in b or "rsa" not in f or FEATURE not in b or FEATURE not in f:
        return None
    arr = {}
    for src, tag in ((b, "bound"), (f, "free")):
        for name in ("rsa", FEATURE):
            arr[(tag, name)] = np.asarray(
                [np.nan if v is None else v for v in src[name]], dtype=float)
    return arr


def shared(arr):
    """Which residues both readings value, which is the residue set."""
    ok = np.ones(len(arr[("bound", "rsa")]), bool)
    for v in arr.values():
        ok &= np.isfinite(v)
    return ok


def side(rec, which):
    """One AntigenFeatures for one coordinate set.

    The mask is that coordinate set's own exposure, not the other's: asking
    what the feature does on the accessible surface of a structure means the
    surface of that structure. Residues either side fails to value are
    dropped from both, so the two columns run on identical residues.
    """
    arr = columns(rec)
    if arr is None:
        return None
    ok = shared(arr)
    if not ok.any():
        return None
    rsa = arr[(which, "rsa")][ok]
    feat = arr[(which, FEATURE)][ok]
    lab = np.asarray(rec[LABEL], dtype=bool)[ok]
    return AntigenFeatures(antigen=rec["accession"], pdb_id=rec["pdb"],
                           chain=rec["chain"],
                           values={"rsa": rsa, FEATURE: feat},
                           epitope=lab, surface=rsa >= GATE,
                           source="complex" if which == "bound" else "free")


def enough(d):
    sel = d.mask(stratified=True)
    y = np.asarray(d.epitope, bool)[sel]
    return int(y.sum()) >= MIN_POSITIVE and int((~y).sum()) >= MIN_NEGATIVE


def stats(data):
    """The four figures, over the antigens that both sides can be scored on."""
    scored = [featscore.score_feature(d, FEATURE, stratified=True,
                                      control=featscore.CONTROL)
              for d in data]
    summary = featscore.summarise(scored)[FEATURE]
    rows = featscore.incremental_auc(data, ["rsa"], FEATURE, stratified=True)
    inc = {}
    if rows:
        base = np.array([r[1] for r in rows])
        full = np.array([r[2] for r in rows])
        gains = full - base
        inc = {"base": float(base.mean()), "with": float(full.mean()),
               "gain": float(gains.mean()), "sd": float(gains.std()),
               "median": float(np.median(gains)),
               "improved": int((gains > 0).sum()), "n": len(rows)}
    return summary, inc, scored


def figures(recs):
    """The pairs, and both sides' figures, for one subset of records.

    Split out of `report` so that an analysis which puts a different
    column on these residues, a corrected accessibility say, can take the
    pair selection and the statistics from exactly here instead of
    rebuilding them and hoping the two agree.
    """
    pairs = []
    for rec in recs:
        bd, fr = side(rec, "bound"), side(rec, "free")
        if bd is None or fr is None:
            continue
        if not (enough(bd) and enough(fr)):
            continue
        pairs.append((rec, bd, fr))
    if not pairs:
        return pairs, {}
    out = {}
    for which, idx in (("bound", 1), ("free", 2)):
        data = [p[idx] for p in pairs]
        out[which] = stats(data)
    return pairs, out


def report(name, recs, fh=None):
    pairs, out = figures(recs)
    print(f"\n=== {name} ===")
    print(f"antigens comparable both ways {len(pairs)}")
    if not pairs:
        return
    s_b, i_b, sc_b = out["bound"]
    s_f, i_f, sc_f = out["free"]
    print(f"  {'figure':28} {'bound':>9} {'free':>9} {'difference':>11}")
    def line(label, a, b):
        print(f"  {label:28} {a:9.4f} {b:9.4f} {b-a:+11.4f}")
    line("AUC (stratified)", s_b["auc"], s_f["auc"])
    line("conditional AUC within RSA", s_b["conditional_auc"],
         s_f["conditional_auc"])
    line("partial rho given RSA", s_b["partial_rho"], s_f["partial_rho"])
    if i_b and i_f:
        line("incremental AUC over RSA", i_b["gain"], i_f["gain"])
        print(f"  {'  base / with':28} {i_b['base']:.3f} / {i_b['with']:.3f}"
              f"      {i_f['base']:.3f} / {i_f['with']:.3f}")
        print(f"  {'  improved antigens':28} "
              f"{i_b['improved']}/{i_b['n']} "
              f"({100.0*i_b['improved']/i_b['n']:.1f}%)   "
              f"{i_f['improved']}/{i_f['n']} "
              f"({100.0*i_f['improved']/i_f['n']:.1f}%)")
    print(f"  residues in the mask: bound {s_b['n_residues']}, "
          f"free {s_f['n_residues']}; labelled bound {s_b['n_positive']}, "
          f"free {s_f['n_positive']}")
    if fh is not None:
        for (rec, _, _), a, b in zip(pairs, sc_b, sc_f):
            fh.write("\t".join(str(x) for x in (
                name, rec["accession"], rec["pdb"], rec["chain"],
                rec["ref_pdb"], rec["ref_chain"], rec["ref_state"],
                rec["ref_rank"], rec["ref_method"], rec["method"],
                rec["n_shared"],
                a.n_positive, a.n_negative,
                round(a.auc, 4), round(b.auc, 4),
                round(a.conditional_auc, 4), round(b.conditional_auc, 4),
                round(a.partial_rho, 4), round(b.partial_rho, 4),
            )) + "\n")


def main():
    rows = load()
    good = [r for r in rows if "error" not in r]
    bad = [r for r in rows if "error" in r]
    print(f"rows {len(rows)}   usable {len(good)}   not usable {len(bad)}")
    print(f"label {LABEL}   gate {GATE}   feature {FEATURE}")
    with PER.open("w") as fh:
        fh.write("\t".join((
            "subset", "accession", "pdb", "chain", "ref_pdb", "ref_chain",
            "ref_state", "ref_rank", "ref_method", "method", "n_shared",
            "n_positive", "n_negative", "auc_bound", "auc_free",
            "cond_bound", "cond_free", "rho_bound", "rho_free")) + "\n")
        report("every comparable antigen", good, fh)
        for state in ("apo", "homo_oligomer"):
            report(f"reference state: {state}",
                   [r for r in good if r.get("ref_state") == state], fh)
        xray = [r for r in good
                if "X-RAY" in (r.get("ref_method") or "").upper()]
        report("reference solved by diffraction", xray, fh)
        both = [r for r in xray
                if (r.get("method") or "") == "X-ray diffraction"]
        report("both sides diffraction", both, fh)
    print(f"\nper-antigen rows written to {PER}")


if __name__ == "__main__":
    main()
