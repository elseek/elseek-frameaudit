"""A published predictor's score on the committed residue set, both readings.

The residue set, the mask and the two statistics are the ones
`analysis/feat/freetable.py` and `episieve.featscore` already hold: this file
puts a different column on those residues and calls them. The mapping from
the numbering a tool reports to the numbering the records carry is
`episieve.benchset.entity_positions` composed with
`episieve.structure.sifts_entity_map`, both of which the pairing itself was
built with, so the two cannot disagree.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = str(Path(__file__).resolve().parents[2])
sys.path.insert(0, REPO)

from episieve import benchset, featscore, structure            # noqa: E402
from episieve.featscore import AntigenFeatures                 # noqa: E402

sys.path.insert(0, os.path.join(REPO, "analysis/db5"))
from score import sign_test                                    # noqa: E402

CACHE = os.environ["MEASURE_CACHE"]
APO = os.path.join(CACHE, "apo_updated")
GATE = 0.10
MIN_POSITIVE = 5
MIN_NEGATIVE = 20


def residue_key(text):
    """``(auth residue, insertion code) -> entity position`` for every chain."""
    return benchset.entity_positions(text)


def parse_resid(s):
    s = str(s).strip()
    code = " "
    if s and not s[-1].isdigit():
        code, s = s[-1], s[:-1]
    try:
        return int(s), code
    except ValueError:
        return None


def to_uniprot(text, chain, accession):
    """``auth residue string -> UniProt residue`` for one chain of one entry."""
    ent = residue_key(text).get(chain, {})
    unp = structure.sifts_entity_map(text).get(accession, {})
    out = {}
    for key, label_seq in ent.items():
        u = unp.get((chain, label_seq))
        if u is None:
            continue
        number, code = key
        out["%d%s" % (number, "" if code == " " else code)] = u
    return out


def column(rec, side, scores, feature):
    """The predictor's score on this antigen's committed residue positions.

    A tool that reports a residue number alone cannot name a residue that
    carries an insertion code, and in one entry here the code column holds a
    segment letter with the numbering restarting inside each segment, so every
    number in that chain stands for three residues. Where the tool returns
    exactly as many values as the entry has residues in that chain, the values
    are in the chain's own order and are matched to it by order, which is
    exact; only where the counts differ is the number read as a name, and then
    a residue whose number is shared is left without a value rather than given
    its neighbour's.
    """
    pdb, chain = rec["%s_pdb" % side], rec["%s_chain" % side]
    path = os.path.join(APO, "%s_updated.cif" % pdb)
    text = Path(path).read_text()
    got = scores.get((pdb, chain))
    if got is None:
        return None, "not scored"

    ent = residue_key(text).get(chain, {})
    unp = structure.sifts_entity_map(text).get(rec["accession"], {})
    held = {}
    for key in ent:
        name = "%d%s" % (key[0], "" if key[1] == " " else key[1])
        held[name] = held.get(name, 0) + 1
    unique = all(held.get(str(r).strip(), 0) == 1 for r in got["resid"])

    by_unp = {}
    if unique:
        at = to_uniprot(text, chain, rec["accession"])
        for resid, value in zip(got["resid"], got["score"]):
            u = at.get(str(resid).strip())
            if u is not None:
                by_unp.setdefault(u, value)
    elif len(got["score"]) == len(ent):
        for label_seq, value in zip(ent.values(), got["score"]):
            u = unp.get((chain, label_seq))
            if u is not None:
                by_unp.setdefault(u, value)
    else:
        at = to_uniprot(text, chain, rec["accession"])
        for resid, value in zip(got["resid"], got["score"]):
            name = str(resid).strip()
            if held.get(name, 0) != 1:
                continue
            u = at.get(name)
            if u is not None:
                by_unp.setdefault(u, value)
    col = np.array([by_unp.get(p, np.nan) for p in rec["positions"]], float)
    return col, None


def entry_of(d):
    """The entry a scored chain belongs to, whichever file named it.

    One tool was handed the entry's own mmCIF and records its path; the other
    was handed a chain written out of it and records the entry's identifier.
    Both are keyed on the entry here so that one reader serves both.
    """
    if "pdb" in d:
        return d["pdb"]
    return os.path.basename(d["cif"]).split("_")[0]


def load_scores(path):
    out, bad = {}, []
    with open(path) as fh:
        for line in fh:
            d = json.loads(line)
            if "error" in d:
                bad.append((entry_of(d), d["chain"], d["error"]))
                continue
            out[(entry_of(d), d["chain"])] = d
    return out, bad


def build(records, scores, feature):
    """One AntigenFeatures per side per antigen, on residues both sides value."""
    kept, dropped = [], []
    for rec in records:
        cb, eb = column(rec, "bound", scores, feature)
        cf, ef = column(rec, "free", scores, feature)
        if cb is None or cf is None:
            dropped.append((rec["accession"], eb or ef))
            continue
        ok = np.isfinite(cb) & np.isfinite(cf)
        if not ok.any():
            dropped.append((rec["accession"], "no residue scored both ways"))
            continue
        lab = np.asarray(rec["label"], bool)[ok]
        sides = {}
        for side, col in (("bound", cb), ("free", cf)):
            rsa = np.asarray(rec["rsa_%s" % side], float)[ok]
            sides[side] = AntigenFeatures(
                antigen=rec["accession"], pdb_id=rec["%s_pdb" % side],
                chain=rec["%s_chain" % side],
                values={feature: col[ok], "rsa": rsa},
                epitope=lab, surface=rsa >= GATE,
                source="complex" if side == "bound" else "free")
        enough = True
        for side, d in sides.items():
            sel = d.mask(stratified=True)
            y = np.asarray(d.epitope, bool)[sel]
            if int(y.sum()) < MIN_POSITIVE or int((~y).sum()) < MIN_NEGATIVE:
                enough = False
        if not enough:
            dropped.append((rec["accession"], "too few residues after mapping"))
            continue
        kept.append((rec, sides["bound"], sides["free"],
                     int(ok.sum()), int(len(ok) - ok.sum())))
    return kept, dropped


def measure(kept, feature, fh=None):
    rows = []
    for rec, bd, fr, n_mapped, n_lost in kept:
        a = featscore.score_feature(bd, feature, stratified=True)
        b = featscore.score_feature(fr, feature, stratified=True)
        if not (np.isfinite(a.auc) and np.isfinite(b.auc)):
            continue
        rows.append((rec["accession"], a, b, n_mapped, n_lost))
        if fh is not None:
            fh.write("\t".join(str(x) for x in (
                feature, rec["accession"], rec["bound_pdb"], rec["bound_chain"],
                rec["free_pdb"], rec["free_chain"], n_mapped, n_lost,
                a.n_positive, a.n_negative, b.n_positive, b.n_negative,
                round(a.auc, 4), round(b.auc, 4),
                round(b.auc - a.auc, 4))) + "\n")
    return rows


def report(feature, rows, family):
    diffs = [b.auc - a.auc for _, a, b, _, _ in rows]
    bound = [a.auc for _, a, _, _, _ in rows]
    free = [b.auc for _, _, b, _, _ in rows]
    clusters = [acc for acc, _, _, _, _ in rows]
    est = featscore.cluster_mean(diffs, clusters)
    pos, neg, tie, p = sign_test(diffs)
    out = {
        "feature": feature, "n_antigens": len(rows),
        "auc_bound": float(np.mean(bound)), "auc_bound_sd": float(np.std(bound)),
        "auc_free": float(np.mean(free)), "auc_free_sd": float(np.std(free)),
        "difference_free_minus_bound": est["mean"], "se": est["se"],
        "lo": est.get("lo"), "hi": est.get("hi"),
        "sign_positive": pos, "sign_negative": neg, "sign_tied": tie,
        "p": p, "p_holm": min(1.0, p * family), "family": family,
    }
    return out


def main():
    feature = sys.argv[1]
    score_file = sys.argv[2]
    family = int(sys.argv[3])
    records = [json.loads(l) for l in open(os.path.join(CACHE, "measure_set.jsonl"))]
    scores, bad = load_scores(score_file)
    print("records %d   chains scored %d   chains failed %d"
          % (len(records), len(scores), len(bad)))
    for c, ch, e in bad[:10]:
        print("   failed", c, ch, e)

    kept, dropped = build(records, scores, feature)
    print("antigens entering the measurement: %d of %d" % (len(kept), len(records)))
    for acc, why in dropped[:20]:
        print("   dropped", acc, why)
    lost = sum(n_lost for *_, n_lost in kept)
    mapped = sum(n_mapped for *_, n_mapped, _ in kept)
    print("residues mapped %d, residues of the committed set the tool did not "
          "value on both sides %d" % (mapped, lost))

    per = os.path.join(CACHE, "measure_%s_per_antigen.tsv" % feature)
    with open(per, "w") as fh:
        fh.write("\t".join((
            "feature", "accession", "bound_pdb", "bound_chain", "free_pdb",
            "free_chain", "n_mapped", "n_lost", "pos_bound", "neg_bound",
            "pos_free", "neg_free", "auc_bound", "auc_free",
            "free_minus_bound")) + "\n")
        rows = measure(kept, feature, fh)
    out = report(feature, rows, family)
    print(json.dumps(out, indent=2))
    with open(os.path.join(CACHE, "measure_%s.json" % feature), "w") as fh:
        json.dump(out, fh, indent=2)
    print("per-antigen rows written to", per)


if __name__ == "__main__":
    main()
