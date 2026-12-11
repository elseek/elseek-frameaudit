# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Candidates for the display case of the three-frame comparison.

A reader shown one antigen in three coordinate frames should be shown one
where the three frames are comparable for reasons the text can state: the
antibody-free reference is close to the bound form, the predicted model is
confident, the chain is small enough to draw, and the labelled epitope is
one patch rather than a scatter. This script measures those four properties
for every antigen the three-frame table scores and ranks them on all four.

What is measured, and under whose definition:

  displacement   the interface RMSD between the bound and the
                 antibody-free frame, by the benchmark's own definition,
                 which is quoted in `../db5/irmsd_confound.txt` and
                 checked here before anything is computed: the C-alpha
                 atoms of the residues with any atom within 10 A of any
                 atom of the binding partner, after the optimal rigid
                 superposition of those atoms.

  confidence     the mean pLDDT the database reports for the model, read
                 from the committed `predicted_plddt.tsv` rather than
                 recomputed.

  size           the residues the bound antigen chain models, and the
                 positions all three frames score, both counted.

  concentration  the radius of gyration of the labelled positions over
                 the radius of gyration of every scored position, in the
                 bound frame, and the number of runs of consecutive
                 labelled positions. Both are ratios or counts and need
                 no distance cut, which is why they are the two reported.

Two things this measurement is not. The benchmark's displacement classes
are a property of a two-body complex and carry a second condition on the
fraction of non-native contacts, so no class is assigned to any candidate
here; the figure is the antigen component's own displacement and is
reported as that. And the ordering is a presentation choice, stated in the
output, not a measurement: no numeric cut is applied to any of the four
properties, because the design fixes none for this purpose, and the whole
ranked table is written beside the report so that any cut a reader wants
can be applied to it afterwards.

The partner, for the 10 A rule, is every chain the committed pairing's own
convention detaches: the bound entry holds the antigen chain, the antigen's
own copies within the declared assembly, and the partner, and the first two
are what the pairing keeps. The per-antigen increments printed beside each
candidate are that antigen's out-of-fold gain in each frame, read from the
committed `predicted_frame.tsv`. One antigen's gain is a line of a mean,
not an estimate of its own.
"""
import argparse
import csv
import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from episieve import benchset, featurise, structure              # noqa: E402

HERE = Path(__file__).resolve().parent
WORK = Path(os.environ.get("EPISIEVE_WORK") or ROOT / "work")
FRAMES = WORK / "feat" / "three_frames.jsonl"
CIF = WORK / "feat" / "tfcif"
GAINS = HERE / "predicted_frame.tsv"
PLDDT = HERE / "predicted_plddt.tsv"
INVENTORY = HERE / "afdb_inventory.tsv"
OUT = HERE / "case_candidates.txt"
TABLE = HERE / "case_candidates.tsv"

FEATURE = "bfactor_z"
#: The radius of the benchmark's own interface rule, in angstrom, and the
#: file whose quotation of the sentence that sets it is checked below.
RADIUS = 10.0
DEFINITION = HERE.parent / "db5" / "irmsd_confound.txt"
DESIGN = ROOT / "docs" / "rescore_design.md"
FLOOR = ROOT / "episieve" / "predicted.py"
#: The published sentences the bands below are taken from, each with the
#: file of this repository that already carries it. Both are checked
#: before anything is measured, so that a band cannot outlive the sentence
#: that sets it.
QUOTED = (
    (DEFINITION, (
        "The I-RMSD was calculated by superposing the",
        "atoms for residues that had any atom within 10 A of any atom of"
        " the",
        "Complexes with I-RMSD > 2.2 A were considered",
        "rigid-body if their f_non-nat were < 0.40.")),
    (DESIGN, (
        "Residues with pLDDT\n>= 90 have very high model confidence,"
        " while residues with 90 > pLDDT >= 70\nare classified as"
        " confident.",
        "`MIN_GLOBAL_PLDDT` in")),
    (FLOOR, (
        "MIN_GLOBAL_PLDDT = 70.0",)),
)
COLUMNS = ("accession", "pdb", "chain", "ref_pdb", "ref_chain", "ref_state",
           "entry_id", "model_version", "chain_residues", "scored",
           "labelled", "interface_10a", "ca_pairs", "i_rmsd", "mean_plddt",
           "rg_ratio", "segments", "gain_bound", "gain_free",
           "gain_predicted", "rank_displacement", "rank_confidence",
           "rank_size", "rank_concentration", "rank_sum")
SHOW = 10


def quotations(quoted=QUOTED):
    """The published sentences, as the files carry them now."""
    held = {}
    for path, lines in quoted:
        text = path.read_text(encoding="utf-8")
        if any(line not in text for line in lines):
            raise SystemExit("this record quotes a line its file no longer "
                             "carries")
        held[path] = text
    return held


def gains(path=GAINS):
    """Each antigen's gain in the three frames, from the committed table."""
    bound, free, predicted = {}, {}, {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["feature"] != FEATURE:
                continue
            acc = row["antigen"]
            if row["comparison"] == "all three frames side by side":
                bound[acc] = float(row["gain_first"])
                free[acc] = float(row["gain_second"])
            elif row["comparison"] == "predicted against bound":
                predicted[acc] = float(row["gain_first"])
    return bound, free, predicted


def confidence(path=PLDDT):
    """The mean pLDDT of each model kept, from the committed table."""
    out = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            out[row["accession"]] = float(row["mean_plddt"])
    return out


def below_the_floor(path=INVENTORY, floor=70.0):
    """Models the inventory obtained whose mean falls below the band edge.

    Counted rather than written down, so that the sentence about them
    cannot outlive the inventory it describes.
    """
    out = 0
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["status"] == "obtained" and row["mean_plddt"]:
                out += float(row["mean_plddt"]) < floor
    return out


def paired(path=FRAMES):
    """The three-frame pairing of every antigen it holds."""
    out = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            rec = json.loads(line)
            if not rec.get("error"):
                out[rec["accession"]] = rec
    return out


def frame_of(pdb, chain, accession, keep):
    """One deposited frame: C-alpha and heavy atoms by UniProt position.

    The model holds every chain of the entry, so that the partner is in it
    for the interface rule; the positions returned are the subject chain's
    alone, keyed through the entity index and the deposited residue map,
    which is how every other reading of this pairing is keyed.
    """
    text = structure.fetch_cif(pdb, cache_dir=CIF)
    index = benchset.entity_positions(text)
    mapped = structure.sifts_entity_map(text).get(accession, {})
    if not mapped:
        raise RuntimeError(f"{pdb} maps no residue of {accession}")
    model = featurise._model_of(text, pdb, keep=tuple(index))
    if chain not in model:
        raise RuntimeError(f"{pdb} has no chain {chain} in its model")
    own = {chain, *keep}
    at = {}
    for res in model[chain]:
        ent = index.get(chain, {}).get((res.id[1], res.id[2]))
        if ent is None or "CA" not in res:
            continue
        u = mapped.get((chain, ent))
        if u is None:
            continue
        at.setdefault(int(u), {
            "ca": np.asarray(res["CA"].coord, dtype=float),
            "atoms": np.asarray([a.coord for a in res], dtype=float)})
    partner = [a.coord for c in model if c.id not in own
               for r in c for a in r]
    return at, np.asarray(partner, dtype=float), len(at)


def interface(at, partner, radius=RADIUS):
    """The positions the benchmark's rule calls interface positions."""
    if not len(partner):
        return set()
    out = set()
    for u, held in at.items():
        gap = np.linalg.norm(
            held["atoms"][:, None, :] - partner[None, :, :], axis=2)
        if float(gap.min()) <= radius:
            out.add(u)
    return out


def superposed_rmsd(first, second):
    """RMSD after the optimal rigid superposition of the second on the first.

    The rotation is the one the singular value decomposition of the cross
    covariance gives, with the reflection removed, which is the standard
    solution and not a fit of this work's own.
    """
    a = first - first.mean(0)
    b = second - second.mean(0)
    u, _, vt = np.linalg.svd(b.T @ a)
    turn = u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt
    return float(np.sqrt((((b @ turn) - a) ** 2).sum(1).mean()))


def gyration(points):
    """The radius of gyration of a set of points."""
    return float(np.sqrt(((points - points.mean(0)) ** 2).sum(1).mean()))


def runs(positions):
    """How many stretches of consecutive positions a set falls into."""
    ordered = sorted(positions)
    if not ordered:
        return 0
    return 1 + sum(1 for one, two in zip(ordered, ordered[1:])
                   if two - one > 1)


def measure(rec):
    """The four properties of one antigen, or the reason there are none."""
    acc = rec["accession"]
    try:
        bound, partner, n_bound = frame_of(
            rec["pdb"], rec["chain"], acc, rec["siblings"]["bound"])
        free, _, _ = frame_of(
            rec["ref_pdb"], rec["ref_chain"], acc, rec["siblings"]["free"])
    except Exception as exc:                                    # noqa: BLE001
        return {"accession": acc, "error": f"{type(exc).__name__}: {exc}"}
    face = interface(bound, partner)
    if not face:
        return {"accession": acc,
                "error": "no chain of the entry is a binding partner"}
    pairs = sorted(face & set(bound) & set(free))
    if not pairs:
        return {"accession": acc,
                "error": "the free frame models no interface position"}
    one = np.asarray([bound[u]["ca"] for u in pairs])
    two = np.asarray([free[u]["ca"] for u in pairs])
    scored = [p for p in rec["positions"] if p in bound]
    labelled = [p for p, flag in zip(rec["positions"], rec["completed"])
                if flag and p in bound]
    whole = gyration(np.asarray([bound[u]["ca"] for u in scored]))
    patch = (gyration(np.asarray([bound[u]["ca"] for u in labelled]))
             if labelled else None)
    return {"accession": acc, "pdb": rec["pdb"], "chain": rec["chain"],
            "ref_pdb": rec["ref_pdb"], "ref_chain": rec["ref_chain"],
            "ref_state": rec.get("ref_state"),
            "entry_id": rec.get("entry_id"),
            "model_version": rec.get("model_version"),
            "chain_residues": n_bound, "scored": len(scored),
            "labelled": len(labelled), "interface_10a": len(face),
            "ca_pairs": len(pairs),
            "i_rmsd": round(superposed_rmsd(one, two), 3),
            "rg_ratio": None if patch is None or whole == 0
            else round(patch / whole, 3),
            "segments": runs(labelled)}


def ranked(rows):
    """The rows with the four ranks and their sum, ordered by that sum.

    Each rank is 1 for the best of that property, ties taking the same
    rank: displacement and size ascending, confidence descending,
    concentration ascending. The sum weights the four equally, which is a
    choice of presentation and is stated in the report as one.
    """
    order = (("rank_displacement", "i_rmsd", 1),
             ("rank_confidence", "mean_plddt", -1),
             ("rank_size", "chain_residues", 1),
             ("rank_concentration", "rg_ratio", 1))
    for name, key, way in order:
        values = sorted({way * row[key] for row in rows})
        place = {v: i + 1 for i, v in enumerate(values)}
        for row in rows:
            row[name] = place[way * row[key]]
    for row in rows:
        row["rank_sum"] = sum(row[name] for name, _, _ in order)
    return sorted(rows, key=lambda r: (r["rank_sum"], r["accession"]))


def bands(rows):
    """The candidates counted into the published bands of two properties."""
    disp = [("below 1.5 A", sum(1 for r in rows if r["i_rmsd"] < 1.5)),
            ("1.5 to 2.2 A", sum(1 for r in rows
                                 if 1.5 <= r["i_rmsd"] <= 2.2)),
            ("above 2.2 A", sum(1 for r in rows if r["i_rmsd"] > 2.2))]
    conf = [("very high, pLDDT >= 90",
             sum(1 for r in rows if r["mean_plddt"] >= 90)),
            ("confident, 90 > pLDDT >= 70",
             sum(1 for r in rows if 70 <= r["mean_plddt"] < 90)),
            ("below the confident band",
             sum(1 for r in rows if r["mean_plddt"] < 70))]
    return disp, conf


def report(rows, left, out, show=SHOW):
    """The record, printed in the order the ranking puts the rows in."""
    def add(line=""):
        out.append(line)

    add("Candidates for the display case of the three-frame comparison")
    add("=" * 74)
    add()
    add("  Every antigen the three-frame table scores is measured on four")
    add("  properties and ranked on all four. No cut is applied to any of")
    add("  them. The ten below are the ten the ranking puts first; the")
    add("  whole ranked set is beside this record at `case_candidates.tsv`")
    add("  so that a reader who wants a cut can apply it there.")
    add()
    add("What each property is")
    add("-" * 74)
    add()
    add("  displacement   the interface RMSD between the bound and the")
    add("                 antibody-free frame of the antigen component, by")
    add("                 the benchmark's own definition: the C-alpha atoms")
    add("                 of the residues with any atom within 10 A of any")
    add("                 atom of the binding partner, after the optimal")
    add("                 rigid superposition of those atoms. The sentence")
    add("                 that sets it is quoted from Vreven et al. 2015 in")
    add("                 `../db5/irmsd_confound.txt` and is checked before")
    add("                 this runs.")
    add("  confidence     the mean pLDDT the database reports, read from")
    add("                 the committed `predicted_plddt.tsv`.")
    add("  size           the residues the bound antigen chain models, and")
    add("                 the positions all three frames score.")
    add("  concentration  the radius of gyration of the labelled positions")
    add("                 over that of every scored position, in the bound")
    add("                 frame, with the number of runs of consecutive")
    add("                 labelled positions beside it.")
    add()
    add("  The labels are the completed set, which is the set the main arm")
    add("  of this work runs on. The partner, for the 10 A rule, is every")
    add("  chain the committed pairing detaches, which is the entry's")
    add("  chains other than the antigen and its own copies.")
    add()
    add("How the ten were ordered")
    add("-" * 74)
    add()
    add("  Each of the four properties is ranked over the candidates, 1 for")
    add("  the best: displacement and modelled residues ascending, mean")
    add("  pLDDT descending, the radius ratio ascending. The four ranks are")
    add("  summed with equal weight and the sum orders the table. That")
    add("  weighting is a presentation choice and is not a measurement of")
    add("  anything; the four columns it is built from are printed beside")
    add("  it so that another ordering can be read off the same rows.")
    add()
    add(f"  candidates measured                      {len(rows):5d}")
    add(f"  candidates with no measurement           {len(left):5d}")
    add()
    add("The ten, as the ranking puts them")
    add("-" * 74)
    add()
    add("   accession   bound      free       state          AFDB entry"
        "            chain  scored  labelled  within 10 A")
    for row in rows[:show]:
        add(f"   {row['accession']:10s}  "
            f"{row['pdb']} {row['chain']:<4s}  "
            f"{row['ref_pdb']} {row['ref_chain']:<4s}  "
            f"{str(row['ref_state']):13s}  "
            f"{str(row['entry_id']):21s}"
            f"{row['chain_residues']:5d}  "
            f"{row['scored']:6d}  {row['labelled']:8d}  "
            f"{row['interface_10a']:11d}")
    add()
    add("   accession   I-RMSD  pairs  mean pLDDT  radius ratio  segments"
        "   increment: bound     free  predicted   rank sum")
    for row in rows[:show]:
        add(f"   {row['accession']:10s}  "
            f"{row['i_rmsd']:6.3f}  {row['ca_pairs']:5d}  "
            f"{row['mean_plddt']:10.2f}  {row['rg_ratio']:12.3f}  "
            f"{row['segments']:8d}  "
            f"{row['gain_bound']:+18.4f}  {row['gain_free']:+7.4f}  "
            f"{row['gain_predicted']:+9.4f}  {row['rank_sum']:9d}")
    add()
    add("  The increment is that antigen's own out-of-fold gain over")
    add("  accessibility in each frame, read from `predicted_frame.tsv`.")
    add("  It is one line of a mean over 303 antigens and is not an")
    add("  estimate of its own; the means it belongs to are in")
    add("  `predicted_frame.txt`.")
    add()
    add("Where the candidates fall in the published bands")
    add("-" * 74)
    add()
    disp, conf = bands(rows)
    add("  The benchmark's two displacement thresholds, applied to the")
    add("  antigen component's own displacement. The benchmark's classes")
    add("  are not these bands: a class is a property of the two-body")
    add("  complex and carries a second condition on the fraction of")
    add("  non-native contacts, so no class is assigned here.")
    add()
    for name, count in disp:
        add(f"     {name:16s}  {count:5d}")
    add()
    add("  The database's own confidence bands, quoted in the design of")
    add("  this reading at `../../docs/rescore_design.md`: a mean of 90 or")
    add("  more is the very high band, 90 down to 70 the confident band.")
    add("  The boundaries are inclusive at 90 and at 70, as that sentence")
    add("  writes them.")
    add()
    for name, count in conf:
        add(f"     {name:28s}  {count:5d}")
    add()
    add("  The last of those three is empty by construction and not by")
    add("  measurement: the arm admits no model whose mean falls below")
    add("  the confident band, which is `MIN_GLOBAL_PLDDT` in")
    add("  `../../episieve/predicted.py`, set at that band edge before")
    add("  any of these figures existed. The models the inventory")
    add("  obtained below it are in `afdb_inventory.tsv` and are not")
    add(f"  candidates; there are {below_the_floor()} of them.")
    add()
    add("  Both tables describe the set. Neither selects a candidate.")
    add()
    add("What had no measurement, and why")
    add("-" * 74)
    add()
    if not left:
        add("  Every scored antigen was measured.")
    else:
        for row in sorted(left, key=lambda r: r["accession"]):
            add(f"     {row['accession']:10s}  {row['error'][:54]}")
    add()
    add("What this record is not")
    add("-" * 74)
    add()
    add("  - It chooses nothing. It measures four properties and orders")
    add("    the rows by a stated weighting of their ranks. Which case a")
    add("    reader is shown is a decision this record informs and does")
    add("    not make.")
    add()
    add("  - The displacement here is one component's. The benchmark's")
    add("    own quantity superposes both unbound components onto the")
    add("    bound complex, and its classes carry a second condition this")
    add("    repository's tables do not hold, so no case here is called")
    add("    rigid-body, medium or difficult.")
    add()
    add("  - The concentration measures are ratios and counts, not cuts.")
    add("    A distance cut would have made a threshold this work has not")
    add("    published, so none is used and neither measure needs one.")
    add()
    add("  - No figure here revises anything. The pairing, the labels and")
    add("    the increments are the committed ones, read and not")
    add("    recomputed, and the coordinates are the cache the three-frame")
    add("    reading already ran on.")
    return out


def write_table(rows, path=TABLE):
    """The whole ranked set, one row per candidate."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for row in rows:
            writer.writerow(["" if row.get(c) is None else row.get(c)
                             for c in COLUMNS])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--show", type=int, default=SHOW)
    args = ap.parse_args(argv)
    quotations()
    if not FRAMES.exists():
        raise SystemExit(f"no three-frame reading at {FRAMES}; run "
                         "analysis/feat/three_frames.py first")
    bound, free, predicted = gains()
    plddt = confidence()
    pairs = paired()
    scored = sorted(set(bound) & set(free) & set(predicted) & set(plddt))
    rows, left = [], []
    for acc in scored:
        rec = pairs.get(acc)
        if rec is None:
            left.append({"accession": acc,
                         "error": "no three-frame record"})
            continue
        got = measure(rec)
        if got.get("error"):
            left.append(got)
            continue
        got["mean_plddt"] = plddt[acc]
        got["gain_bound"] = bound[acc]
        got["gain_free"] = free[acc]
        got["gain_predicted"] = predicted[acc]
        if got["rg_ratio"] is None:
            left.append({"accession": acc,
                         "error": "no labelled position in the bound frame"})
            continue
        rows.append(got)
    rows = ranked(rows)
    write_table(rows)
    lines = report(rows, left, [], show=args.show)
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nwritten to {OUT}")
    print(f"written to {TABLE}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
