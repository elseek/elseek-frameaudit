# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""One antigen's three coordinate frames, written out in one orientation.

The three-frame comparison is read off three structures of the same antigen:
the chain of the antibody complex, the chain of an antibody-free entry, and
the model the AlphaFold database serves for the accession. A reader shown
all three has to be shown them in one frame of reference, so this writes the
antibody-free entry and the model superposed on the complex, by the rotation
that minimises the C-alpha deviation over the positions all three frames
hold. Nothing else about any of the three is altered.

What the files carry, so that nothing has to be guessed from them:

  - the subject chain only, with the antigen's own copies and every other
    chain of the entry left out, because the comparison is of one chain in
    three frames;

  - residues renumbered to the antigen's own UniProt positions, through
    the same deposited residue map every other reading of this pairing is
    keyed through, so that one residue number means one residue in all
    three files and in the table beside them;

  - every residue that map places, not only the positions all three share,
    so that a frame's own coverage stays visible. The superposition is on
    the shared positions and is stated with its deviation;

  - the chain renamed to one letter, because the format needs one, with
    the entry's own chain name recorded here;

  - the temperature-factor column as deposited, which for the predicted
    model is pLDDT and not a crystallographic displacement parameter. The
    two are not the same quantity and the column is not relabelled.

The labels and the per-position values are written beside the coordinates
rather than packed into an occupancy or temperature-factor column, so that
no column of a coordinate file means something other than what the format
says it means.

This writes coordinates for a display. It measures nothing and revises
nothing: every value in the table beside it is read from the committed
three-frame reading.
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
AFDB = WORK / "feat" / "afdb"
OUT = HERE / "display_case"

#: The single letter the written chain carries, because the format allows
#: one character and the pairing's chain names do not all fit in one.
LETTER = "A"
VALUES = ("rsa", "bfactor_z")
COLUMNS = ("position", "residue", "completed", "curated",
           "bound_rsa", "free_rsa", "predicted_rsa",
           "bound_bfactor_z", "free_bfactor_z", "predicted_bfactor_z",
           "in_all_three")


def paired(accession, path=FRAMES):
    """The committed three-frame record of one antigen."""
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            rec = json.loads(line)
            if rec.get("accession") == accession:
                if rec.get("error"):
                    raise SystemExit(f"{accession}: {rec['error']}")
                return rec
    raise SystemExit(f"no three-frame record for {accession}")


def deposited(pdb, chain, accession):
    """One deposited frame: the subject chain, keyed by UniProt position."""
    text = structure.fetch_cif(pdb, cache_dir=CIF)
    index = benchset.entity_positions(text).get(chain, {})
    mapped = structure.sifts_entity_map(text).get(accession, {})
    if not index or not mapped:
        raise SystemExit(f"{pdb} maps no residue of {accession}")
    model = featurise._model_of(text, pdb, keep=(chain,))
    at = {}
    for res in model[chain]:
        ent = index.get((res.id[1], res.id[2]))
        if ent is None:
            continue
        position = mapped.get((chain, ent))
        if position is not None:
            at.setdefault(int(position), res)
    return model[chain], at


def predicted(accession, cache=AFDB):
    """The predicted frame, keyed by UniProt position.

    The offset is the start the database reports for the entry, which is
    the reading `three_frames.py` takes and checks against the sequence
    the database serves; it is read here from the same stored record.
    """
    held = json.loads(
        (Path(cache) / f"alphafold_{accession}.json").read_text())
    entry = held[0]
    name = str(entry.get("entryId") or entry.get("modelEntityId"))
    version = int(entry.get("latestVersion") or 1)
    chain = str(entry.get("chainId") or "A")
    start = int(entry.get("uniprotStart") or 1)
    path = Path(cache) / f"{name}_v{version}.cif"
    text = (path.read_text() if path.exists() else
            __import__("gzip").open(
                str(path) + ".gz", "rt", encoding="utf-8").read())
    model = featurise._model_of(text, name, keep=(chain,))
    at = {int(res.id[1]) + start - 1: res for res in model[chain]}
    return model[chain], at, entry


def turn_onto(reference, mobile, positions):
    """The rigid motion that puts the mobile frame on the reference.

    Returns the rotation, the translation and the deviation left after
    it, over the C-alpha atoms of `positions`. The rotation is the one
    the singular value decomposition of the cross covariance gives, with
    the reflection removed.
    """
    one = np.asarray([reference[p]["CA"].coord for p in positions], float)
    two = np.asarray([mobile[p]["CA"].coord for p in positions], float)
    a, b = one - one.mean(0), two - two.mean(0)
    u, _, vt = np.linalg.svd(b.T @ a)
    rot = u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt
    shift = one.mean(0) - two.mean(0) @ rot
    left = float(np.sqrt((((b @ rot) - a) ** 2).sum(1).mean()))
    return rot, shift, left


def flatten(chain):
    """One conformer per atom: the one the feature reading was taken on.

    An entry that models a residue in two alternate positions carries
    both in the file, and the two can be far apart where the alternates
    belong to different parts of the model. A reading of this pairing
    sees the selected conformer, so that is the one written; keeping both
    would put a second copy of those residues in the drawing and, since a
    rigid motion reaches only the selected one, would put it in the wrong
    place. The count of residues this touches is reported.
    """
    touched = 0
    for res in list(chain):
        if res.is_disordered() == 2:
            chosen = res.disordered_get()
            chain.detach_child(res.id)
            chain.add(chosen)
            res, touched = chosen, touched + 1
        for atom in list(res):
            if not atom.is_disordered():
                continue
            chosen = atom.disordered_get()
            res.detach_child(atom.get_id())
            chosen.set_altloc(" ")
            # The chosen conformer still carries the flag that says it is
            # one of several, and the writer follows that flag back to a
            # list that is no longer there.
            chosen.disordered_flag = 0
            res.add(chosen)
            touched += 1
    return chain, touched


def place(chain, at, rot=None, shift=None, letter=LETTER):
    """The chain with only its mapped residues, renumbered and moved."""
    for res in [r for r in chain if r not in at.values()]:
        chain.detach_child(res.id)
    if rot is not None:
        for res in chain:
            for atom in res:
                atom.set_coord(np.asarray(atom.coord, float) @ rot + shift)
    number = {id(res): p for p, res in at.items()}
    for res in chain:
        res.id = (" ", -abs(number[id(res)]), " ")
    for res in chain:
        res.id = (" ", abs(res.id[1]), " ")
    chain.id = letter
    return chain


def write_chain(chain, path):
    """One chain, as a coordinate file a drawing program reads."""
    from Bio.PDB.PDBIO import PDBIO
    from Bio.PDB.Structure import Structure
    from Bio.PDB.Model import Model

    built = Structure(path.stem)
    model = Model(0)
    built.add(model)
    model.add(chain)
    io = PDBIO()
    io.set_structure(built)
    io.save(str(path))
    return sum(1 for _ in chain)


def table(rec, path):
    """The labels and the committed per-position values, one row each."""
    rows = []
    for i, position in enumerate(rec["positions"]):
        row = {"position": position,
               "residue": rec.get("residues", "")[i:i + 1] or "",
               "completed": int(bool(rec["completed"][i])),
               "curated": int(bool(rec["curated"][i]))}
        held = True
        for frame in ("bound", "free", "predicted"):
            for name in VALUES:
                value = rec[frame].get(name, [None] * len(
                    rec["positions"]))[i]
                row[f"{frame}_{name}"] = "" if value is None else round(
                    float(value), 6)
                held = held and value is not None
        row["in_all_three"] = int(held)
        rows.append(row)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return rows


def outside(at, shared):
    """The residues a frame places that the shared set does not hold."""
    rest = sorted(set(at) - set(shared))
    if not rest:
        return "nothing: every residue it places is in the shared set"
    runs, start = [], rest[0]
    for one, two in zip(rest, rest[1:] + [None]):
        if two is None or two - one > 1:
            runs.append(f"{start}" if start == one else f"{start} to {one}")
            start = two
    return f"{len(rest)} residues, at " + ", ".join(runs)


def report(rec, entry, written, left, shared, rows, extra, flat, out):
    """The record of what was written, beside the files themselves."""
    def add(line=""):
        out.append(line)

    accession = rec["accession"]
    add(f"The three coordinate frames of {accession}, in one orientation")
    add("=" * 74)
    add()
    add("  Three files, one per frame, each holding the subject chain alone")
    add("  with its residues renumbered to the antigen's own UniProt")
    add("  positions. The antibody-free entry and the predicted model are")
    add("  superposed on the complex; the complex itself is written as")
    add("  deposited, moved by nothing.")
    add()
    add("What each file is")
    add("-" * 74)
    add()
    for name, what in written:
        add(f"   {name:34s}  {what}")
    add()
    add("   the table beside them                display_case_values.tsv")
    add()
    add("The frames")
    add("-" * 74)
    add()
    add(f"   accession                       {accession}")
    add(f"   bound, the complex              {rec['pdb']} chain "
        f"{rec['chain']}, {rec.get('method')}")
    add(f"   free, the reference             {rec['ref_pdb']} chain "
        f"{rec['ref_chain']}, {rec.get('ref_method')}, state "
        f"{rec.get('ref_state')}")
    add(f"   predicted, the model            {rec['entry_id']} version "
        f"{rec['model_version']}, mean pLDDT {rec['mean_plddt']}")
    add(f"   served at                       {entry.get('cifUrl')}")
    add(f"   the model's own chain and start chain "
        f"{entry.get('chainId')}, UniProt {entry.get('uniprotStart')} to "
        f"{entry.get('uniprotEnd')}")
    add()
    add("  Every chain above is written under the name "
        f"`{LETTER}`, because the")
    add("  format carries one character. The entry's own chain name is in")
    add("  the line for that frame.")
    add()
    add("The superposition")
    add("-" * 74)
    add()
    add(f"   positions all three frames hold            {len(shared):6d}")
    for name, value in left:
        add(f"   C-alpha deviation left, {name:17s}  {value:6.3f} A")
    add()
    add("  The deviation is over the positions all three frames hold, which")
    add("  is the set the committed three-frame reading runs on. It is the")
    add("  deviation of a whole-chain superposition and is not the interface")
    add("  displacement of the benchmark's definition, which is measured on")
    add("  the interface residues alone and is in `case_candidates.tsv`.")
    add()
    add("  What each file holds outside that set, which is what a drawing")
    add("  of the three together has to leave out or account for:")
    add()
    for name, outside in extra:
        add(f"   {name:34s}  {outside}")
    add()
    add("  Where an entry models an atom in two alternate positions, the")
    add("  conformer the feature reading was taken on is the one written,")
    add("  so each file holds one atom per name. How many of each frame's")
    add("  atoms or residues that reached:")
    add()
    for name, count in flat:
        add(f"   {name:34s}  {count:5d}")
    add()
    add("What is in the table")
    add("-" * 74)
    add()
    labelled = sum(r["completed"] for r in rows)
    curated = sum(r["curated"] for r in rows)
    add(f"   positions written                          {len(rows):6d}")
    add(f"   labelled, the completed set                {labelled:6d}")
    add(f"   labelled, the curated set                  {curated:6d}")
    add(f"   held by all three frames                   "
        f"{sum(r['in_all_three'] for r in rows):6d}")
    add()
    add("  The completed set is the label the main arm of this work runs on")
    add("  and is the union over every entry of this antigen; the curated")
    add("  set is the footprint of the representative entry alone. Both are")
    add("  read from the committed three-frame reading, as are the")
    add("  accessibility and displacement columns beside them.")
    add()
    add("What this is not")
    add("-" * 74)
    add()
    add("  - No measurement. Every value in the table is the committed")
    add("    one, and the coordinates are the cached entries moved by a")
    add("    rigid motion, which changes no distance within a frame.")
    add()
    add("  - The predicted file's temperature-factor column is pLDDT, the")
    add("    model's confidence in its own prediction. It is not a")
    add("    crystallographic displacement parameter and the two are not")
    add("    comparable; anything drawn from that column has to say which")
    add("    of the two it is.")
    add()
    add("  - The reuse terms of the predicted model are the serving")
    add("    database's. They are not restated here, because no record in")
    add("    this repository carries them.")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--accession", default="P61823")
    ap.add_argument("--out", type=Path, default=OUT)
    args = ap.parse_args(argv)
    if not FRAMES.exists():
        raise SystemExit(f"no three-frame reading at {FRAMES}; run "
                         "analysis/feat/three_frames.py first")
    rec = paired(args.accession)
    args.out.mkdir(parents=True, exist_ok=True)

    bound, at_bound = deposited(rec["pdb"], rec["chain"], args.accession)
    free, at_free = deposited(rec["ref_pdb"], rec["ref_chain"],
                              args.accession)
    model, at_model, entry = predicted(args.accession)
    shared = [p for p in rec["positions"]
              if p in at_bound and p in at_free and p in at_model
              and all("CA" in at[p] for at in (at_bound, at_free, at_model))]
    if not shared:
        raise SystemExit("no position with a C-alpha in all three frames")

    free_rot, free_shift, free_left = turn_onto(at_bound, at_free, shared)
    model_rot, model_shift, model_left = turn_onto(
        at_bound, at_model, shared)
    stem = args.accession.lower()
    flat = {}
    for name, chain in (("bound", bound), ("free", free),
                        ("predicted", model)):
        _, flat[name] = flatten(chain)
    files = [
        (f"{stem}_bound.pdb", place(bound, at_bound),
         f"{rec['pdb']} chain {rec['chain']}, as deposited"),
        (f"{stem}_free.pdb",
         place(free, at_free, free_rot, free_shift),
         f"{rec['ref_pdb']} chain {rec['ref_chain']}, superposed"),
        (f"{stem}_predicted.pdb",
         place(model, at_model, model_rot, model_shift),
         f"{rec['entry_id']}, superposed"),
    ]
    written = []
    for name, chain, what in files:
        count = write_chain(chain, args.out / name)
        written.append((name, f"{what}, {count} residues"))
    rows = table(rec, args.out / "display_case_values.tsv")
    lines = report(rec, entry, written,
                   [("the free frame", free_left),
                    ("the predicted frame", model_left)],
                   shared, rows,
                   [(name, outside(at, shared)) for name, at in
                    ((files[0][0], at_bound), (files[1][0], at_free),
                     (files[2][0], at_model))],
                   [(files[i][0], flat[key]) for i, key in
                    enumerate(("bound", "free", "predicted"))], [])
    (args.out / "display_case.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nwritten to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
