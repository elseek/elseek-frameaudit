# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Every feature of the committed pairing, read in three coordinate frames.

The bound and free frames were measured once and kept only as the two
columns a controlled comparison of the displacement parameter needs, because
the coordinates behind them are a cache that does not outlive a container.
The predicted frame needs all eleven features, and so, to stand beside it,
do the other two. So all three are read here from coordinates, with one
function for all of them, and the committed columns are used to check the
reading rather than to replace it.

What that check is: the bound and free readings of accessibility and of the
displacement parameter already exist for these antigens, on these positions,
in the committed per-residue file. Recomputing them here has to return the
same numbers. The agreement is reported per antigen and in summary, and an
antigen whose recomputation disagrees is listed rather than quietly kept.

The residue set is the positions all three frames model and value, which is
the rule the design fixes for a table that puts three frames side by side.
The surface mask is each frame's own exposure, as the committed pairing has
it. Nothing about the committed bound-against-free estimate is revised by
anything here: that estimate stands on its own residue set, which is the
intersection of two frames and not of three.

The frames:

  bound       the antigen chain of the complex, the antibody gone, the
              antigen's own copies within the declared assembly kept
  free        the antibody-free reference entry and chain, same convention
  predicted   the model the AlphaFold database serves for the antigen's own
              accession, which is one chain and therefore isolated

The predicted frame's B-factor column is pLDDT and not a crystallographic
temperature factor, so `bfactor_z` in that frame is the within-chain z score
of a model confidence estimate. The design says so before any figure of it
exists; this script carries the same statement into its output.
"""
import argparse
import gzip
import io
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from episieve import featurise, structure                       # noqa: E402

HERE = Path(__file__).resolve().parent
WORK = Path(os.environ.get("EPISIEVE_WORK") or ROOT / "work")
PAIRED = WORK / "feat" / "freestrat.jsonl"
AFDB = WORK / "feat" / "afdb"
CIF = WORK / "feat" / "tfcif"
OUT = WORK / "feat" / "three_frames.jsonl"

FRAMES = ("bound", "free", "predicted")
BASE = "rsa"
EXTRAS = ("cx", "hse_discotope2", "hse_up", "hse_down", "ellipsoid_pi",
          "bfactor_z", "emini", "parker", "flexibility",
          "chou_fasman_turn", "kolaskar_tongaonkar")
FEATURES = (BASE,) + EXTRAS
#: Kept beside the standardised form for the same reason the committed
#: pairing keeps it: only the standardised one compares between entries.
ALSO = ("bfactor",)
CHECK = ("rsa", "bfactor_z")


def own_copies(cif_text, chain):
    """The chains of the same entity in a declared assembly with it.

    The committed pairing's own function, copied in its own words rather
    than imported, because that script reads a path that is not here.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    auth = d.get("_atom_site.auth_asym_id") or []
    ent = d.get("_atom_site.label_entity_id") or []
    ent_of = {}
    for a, e in zip(auth, ent):
        ent_of.setdefault(a, e)
    want = ent_of.get(chain)
    if want is None:
        return []
    groups, _ = structure.assembly_chains(cif_text)
    return sorted({c for g in groups if chain in g for c in g
                   if c != chain and ent_of.get(c) == want})


def deposited(accession, pdb, chain, cache, keep=None):
    """One deposited frame, keyed by the antigen's own UniProt position.

    `keep` names the copies to put in the model. Left out, it is the set
    this script's own rule works out, which is what every reading written
    here uses. A sensitivity that wants the set another rule worked out
    passes it, so that the two readings differ in that argument and in
    nothing else.
    """
    text = structure.fetch_cif(pdb, cache_dir=cache)
    if keep is None:
        keep = own_copies(text, chain)
    feat = featurise.chain_features(text, chain, pdb_id=pdb, keep=keep)
    frame = structure.sifts_entity_map(text).get(accession, {})
    if not frame:
        raise RuntimeError(f"{pdb} maps no residue of {accession}")
    at = {}
    for i, p in enumerate(feat.positions):
        u = frame.get((chain, p))
        if u is not None:
            at.setdefault(int(u), i)
    return feat, at, keep


def model(accession, cache=AFDB):
    """The predicted frame, keyed by UniProt position.

    The model's own numbering is the accession's, offset by the start the
    database reports for the entry, so no alignment step enters here. The
    offset is checked against the sequence the database serves and the
    residues the coordinates carry; a mismatch raises rather than shifts a
    track by an unknown amount.
    """
    held = Path(cache) / f"alphafold_{accession}.json"
    meta = json.loads(held.read_text())
    entry = meta[0]
    name = str(entry.get("entryId") or entry.get("modelEntityId"))
    version = int(entry.get("latestVersion") or 1)
    path = Path(cache) / f"{name}_v{version}.cif.gz"
    if path.exists():
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            text = handle.read()
    else:
        text = (Path(cache) / f"{name}_v{version}.cif").read_text()
    chain = str(entry.get("chainId") or "A")
    start = int(entry.get("uniprotStart") or 1)
    feat = featurise.chain_features(text, chain, pdb_id=name)
    served = str(entry.get("uniprotSequence") or entry.get("sequence") or "")
    piece = served[start - 1:start - 1 + len(feat.residues)]
    if feat.residues != piece:
        raise RuntimeError(f"{name} does not carry the sequence it serves")
    at = {int(p) + start - 1: i for i, p in enumerate(feat.positions)}
    return feat, at, entry


def values_at(feat, at, positions, names):
    """One frame's feature columns at the positions asked for."""
    out = {}
    index = [at.get(p) for p in positions]
    for name in names:
        column = feat.values.get(name)
        if column is None:
            continue
        out[name] = [None if i is None or not np.isfinite(column[i])
                     else float(column[i]) for i in index]
    return out


def agreement(fresh, kept):
    """How far a recomputed column is from the committed one."""
    a = np.asarray([np.nan if v is None else v for v in fresh], dtype=float)
    b = np.asarray([np.nan if v is None else v for v in kept], dtype=float)
    both = np.isfinite(a) & np.isfinite(b)
    if not both.any():
        return {"n": 0, "max": None}
    d = np.abs(a[both] - b[both])
    return {"n": int(both.sum()), "max": round(float(d.max()), 6)}


def one(job):
    """All three frames for one antigen, on the positions all three hold."""
    rec, cache = job
    acc = rec["accession"]
    start = time.time()
    try:
        bound, at_bound, keep_bound = deposited(
            acc, rec["pdb"], rec["chain"], cache)
        free, at_free, keep_free = deposited(
            acc, rec["ref_pdb"], rec["ref_chain"], cache)
        pred, at_pred, entry = model(acc)
    except Exception as exc:                                    # noqa: BLE001
        return {"accession": acc,
                "error": f"{type(exc).__name__}: {exc}"[:160]}

    # Every position the committed pair holds is written, with an empty
    # cell where a frame has no value for it, so that a comparison of two
    # frames can be run on the positions those two share and a table of
    # three on the positions all three share. Keeping only the three-way
    # set here would make the design's pairwise rule unreachable from the
    # file, and the design fixes both.
    common = [int(p) for p in rec["positions"]]
    take = np.arange(len(common))
    inside = [p for p in common
              if p in at_bound and p in at_free and p in at_pred]
    if not inside:
        return {"accession": acc, "error": "no position in all three frames"}

    out = {"accession": acc, "pdb": rec["pdb"], "chain": rec["chain"],
           "ref_pdb": rec["ref_pdb"], "ref_chain": rec["ref_chain"],
           "method": rec.get("method"), "ref_method": rec.get("ref_method"),
           "ref_state": rec.get("ref_state"),
           "entry_id": str(entry.get("entryId")),
           "model_version": int(entry.get("latestVersion") or 1),
           "mean_plddt": round(
               float(entry.get("globalMetricValue") or 0.0), 2),
           "bands": {k: round(float(entry.get(k) or 0.0), 3) for k in
                     ("fractionPlddtVeryHigh", "fractionPlddtConfident",
                      "fractionPlddtLow", "fractionPlddtVeryLow")},
           "n_kept": len(common), "n_common": len(inside),
           "positions": common,
           "curated": [bool(v) for v in
                       np.asarray(rec["curated"], dtype=bool)[take]],
           "completed": [bool(v) for v in
                         np.asarray(rec["completed"], dtype=bool)[take]],
           "siblings": {"bound": keep_bound, "free": keep_free},
           "seconds": round(time.time() - start, 2)}

    names = FEATURES + ALSO
    for tag, feat, at in (("bound", bound, at_bound), ("free", free, at_free),
                          ("predicted", pred, at_pred)):
        got = values_at(feat, at, common, names)
        out[tag] = {k: [None if v is None else round(v, 4 if k != "bfactor"
                                                     else 2)
                        for v in column] for k, column in got.items()}

    out["check"] = {}
    for tag in ("bound", "free"):
        for name in CHECK:
            if name in rec.get(tag, {}) and name in out[tag]:
                committed = np.asarray(
                    [np.nan if v is None else v for v in rec[tag][name]],
                    dtype=float)[take]
                out["check"][f"{tag}.{name}"] = agreement(
                    out[tag][name], list(committed))
    return out


def jobs(paired, inventory, cache):
    """One job per antigen that has a model and a committed pair."""
    have = set()
    lines = Path(inventory).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    for line in lines[1:]:
        row = dict(zip(head, line.split("\t")))
        if row["status"] == "obtained":
            have.add(row["accession"])
    listed = set()
    for line in Path(inventory).read_text(encoding="utf-8").splitlines()[1:]:
        listed.add(line.split("\t")[0])
    out, no_model, not_comparable = [], [], []
    for line in Path(paired).open():
        rec = json.loads(line)
        if "error" in rec:
            continue
        if rec["accession"] not in listed:
            # In the committed per-residue file but not in the comparable
            # subset the inventory was built from, so it was never asked
            # for: the pairing itself does not carry it.
            not_comparable.append(rec["accession"])
        elif rec["accession"] not in have:
            no_model.append(rec["accession"])
        else:
            out.append((rec, cache))
    return out, no_model, not_comparable


def run(args):
    cache = Path(args.cif)
    cache.mkdir(parents=True, exist_ok=True)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    work, no_model, not_comparable = jobs(args.paired, args.inventory, cache)
    asked = len(work)
    done = set()
    if Path(args.out).exists() and not args.restart:
        for line in Path(args.out).open():
            try:
                done.add(json.loads(line)["accession"])
            except ValueError:
                pass
    work = [j for j in work if j[0]["accession"] not in done]
    if args.first:
        work = work[:args.first]
    print(f"antigens with a model and a committed pair {asked}   "
          f"already written {len(done)}   to do {len(work)}   "
          f"in the subset with no model {len(no_model)}   "
          f"not in the comparable subset {len(not_comparable)}",
          file=sys.stderr, flush=True)
    with open(args.out, "a", encoding="utf-8") as handle:
        with Pool(args.workers) as pool:
            for n, row in enumerate(pool.imap_unordered(one, work), 1):
                handle.write(json.dumps(row) + "\n")
                handle.flush()
                note = row.get("error") or (
                    f"{row['n_common']}/{row['n_kept']} shared  "
                    f"pLDDT {row['mean_plddt']}")
                print(f"  {n:>4}/{len(work)}  {row['accession']:<12}{note}",
                      file=sys.stderr, flush=True)
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--paired", default=PAIRED)
    ask.add_argument("--inventory", default=HERE / "afdb_inventory.tsv")
    ask.add_argument("--cif", default=CIF)
    ask.add_argument("--out", default=OUT)
    ask.add_argument("--workers", type=int, default=3)
    ask.add_argument("--first", type=int, default=0)
    ask.add_argument("--restart", action="store_true")
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
