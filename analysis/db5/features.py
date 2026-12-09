# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Per-residue features and contact labels for every side of Docking
Benchmark 5.5, in each of four coordinate readings.

The question this answers is the one `../../docs/db5_design.md` fixes: holding
the proteins, the residues and the labels constant and changing only the
coordinates the features are read from, how much of each feature's apparent
skill at finding an interface survives. The labels come from the bound complex
and never move, because a 4.5 A heavy-atom contact reads no accessibility. The
features are computed twice over, once on the bound coordinates and once on the
unbound ones the benchmark curated for the same protein.

Four readings, because two decisions are separable and both are usually left
unstated:

    bound_single     the chain alone, cut out of the bound complex
    free_single      the chain alone, from the unbound entry
    bound_component  the side's chains together, cut out of the bound complex
    free_assembly    the unbound file as the benchmark distributes it

The first two are the main analysis. The second pair is the same comparison
with the component left whole on both sides, and the difference between the
pairs is the cost of the coordinate convention rather than of the binding
state.

The maths is `episieve.featurise.model_features`, the same code the
antibody-antigen study runs, so a difference between the two studies cannot
come from a difference between two implementations.
"""
import argparse
import csv
import io
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from Bio.Align import PairwiseAligner, substitution_matrices   # noqa: E402
from Bio.PDB import NeighborSearch                             # noqa: E402
from Bio.PDB.PDBParser import PDBParser                        # noqa: E402

from episieve.benchset import THREE_TO_ONE                     # noqa: E402
from episieve.featurise import FeatureError, model_features    # noqa: E402
from episieve.structure import HSE_RADIUS                      # noqa: E402

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
HERE = Path(__file__).resolve().parent

#: The twelve single-chain quantities of the antibody-antigen study, in the
#: order `docs/db5_design.md` names them. `bfactor` is carried as well because
#: `bfactor_z` is derived from it and a reader may want the raw column, but it
#: is not one of the twelve.
FEATURES = ("rsa", "ellipsoid_pi", "cx", "hse_up", "hse_down",
            "hse_discotope2", "bfactor_z", "parker", "emini", "flexibility",
            "kolaskar_tongaonkar", "chou_fasman_turn")

READINGS = ("bound_single", "free_single", "bound_component", "free_assembly")

#: A heavy atom of one partner within this distance of a heavy atom of the
#: other, in the bound complex. The same definition as the footprint labels.
CONTACT = 4.5

SIDE_CODE = {"receptor": "r", "ligand": "l"}

_ALIGNER = PairwiseAligner(
    mode="global", open_gap_score=-11.0, extend_gap_score=-1.0,
    substitution_matrix=substitution_matrices.load("BLOSUM62"))


def without_tail(text):
    """The coordinate lines with columns 73-80 blanked.

    Eighty-two of the 1,084 files the benchmark distributes are in the format
    the PDB used before 1996, where those columns hold the entry identifier and
    a footnote number rather than the element and the formal charge. A parser
    that reads the element from columns 77-78 then reads something that is not
    an element. Reading all 1,084 files twice, once as distributed and once
    with those columns blanked, and comparing the 2,301,348 atoms the two
    readings share, two of the eighty-two carry a footnote a parser resolves
    as an element and so types sixteen atoms of three standard residues
    wrongly; in the other eighty it never resolves, so the parser falls back
    to the atom name and is right. In `1VFB_l_u.pdb` the field reads "8LYZ"
    and a footnote number for 1,084 of its 1,092 atoms and "8LYZH" for the
    other eight, which are the whole of ASN 103, so those eight are read as
    hydrogen in a lysozyme that holds none; dropping hydrogens then leaves
    that residue with no atoms and so no accessibility, and keeping them
    would give those eight the hydrogen radius. In `1D6R_r_u.pdb` seventeen
    lines carry the footnote "C", and eight of them are nitrogens and oxygens
    of ASP 165 and GLU 186, which take a radius 0.15 to 0.18 A too large. The
    parser warns on each atom it corrects and is silent on the sixteen it
    gets wrong. In neither file does the mistyping reach a second chain.
    Blanking the field makes every file take the same route, the atom name,
    which all of them spell by the convention; its cost is 292 heteroatoms
    in ten files whose names a parser cannot resolve, none of them in a
    standard residue and so none of them in any surface measured here.
    """
    out = []
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")) and len(line) > 72:
            line = line[:72]
        out.append(line)
    return "\n".join(out) + "\n"


def load_model(path, pdb_id):
    """One model of a benchmark file: standard residues, heavy atoms only.

    The benchmark keeps the small molecules it judged important for binding.
    They are dropped here, as `episieve.featurise` drops them for the solved
    antibody complexes, so that the two studies measure the same thing.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        structure = PDBParser(QUIET=True).get_structure(
            pdb_id, io.StringIO(without_tail(Path(path).read_text())))
    model = next(iter(structure))
    for chain in model:
        for res in [r for r in chain
                    if r.id[0] != " " or r.get_resname() not in THREE_TO_ONE]:
            chain.detach_child(res.id)
        for res in chain:
            for atom in [a for a in res if a.element in ("H", "D")]:
                res.detach_child(atom.id)
    for chain in [c for c in model if not len(c)]:
        model.detach_child(chain.id)
    return model


def chain_index(chain):
    """Each residue's place in the chain as modelled, counting from one.

    The benchmark distributes coordinates without SEQRES, so there is no entity
    polymer to index against and no way to tell a gap in the model from a gap
    in the construct. The modelled order is therefore the index, and it is the
    index the bound-to-unbound alignment is carried out on.
    """
    return {(res.id[1], res.id[2]): i + 1 for i, res in enumerate(chain)}


def chain_sequence(chain):
    return "".join(THREE_TO_ONE[r.get_resname()] for r in chain)


def reading(path, pdb_id, subject, *, whole, hse_radius=HSE_RADIUS):
    """Features for one chain of one file, read alone or with its neighbours."""
    model = load_model(path, pdb_id)
    present = tuple(c.id for c in model) if whole else (subject,)
    for cid in [c.id for c in model]:
        if cid not in present:
            model.detach_child(cid)
    index = chain_index(model[subject])
    return model_features(model, subject, index=index, pdb_id=pdb_id,
                          present=present, hse_radius=hse_radius)


def contacts(receptor_path, ligand_path, case):
    """Contact labels for both sides, from the bound complex.

    Returns, for each side, the set of (chain, residue number, insertion code)
    whose residue has a heavy atom within `CONTACT` of the other side.
    """
    rec = load_model(receptor_path, case)
    lig = load_model(ligand_path, case)
    rec_atoms = [a for c in rec for r in c for a in r]
    lig_atoms = [a for c in lig for r in c for a in r]
    if not rec_atoms or not lig_atoms:
        raise FeatureError(f"{case} has a side with no heavy atom")
    search = NeighborSearch(lig_atoms)
    touched_r, touched_l = set(), set()
    for atom in rec_atoms:
        near = search.search(atom.coord, CONTACT)
        if not near:
            continue
        res = atom.get_parent()
        touched_r.add((res.get_parent().id, res.id[1], res.id[2]))
        for other in near:
            ores = other.get_parent()
            touched_l.add((ores.get_parent().id, ores.id[1], ores.id[2]))
    return touched_r, touched_l


def identity(a, b):
    """Aligned identities, and what fraction of the shorter sequence they are.

    Both numbers are returned because the fraction alone cannot order
    candidate chains: a chain with one modelled residue matches any sequence
    that contains that residue at a fraction of 1.0.
    """
    if not a or not b:
        return 0, 0.0, None
    alignment = _ALIGNER.align(a, b)[0]
    same = 0
    for (i0, i1), (j0, j1) in zip(*alignment.aligned):
        same += sum(1 for k in range(i1 - i0) if a[i0 + k] == b[j0 + k])
    return same, same / min(len(a), len(b)), alignment


def pair_chains(bound, free):
    """Match each bound chain to an unbound chain by sequence identity.

    The two files carry the chain identifiers of two different entries, so the
    letters cannot be trusted: `1AHW_r_b` is A and B where `1AHW_r_u` is L and
    H, and `1DQJ_l_u` has no chain identifier at all. Matching is greedy on the
    number of identically aligned residues, most first, falling back on the
    fraction to break a tie. The count has to lead: `3H11_BC:A` pairs
    caspase-8 chains of 229 and 4 modelled residues against reference chains
    of 241 and 1, and ranking on the fraction of the shorter sequence gives
    the single residue a perfect score and lets it take the long chain's
    partner, which would leave 228 of 233 residues unmapped. Greedy matching
    is exact whenever the component's chains differ from one another, and is
    the only available answer when they do not.
    """
    scores = []
    for bid, bseq in bound.items():
        for fid, fseq in free.items():
            same, frac, _ = identity(bseq, fseq)
            scores.append((same, frac, bid, fid))
    scores.sort(key=lambda s: (-s[0], -s[1], s[2], s[3]))
    used_b, used_f, pairs = set(), set(), {}
    for same, frac, bid, fid in scores:
        if bid in used_b or fid in used_f:
            continue
        pairs[bid] = (fid, frac)
        used_b.add(bid)
        used_f.add(fid)
    for bid in bound:
        pairs.setdefault(bid, (None, 0.0))
    return pairs


def transfer(bseq, fseq):
    """Map each bound sequence position to its unbound counterpart.

    Positions count from one, as `chain_index` numbers them. A bound position
    the alignment leaves unpaired maps to nothing and is counted as a loss
    rather than dropped quietly.
    """
    _, _, alignment = identity(bseq, fseq)
    if alignment is None:
        return {}
    out = {}
    for (i0, i1), (j0, j1) in zip(*alignment.aligned):
        for k in range(i1 - i0):
            out[int(i0) + k + 1] = int(j0) + k + 1
    return out


def values_at(features, positions):
    """The feature columns of one reading, read at the positions asked for."""
    place = {p: i for i, p in enumerate(features.positions)}
    out = {}
    for name in FEATURES:
        column = features.values[name]
        out[name] = [None if (p not in place)
                     or not np.isfinite(column[place[p]])
                     else round(float(column[place[p]]), 4)
                     for p in positions]
    return out


def side_record(row, prefix, structures, labels, *, hse_radius=HSE_RADIUS):
    """One side of one case: both chains' worth of features in four readings."""
    side = SIDE_CODE[row["side"]]
    bound_path = structures / f"{prefix}_{side}_b.pdb"
    free_path = structures / f"{prefix}_{side}_u.pdb"
    bound = load_model(bound_path, row["bound_pdb"])
    free = load_model(free_path, row["unbound_pdb"])
    bseqs = {c.id: chain_sequence(c) for c in bound}
    fseqs = {c.id: chain_sequence(c) for c in free}
    pairs = pair_chains(bseqs, fseqs)

    chains = []
    for bid in sorted(bseqs):
        fid, frac = pairs[bid]
        bidx = chain_index(bound[bid])
        positions = sorted(bidx.values())
        back = {v: k for k, v in bidx.items()}
        label = [1 if (bid, *back[p]) in labels else 0 for p in positions]

        entry = {"bound_chain": bid, "free_chain": fid,
                 "identity": round(frac, 4),
                 "n_bound": len(positions), "n_free": len(fseqs.get(fid, "")),
                 "n_label": int(sum(label)),
                 "positions": positions, "label": label}

        got = {}
        got["bound_single"] = values_at(
            reading(bound_path, row["bound_pdb"], bid, whole=False,
                    hse_radius=hse_radius), positions)
        got["bound_component"] = values_at(
            reading(bound_path, row["bound_pdb"], bid, whole=True,
                    hse_radius=hse_radius), positions)
        if fid is None:
            entry["n_mapped"] = 0
            entry["n_label_mapped"] = 0
            for name in ("free_single", "free_assembly"):
                got[name] = {f: [None] * len(positions) for f in FEATURES}
        else:
            carry = transfer(bseqs[bid], fseqs[fid])
            fpos = [carry.get(p) for p in positions]
            entry["n_mapped"] = sum(1 for p in fpos if p is not None)
            entry["n_label_mapped"] = sum(
                1 for p, y in zip(fpos, label) if y and p is not None)
            entry["free_positions"] = fpos
            want = [p for p in fpos if p is not None] or [1]
            fs = reading(free_path, row["unbound_pdb"], fid, whole=False,
                         hse_radius=hse_radius)
            fa = reading(free_path, row["unbound_pdb"], fid, whole=True,
                         hse_radius=hse_radius)
            for name, feats in (("free_single", fs), ("free_assembly", fa)):
                taken = values_at(feats, want)
                it = {p: i for i, p in enumerate(want)}
                got[name] = {
                    f: [None if p is None else taken[f][it[p]] for p in fpos]
                    for f in FEATURES}
        entry["readings"] = got
        chains.append(entry)
    return chains


def resolve_prefix(case, rows, structures, cache):
    """Which file prefix holds this case.

    The benchmark invents a unique four-character prefix where one entry gives
    more than one case: BAAD for the second case of 3AAD, BOYV for 1OYV,
    BP57 and CP57 for 3P57, 9QFW for 1QFW. The table keeps the real entry
    code, so the prefix is recovered by matching the bound chains of both
    sides against the files, which is unambiguous for every such case.
    """
    code = case.split("_")[0].upper()
    want = {SIDE_CODE[r["side"]]: set(r["bound_chains"]) for r in rows}
    candidates = sorted(
        p for p in cache
        if p == code or (len(p) == len(code) and p[1:] == code[1:]))
    hits = []
    for prefix in candidates:
        if all(cache[prefix].get(s) == want[s] for s in want):
            hits.append(prefix)
    if len(hits) == 1:
        return hits[0]
    if code in candidates and not hits:
        return code
    raise FeatureError(
        f"{case}: {len(hits)} of {len(candidates)} prefixes match {want}")


def chain_sets(structures):
    """The chain identifiers of every bound file, by prefix and side."""
    out = {}
    for path in sorted(structures.glob("[0-9A-Za-z]???_?_b.pdb")):
        prefix, side, _ = path.stem.split("_")
        letters = set()
        for line in path.read_text().splitlines():
            if line.startswith("ATOM"):
                letters.add(line[21])
        out.setdefault(prefix, {})[side] = letters
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--components", type=Path,
                    default=HERE / "components_bm55.tsv")
    ap.add_argument("--structures", type=Path,
                    default=ROOT / "db5" / "structures")
    ap.add_argument("--out", type=Path,
                    default=ROOT / "db5" / "features.jsonl")
    ap.add_argument("--only", default="", help="one case, for a trial run")
    ap.add_argument("--cases", type=Path,
                    help="a file of case identifiers, one per line, blank "
                         "lines and lines opening with # ignored. Only those "
                         "cases are measured, which is how the small example "
                         "in `example/` runs the same code on a subset.")
    ap.add_argument("--hse-radius", type=float, default=HSE_RADIUS,
                    help="neighbour radius for the half-sphere counts, in "
                         "angstrom. DiscoTope 2.0 reports a per-fold optimum "
                         "of 16 to 18 for the combination hse_discotope2 "
                         "computes; the default is the one the rest of this "
                         "package uses. A run at another radius goes to its "
                         "own --out file, which records the radius.")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1,
                    help="split the cases over this many processes; each "
                         "writes its own file, so each is resumable alone")
    args = ap.parse_args()

    with open(args.components, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_case = {}
    for row in rows:
        by_case.setdefault(row["case"], []).append(row)
    if args.only:
        by_case = {args.only: by_case[args.only]}
    if args.cases:
        wanted = [line.split("#")[0].strip()
                  for line in args.cases.read_text().splitlines()]
        wanted = [c for c in wanted if c]
        missing = [c for c in wanted if c not in by_case]
        if missing:
            raise SystemExit(
                f"not in {args.components.name}: {' '.join(missing)}")
        by_case = {c: by_case[c] for c in wanted}
    if args.shards > 1:
        keys = sorted(by_case)[args.shard::args.shards]
        by_case = {k: by_case[k] for k in keys}

    args.out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if args.out.exists():
        with open(args.out) as fh:
            for line in fh:
                try:
                    done.add(json.loads(line)["case"])
                except (ValueError, KeyError):
                    continue
    cache = chain_sets(args.structures)
    if not cache:
        raise SystemExit(
            f"no bound coordinate file under {args.structures}; the archive "
            f"of Docking Benchmark 5.5 is unpacked there, as "
            f"analysis/README.md describes. Without it every case fails to "
            f"resolve and the run would write a file of errors and report "
            f"success.")

    measured = written = 0
    with open(args.out, "a") as out:
        for n, (case, sides) in enumerate(sorted(by_case.items()), 1):
            if case in done:
                continue
            record = {"case": case, "hse_radius": args.hse_radius,
                      "arm": sides[0]["arm"],
                      "category": sides[0]["category"],
                      "difficulty": sides[0]["difficulty"],
                      "scop_redundant": sides[0]["scop_redundant"],
                      "irmsd": sides[0]["irmsd"], "dasa": sides[0]["dasa"]}
            try:
                prefix = resolve_prefix(case, sides, args.structures, cache)
                record["prefix"] = prefix
                touched = contacts(
                    args.structures / f"{prefix}_r_b.pdb",
                    args.structures / f"{prefix}_l_b.pdb", case)
                labels = {"r": touched[0], "l": touched[1]}
                for row in sides:
                    record[row["side"]] = {
                        "bound_pdb": row["bound_pdb"],
                        "bound_chains": row["bound_chains"],
                        "unbound_pdb": row["unbound_pdb"],
                        "unbound_chains": row["unbound_chains"],
                        "nmr_model": row["nmr_model"],
                        "multimer": row.get("multimer", ""),
                        "chains": side_record(
                            row, prefix, args.structures,
                            labels[SIDE_CODE[row["side"]]],
                            hse_radius=args.hse_radius)}
            except (FeatureError, KeyError, ValueError, IndexError) as exc:
                record["error"] = f"{type(exc).__name__}: {exc}"
            out.write(json.dumps(record) + "\n")
            out.flush()
            written += 1
            measured += "error" not in record
            mark = record.get("error", "ok")
            print(f"[{n}/{len(by_case)}] {case} {record.get('prefix', '?')} "
                  f"{mark}", flush=True)

    if written and not measured:
        raise SystemExit(
            f"all {written} cases carry an error and no feature was "
            f"measured; the errors are in {args.out}, one record a case")


if __name__ == "__main__":
    main()
