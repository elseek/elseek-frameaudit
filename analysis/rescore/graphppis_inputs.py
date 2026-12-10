# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The coordinates the published predictor is handed, and nothing else.

Stage one of three. `../../docs/rescore_design.md` fixes what the method sees:
the antigen chain alone, the antibody gone, the residue set and the mask taken
from the committed bound-against-free tables rather than rebuilt here. This
script turns each side of each unit into one coordinate file in the form the
method's own pipeline produces, and writes an index saying which residue of
that file is which residue of our tables. It computes no feature and reads no
score, so nothing it does can be steered by a result.

The split into three scripts is forced by the environment and not chosen: the
interpreter that holds the structure parser holds no tensor library, and the
one that holds the tensor library holds no structure parser. Stage one runs
under the first, stage two under the second, stage three under the first
again.

Two things are deliberately not reimplemented.

The chain is extracted by the method's own `getchain.pl`, run as a
subprocess. That script is where the method decides what counts as a residue
of a chain: it drops hydrogens, keeps one alternate location, renames the two
ambiguous residue codes, promotes selenomethionine and the modified cysteines
to ordinary residues and drops every other heteroatom. Those decisions belong
to the method, and reproducing them in our own code would make a figure of
ours depend on our reading of their Perl.

The residue order is read back off the extracted file by the rule the
method's own predictor uses - a new residue each time the number in columns
23 to 26 changes - so that the index maps exactly the rows the network will
be given. One consequence of that rule is recorded rather than corrected: two
residues sharing a number and differing only in insertion code are one row to
the method, and are one row here.

What this script does do itself is format conversion. Our antigen path reads
PDBe updated mmCIF, which `getchain.pl` cannot open, so each wanted chain's
atom records are written out as PDB first. The chain identifier is rewritten
to a single letter because the PDB column holds one character and some
entries use more; the original identifier travels in the index, and the
residue numbers are left exactly as the entry has them, because they are the
frame everything else is keyed on.
"""
import argparse
import csv
import io
import json
import os
import pathlib
import subprocess
import sys
from multiprocessing import Pool

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "db5"))

from episieve.structure import sifts_map_of                     # noqa: E402

#: The subset row of the committed per-antigen table that is the 389.
SUBSET = "every comparable antigen"

#: The feature and reading whose reported case set the benchmark arm runs on.
#: `../../docs/rescore_design.md` puts the benchmark arm on the set the
#: displacement-parameter figure is reported on, so that the two are the same
#: cases; the set is read out of the committed increment table rather than
#: written down here, so that it cannot drift from the table it names.
CASE_FEATURE = "bfactor_z"
CASE_READING = "bound_single"

#: The atom names a chain has to carry more of than these for the
#: secondary-structure program to work on it. A model deposited as alpha
#: carbons alone, or as a bare backbone, is refused by that program, and the
#: refusal is a property of the deposited model rather than of this work; the
#: set is here so that such a model can be counted instead of described.
BACKBONE = frozenset(("N", "CA", "C", "O", "OXT"))

#: The letter the chain column is rewritten to, and the only one `getchain.pl`
#: is ever asked for.
LETTER = "A"

#: The two sides of a benchmark case, and the file suffix each carries.
SIDES = (("receptor", "r"), ("ligand", "l"))
STATES = (("bound", "b"), ("free", "u"))


def read_rows(path, delimiter="\t"):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def antigen_units(path, subset=SUBSET):
    """The units of the committed bound-against-free table, in its order."""
    return [row for row in read_rows(path) if row["subset"] == subset]


def locate(entry, caches):
    """The cached mmCIF of one entry, wherever it was left."""
    code = entry.lower()
    for cache in caches:
        for name in (f"{code}_updated.cif", f"{code}.cif"):
            path = pathlib.Path(cache) / name
            if path.exists():
                return path
        for path in pathlib.Path(cache).rglob(f"{code}*.cif"):
            return path
    return None


def parse(cif_text):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    return MMCIF2Dict(io.StringIO(cif_text))


def atom_lines(d, chain):
    """One auth chain's atom records of the first model, as PDB lines.

    Written out rather than converted by a library because only the fields
    `getchain.pl` reads are needed and the rest would be invention. The chain
    column is `LETTER`; the residue number, insertion code, alternate location
    and residue name are the entry's own, unchanged.
    """
    want = ("_atom_site.group_PDB", "_atom_site.type_symbol",
            "_atom_site.label_atom_id", "_atom_site.label_alt_id",
            "_atom_site.label_comp_id", "_atom_site.auth_asym_id",
            "_atom_site.auth_seq_id", "_atom_site.Cartn_x",
            "_atom_site.Cartn_y", "_atom_site.Cartn_z")
    for key in want:
        if key not in d:
            raise KeyError(f"mmCIF lacks {key}")
    icode = d.get("_atom_site.pdbx_PDB_ins_code") or ["?"] * len(d[want[0]])
    occ = d.get("_atom_site.occupancy") or ["1.00"] * len(d[want[0]])
    biso = d.get("_atom_site.B_iso_or_equiv") or ["0.00"] * len(d[want[0]])
    model = d.get("_atom_site.pdbx_PDB_model_num") or ["1"] * len(d[want[0]])
    first = model[0]

    out = []
    serial = 0
    for i, group in enumerate(d["_atom_site.group_PDB"]):
        if model[i] != first or d["_atom_site.auth_asym_id"][i] != chain:
            continue
        name = d["_atom_site.label_atom_id"][i].strip('"')
        element = d["_atom_site.type_symbol"][i]
        field = f"{name:<4s}" if len(name) >= 4 or len(element) > 1 \
            else f" {name:<3s}"
        alt = d["_atom_site.label_alt_id"][i]
        alt = " " if alt in (".", "?") else alt[:1]
        ins = icode[i]
        ins = " " if ins in (".", "?") else ins[:1]
        serial += 1
        try:
            number = int(d["_atom_site.auth_seq_id"][i])
            x = float(d["_atom_site.Cartn_x"][i])
            y = float(d["_atom_site.Cartn_y"][i])
            z = float(d["_atom_site.Cartn_z"][i])
            o = float(occ[i]) if occ[i] not in (".", "?") else 1.0
            b = float(biso[i]) if biso[i] not in (".", "?") else 0.0
        except ValueError:
            continue
        out.append(
            f"{group:<6s}{serial:>5d} {field}{alt}"
            f"{d['_atom_site.label_comp_id'][i]:>3s} {LETTER}{number:>4d}{ins}"
            f"   {x:8.3f}{y:8.3f}{z:8.3f}{o:6.2f}{b:6.2f}          "
            f"{element:>2s}")
    return out


def chain_lines(pdb_text, chain):
    """One chain's atom records of an already-PDB file, chain column rewritten."""
    out = []
    for line in pdb_text.splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 22:
            continue
        if line[21] != chain:
            continue
        out.append(line[:21] + LETTER + line[22:80])
    return out


def residues_of(text):
    """The extracted file grouped into residues, in file order.

    A residue is one run of atom records sharing a number and an insertion
    code. The method's own predictor instead starts a new residue whenever the
    number alone changes, which merges an inserted residue into its neighbour;
    the distance program it calls does not merge them, and the predictor then
    refuses the chain for the disagreement between the two. Grouping on both
    fields here is what removes that disagreement, and `renumber` is what makes
    the method's rule agree with this one.
    """
    out = []
    for line in text.splitlines():
        if line[0:4].strip() != "ATOM" or len(line) < 27:
            continue
        key = (int(line[22:26].strip()), line[26])
        if not out or out[-1][0] != key:
            out.append((key, [line]))
        else:
            out[-1][1].append(line)
    return out


def renumber(text):
    """The same atoms, counted from one, with no insertion codes.

    Three things in a deposited chain make the method refuse it, and none of
    them is a property of the protein: a residue inserted under a letter, a
    numbering that jumps, and a residue modelled without its alpha carbon.
    The first two make the predictor's residue rule and its distance program
    count differently; the third gives the distance program a residue it
    cannot place. Rewriting the number column and dropping the residues with
    no alpha carbon removes all three. No coordinate, residue name, atom or
    order is changed, and the original numbers travel in the index, so nothing
    downstream is keyed on the rewritten ones.

    Returns the rewritten text, the kept residues' own numbers and codes in
    order, and what was done, so the report can say how many chains needed it.
    """
    kept, dropped, inserted, jumped = [], 0, 0, False
    previous = None
    for (number, code), lines in residues_of(text):
        if not any(line[12:16] == " CA " for line in lines):
            dropped += 1
            continue
        if code != " ":
            inserted += 1
        if previous is not None and number != previous + 1:
            jumped = True
        previous = number
        kept.append(((number, code), lines))
    out, atoms = [], set()
    for position, (_, lines) in enumerate(kept, start=1):
        for line in lines:
            atoms.add(line[12:16].strip())
            out.append(f"{line[:22]}{position:>4d} {line[27:]}")
    out.append("TER")
    return ("\n".join(out) + "\n", [key for key, _ in kept],
            {"no_alpha_carbon": dropped, "inserted": inserted,
             "renumbered": jumped or inserted > 0 or dropped > 0,
             "atom_names": len(atoms),
             "backbone_only": atoms.issubset(BACKBONE)})


def extract(lines, code, getchain, staging, coords, key):
    """`getchain.pl` on those lines, then the file stage two is given."""
    staging.mkdir(parents=True, exist_ok=True)
    coords.mkdir(parents=True, exist_ok=True)
    source = staging / f"{code}.pdb"
    source.write_text("\n".join(lines) + "\n")
    done = subprocess.run(["perl", str(pathlib.Path(getchain).resolve()),
                           str(staging), f"{code}{LETTER}"],
                          cwd=str(staging), capture_output=True, text=True)
    written = staging / f"{code}{LETTER}"
    if done.returncode != 0 or not written.exists():
        raise RuntimeError("the chain extractor refused the file: "
                           f"{(done.stderr or done.stdout).strip()[:120]}")
    text, order, touched = renumber(written.read_text())
    if not order:
        raise RuntimeError("no residue of the chain carries an alpha carbon")
    target = coords / f"{key}.pdb"
    target.write_text(text)
    written.unlink()
    source.unlink()
    return target, order, touched


def one_antigen_side(unit, caches, getchain, staging, coords, side):
    """One side of one antigen: the file, and which UniProt residue each row is.

    The frame is the antigen's own UniProt numbering, because that is the frame
    the committed per-residue table is in and the only one a complex and a
    different construct of the same protein share. A residue the entry carries
    under an insertion code is given no position: the cross-reference is keyed
    on the number alone and cannot tell such a residue from its neighbour, and
    inventing a position for it would put a score on the wrong residue.
    """
    entry = unit["pdb"] if side == "bound" else unit["ref_pdb"]
    chain = unit["chain"] if side == "bound" else unit["ref_chain"]
    key = f"ag_{side}_{entry.lower()}_{chain}"
    path = locate(entry, caches)
    if path is None:
        raise RuntimeError(f"{entry} is not in any cache")
    d = parse(path.read_text())
    written, order, touched = extract(
        atom_lines(d, chain), entry.lower()[:4], getchain, staging,
        coords, key)
    sifts = sifts_map_of(d, unit["accession"])
    unp = [sifts.get((chain, str(number))) if code == " " else None
           for number, code in order]
    return {"key": key, "entry": entry, "chain": chain, "side": side,
            "accession": unit["accession"], "residues": len(order),
            "positions": unp, "mapped": sum(1 for u in unp if u is not None),
            "touched": touched, "file": str(written), "source": str(path)}


def case_set(increments, feature=CASE_FEATURE, reading=CASE_READING):
    """The cases the reported figure of that feature is computed on."""
    import fold_check

    return fold_check.reported_cases(increments)[(feature, reading)]


def benchmark_chains(features, states_path, keep, structures, getchain,
                     staging, coords):
    """Every paired chain of every side of the kept cases, both coordinate states.

    The frame here is not a residue number but the residue's place in the chain
    as modelled, counting from one, because that is the frame the benchmark's
    own feature records are in: the distributed coordinates carry no sequence
    record, so `../db5/features.py` indexes the modelled order and the
    bound-to-unbound transfer is carried out on it. That index is recomputed
    through the same two functions of that file rather than inferred from the
    position of a residue in the file prepared here, which would differ
    wherever the method's chain extractor and our featuriser disagree about
    what counts as a residue.
    """
    import features as db5_features
    import score

    states = score.load_states(states_path)
    models = {}

    def index_of(path, chain):
        if path not in models:
            models[path] = db5_features.load_model(path, path.stem)
        model = models[path]
        if chain not in model:
            raise RuntimeError(f"{path.name} holds no chain {chain}")
        return db5_features.chain_index(model[chain])

    prepared, skipped = [], []
    for path in features:
        with open(path) as handle:
            for line in handle:
                rec = json.loads(line)
                if "error" in rec or rec["case"] not in keep:
                    continue
                prefix = rec["prefix"]
                for which, letter in SIDES:
                    block = rec[which]
                    state = states.get((block["unbound_pdb"],
                                        block["unbound_chains"]), "unknown")
                    for position, chain in enumerate(block["chains"]):
                        for state_name, suffix in STATES:
                            cid = chain["bound_chain"] if state_name == "bound" \
                                else chain["free_chain"]
                            if cid is None:
                                skipped.append((rec["case"], which, position,
                                                state_name,
                                                "no chain was paired"))
                                continue
                            key = (f"db_{state_name}_{prefix}_{letter}"
                                   f"{suffix}_{cid}")
                            src = (pathlib.Path(structures)
                                   / f"{prefix}_{letter}_{suffix}.pdb")
                            code = f"{len(prepared) + len(skipped):04d}"
                            try:
                                place = index_of(src, cid)
                                written, order, touched = extract(
                                    chain_lines(src.read_text(), cid), code,
                                    getchain, staging, coords, key)
                            except Exception as exc:        # noqa: BLE001
                                skipped.append((rec["case"], which, position,
                                                state_name,
                                                f"{type(exc).__name__}: {exc}"[:90]))
                                continue
                            prepared.append({
                                "key": key, "case": rec["case"],
                                "side": which, "chain_index": position,
                                "state": state_name,
                                "entry": block["bound_pdb"]
                                if state_name == "bound"
                                else block["unbound_pdb"],
                                "chain": cid, "stratum": state,
                                "difficulty": rec["difficulty"], "arm": rec["arm"],
                                "scop_redundant": rec["scop_redundant"],
                                "generated": bool(block.get("multimer")
                                                  or rec.get("multimer")),
                                "residues": len(order),
                                "positions": [place.get(k) for k in order],
                                "touched": touched,
                                "file": str(written), "source": str(src)})
    return prepared, skipped


def one_antigen_unit(job):
    """Both sides of one antigen, in a worker of its own.

    The sides are prepared in one task because they are one unit of the
    measurement: an antigen with only one side prepared cannot enter a
    bound-against-free difference, and the refusal is more useful reported
    against the unit than against the file.
    """
    unit, caches, getchain, staging, coords = job
    mine = pathlib.Path(staging) / f"w{os.getpid()}"
    row, refused = {"accession": unit["accession"], "sides": {}}, []
    for side in ("bound", "free"):
        try:
            row["sides"][side] = one_antigen_side(
                unit, caches, getchain, mine, pathlib.Path(coords), side)
        except Exception as exc:                            # noqa: BLE001
            refused.append([unit["accession"], side,
                            f"{type(exc).__name__}: {exc}"[:120]])
    return (row if len(row["sides"]) == 2 else None), refused


def run(args):
    caches = [pathlib.Path(c) for c in args.cache]
    staging = pathlib.Path(args.staging)
    coords = pathlib.Path(args.coords)
    index = {"antigens": [], "benchmark": [], "antigen_skipped": [],
             "benchmark_skipped": []}

    units = antigen_units(args.antigens, args.subset)
    if args.limit:
        units = units[:args.limit]
    jobs = [(unit, caches, args.getchain, staging, coords) for unit in units]
    with Pool(args.workers) as pool:
        for row, refused in pool.imap(one_antigen_unit, jobs, chunksize=1):
            index["antigen_skipped"].extend(refused)
            if row is not None:
                index["antigens"].append(row)

    if args.features:
        keep = set(case_set(args.increments))
        if args.case_limit:
            keep = set(sorted(keep)[:args.case_limit])
        prepared, skipped = benchmark_chains(
            args.features, args.states, keep, args.structures, args.getchain,
            staging, coords)
        index["benchmark"] = prepared
        index["benchmark_skipped"] = [list(s) for s in skipped]
        index["benchmark_cases"] = len(keep)

    pathlib.Path(args.index).write_text(json.dumps(index))
    blocks = [b for row in index["antigens"] for b in row["sides"].values()]
    blocks += index["benchmark"]
    print(f"antigen units prepared        {len(index['antigens']):>6d}")
    print(f"antigen sides refused         {len(index['antigen_skipped']):>6d}")
    print(f"benchmark cases asked for     "
          f"{index.get('benchmark_cases', 0):>6d}")
    print(f"benchmark chain readings      {len(index['benchmark']):>6d}")
    print(f"benchmark readings refused    "
          f"{len(index['benchmark_skipped']):>6d}")
    print(f"chains prepared               {len(blocks):>6d}")
    print(f"  numbering rewritten         "
          f"{sum(1 for b in blocks if b['touched']['renumbered']):>6d}")
    print(f"  with an inserted residue    "
          f"{sum(1 for b in blocks if b['touched']['inserted']):>6d}")
    print(f"  a residue had no CA         "
          f"{sum(1 for b in blocks if b['touched']['no_alpha_carbon']):>6d}")
    print(f"coordinate files under        {coords}")
    print(f"index written to              {args.index}")
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--antigens", required=True,
                     help="the committed per-antigen bound-against-free table")
    ask.add_argument("--subset", default=SUBSET)
    ask.add_argument("--cache", nargs="+", required=True,
                     help="directories holding the cached mmCIF entries")
    ask.add_argument("--features", nargs="*", default=(),
                     help="the benchmark's per-case feature records")
    ask.add_argument("--states", help="the unbound-state table")
    ask.add_argument("--increments",
                     help="the committed increment table the case set is read from")
    ask.add_argument("--structures", help="the benchmark's coordinate files")
    ask.add_argument("--getchain", required=True,
                     help="the method's own chain extractor")
    ask.add_argument("--staging", required=True)
    ask.add_argument("--coords", required=True)
    ask.add_argument("--index", required=True)
    ask.add_argument("--limit", type=int, default=0,
                     help="prepare only the first n antigens, for a trial run")
    ask.add_argument("--workers", type=int, default=4)
    ask.add_argument("--case-limit", type=int, default=0,
                     help="prepare only the first n benchmark cases, likewise")
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
