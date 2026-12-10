# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""What the feature called `emini` is, and how far it is from Emini's own.

The scale is Emini's and the window is Emini's, but the combination is not.
Emini et al. 1985 (doi:10.1128/jvi.55.3.836-839.1985) multiply the window's
accessibility values and divide by the mean to the window's power, so that
one is average exposure; the feature table of this work takes the window's
arithmetic mean of the same values instead, which is what
`episieve.featurise.propensity_tracks` does for every scale it carries. The
published multiplicative form is implemented too, in
`episieve.bcell.emini_surface_probability`, and is what the sequence pipeline
uses; the structural feature column is the other one.

That is a naming problem before it is anything else, and this file is what
lets the name be fixed honestly: it measures how differently the two forms
rank the residues of the antigens the feature study ran on, so that the
Methods line can carry a figure rather than an assurance. No figure of the
feature study is recomputed here and none is changed.

Both forms are computed over one string per chain - the chain's modelled
standard residues, in the entry's own order - because that is the string the
feature column's window ran over: `propensity_tracks` is handed the observed
residues wherever no gapless entity sequence was supplied, which is the case
for both readings of this set. The index the string is later read at does not
enter the comparison, because the two forms are read at the same positions of
the same string.
"""
import argparse
import csv
import io
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from episieve import bcell, featurise                             # noqa: E402
from episieve.calibrate import spearman                           # noqa: E402

SUBSET = "every comparable antigen"
FEATURE = "emini"

#: What the feature is to be called where it is named rather than keyed, so
#: that a reader is not told the published quantity was computed.
LABEL = "Emini accessibility (window mean)"


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def locate(entry, caches):
    code = entry.lower()
    for cache in caches:
        for name in (f"{code}_updated.cif", f"{code}.cif"):
            path = pathlib.Path(cache) / name
            if path.exists():
                return path
    return None


def observed(cif_text, chain):
    """One chain's modelled standard residues, one letter each, in file order.

    A residue is one run of atom records sharing a number and an insertion
    code, and a residue whose name is not one of the twenty is left out, which
    is the rule `episieve.featurise.model_features` applies when it builds the
    string its windows run over.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    model = d.get("_atom_site.pdbx_PDB_model_num") or ["1"]
    first = model[0]
    icode = d.get("_atom_site.pdbx_PDB_ins_code") \
        or ["?"] * len(d["_atom_site.group_PDB"])
    out, seen = [], None
    for i, name in enumerate(d["_atom_site.label_comp_id"]):
        if model[i] != first or d["_atom_site.auth_asym_id"][i] != chain:
            continue
        key = (d["_atom_site.auth_seq_id"][i], icode[i])
        if key == seen:
            continue
        seen = key
        one = featurise.THREE_TO_ONE.get(name)
        if one is not None:
            out.append(one)
    return "".join(out)


def two_forms(sequence):
    """The feature's column and Emini's own quantity, on one sequence."""
    window = featurise.PROPENSITY_WINDOW[FEATURE]
    ours = featurise.propensity_tracks(sequence)[FEATURE]
    theirs = bcell.emini_surface_probability(sequence, window)
    return np.asarray(ours, dtype=float), np.asarray(theirs, dtype=float)


def rows_for(units, caches):
    """One row per chain of the set, both readings, with the two forms' rho."""
    rows, missing = [], []
    for unit in units:
        for side, entry, chain in (("bound", unit["pdb"], unit["chain"]),
                                   ("free", unit["ref_pdb"],
                                    unit["ref_chain"])):
            path = locate(entry, caches)
            if path is None:
                missing.append((unit["accession"], side, entry, chain,
                                "not in any cache"))
                continue
            sequence = observed(path.read_text(), chain)
            if len(sequence) < 2:
                missing.append((unit["accession"], side, entry, chain,
                                f"{len(sequence)} modelled residues"))
                continue
            ours, theirs = two_forms(sequence)
            rows.append({"accession": unit["accession"], "side": side,
                         "pdb": entry, "chain": chain,
                         "residues": len(sequence),
                         "rho": spearman(ours, theirs)})
    return rows, missing


def summary(rows):
    rho = np.asarray([r["rho"] for r in rows], dtype=float)
    ok = np.isfinite(rho)
    return {"chains": len(rows), "valued": int(ok.sum()),
            "median": float(np.median(rho[ok])) if ok.any() else float("nan"),
            "lowest": float(rho[ok].min()) if ok.any() else float("nan"),
            "highest": float(rho[ok].max()) if ok.any() else float("nan"),
            "below_0_9": int((rho[ok] < 0.9).sum()),
            "residues": sum(r["residues"] for r in rows)}


def report(rows, missing, out_path):
    got = summary(rows)
    out = []

    def add(text=""):
        out.append(text)

    add("The feature called emini, against Emini's own quantity")
    add("=" * 70)
    add()
    add("The scale is Emini's and the window is Emini's. The combination is")
    add("not: the published quantity is the window's product of the")
    add("accessibility values divided by the mean to the window's power, and")
    add("this work's feature column is the window's arithmetic mean of the")
    add("same values. Both are implemented in this repository, the")
    add("multiplicative one in `episieve/bcell.py` for the sequence")
    add("pipeline and the arithmetic one in `episieve/featurise.py` for the")
    add("feature tables, and the feature tables carry the second.")
    add()
    add("So the column is named for what it is, and the figure below is what")
    add("the renaming rests on rather than an assurance that the difference")
    add("is small.")
    add()
    add(f"  the name used where it is named    {LABEL}")
    add(f"  the key used where it is keyed     {FEATURE}")
    add()
    add("Spearman rank correlation of the two forms, per chain")
    add("-" * 70)
    add()
    add(f"  chains, both readings of the set   {got['chains']:>8d}")
    add(f"  chains with a rank correlation     {got['valued']:>8d}")
    add(f"  residues they hold                 {got['residues']:>8d}")
    add(f"  median rho                         {got['median']:>8.4f}")
    add(f"  lowest rho                         {got['lowest']:>8.4f}")
    add(f"  highest rho                        {got['highest']:>8.4f}")
    add(f"  chains below 0.9                   {got['below_0_9']:>8d}")
    add()
    add("  The two forms are not the same quantity and the correlation is")
    add("  not offered as evidence that they are. It says how far the")
    add("  ranking the feature tables were built on is from the ranking")
    add("  Emini's formula gives, which is the only thing a reader of those")
    add("  tables needs in order to judge the substitution. No figure of the")
    add("  feature study was recomputed to produce it.")
    add()
    if missing:
        add(f"  chains not read                    {len(missing):>8d}")
        for accession, side, entry, chain, why in missing[:20]:
            add(f"    {accession:<10s} {side:<6s} {entry} {chain:<3s} {why}")
        add()
    pathlib.Path(out_path).write_text("\n".join(out) + "\n")
    return out


def run(args):
    units = [r for r in read_rows(args.antigens) if r["subset"] == args.subset]
    if args.limit:
        units = units[:args.limit]
    rows, missing = rows_for(units, args.cache)
    with open(args.table, "w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(("accession", "side", "pdb", "chain", "residues", "rho"))
        for row in rows:
            out.writerow((row["accession"], row["side"], row["pdb"],
                          row["chain"], row["residues"],
                          f"{row['rho']:.4f}"))
    for text in report(rows, missing, args.out):
        print(text)
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--antigens", required=True)
    ask.add_argument("--subset", default=SUBSET)
    ask.add_argument("--cache", nargs="+", required=True)
    ask.add_argument("--table", required=True)
    ask.add_argument("--out", required=True)
    ask.add_argument("--limit", type=int, default=0)
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
