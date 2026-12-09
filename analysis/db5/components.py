# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""One row per side of every Docking Benchmark 5.5 case.

The benchmark names each case as ``PDBID_receptorchains:ligandchains`` and
gives, for each side, the entry its unbound coordinates came from. Both are
read off the benchmark's own table, which is also where the category and the
difficulty class come from: neither is re-derived here, because a benchmark
whose classification the user redefines is no longer the published benchmark.

An unbound identifier takes one of three shapes. ``1FGN_LH`` names chains L
and H of entry 1FGN. ``3LZT`` or ``3LZT_`` names an entry whose author chain
identifier is blank, which old-format files carry and which the benchmark
reproduces as a blank column; the chain has to be resolved from the entry.
``1J0S_A(6)`` names model 6 of an NMR ensemble, which changes the coordinates
chosen but not which chains are present.

The multimer note is carried through verbatim. Where it is not empty the
benchmark built the unbound coordinates itself from a smaller deposited
entity, so those coordinates are partly a model and the case is excluded from
the main analysis by `../../docs/db5_design.md`.
"""
import argparse
import csv
import json
import re
import sys

UNBOUND = re.compile(r"^([0-9A-Za-z]{4})(?:_([A-Za-z0-9]*))?(?:\((\d+)\))?$")


def parse_unbound(text):
    m = UNBOUND.match(text.strip())
    if not m:
        return None
    return m.group(1).upper(), (m.group(2) or ""), (m.group(3) or "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table", help="unbound.json from the benchmark page")
    ap.add_argument("cases", help="cases_bm55.tsv with arm and difficulty")
    ap.add_argument("out")
    args = ap.parse_args()

    rows = json.load(open(args.table))
    meta = {}
    with open(args.cases) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            meta[rec["case"].replace(" *", "").strip()] = rec

    out = []
    for r in rows:
        case = r["case"]
        info = meta.get(case)
        if info is None:
            print("no arm/difficulty for", case, file=sys.stderr)
            continue
        bound_pdb, sides = case.split("_", 1)
        rchains, lchains = sides.split(":")
        for side, chains, field, name in (
                ("receptor", rchains, r["r_unbound"], r["r_name"]),
                ("ligand", lchains, r["l_unbound"], r["l_name"])):
            parsed = parse_unbound(field)
            if parsed is None:
                print("unparsable unbound id", case, side, field,
                      file=sys.stderr)
                continue
            pdb, uchains, model = parsed
            out.append({
                "case": case, "arm": info["arm"],
                "category": info["category"],
                "difficulty": info["difficulty"],
                "scop_redundant": int(bool(r["scop_redundant"])),
                "side": side,
                "bound_pdb": bound_pdb.upper(), "bound_chains": chains,
                "unbound_pdb": pdb, "unbound_chains": uchains,
                "nmr_model": model, "name": name,
                "irmsd": r["irmsd"], "dasa": r["dasa"],
                "multimer": r["multimer"],
            })

    fields = list(out[0])
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(len(out), "components;",
          len({r["unbound_pdb"] for r in out}), "distinct unbound entries",
          file=sys.stderr)


if __name__ == "__main__":
    main()
