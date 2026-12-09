# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Is the replacement entry the same data the benchmark distributed?

Sequence identity is not enough: a superseding entry can be a different
crystal. The distributed files were superimposed onto the bound complex, so
raw coordinates cannot be compared, but a rigid-body superposition does not
touch displacement parameters. Equal B-factors, residue for residue, mean the
same refinement; different ones mean a different experiment.
"""
import argparse
import difflib
import os
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import structure, complexes                        # noqa: E402

#: The work directory every script here shares; analysis/README.md gives its
#: layout. Overridden by EPISIEVE_WORK.
ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
THREE = complexes.THREE_TO_ONE

#: Each obsolete entry with the successor PDBe names for it, the case and side
#: whose unbound coordinates came from it, and the chain to compare.
OBSOLETE = (("4IZ7", "r", "1ERK", "5UMO", "A"),
            ("5CBA", "l", "4ZAI", "7JNY", "A"))


def pdb_ca(path, chain):
    seen, out = set(), []
    for line in open(path, errors="replace"):
        if line[:4] != "ATOM" or line[12:16].strip() != "CA":
            continue
        if line[21] != chain:
            continue
        key = line[22:27]
        if key in seen:
            continue
        seen.add(key)
        out.append((key.strip(), THREE.get(line[17:20].strip().upper(), "X"),
                    float(line[60:66])))
    return out


def cif_ca(cif, chain):
    import io
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser
        st = MMCIFParser(QUIET=True).get_structure("e", io.StringIO(cif))
    out = []
    for ch in next(iter(st)):
        if ch.id != chain:
            continue
        for res in ch:
            if res.get_resname() not in THREE or "CA" not in res:
                continue
            out.append((str(res.id[1]) + res.id[2].strip(),
                        THREE[res.get_resname()],
                        float(res["CA"].get_bfactor())))
    return out


ap = argparse.ArgumentParser()
ap.add_argument("--structures",
                default=str(ROOT / "db5" / "benchmark5.5" / "structures"))
ap.add_argument("--cache", default=str(ROOT / "db5" / "cif"))
args = ap.parse_args()
S, CACHE = args.structures, args.cache

for case, side, old, new, chain in OBSOLETE:
    dist = pdb_ca(f"{S}/{case}_{side}_u.pdb", "A")
    cif = structure.fetch_cif(new, CACHE, require_sifts=False)
    rep = cif_ca(cif, chain)
    print(f"=== {old} obsolete, superseded by {new}: "
          f"{case}_{side}_u.pdb chain A")
    print(f"  residues: distributed {len(dist)}, {new} {len(rep)}")

    sm = difflib.SequenceMatcher(None, [d[1] for d in dist],
                                 [r[1] for r in rep])
    aligned = sum(b.size for b in sm.get_matching_blocks())
    print(f"  aligned residues {aligned}, sequence identity over them 100% "
          f"by construction; unaligned "
          f"{len(dist) - aligned} distributed / {len(rep) - aligned} {new}")

    # Residue numbers are the other cross-check: a re-refinement keeps them.
    by_num = {r[0]: r for r in rep}
    shared = [(d, by_num[d[0]]) for d in dist if d[0] in by_num]
    same_aa = sum(1 for d, r in shared if d[1] == r[1])
    print(f"  residue numbers shared {len(shared)} of {len(dist)}; "
          f"same residue type at {same_aa}")
    if shared:
        exact = sum(1 for d, r in shared if abs(d[2] - r[2]) < 0.005)
        diffs = [abs(d[2] - r[2]) for d, r in shared]
        print(f"  CA B-factor identical at {exact} of {len(shared)} "
              f"({100.0 * exact / len(shared):.1f}%); "
              f"median |difference| {statistics.median(diffs):.2f}, "
              f"max {max(diffs):.2f}")
    print()
