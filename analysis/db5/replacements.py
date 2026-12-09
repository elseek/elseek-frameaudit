# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Is a replacement entry the same data the benchmark distributed?

Sequence identity is not enough: a superseding entry can be a re-refinement
of the same crystal or a different experiment altogether, and both keep the
sequence. The benchmark's unbound files were rigid-body superimposed onto the
bound complex, which moves coordinates and leaves displacement parameters
untouched, so equal B-factors residue for residue mean the same refinement
and unequal ones mean different data. That is the test used here.

Importable: `obsolete.py` runs the same comparison over every obsolete entry
in the benchmark.
"""
import argparse
import difflib
import io
import os
import statistics
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import complexes, structure                        # noqa: E402

#: The work directory every script here shares; analysis/README.md gives its
#: layout. Overridden by EPISIEVE_WORK.
ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
THREE = complexes.THREE_TO_ONE

#: The two entries PDBe no longer serves, with the successor it names, and
#: the case, side and chain whose unbound coordinates came from each.
OBSOLETE = (("4IZ7", "r", "1ERK", "5UMO", "A"),
            ("5CBA", "l", "4ZAI", "7JNY", "A"))


def pdb_ca(path, chain):
    """One record per residue of one chain: number, residue letter, B-factor.

    The first occurrence of a residue number wins, so an alternate location
    does not enter twice.
    """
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


def cif_ca(cif_text, chain):
    """The same, from an mmCIF."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser

        st = MMCIFParser(QUIET=True).get_structure(
            "entry", io.StringIO(cif_text))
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


def compare(dist, rep):
    """How far the replacement is from the coordinates that were distributed.

    ``same_refinement`` is the verdict: the sequence and the residue numbering
    agree and most B-factors agree to within 0.005 of an A squared, which only
    the same refinement produces.
    """
    sm = difflib.SequenceMatcher(None, [d[1] for d in dist],
                                 [r[1] for r in rep])
    aligned = sum(b.size for b in sm.get_matching_blocks())
    by_num = {r[0]: r for r in rep}
    shared = [(d, by_num[d[0]]) for d in dist if d[0] in by_num]
    same_aa = sum(1 for d, r in shared if d[1] == r[1])
    diffs = [abs(d[2] - r[2]) for d, r in shared]
    exact = sum(1 for x in diffs if x < 0.005)
    out = {
        "n_distributed": len(dist), "n_replacement": len(rep),
        "aligned": aligned,
        "shared_numbers": len(shared), "same_residue_type": same_aa,
        "bfactor_identical": exact,
        "bfactor_share": (exact / len(shared)) if shared else float("nan"),
        "bfactor_median_diff": statistics.median(diffs) if diffs else
        float("nan"),
        "bfactor_max_diff": max(diffs) if diffs else float("nan"),
    }
    out["same_refinement"] = bool(
        shared and same_aa == len(shared) and out["bfactor_share"] >= 0.5)
    return out


def report(dist, rep, old, new, label):
    c = compare(dist, rep)
    print(f"=== {old} obsolete, superseded by {new}: {label}")
    print(f"  residues: distributed {c['n_distributed']}, "
          f"{new} {c['n_replacement']}")
    print(f"  aligned residues {c['aligned']}; unaligned "
          f"{c['n_distributed'] - c['aligned']} distributed / "
          f"{c['n_replacement'] - c['aligned']} {new}")
    print(f"  residue numbers shared {c['shared_numbers']} of "
          f"{c['n_distributed']}; same residue type at "
          f"{c['same_residue_type']}")
    if c["shared_numbers"]:
        print(f"  CA B-factor identical at {c['bfactor_identical']} of "
              f"{c['shared_numbers']} ({100 * c['bfactor_share']:.1f}%); "
              f"median |difference| {c['bfactor_median_diff']:.2f}, "
              f"max {c['bfactor_max_diff']:.2f}")
    print(f"  same refinement: {'yes' if c['same_refinement'] else 'no'}")
    print()
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--structures",
                    default=str(ROOT / "db5" / "benchmark5.5" / "structures"))
    ap.add_argument("--cache", default=str(ROOT / "db5" / "cif"))
    args = ap.parse_args()

    for case, side, old, new, chain in OBSOLETE:
        name = f"{case}_{side}_u.pdb"
        dist = pdb_ca(Path(args.structures) / name, "A")
        cif = structure.fetch_cif(new, args.cache, require_sifts=False)
        report(dist, cif_ca(cif, chain), old, new, f"{name} chain {chain}")


if __name__ == "__main__":
    main()
