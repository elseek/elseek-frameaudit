# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The bound-against-free difference, read within one refinement protocol.

A temperature factor is the output of a refinement, not an observation, so
the difference this work reports between a bound and an antibody-free reading
could in principle follow from the two entries having been refined
differently rather than from the antibody. The objection is answerable
because the protocol is recorded: `refine_fetch.py` reads it from each
entry's header, and this script joins it to the pairs and reports the
difference within each stratum.

The difference reported here is the one `freetable.py` reports for the whole
comparable set, taken per antigen from `freetable_per_antigen.tsv`: the
stratified AUC of the normalized B factor read from the antibody-free
structure less the same quantity read from the complex. Nothing is
recomputed; the strata are the only thing this script adds. Intervals are
`featscore.cluster_mean`'s, clustered on the accession, as everywhere else in
this work.
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from episieve import featscore                                 # noqa: E402

#: A stratum is read only when it holds this many pairs. Below it the
#: interval is wider than the difference it is meant to bound.
FEWEST = 12

#: The programs named often enough to carry a stratum of their own.
NAMED = ("PHENIX", "REFMAC", "BUSTER", "CNS", "X-PLOR")

XRAY = "X-RAY DIFFRACTION"


def inventory(path):
    """What each entry's header says, keyed by entry."""
    out = {}
    for row in csv.DictReader(path.open(encoding="utf-8"), delimiter="\t"):
        out[row["pdb"].lower()] = {
            "program": row["program"] or None,
            "tls": row["tls"] == "yes",
            "aniso": row["aniso"] == "yes",
            "method": row["method"] or None,
        }
    return out


def pairs(table, said):
    """Every comparable pair, with the protocol of each of its two entries."""
    out = []
    for row in csv.DictReader(table.open(encoding="utf-8"), delimiter="\t"):
        if row["subset"] != "every comparable antigen":
            continue
        row["gap"] = float(row["auc_free"]) - float(row["auc_bound"])
        row["one"] = said.get(row["pdb"].lower(), {})
        row["other"] = said.get(row["ref_pdb"].lower(), {})
        out.append(row)
    return out


def difference(part):
    """The mean difference over a stratum, with its cluster-robust interval."""
    return featscore.cluster_mean([r["gap"] for r in part],
                                  [r["accession"] for r in part])


def line(name, part):
    if len(part) < FEWEST:
        print(f"  {name:<40} {len(part):>5}   too few to read")
        return
    out = difference(part)
    print(f"  {name:<40} {len(part):>5}   {out['mean']:+.4f}   "
          f"{out['lo']:+.4f} to {out['hi']:+.4f}")


def same_program(row):
    return bool(row["one"].get("program")) and \
        row["one"]["program"] == row["other"].get("program")


def both_named(row):
    return bool(row["one"].get("program")) and bool(row["other"].get("program"))


def report(found):
    whole = difference(found)
    print(f"pairs {len(found)}   accessions {whole['clusters']}")
    print("quantity: AUC of the normalized B factor read from the "
          "antibody-free")
    print("structure less the same quantity read from the complex")
    print()
    print("  stratum                                  pairs   difference"
          "   95% CI")
    line("every pair", found)
    print()
    print("  the refinement program")
    line("the same program in both entries",
         [r for r in found if same_program(r)])
    line("a different program in each",
         [r for r in found if both_named(r) and not same_program(r)])
    for name in NAMED:
        line(f"both refined in {name}",
             [r for r in found if r["one"].get("program") == name
              and r["other"].get("program") == name])
    print()
    print("  the displacement model")
    line("TLS in neither entry",
         [r for r in found if not r["one"].get("tls")
          and not r["other"].get("tls")])
    line("TLS in both entries",
         [r for r in found if r["one"].get("tls") and r["other"].get("tls")])
    line("TLS in one entry only",
         [r for r in found
          if bool(r["one"].get("tls")) != bool(r["other"].get("tls"))])
    line("anisotropic B in neither",
         [r for r in found if not r["one"].get("aniso")
          and not r["other"].get("aniso")])
    line("anisotropic B in both",
         [r for r in found if r["one"].get("aniso")
          and r["other"].get("aniso")])
    print()
    print("  matched on protocol")
    line("same program, same TLS, both X-ray",
         [r for r in found if same_program(r)
          and bool(r["one"].get("tls")) == bool(r["other"].get("tls"))
          and r["one"].get("method") == XRAY
          and r["other"].get("method") == XRAY])
    print()
    print("  how the two entries of a pair were refined")
    print(f"    program named in both   {sum(both_named(r) for r in found)}")
    for key, n in Counter((r["one"].get("program"), r["other"].get("program"))
                          for r in found).most_common(6):
        bound, free = (k or "not named" for k in key)
        print(f"    {bound:>10} / {free:<10}  {n:>5}")


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--table", type=Path,
                     default=HERE / "freetable_per_antigen.tsv")
    ask.add_argument("--inventory", type=Path,
                     default=HERE / "refine_inventory.tsv")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    report(pairs(args.table, inventory(args.inventory)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
