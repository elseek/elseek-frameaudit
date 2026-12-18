# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""What the deposition says about how each entry's B factors were refined.

The bound-against-free comparison reads a temperature factor from two
structures of one antigen, and a reader is right to ask whether the two were
refined the same way. A B factor is not an observation; it is the output of a
refinement, and the program, the displacement model and the choice of TLS all
leave their mark on it. If the entries solved with an antibody were refined
differently from the entries solved without one, the difference this work
reports could follow from the protocol rather than from the antibody.

The header of an mmCIF entry carries that protocol. This script reads one
header per entry and writes `refine_inventory.tsv`, which `refinement.py`
then joins to the pairs. The inventory is kept in the repository so that the
comparison can be repeated without the network.
"""
import argparse
import csv
import re
import sys
import time
import urllib.request
from pathlib import Path

HEADER = "https://files.rcsb.org/header/{}.cif"

#: Programs that refine a macromolecular model. The one a deposition names
#: sets, among other things, how its displacement parameters were restrained.
PROGRAMS = ("REFMAC", "SERVALCAT", "PHENIX", "BUSTER", "CNS", "CNX", "X-PLOR",
            "SHELX", "TNT", "PROLSQ", "NUCLSQ", "EREF", "MAIN", "ISOLDE",
            "ROSETTA", "DIRDIF", "RESTRAIN", "ARP/WARP")

#: mmCIF writes a value it does not have as a full stop or a question mark.
MISSING = (".", "?")

FIELDS = ("pdb", "program", "tls", "aniso", "b_iso_mean", "resolution",
          "method")


def header(pdb, cache, tries=3, pause=2.0):
    """The entry's header, from the cache when it is already there."""
    keep = cache / f"{pdb}.cif"
    if keep.exists() and keep.stat().st_size > 400:
        return keep.read_text(encoding="utf-8", errors="replace")
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(HEADER.format(pdb.upper()),
                                        timeout=30) as fh:
                text = fh.read().decode("utf-8", errors="replace")
        except Exception as exc:                      # noqa: BLE001
            if attempt == tries - 1:
                print(f"  {pdb}: {type(exc).__name__}", file=sys.stderr)
                return ""
            time.sleep(pause)
            continue
        keep.write_text(text, encoding="utf-8")
        return text
    return ""


def number(text, name):
    """A numeric field of the header, or None where it is not recorded."""
    found = re.search(re.escape(name) + r"\s+(\S+)", text)
    if not found or found.group(1) in MISSING:
        return None
    try:
        return float(found.group(1))
    except ValueError:
        return None


def protocol(text):
    """How this model's displacement parameters were refined."""
    out = dict.fromkeys(FIELDS[1:])
    if not text:
        return out
    out["tls"] = "pdbx_refine_tls" in text
    out["aniso"] = number(text, "_refine.aniso_B[1][1]") is not None
    out["b_iso_mean"] = number(text, "_refine.B_iso_mean")
    out["resolution"] = number(text, "_refine.ls_d_res_high")
    said = re.search(r"_refine\.pdbx_refine_id\s+'?([^'\n]+?)'?\s*$", text,
                     re.M)
    if said and said.group(1).strip() not in MISSING:
        out["method"] = said.group(1).strip()
    for line in text.splitlines():
        if not re.search(r"\brefinement\b", line, re.I):
            continue
        for name in PROGRAMS:
            if re.search(re.escape(name), line, re.I):
                out["program"] = name.upper()
                break
        if out["program"]:
            break
    return out


def entries(table):
    """Every entry named on either side of a pair."""
    rows = list(csv.DictReader(table.open(encoding="utf-8"), delimiter="\t"))
    pairs = [r for r in rows if r["subset"] == "every comparable antigen"]
    return pairs, sorted({r["pdb"].lower() for r in pairs}
                         | {r["ref_pdb"].lower() for r in pairs})


def written(pdb, found):
    return [pdb,
            found["program"] or "",
            "yes" if found["tls"] else "no",
            "yes" if found["aniso"] else "no",
            "" if found["b_iso_mean"] is None else f"{found['b_iso_mean']:g}",
            "" if found["resolution"] is None else f"{found['resolution']:g}",
            found["method"] or ""]


def parser():
    here = Path(__file__).resolve().parent
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--table", type=Path,
                     default=here / "freetable_per_antigen.tsv",
                     help="the per-antigen table the pairs are read from")
    ask.add_argument("--out", type=Path, default=here / "refine_inventory.tsv")
    ask.add_argument("--cache", type=Path, default=here / ".headers",
                     help="where the fetched headers are kept")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.cache.mkdir(parents=True, exist_ok=True)
    pairs, ids = entries(args.table)
    print(f"{len(pairs)} paired antigens, {len(ids)} distinct entries")
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        out = csv.writer(fh, delimiter="\t", lineterminator="\n")
        out.writerow(FIELDS)
        for n, pdb in enumerate(ids, 1):
            out.writerow(written(pdb, protocol(header(pdb, args.cache))))
            if n % 200 == 0:
                print(f"  {n} of {len(ids)}")
    print(f"written to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
