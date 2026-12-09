# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""What the distributed benchmark archive contains, counted rather than assumed.

Every figure the write-up gives about the coordinate files themselves comes
from here, so that a reader can regenerate it instead of taking it on trust.
None of it is a criticism of the benchmark, which has been maintained for two
decades and is the reason this measurement is possible at all. It is the
information a reader needs in order to know what was measured: which cases the
published table still lists, which files a standard parser reads wrongly, and
for how many chains the displacement parameter does not exist.
"""
import argparse
import collections
import csv
import os
from pathlib import Path

from Bio.Data import IUPACData

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
HERE = Path(__file__).resolve().parent

PROTEIN_ELEMENTS = {"C", "N", "O", "S", "SE"}
VALID_ELEMENTS = {e.upper() for e in IUPACData.atom_weights}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--structures", type=Path,
                    default=ROOT / "db5" / "structures")
    ap.add_argument("--components", type=Path,
                    default=HERE / "components_bm55.tsv")
    args = ap.parse_args()

    everything = sorted(p.name for p in args.structures.iterdir())
    apple = [n for n in everything if n.startswith("._")]
    coords = sorted(p for p in args.structures.glob("[0-9A-Za-z]???_?_?.pdb"))
    alternates = [n for n in everything
                  if n.endswith(".pdb.2") and not n.startswith("._")]
    prefixes = sorted({p.stem.split("_")[0] for p in coords})

    with open(args.components, newline="") as fh:
        table = list(csv.DictReader(fh, delimiter="\t"))
    cases = sorted({r["case"] for r in table})
    listed = {r["case"].split("_")[0].upper() for r in table}
    # The archive's own four-character prefix differs from the entry code
    # wherever one entry gives more than one case, so a prefix counts as
    # listed when the code it was derived from is in the table.
    retired = [p for p in prefixes
               if p not in listed and p[1:] not in {c[1:] for c in listed}]

    print("== the archive ==")
    print(f"  files in the directory          {len(everything):6d}")
    print(f"    coordinate files              {len(coords):6d}")
    print(f"    alternate unbound files       {len(alternates):6d}"
          f"   {' '.join(alternates)}")
    print(f"    AppleDouble metadata files    {len(apple):6d}"
          "   a macOS artefact of the archive, not data")
    print(f"  cases with coordinate files     {len(prefixes):6d}")
    print(f"  cases in the published 5.5 table{len(cases):6d}")
    print(f"  cases the archive keeps and the table no longer lists "
          f"{len(retired):3d}")
    print(f"    {' '.join(retired)}")
    print("    the table's revision note gives the reason: the former AB "
          "category,")
    print("    antibody-antigen complexes without unbound antibodies, was "
          "removed,")
    print("    together with 1BVK and 1BGX. Their files are still "
          "distributed.")
    print()

    pre96, mislabelled, hydrogens = [], [], []
    hetatm = glx = 0
    blank_chain, chains = [], 0
    flat_b = []
    for path in coords:
        text = path.read_text()
        tail, elems = set(), set()
        names = 0
        bfac = collections.defaultdict(list)
        letters = set()
        for line in text.splitlines():
            if line.startswith("HETATM"):
                hetatm += 1
                continue
            if not line.startswith("ATOM"):
                continue
            if line[17:20] == "GLX":
                glx += 1
            letters.add(line[21])
            name = line[12:16].strip()
            first = next((c for c in name if c.isalpha()), "")
            if first in ("H", "D"):
                names += 1
            if len(line) > 72:
                tail.add(line[72:80].rstrip())
                elems.add(line[76:78].strip())
            if name == "CA":
                try:
                    bfac[line[21]].append(float(line[60:66]))
                except ValueError:
                    pass
        wrong = {e for e in elems if e and e not in PROTEIN_ELEMENTS}
        if wrong:
            pre96.append(path.name)
            taken = wrong & VALID_ELEMENTS
            if taken:
                # A symbol a parser accepts is used as given, so count the
                # atoms it is given for and the residues they belong to: the
                # rest of the file warns and falls back on the atom name.
                hit = [line for line in text.splitlines()
                       if line.startswith("ATOM")
                       and line[76:78].strip() in taken]
                where = sorted({(line[21], line[22:27].strip(), line[17:20])
                                for line in hit})
                mislabelled.append((path.name, sorted(taken), len(hit), where))
        if names:
            hydrogens.append((path.name, names))
        if " " in letters:
            blank_chain.append(path.name)
        for chain, values in bfac.items():
            chains += 1
            if len(set(values)) <= 1:
                flat_b.append((path.stem, chain, len(values), values[0]))

    print("== how a parser reads the files ==")
    print(f"  files whose columns 73-80 hold something that is not an "
          f"element  {len(pre96):4d}")
    print("    the format the PDB used before 1996 puts the entry identifier "
          "and a")
    print("    footnote number there, which overlaps the element column of "
          "the format")
    print("    that replaced it")
    print(f"  of those, files where that text is a valid element symbol      "
          f"    {len(mislabelled):4d}")
    for name, what, n_atoms, where in mislabelled:
        plural = "residue" if len(where) == 1 else "residues"
        print(f"    {name}  reads as {','.join(what)} for {n_atoms} atoms of "
              f"{len(where)} {plural}:")
        for chain, number, resname in where:
            print(f"      {resname} {number} of chain {chain!r}")
        print("      a parser accepts the symbol and does not warn, where it "
              "warns on")
        print("      every atom it corrects. Dropping hydrogens leaves the "
              "residue with no")
        print("      atoms and no accessibility; keeping them gives heavy "
              "atoms the")
        print("      hydrogen radius in a surface calculation")
    print(f"  files holding a hydrogen by atom name                          "
          f"    {len(hydrogens):4d}")
    print(f"  files with a blank chain identifier                            "
          f"    {len(blank_chain):4d}")
    print(f"  HETATM lines, kept by the benchmark and dropped here           "
          f"  {hetatm:6d}")
    print(f"  GLX atom lines, which no standard residue table maps           "
          f"  {glx:6d}")
    print()

    print("== where the displacement parameter does not exist ==")
    kinds = collections.Counter(n[0][-3:] for n in flat_b)
    print(f"  chains in the archive                      {chains:5d}")
    print(f"  chains whose CA B column holds one value   {len(flat_b):5d}")
    print("    by file: " + "  ".join(f"{k} {v}" for k, v in
                                      sorted(kinds.items())))
    print("    a within-chain z score needs a spread, so `bfactor_z` is not")
    print("    defined for these chains and they leave that comparison "
          "while")
    print("    staying in every other")
    for stem, chain, n, value in sorted(flat_b)[:60]:
        print(f"    {stem:<12}{chain!r:>5}  residues {n:4d}  value {value:7.2f}")


if __name__ == "__main__":
    main()
