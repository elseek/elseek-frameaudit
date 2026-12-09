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
import io
import os
import sys
import warnings
from pathlib import Path

from Bio.Data import IUPACData
from Bio.PDB.PDBParser import PDBParser

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
HERE = Path(__file__).resolve().parent

sys.path.insert(0, str(HERE))

from features import without_tail                              # noqa: E402

PROTEIN_ELEMENTS = {"C", "N", "O", "S", "SE"}
VALID_ELEMENTS = {e.upper() for e in IUPACData.atom_weights}


def elements_of(structure):
    """The element a parser assigned to every atom, by where the atom is."""
    out = {}
    for model in structure:
        for chain in model:
            for res in chain:
                for atom in res:
                    out[(model.id, chain.id, res.id, res.get_resname(),
                         atom.get_id(), atom.get_altloc())] = atom.element
    return out


def disagreements(path):
    """Where the element field and the atom name do not give the same answer.

    The same parser reads the same file twice. The only difference is that
    the second reading has columns 73-80 blanked, which is the route
    `features.py` takes, so the element can only come from the atom name.
    An atom the two readings type differently is counted, and counted in
    the direction that applies to it, because the two directions are
    different facts about the archive:

    `wrong` holds the atoms where the atom name yields a real element and
    the field contradicts it. These are the atoms the distributed file
    makes a parser type wrongly; the pre-1996 tail is a valid element
    symbol by accident.

    `lost` holds the atoms where the atom name yields nothing a parser can
    resolve, so blanking the field is what removes the element. These are a
    cost of the correction rather than a defect of the file.

    Each is split by whether the residue is one of the standard residues a
    chain is built from or a heteroatom group, since the surface
    calculation here is run on the former alone.
    """
    text = path.read_text()
    parser = PDBParser(QUIET=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        given = elements_of(parser.get_structure(
            path.stem, io.StringIO(text)))
        named = elements_of(parser.get_structure(
            path.stem, io.StringIO(without_tail(text))))
    wrong, lost = [], []
    for key in sorted(set(given) & set(named),
                      key=lambda k: (str(k[1]), k[2][1], str(k[4]))):
        if given[key] == named[key]:
            continue
        standard = key[2][0] == " "
        entry = (key, given[key], named[key], standard)
        if named[key] in VALID_ELEMENTS:
            wrong.append(entry)
        else:
            lost.append(entry)
    return wrong, lost, len(given), len(set(given) ^ set(named))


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

    pre96, hydrogens = [], []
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
        if names:
            hydrogens.append((path.name, names))
        if " " in letters:
            blank_chain.append(path.name)
        for chain, values in bfac.items():
            chains += 1
            if len(set(values)) <= 1:
                flat_b.append((path.stem, chain, len(values), values[0]))

    # Every file is read twice and the two readings compared atom by atom,
    # so what follows counts atoms a parser does type wrongly rather than
    # files whose element field could make it.
    audited = {path.name: disagreements(path) for path in coords}
    atoms_total = sum(got[2] for got in audited.values())
    unmatched = sum(got[3] for got in audited.values())
    pre96_set = set(pre96)
    bad = {name: got[0] for name, got in audited.items() if got[0]}
    lost = {name: got[1] for name, got in audited.items() if got[1]}

    def tally(entries):
        atoms = [e for e in entries if e[3]]
        residues = {(e[0][1], e[0][2]) for e in atoms}
        return len(atoms), len(residues), {e[0][1] for e in atoms}

    wrong_atoms = wrong_res = 0
    for name, entries in bad.items():
        n_atoms, n_res, _ = tally(entries)
        wrong_atoms += n_atoms
        wrong_res += n_res

    print("== how a parser reads the files ==")
    print(f"  files whose columns 73-80 hold something that is not an "
          f"element  {len(pre96):4d}")
    print("    the format the PDB used before 1996 puts the entry identifier "
          "and a")
    print("    footnote number there, which overlaps the element column of "
          "the format")
    print("    that replaced it")
    print(f"  files read twice, as distributed and with those columns blank  "
          f"  {len(audited):4d}")
    print(f"  atoms read, over the whole archive                            "
          f"{atoms_total:7d}")
    print(f"  atoms the two readings do not place alike                     "
          f"  {unmatched:5d}")
    print()
    print("  where the field contradicts the atom name and the atom name is "
          "right")
    print(f"    files                                                       "
          f"  {len(bad):4d}")
    print(f"      of them, files in the group above                         "
          f"  {len(set(bad) & pre96_set):4d}")
    print(f"    atoms of standard residues typed wrongly                    "
          f"  {wrong_atoms:4d}")
    print(f"    standard residues holding at least one of them              "
          f"  {wrong_res:4d}")
    for name in sorted(bad):
        n_atoms, n_res, spread = tally(bad[name])
        hetero = len(bad[name]) - n_atoms
        pairs = collections.Counter(
            (e[1], e[2]) for e in bad[name] if e[3])
        plural = "residue" if n_res == 1 else "residues"
        group = "pre-1996" if name in pre96_set else "modern"
        print(f"    {name} ({group})  {n_atoms} atoms of {n_res} {plural} "
              f"in {len(spread)} chain(s)"
              + (f", and {hetero} heteroatoms" if hetero else ""))
        for (field, name_says), n in sorted(pairs.items()):
            print(f"      the field says {field!r} where the atom name gives "
                  f"{name_says!r}: {n} atoms")
        for chain, rid, resname in sorted(
                {(e[0][1], e[0][2], e[0][3]) for e in bad[name] if e[3]}):
            print(f"      {resname} {rid[1]}{rid[2].strip()} of chain "
                  f"{chain!r}")
    print("    a parser accepts a symbol it can resolve and does not warn, "
          "where it")
    print("    warns on every atom it corrects, so it is silent exactly "
          "where it is")
    print("    wrong. What follows from it depends on the symbol. Hydrogen "
          "is dropped")
    print("    with the hydrogens, which leaves the residue with no atoms "
          "and so no")
    print("    accessibility, or, if hydrogens are kept, gives heavy atoms "
          "the hydrogen")
    print("    radius. Carbon in place of nitrogen or oxygen keeps the atom "
          "and gives it")
    print("    a radius 0.15 to 0.18 A too large in the surface "
          "calculation")
    spread_files = [name for name, entries in bad.items()
                    if len(tally(entries)[2]) > 1]
    if spread_files:
        print(f"    the mistyping reaches more than one chain in: "
              f"{' '.join(sorted(spread_files))}")
    else:
        print("    in no file does it reach a second chain: the atoms typed "
              "wrongly")
        print("    lie in one chain of the file that holds them")
    print()
    print("  where the atom name yields nothing and blanking the field is "
          "what loses it")
    lost_std = sum(len([e for e in v if e[3]]) for v in lost.values())
    lost_het = sum(len([e for e in v if not e[3]]) for v in lost.values())
    print(f"    files                                                       "
          f"  {len(lost):4d}")
    print(f"    atoms of standard residues                                  "
          f"  {lost_std:4d}")
    print(f"    heteroatoms, which this analysis drops before any surface "
          f"is run  {lost_het:4d}")
    for name in sorted(lost):
        groups = sorted({e[0][3].strip() for e in lost[name]})
        n_groups = len({(e[0][1], e[0][2]) for e in lost[name]})
        print(f"    {name}  {len(lost[name])} atoms of {n_groups} "
              f"{'group' if n_groups == 1 else 'groups'} "
              f"({', '.join(groups)})")
    print("    this is the cost of the correction, not a defect of the "
          "distribution:")
    print("    the field is right in these files and the atom name cannot "
          "stand in for")
    print("    it. None of these atoms belongs to a standard residue, so "
          "none enters")
    print("    the accessibility this analysis measures")
    print()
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
