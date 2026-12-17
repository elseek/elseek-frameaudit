"""The antigen chain of each entry as the coordinate file GraphPPIS expects.

GraphPPIS ships reading a PDB-format file and extracting the chain with its own
`getchain.pl`, which applies the tool's own conventions: one model, no
hydrogens, one alternate location, selenomethionine read as methionine. Those
are left to it. What this file does is the step before: it writes the antigen
chain of the PDBe entry, and nothing else, as a PDB-format file, so that the
chain the tool extracts is the chain the measurement means and carries the
author numbering the residue mapping is built on.

Eight of the 777 chains carry an author chain identifier of more than one
character, which the format cannot hold. Those are written under a single
character and the original is kept beside the file, so the mapping back is not
lost.
"""
import json
import os
import sys
import warnings

from Bio.PDB import MMCIFParser, PDBIO, Select

CACHE = os.environ["MEASURE_CACHE"]
APO = os.path.join(CACHE, "apo_updated")
OUT = os.path.join(CACHE, "gppis_chains")


class OneChain(Select):
    def __init__(self, chain_id):
        self.chain_id = chain_id

    def accept_model(self, model):
        return model.id == 0

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        """Leave out a component whose code the format cannot hold.

        The newer chemical-component codes are five characters long and belong
        to ligands and other non-polymer components. `getchain.pl` keeps only
        `ATOM` records, besides the selenomethionine and modified-cysteine
        substitutions it makes itself, all of which carry three-character
        codes, so a component left out here is one the tool would have dropped
        on reading the file.
        """
        return len(residue.get_resname().strip()) <= 3


def write_chain(pdb, chain):
    """The chain as a PDB file; returns its path and the identifier written."""
    os.makedirs(OUT, exist_ok=True)
    out = os.path.join(OUT, "%s_%s.pdb" % (pdb, chain))
    written = chain if len(chain) == 1 else "A"
    if os.path.exists(out) and os.path.getsize(out) > 200:
        return out, written, "cached"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        structure = MMCIFParser(QUIET=True).get_structure(
            pdb, os.path.join(APO, "%s_updated.cif" % pdb))
    try:
        obj = structure[0][chain]
    except KeyError:
        return None, written, "chain not in the entry"
    if written != chain:
        obj.id = written
    io = PDBIO()
    io.set_structure(structure)
    try:
        io.save(out, OneChain(written), preserve_atom_numbering=False)
    except Exception as exc:                                   # noqa: BLE001
        return None, written, "%s: %s" % (type(exc).__name__, exc)
    if os.path.getsize(out) < 200:
        return None, written, "nothing written"
    return out, written, "ok"


def renumber(path):
    """Number the residues of a written chain 1..N, and return what they were.

    GraphPPIS reads a new residue where the number in columns 23-26 changes and
    does not look at the insertion code, so on a chain that carries one it
    counts two residues as one while DSSP counts both, and the two lengths no
    longer agree. Numbering the file's residues in the order they appear makes
    the tool's own rule read every residue exactly once. No coordinate, atom or
    residue name is touched, and the author numbering is returned so that the
    scores can be put back on the residues they belong to.
    """
    keys, index = [], {}
    lines = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            key = (line[22:26], line[26])
            if key not in index:
                keys.append(key)
                index[key] = len(keys)
            line = line[:22] + "%4d " % index[key] + line[27:]
        lines.append(line)
    with open(path, "w") as fh:
        fh.writelines(lines)
    out = []
    for number, code in keys:
        try:
            out.append([int(number.strip()), code if code.strip() else " "])
        except ValueError:
            out.append([None, code])
    return out


def main():
    rows = [json.loads(l) for l in
            open(os.path.join(CACHE, "measure_set.jsonl"))]
    want = []
    seen = set()
    for r in rows:
        for side in ("bound", "free"):
            key = (r["%s_pdb" % side], r["%s_chain" % side])
            if key not in seen:
                seen.add(key)
                want.append(key)
    print("chains to write: %d" % len(want))

    index, bad = [], []
    for i, (pdb, chain) in enumerate(want, 1):
        path, written, status = write_chain(pdb, chain)
        if path is None:
            bad.append((pdb, chain, status))
            continue
        keys = renumber(path)
        index.append({"pdb": pdb, "chain": chain,
                      "written_chain": written, "path": path,
                      "keys": keys})
        if i % 100 == 0:
            print("%4d/%d" % (i, len(want)), flush=True)

    with open(os.path.join(CACHE, "gppis_chains.jsonl"), "w") as fh:
        for row in index:
            fh.write(json.dumps(row) + "\n")
    renamed = [r for r in index if r["written_chain"] != r["chain"]]
    print("written %d, failed %d, renamed %d"
          % (len(index), len(bad), len(renamed)))
    for r in renamed:
        print("   renamed", r["pdb"], r["chain"], "->", r["written_chain"])
    for pdb, chain, why in bad:
        print("   failed", pdb, chain, why)


if __name__ == "__main__":
    main()
