# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Classify every unbound entry of Docking Benchmark 5.5 by what is bound to it.

The benchmark's unbound structures are not all apo. Some were solved on their
own; others were lifted out of a complex with a protein that is not the
benchmark's partner, and a surface read from one of those already carries the
imprint of a binding event. The distinction decides what a bound/unbound
comparison measures, so it is made before the comparison and not after.

The classification is the same device the antibody-antigen work uses, called
with the component named by author chain rather than by accession: a side of a
benchmark case is a set of chains, and a two-chain side classified chain by
chain would count its own second chain as a bound partner. The contact cutoff,
the assembly rule that discards crystal contacts, and the immunoglobulin scan
are unchanged.

Entries whose chain column the benchmark leaves blank carry a blank author
chain identifier in their original file. The chain is resolved against the
sequence of the coordinates the benchmark itself distributes, so that an entry
holding more than one protein chain is settled by evidence rather than by the
assumption that it holds one.

Written as one JSON record per line, appended, so that a run killed partway
resumes from what is already on disk.
"""
import argparse
import csv
import json
import os
import sys
import traceback
from pathlib import Path

#: The work directory every script here shares; analysis/README.md gives its
#: layout. Overridden by EPISIEVE_WORK.
ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}


def distributed_sequence(path):
    """One-letter sequence of the coordinates the benchmark distributes."""
    seen, letters = set(), []
    with open(path, errors="replace") as fh:
        for line in fh:
            if line[:4] != "ATOM" and line[:6] != "HETATM":
                continue
            if line[12:16].strip() != "CA":
                continue
            key = (line[21], line[22:27])
            if key in seen:
                continue
            seen.add(key)
            letters.append(THREE_TO_ONE.get(line[17:20].strip().upper(), "X"))
    return "".join(letters)


def resolve_blank(cif, reference):
    """Which protein chains of the entry the benchmark took, and how it was told.

    Returns the chains and a word naming the evidence: ``single`` when the
    entry holds one protein chain and there is nothing to choose, ``matched``
    when a chain's sequence is the one the benchmark distributes, and
    ``ambiguous`` when neither settles it.
    """
    from episieve.complexes import chain_sequences

    sequences, _ = chain_sequences(cif)
    if len(sequences) == 1:
        return tuple(sequences), "single"
    if reference:
        hits = [c for c, seq in sorted(sequences.items())
                if seq and (seq in reference or reference in seq)]
        if len(hits) == 1:
            return tuple(hits), "matched"
        if hits:
            return tuple(hits), "matched_several"
    return (), "ambiguous"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("components")
    ap.add_argument("out")
    ap.add_argument("--cache", default=str(ROOT / "db5" / "cif"))
    ap.add_argument("--structures", default="",
                    help="the benchmark's own structures directory")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    from episieve import complexes

    library = complexes.hmm_library()
    cache = Path(args.cache) if args.cache else None
    structures = Path(args.structures) if args.structures else None

    with open(args.components) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    done = {}
    out = Path(args.out)
    if out.exists():
        for line in out.read_text().splitlines():
            if not line.strip():
                continue
            rec = json.loads(line)
            done[(rec["unbound_pdb"], rec["unbound_chains"])] = rec

    # One classification per entry-and-chains pair: the same unbound structure
    # serves more than one case, and the verdict does not depend on the case.
    todo, queued = [], set()
    for r in rows:
        key = (r["unbound_pdb"], r["unbound_chains"])
        if key in done or key in queued:
            continue
        queued.add(key)
        todo.append((key, r))

    if args.limit:
        todo = todo[:args.limit]
    print(f"{len(done)} on disk, {len(todo)} to classify", file=sys.stderr)

    fh = out.open("a")
    for n, ((pdb, chains), r) in enumerate(todo, 1):
        rec = {"unbound_pdb": pdb, "unbound_chains": chains,
               "state": "", "verdict_chain": "", "partners": [],
               "source": "", "resolved_by": "table", "n_protein_chains": 0,
               "error": ""}
        try:
            from episieve import structure as structure_mod

            cif = structure_mod.fetch_cif(pdb, cache, require_sifts=False)
            sequences, _ = complexes.chain_sequences(cif)
            rec["n_protein_chains"] = len(sequences)
            subject = tuple(chains)
            # The benchmark's chain letters are the ones its own files carry,
            # which are the original entry's. Where the updated coordinates
            # do not place all of them, the component is resolved against the
            # sequence of the coordinates the benchmark distributes instead
            # of being dropped, and how it was resolved is recorded.
            named_present = all(c in sequences for c in subject)
            if not chains or not named_present:
                reference = ""
                if structures is not None:
                    side = "r" if r["side"] == "receptor" else "l"
                    path = structures / f"{r['bound_pdb']}_{side}_u.pdb"
                    if path.exists():
                        reference = distributed_sequence(path)
                subject, rec["resolved_by"] = resolve_blank(cif, reference)
                if chains:
                    rec["resolved_by"] += "_after_miss"
            rec["subject"] = list(subject)
            if not subject:
                rec["state"] = "unresolved"
            else:
                verdict = complexes.partner_state(
                    pdb, subject=subject, cache_dir=cache,
                    library=library, hmm_cpu=2)
                rec.update(state=verdict.state, verdict_chain=verdict.chain,
                           partners=list(verdict.partners),
                           source=verdict.source)
        except Exception as exc:  # recorded, not fatal: one unreadable entry
            rec["state"] = "error"       # must not end a run of 472
            rec["error"] = f"{type(exc).__name__}: {exc}"
            traceback.print_exc(file=sys.stderr)
        fh.write(json.dumps(rec) + "\n")
        fh.flush()
        print(f"{n}/{len(todo)} {pdb}_{chains} -> {rec['state']}",
              file=sys.stderr, flush=True)
    fh.close()


if __name__ == "__main__":
    main()
