"""GraphPPIS, the simplified model the repository runs by default, chain by chain.

Every step of the method is the repository's own function, called and not
rewritten: `get_PDB` for the chain and its sequence, `BLOSUM_embedding`,
`get_dssp`, `get_distance_map` for the inputs, and `Model.model.test` for the
prediction. The file handed to `get_PDB` is the antigen chain written by
`gppis_prepare.py`, which is the tool's own user-supplied-structure path.

The result file the tool writes carries one line per residue in the order of
the chain's coordinates and no residue numbers at all, so the numbers are read
back from the chain file the tool itself produced, by the rule the tool uses to
build its sequence, and the length is checked against that sequence before any
score is kept.
"""
import json
import os
import shutil
import sys
import time

S = os.environ["GRAPHPPIS_DIR"]
sys.path.insert(0, S)
os.chdir(S)

import GraphPPIS_predict as G                                  # noqa: E402
from Model.model import test as gppis_test                     # noqa: E402
import pandas as pd                                            # noqa: E402

CACHE = os.environ["MEASURE_CACHE"]
WORK = os.path.join(CACHE, "gppis_work")
OUT = os.path.join(CACHE, "graphppis_scores.jsonl")
MODE = "fast"

if os.environ.get("DSSP_BIN"):
    G.DSSP = os.environ["DSSP_BIN"]


def ordered_residues(chain_file, keys):
    """Which author residue each position of the tool's output belongs to.

    The chain file was numbered 1..N in the order its residues appear and
    `keys` holds the author numbering in that same order, so the number the
    tool reads is an index into it. The tool's own rule is applied here as the
    tool applies it - a new residue where the number in columns 23-26 changes -
    because `getchain.pl` drops records of its own and the positions must
    follow what it left, not what was written.
    """
    out = []
    current = None
    with open(chain_file) as fh:
        for line in fh:
            if line[0:4].strip() != "ATOM":
                continue
            number = int(line[22:26].strip())
            if number != current:
                if not 1 <= number <= len(keys):
                    raise ValueError("residue %d outside the written set of %d"
                                     % (number, len(keys)))
                out.append(tuple(keys[number - 1]))
                current = number
    return out


def one(pdb, chain, written, source, keys):
    data_path = os.path.join(WORK, "%s_%s" % (pdb, chain)) + "/"
    for sub in ("", "blosum", "dssp", "dismap"):
        os.makedirs(os.path.join(data_path, sub), exist_ok=True)
    staged = os.path.join(data_path, "input.pdb")
    shutil.copyfile(source, staged)

    ID = "user" + written
    seq, code = G.get_PDB("user", staged, written, data_path)
    if code != 0:
        return {"error": "get_PDB code %d" % code}
    with open(data_path + ID + ".fa", "w") as fh:
        fh.write(">" + ID + "\n" + seq)

    G.BLOSUM_embedding(ID, seq, data_path)
    code = G.get_dssp(ID, seq, data_path)
    if code != 0:
        return {"error": "dssp code %d" % code}
    code = G.get_distance_map(ID, seq, data_path)
    if code != 0:
        return {"error": "distance map code %d" % code}

    resids = ordered_residues(data_path + ID, keys)
    if len(resids) != len(seq):
        return {"error": "residues %d but sequence %d" % (len(resids), len(seq))}

    scores = [round(float(v), 4) for v in
              gppis_test(pd.DataFrame({"ID": [ID]}), data_path, MODE)]
    if len(scores) != len(seq):
        return {"error": "scores %d but sequence %d" % (len(scores), len(seq))}
    return {"sequence": seq,
            "resid": ["%d%s" % (n, "" if c == " " else c) for n, c in resids],
            "score": scores}


def done_already():
    out = set()
    if os.path.exists(OUT):
        for line in open(OUT):
            try:
                d = json.loads(line)
            except ValueError:
                continue
            out.add((d["pdb"], d["chain"]))
    return out


def main():
    rows = [json.loads(l) for l in
            open(os.path.join(CACHE, "gppis_chains.jsonl"))]
    have = done_already()
    todo = [r for r in rows if (r["pdb"], r["chain"]) not in have]
    print("chains to score: %d of %d" % (len(todo), len(rows)), flush=True)

    t0 = time.time()
    with open(OUT, "a") as fh:
        for i, r in enumerate(todo, 1):
            try:
                got = one(r["pdb"], r["chain"], r["written_chain"], r["path"],
                          r["keys"])
            except Exception as exc:                           # noqa: BLE001
                got = {"error": "%s: %s" % (type(exc).__name__, exc)[:200]}
            got.update({"pdb": r["pdb"], "chain": r["chain"]})
            fh.write(json.dumps(got) + "\n")
            fh.flush()
            if i % 25 == 0:
                print("%4d/%d  %7.0f s" % (i, len(todo), time.time() - t0),
                      flush=True)
    print("DONE %.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
