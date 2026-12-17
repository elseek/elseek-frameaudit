"""ScanNet_PAI, --noMSA, ensemble of the five folds, on one chain per call.

The tool is run through its own `predict_interface_residues`, with the
settings the design fixes: `--mode epitope` (the `ScanNet_PAI` models),
`--noMSA`, the assembly off and the coordinate file handed to it, so the
antigen chain is the only thing it sees. Nothing is reimplemented; the score
read is the binding-site probability the tool writes, at the precision it
writes it.

Written for the interpreter ScanNet installs into, so it imports nothing of
ours: the residue numbers come out as the tool reports them and are mapped
afterwards.
"""
import json
import os
import sys
import time

import numpy as np

S = os.environ["SCANNET_DIR"]
sys.path.insert(0, S)
os.chdir(S)

import predict_bindingsites as pb                             # noqa: E402

CACHE = os.environ["MEASURE_CACHE"]
QUERIES = os.path.join(CACHE, "scannet_queries.tsv")
OUT = os.path.join(CACHE, "scannet_scores.jsonl")
CHUNK = int(os.environ.get("MEASURE_CHUNK", "24"))


def chains():
    """Every distinct (file, chain) the measurement needs, longest last."""
    seen = []
    with open(QUERIES) as fh:
        next(fh)
        for line in fh:
            _, cif, chain = line.rstrip("\n").split("\t")
            if (cif, chain) not in seen:
                seen.append((cif, chain))
    return seen


def done_already():
    if not os.path.exists(OUT):
        return set()
    out = set()
    with open(OUT) as fh:
        for line in fh:
            try:
                d = json.loads(line)
            except ValueError:
                continue
            out.add((d["cif"], d["chain"]))
    return out


def available_bytes():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) * 1024
    return None


def wait_for_memory(floor, patience=120):
    """Hold a batch back while another job has the machine's memory.

    The five fold models are built to the longest chain of the batch, so a
    batch of long chains asks for much more than a batch of short ones. With a
    second job running there is no margin for both, and a batch that starts
    without the room is killed rather than slowed.
    """
    for _ in range(patience):
        free = available_bytes()
        if free is None or free >= floor:
            return
        print("waiting for memory: %.1f GB free, want %.1f"
              % (free / 1e9, floor / 1e9), flush=True)
        time.sleep(30)


def call(batch, model):
    return pb.predict_interface_residues(
        query_pdbs=[cif for cif, _ in batch],
        query_chain_ids=[[(0, chain)] for _, chain in batch],
        pipeline=pb.pipeline_noMSA,
        model=model,
        model_name=pb.epitope_model_name_noMSA,
        model_folder=pb.epitope_model_folder,
        biounit=False,
        assembly=False,
        use_MSA=False,
        output_predictions=False,
        aggregate_models=True,
        output_chimera=None,
        permissive=False,
        output_format='numpy')


def run(batch, one_at_a_time=False):
    """The ensemble of the five fold models, as the tool averages them.

    The tool builds all five to the longest chain of the batch and holds them
    at once, which the longest chains here leave no room for. With
    `one_at_a_time` the same average is taken a model at a time, which is the
    same arithmetic on the same five numbers and holds one model instead of
    five. The chains and the settings are untouched.
    """
    if not one_at_a_time:
        _, _, preds, resids, seqs = call(batch, pb.epitope_model_noMSA)
        return preds, resids, seqs

    total, resids, seqs = None, None, None
    for name in pb.epitope_model_noMSA:
        _, _, preds, resids, seqs = call(batch, name)
        preds = [np.asarray(p, dtype=np.float64).ravel() for p in preds]
        if total is None:
            total = preds
        else:
            if len(total) != len(preds):
                raise RuntimeError("fold models returned %d and %d chains"
                                   % (len(total), len(preds)))
            total = [a + b for a, b in zip(total, preds)]
    n = len(pb.epitope_model_noMSA)
    return [p / n for p in total], resids, seqs


def main():
    todo = [c for c in chains() if c not in done_already()]
    print("chains to score: %d" % len(todo), flush=True)
    if not todo:
        return
    # grouped by length so the padding of a batch is set by chains like it
    order = []
    for cif, chain in todo:
        try:
            n = os.path.getsize(cif)
        except OSError:
            n = 0
        order.append((n, cif, chain))
    order.sort()
    todo = [(cif, chain) for _, cif, chain in order]

    # A batch is padded to its longest chain and the five fold models are built
    # to that length, so the cost of a batch is its count times that length.
    # The length is taken from the committed residue counts rather than from
    # the file, because an entry holding a whole assembly is a large file
    # whatever the antigen chain in it measures.
    budget = int(os.environ.get("MEASURE_BUDGET", "40000"))
    length = {}
    with open(os.path.join(CACHE, "measure_set.jsonl")) as fh:
        for line in fh:
            d = json.loads(line)
            n = len(d["positions"])
            for side in ("bound", "free"):
                key = (os.path.join(CACHE, "apo_updated",
                                    "%s_updated.cif" % d["%s_pdb" % side]),
                       d["%s_chain" % side])
                length[key] = max(length.get(key, 0), n)
    todo.sort(key=lambda c: length.get(c, 0))

    batches, current = [], []
    for item in todo:
        trial = current + [item]
        biggest = max(length.get(c, 0) for c in trial) or 1
        if current and (len(trial) * biggest > budget or len(trial) > CHUNK):
            batches.append(current)
            current = [item]
        else:
            current = trial
    if current:
        batches.append(current)
    print("batches: %d (%d chains), longest chain %d residues"
          % (len(batches), len(todo), max(length.get(c, 0) for c in todo)),
          flush=True)

    t0 = time.time()
    fh = open(OUT, "a")
    done = 0
    floor = float(os.environ.get("MEASURE_MEM_FLOOR", "2.5e9"))
    # The five fold models are loaded afresh for every batch and the graphs of
    # the ones before are not released, so the process grows batch by batch.
    # It is stopped after a fixed number of them and started again, which costs
    # one model load and keeps the memory flat; the chains already written are
    # read back on the next start, so nothing is scored twice.
    max_batches = int(os.environ.get("MEASURE_MAX_BATCHES", "0"))
    sequential = os.environ.get("MEASURE_ONE_MODEL_AT_A_TIME") == "1"
    for n_batch, batch in enumerate(batches):
        if max_batches and n_batch >= max_batches:
            print("stopping after %d batches, %d chains left for the next run"
                  % (n_batch, len(todo) - done), flush=True)
            break
        wait_for_memory(floor)
        try:
            preds, resids, seqs = run(batch, one_at_a_time=sequential)
        except Exception as exc:                               # noqa: BLE001
            for cif, chain in batch:
                fh.write(json.dumps({"cif": cif, "chain": chain,
                                     "error": "%s: %s" % (type(exc).__name__, exc)[:200]}) + "\n")
            fh.flush()
            done += len(batch)
            print("batch of %d failed: %s" % (len(batch), exc), flush=True)
            continue
        for (cif, chain), p, r, s in zip(batch, preds, resids, seqs):
            p = np.asarray(p).ravel()
            r = np.asarray(r)
            if len(p) != len(r):
                fh.write(json.dumps({"cif": cif, "chain": chain,
                                     "error": "len %d vs %d" % (len(p), len(r))}) + "\n")
                continue
            fh.write(json.dumps({
                "cif": cif, "chain": chain, "sequence": str(s),
                "resid": [str(x) for x in r[:, 2]],
                "resid_chain": [str(x) for x in r[:, 1]],
                "score": [float("%.3f" % v) for v in p]}) + "\n")
        fh.flush()
        done += len(batch)
        print("%4d/%d  %7.0f s" % (done, len(todo), time.time() - t0), flush=True)
    fh.close()
    print("DONE %.0f s" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
