# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The published predictor's score for every prepared chain.

Stage two of three, and the only stage that loads the network. It reads the
index stage one wrote, featurises each coordinate file by the method's own
route and writes out one probability per residue, in the residue order the
index records. It knows nothing about labels, masks, antigens or cases: a
score here cannot be conditioned on what it will later be compared against,
because the information needed to condition it is not in this process.

Everything about the model is the method's, through
`graphppis_featurisation.py`: the same `Build` that reproduced the published
figure on the method's own held-out set builds the features, and the same
`loaded` builds the network from the same weight file. The simplified model is
the one the design fixed, for the reason fixed there - the full model's two
sequence profiles need databases this environment cannot hold - and it is the
method's own default.

Scratch is removed per chain as soon as that chain is scored. The distance map
of a single chain is a square matrix written as text, and keeping sixteen
hundred of them would need more disk than the container has.
"""
import argparse
import importlib.util
import json
import pathlib
import shutil
import sys
import time


def module_from(path, name):
    """Import one file as a module without putting its directory on the path."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def keys_of(index):
    """Every prepared chain, in a fixed order, with what it belongs to."""
    out = []
    for row in index.get("antigens", ()):
        for side, block in sorted(row["sides"].items()):
            out.append((block["key"], block["residues"]))
    for row in index.get("benchmark", ()):
        out.append((row["key"], row["residues"]))
    seen, unique = set(), []
    for key, n in out:
        if key in seen:
            continue
        seen.add(key)
        unique.append((key, n))
    return unique


def run(args):
    featurisation = module_from(
        pathlib.Path(__file__).resolve().parent / "graphppis_featurisation.py",
        "graphppis_featurisation")
    index = json.loads(pathlib.Path(args.index).read_text())
    wanted = keys_of(index)
    scratch = pathlib.Path(args.scratch).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    out_path = pathlib.Path(args.out).resolve()

    done = set()
    if args.resume and out_path.exists():
        with open(out_path) as handle:
            for line in handle:
                try:
                    done.add(json.loads(line)["key"])
                except Exception:                           # noqa: BLE001
                    continue

    build = featurisation.Build(args.tree, args.coords, args.evaluation,
                                args.dssp, scratch)
    started = time.time()
    scored = refused = 0
    try:
        sys.path.insert(0, str(pathlib.Path(args.evaluation).resolve()))
        torch, model = featurisation.loaded(build)
        with open(out_path, "a" if done else "w") as handle:
            for position, (key, expected) in enumerate(wanted, start=1):
                if key in done:
                    continue
                record = {"key": key}
                try:
                    seq, graph, dssp = build.one(key)
                    record["sequence"] = seq
                    record["score"] = featurisation.probabilities(
                        build, torch, model, seq, graph, dssp)
                    record["residues"] = len(seq)
                    record["expected"] = expected
                    scored += 1
                except Exception as exc:                    # noqa: BLE001
                    record["error"] = f"{type(exc).__name__}: {exc}"[:200]
                    refused += 1
                handle.write(json.dumps(record) + "\n")
                handle.flush()
                shutil.rmtree(scratch / key, ignore_errors=True)
                if position % args.progress == 0:
                    print(f"{position:>5d}/{len(wanted)}  scored {scored}  "
                          f"refused {refused}  "
                          f"{time.time() - started:7.1f}s", flush=True)
    finally:
        build.close()

    print(f"chains asked for   {len(wanted):>6d}")
    print(f"already present    {len(done):>6d}")
    print(f"scored             {scored:>6d}")
    print(f"refused            {refused:>6d}")
    print(f"scores written to  {out_path}")
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--index", required=True,
                     help="the index stage one wrote")
    ask.add_argument("--coords", required=True,
                     help="the directory stage one filled with chain files")
    ask.add_argument("--tree", required=True,
                     help="the method's prediction repository")
    ask.add_argument("--evaluation", required=True,
                     help="the method's evaluation repository, which holds "
                          "the weights and the substitution matrix")
    ask.add_argument("--dssp", required=True,
                     help="the secondary-structure program the method calls")
    ask.add_argument("--scratch", required=True)
    ask.add_argument("--out", required=True)
    ask.add_argument("--resume", action="store_true",
                     help="keep the scores already written and do the rest")
    ask.add_argument("--progress", type=int, default=50)
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
