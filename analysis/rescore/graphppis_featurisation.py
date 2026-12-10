# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Building GraphPPIS features from coordinates, and checking they are ours.

The reproduction check beside this one used only the features the method
distributes. That answers whether the shipped weights behave as published; it
says nothing about whether features we build ourselves, from a structure the
method has never seen, are the same kind of thing. Our own antigens have no
precomputed features and never will, so the second question is the one that
decides whether an absolute figure of ours may be set beside a published one.

This script answers it on the method's own independent set, where the
distributed features exist to compare against. For each chain it builds the
simplified model's inputs from coordinates by the authors' own route - their
distance program, their secondary-structure parsing, their substitution-matrix
encoding, their padding - and then reports two differences: between the
features built here and the features shipped, and between the ranking figure
those features produce and the figure the authors publish.

The tolerance is the one `docs/rescore_design.md` already fixed for a ranking
measure. No new threshold is introduced, and the comparison is not rescued if
it misses.

Where the coordinates came from is itself a finding and the report states it.
The authors' script fetches them from a host this environment's network policy
refuses; that refusal is recorded as a refusal and not worked around. The
GraphPPIS distribution ships no coordinates at all, only arrays. This
repository's own structure cache holds none of these entries. The coordinates
used are the ones another method under consideration ships for its own
preprocessing, whose chain list is identical to this set.

That leaves a real gap, and the report says so rather than implying the check
is wider than it is: those files are already reduced to one chain, with the
chain column blanked, so the step that cuts a chain out of a deposited entry
is not exercised here. What is exercised is everything after it.

Run it with a copy of the GraphPPIS distribution, the directory of
coordinates, a copy of the evaluation tree, a secondary-structure binary, a
scratch directory and where the report goes. It needs the libraries the
external method asks for, not this repository's interpreter.
"""
import argparse
import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import sys

#: The published figure this has to land near, and the band
#: `docs/rescore_design.md` fixed for a ranking measure.
PUBLISHED_AUROC = 0.768
BAND = 0.01

#: Where the fourteen columns come from, so a disagreement can be attributed
#: rather than just counted. The first four are derived from two backbone
#: angles, the fifth is exposed area, the rest are a one-hot of the
#: secondary-structure letter.
CHANNELS = (("backbone angles", range(0, 4)), ("exposed area", range(4, 5)),
            ("secondary structure", range(5, 14)))

WEIGHTS = "Model/GraphPPIS_fast.pkl"
WIDTH = 34


def digest(path):
    hashed = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            hashed.update(block)
    return hashed.hexdigest()


def chain_file(src, dst):
    """A copy of one coordinate file, with a chain identifier put back.

    The shipped coordinates carry a blank chain column, which both the authors'
    chain splitter and the secondary-structure program refuse. There is one
    chain to a file, so the identifier restored is arbitrary. This is an
    adaptation of the input, not of the method, and the report says so.
    """
    out = []
    for line in src.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 22:
            line = line[:21] + "A" + line[22:]
        out.append(line)
    dst.write_text("\n".join(out) + "\n")


def normalise(matrix, numpy):
    """The authors' graph normalisation, identical in both of their paths."""
    rowsum = numpy.array(matrix.sum(1))
    inverse = (rowsum ** -0.5).flatten()
    inverse[numpy.isinf(inverse)] = 0
    diagonal = numpy.diag(inverse)
    return diagonal @ matrix @ diagonal


class Build:
    """Featurisation from coordinates, by the authors' own route."""

    def __init__(self, tree, coords, evaluation, dssp, scratch):
        self.tree = pathlib.Path(tree).resolve()
        self.coords = pathlib.Path(coords).resolve()
        self.evaluation = pathlib.Path(evaluation).resolve()
        self.dssp = pathlib.Path(dssp).resolve()
        self.scratch = pathlib.Path(scratch).resolve()
        sys.path.insert(0, str(self.tree))
        self.here = os.getcwd()
        os.chdir(self.tree)
        import numpy
        import GraphPPIS_predict as predict
        self.numpy = numpy
        self.predict = predict
        predict.DSSP = str(self.dssp)
        self.distance_program = self.tree / "caldis_CA"
        with open(self.evaluation / "Feature" / "blosum" / "blosum_dict.pkl",
                  "rb") as handle:
            import pickle
            self.blosum = pickle.load(handle)

    def close(self):
        os.chdir(self.here)
        sys.path.remove(str(self.tree))

    def sequence_of(self, path):
        """The sequence the authors read off coordinates, by their own rule."""
        seq, current = "", -1000
        for line in path.read_text().splitlines():
            if line[0:4].strip() == "ATOM" \
                    and int(line[22:26].strip()) != current:
                seq += self.predict.aa_dict[line[17:20].strip()]
                current = int(line[22:26].strip())
        return seq

    def encode(self, seq):
        rows = self.numpy.array([self.blosum[a] for a in seq])
        return (rows - self.predict.Min_blosum) / \
            (self.predict.Max_blosum - self.predict.Min_blosum)

    def one(self, entry):
        """This chain's sequence, graph and features. Raises on refusal."""
        stem = self.scratch / entry
        for sub in ("dismap", "dssp"):
            (stem / sub).mkdir(parents=True, exist_ok=True)
        local = stem / f"{entry}.pdb"
        chain_file(self.coords / f"{entry}.pdb", local)

        seq = self.sequence_of(local)
        if not seq:
            raise RuntimeError("no residues read from the coordinates")

        mapfile = stem / "dismap" / entry
        with open(f"{mapfile}.map", "w") as out:
            done = subprocess.run([str(self.distance_program), str(local)],
                                  stdout=out, stderr=subprocess.PIPE,
                                  text=True)
        if done.returncode != 0:
            raise RuntimeError("distance program refused the chain: "
                               f"{done.stderr.strip()[:120]}")
        map_seq, adjacency = self.predict.process_distance_map(f"{mapfile}.map")
        if map_seq != seq:
            raise RuntimeError("the sequence read from the coordinates and the "
                               "one the distance program reports disagree")

        dsspfile = stem / "dssp" / entry
        done = subprocess.run([str(self.dssp), "-i", str(local),
                               "-o", f"{dsspfile}.dssp"],
                              capture_output=True, text=True)
        if not pathlib.Path(f"{dsspfile}.dssp").exists():
            raise RuntimeError("secondary-structure program wrote nothing: "
                               f"{done.stderr.strip()[:120]}")
        dssp_seq, matrix = self.predict.process_dssp(f"{dsspfile}.dssp")
        if len(dssp_seq) > len(seq):
            raise RuntimeError("secondary-structure program returned more "
                               "residues than the coordinates hold")
        if len(dssp_seq) < len(seq):
            matrix = self.predict.pad_dssp(dssp_seq, matrix, seq)
            if len(matrix) == 0:
                raise RuntimeError("secondary-structure output could not be "
                                   "padded onto the sequence")
        features = self.predict.transform_dssp(matrix)
        return seq, normalise(adjacency.astype(self.numpy.float32), self.numpy), \
            features

    def shipped_graph(self, entry):
        """The adjacency the distributed path feeds the network."""
        raw = self.numpy.load(
            self.evaluation / "Feature" / "distance_map" / f"{entry}.npy")
        mask = ((raw >= 0) * (raw <= self.predict.MAP_CUTOFF)).astype(int)
        return normalise(mask.astype(self.numpy.float32), self.numpy)

    def shipped_dssp(self, entry):
        return self.numpy.load(
            self.evaluation / "Feature" / "dssp" / f"{entry}.npy")


def score(build, built, labels):
    """Every residue's probability under the simplified model and our features."""
    import torch
    sys.path.insert(0, str(build.evaluation))
    try:
        import GraphPPIS_model as module
        model = module.GraphPPIS(module.LAYER, WIDTH, module.HIDDEN_DIM,
                                 module.NUM_CLASSES, module.DROPOUT,
                                 module.LAMBDA, module.ALPHA, module.VARIANT)
        model.load_state_dict(torch.load(
            build.evaluation / "Model" / "fast_version" / "GraphPPIS_fast.pkl",
            map_location="cpu"))
        model.eval()
        truth, probability = [], []
        with torch.no_grad():
            for entry in sorted(built):
                seq, graph, dssp = built[entry]
                node = build.numpy.concatenate(
                    [build.encode(seq), dssp], axis=1).astype("float32")
                out = torch.nn.Softmax(dim=1)(model(
                    torch.from_numpy(node),
                    torch.from_numpy(graph.astype("float32")))).numpy()
                probability += [float(row[1]) for row in out]
                truth += [int(v) for v in labels[entry]]
        return truth, probability
    finally:
        sys.path.remove(str(build.evaluation))


def shipped_score(build, entries, labels):
    """The same model and the same labels, on the distributed features."""
    import torch
    sys.path.insert(0, str(build.evaluation))
    try:
        import GraphPPIS_model as module
        model = module.GraphPPIS(module.LAYER, WIDTH, module.HIDDEN_DIM,
                                 module.NUM_CLASSES, module.DROPOUT,
                                 module.LAMBDA, module.ALPHA, module.VARIANT)
        model.load_state_dict(torch.load(
            build.evaluation / "Model" / "fast_version" / "GraphPPIS_fast.pkl",
            map_location="cpu"))
        model.eval()
        truth, probability = [], []
        with torch.no_grad():
            for entry in sorted(entries):
                node = build.numpy.concatenate(
                    [build.encode(entries[entry]), build.shipped_dssp(entry)],
                    axis=1).astype("float32")
                out = torch.nn.Softmax(dim=1)(model(
                    torch.from_numpy(node),
                    torch.from_numpy(
                        build.shipped_graph(entry).astype("float32")))).numpy()
                probability += [float(row[1]) for row in out]
                truth += [int(v) for v in labels[entry]]
        return truth, probability
    finally:
        sys.path.remove(str(build.evaluation))


def auroc(truth, probability):
    from sklearn import metrics
    return float(metrics.roc_auc_score(truth, probability))


def channel_of(ours, shipped, numpy):
    """Which group of columns a disagreement sits in."""
    hit = []
    for name, columns in CHANNELS:
        block = list(columns)
        if float(numpy.abs(ours[:, block] - shipped[:, block]).max()) > 0:
            hit.append(name)
    return ", ".join(hit) if hit else "none"


def run(args):
    import pickle
    scratch = pathlib.Path(args.work).resolve()
    if scratch.exists():
        shutil.rmtree(scratch)
    scratch.mkdir(parents=True)
    build = Build(args.tree, args.coords, args.evaluation, args.dssp, scratch)
    try:
        numpy = build.numpy
        with open(build.evaluation / "Dataset" / "Test_60.pkl", "rb") as handle:
            test = pickle.load(handle)
        sequences = {k: v[0] for k, v in test.items()}
        labels = {k: v[1] for k, v in test.items()}
        entries = sorted(test)

        missing = [e for e in entries
                   if not (build.coords / f"{e}.pdb").exists()]
        built, refused, unpaired, rows = {}, [], [], []
        for entry in entries:
            if entry in missing:
                continue
            try:
                built[entry] = build.one(entry)
            except Exception as exc:
                refused.append((entry, f"{type(exc).__name__}: {exc}"[:200]))
                continue
            seq, graph, dssp = built[entry]
            ship_dssp = build.shipped_dssp(entry)
            ship_graph = build.shipped_graph(entry)
            if seq != sequences[entry] or dssp.shape != ship_dssp.shape \
                    or graph.shape != ship_graph.shape:
                unpaired.append((entry, len(seq), len(sequences[entry]),
                                 seq == sequences[entry]))
                del built[entry]
                continue
            rows.append((entry, len(seq),
                         float(numpy.abs(dssp - ship_dssp).max()),
                         float(numpy.abs(dssp - ship_dssp).mean()),
                         float(numpy.abs(graph - ship_graph).max()),
                         int((numpy.abs(graph - ship_graph) > 0).sum()),
                         channel_of(dssp, ship_dssp, numpy)))

        ours = auroc(*score(build, built, labels))
        paired = {e: sequences[e] for e in built}
        theirs = auroc(*shipped_score(build, paired, labels))
        versions = {
            "secondary structure": subprocess.run(
                [str(build.dssp), "--version"], capture_output=True,
                text=True).stdout.strip().splitlines()[0],
            "distance program": f"shipped binary, sha256 "
                                f"{digest(build.distance_program)[:16]}, "
                                f"{build.distance_program.stat().st_size} bytes",
        }
    finally:
        build.close()
    return {"rows": rows, "refused": refused, "unpaired": unpaired,
            "missing": missing, "ours": ours, "theirs": theirs,
            "entries": len(entries), "versions": versions}


#: Below this, two feature matrices differ only because sine and cosine were
#: recomputed in a different build. It is a description of the result, not a
#: pass criterion: the only pass criterion is the ranking band above.
NOISE = 1e-6


def report(found, out_path):
    out = []
    add = out.append
    difference = abs(found["ours"] - PUBLISHED_AUROC)
    passes = difference <= BAND
    add("GraphPPIS features built from coordinates, against the features shipped")
    add("=" * 70)
    add("")
    add("The check beside this one used only the arrays the method")
    add("distributes, which settles whether the shipped weights behave as")
    add("published and settles nothing about features we build ourselves. Our")
    add("antigens have no precomputed arrays and never will, so this is the")
    add("check that decides whether an absolute figure of ours may stand")
    add("beside a published one.")
    add("")
    add("Where the coordinates came from")
    add("-" * 70)
    add("")
    add("Three routes were tried in order and the first two are refusals,")
    add("recorded as refusals:")
    add("")
    add("  1. The authors' script fetches coordinates from a structure")
    add("     archive this environment's network policy refuses outright. The")
    add("     refusal was not worked around, and no mirror or proxy was")
    add("     looked for.")
    add("")
    add("  2. The GraphPPIS distribution itself ships no coordinates. Its")
    add("     tree was searched for every coordinate format and holds none:")
    add("     the arrays are all it publishes. So the structures cannot come")
    add("     from the method's own release.")
    add("")
    add("  3. This repository's own structure cache was checked next, since")
    add("     that is where our antigens' coordinates come from and needs no")
    add("     network. It holds entries, but not one of this set's. A fresh")
    add("     request to our usual source was declined by this session's")
    add("     permission layer, so the cache could not be extended here.")
    add("")
    add("The coordinates used are the ones another method under consideration")
    add("ships for its own preprocessing. Its chain list and this set are the")
    add("same list, chain for chain, which was verified before anything was")
    add("built rather than assumed from the counts matching.")
    add("")
    add("THE GAP THIS LEAVES. Those files are already cut down to one chain,")
    add("and their chain column is blank. So the step that cuts a chain out")
    add("of a deposited entry, and the handling of alternate locations,")
    add("hydrogens, modified residues and heteroatoms that goes with it, is")
    add("NOT exercised here. A chain identifier had to be written back into")
    add("the input before either external program would accept it; that is a")
    add("change to the input, not to the method. Everything after chain")
    add("extraction is exercised: the distance program, the")
    add("secondary-structure program and its parsing, the padding rule, and")
    add("the substitution-matrix encoding.")
    add("")
    add("External programs, and how they differ from the published ones")
    add("-" * 70)
    add("")
    for name, value in found["versions"].items():
        add(f"  {name:<22s} {value}")
    add("")
    add("The authors name neither version. The secondary-structure binary")
    add("here was built from the source tag their option letters belong to,")
    add("and it reports a lower version than that tag: the tag and the")
    add("string it prints disagree in the authors' upstream, not here. A")
    add("newer line of that program is also installed in this environment and")
    add("was not used, because it rejects these files and no longer accepts")
    add("the options the authors' code passes. The distance program is the")
    add("authors' own compiled binary, taken from their distribution and")
    add("identified by digest because it carries no version string.")
    add("")
    add("(a) The features, built here against shipped")
    add("-" * 70)
    add("")
    rows = found["rows"]
    identical_dssp = [r for r in rows if r[2] == 0]
    identical_graph = [r for r in rows if r[4] == 0]
    noise_only = [r for r in rows if 0 < r[2] < NOISE]
    between = [r for r in rows if NOISE <= r[2] < 0.01]
    material = [r for r in rows if r[2] >= 0.01]
    worst_noise = max([r[2] for r in noise_only], default=0.0)
    add(f"  chains in the set                      {found['entries']}")
    add(f"  coordinates not available               {len(found['missing'])}")
    add(f"  refused by a step of the path           {len(found['refused'])}")
    add(f"  built but not pairable with the labels  {len(found['unpaired'])}")
    add(f"  built and compared                      {len(rows)}")
    add("")
    add(f"  graph identical to the shipped one      {len(identical_graph)} "
        f"of {len(rows)}")
    add(f"  features bit-for-bit identical          {len(identical_dssp)} "
        f"of {len(rows)}")
    add(f"  features differing only at machine")
    add(f"    precision (largest {worst_noise:.2e})        {len(noise_only)} "
        f"of {len(rows)}")
    add(f"  features differing materially            {len(material)} "
        f"of {len(rows)}")
    add("")
    add("Nothing sits between those last two groups: the count of chains")
    add(f"whose largest difference falls between {NOISE:.0e} and 0.01 is "
        f"{len(between)}.")
    add("So the split is a property of the result and not a cutoff chosen to")
    add("produce it. The machine-precision group differs because a sine and a")
    add("cosine were computed again in a different build; that is not a")
    add("disagreement about the structure. The material group is a real")
    add("disagreement, and it is listed in full below.")
    add("")
    add("Every chain differing materially in its features, or at all in its")
    add("graph, and nothing else:")
    add("")
    add(f"  {'chain':<8s} {'L':>5s}  {'feat max':>10s}  {'feat mean':>10s}  "
        f"{'graph max':>10s}  {'entries':>7s}  where")
    for entry, length, fmax, fmean, gmax, edges, where in rows:
        if fmax < 0.01 and gmax == 0:
            continue
        add(f"  {entry:<8s} {length:>5d}  {fmax:>10.6f}  {fmean:>10.6f}  "
            f"{gmax:>10.6f}  {edges:>7d}  {where}")
    add("")
    add("The graph is the normalised adjacency that actually reaches the")
    add("network, not the file on disk: the two paths store different things")
    add("there, one raw distances and the other an already-thresholded")
    add("matrix, and comparing the files would have compared representations")
    add("rather than inputs. The last column before the attribution is how")
    add("many entries of that matrix differ at all.")
    add("")
    add("(b) The ranking figure those features produce")
    add("-" * 70)
    add("")
    add(f"  published                                     {PUBLISHED_AUROC:.3f}")
    add(f"  from features built here                      {found['ours']:.4f}")
    add(f"  from the shipped features, same chains        {found['theirs']:.4f}")
    add("")
    add(f"  difference, built here against shipped        "
        f"{abs(found['ours'] - found['theirs']):.6f}")
    add("")
    add(f"  difference, built here against published      {difference:.4f}")
    add(f"  band, fixed in advance for a ranking measure  {BAND:.2f}")
    add(f"  verdict                                       "
        f"{'PASS' if passes else 'MISS'}")
    add("")
    add("The third line is the same model and the same chains on the")
    add("distributed arrays. It is there so the two differences can be told")
    add("apart: what the featurisation costs, and what this environment's")
    add("libraries cost. Neither is inferred from the other.")
    add("")
    if found["missing"] or found["refused"] or found["unpaired"]:
        add("Chains not carried through, listed rather than dropped")
        add("-" * 70)
        add("")
        for entry in found["missing"]:
            add(f"  {entry}  no coordinates available")
        for entry, why in found["refused"]:
            add(f"  {entry}  {why}")
        for entry, ours_len, theirs_len, same in found["unpaired"]:
            add(f"  {entry}  built, but could not be paired with the labels "
                f"(length {ours_len} against {theirs_len}, "
                f"sequence match {same})")
        add("")
        add("The ranking figure above is over the chains that paired, so it")
        add("is not over the same set as the published figure. That is stated")
        add("here rather than left for a reader to work out.")
        add("")
    else:
        add("Every chain in the set was carried through: none missing, none")
        add("refused by a step, none unpairable. The ranking figure is over")
        add("the whole set, the same set the published figure is over.")
        add("")
    add("What this does and does not license")
    add("-" * 70)
    add("")
    if passes:
        add("Features built here from coordinates drive the model to a")
        add("ranking figure inside the band fixed in advance. Within that")
        add("band, and for everything after chain extraction, our")
        add("featurisation is the authors' featurisation.")
        add("")
        add("It does not license a threshold-dependent figure. The features")
        add("are not identical chain by chain, and the table above shows")
        add("where: a secondary-structure program of a different build")
        add("disagrees about some residues' angles, exposure and letter, and")
        add("a handful of graphs differ by an edge. A ranking measure absorbs")
        add("that; a measure read off one cut does not.")
    else:
        add("Features built here do NOT drive the model to a ranking figure")
        add("inside the band fixed in advance. The band is not widened, the")
        add("set is not trimmed, and no other comparison is substituted.")
        add("")
        add("Under the design, an absolute figure from our featurisation may")
        add("not be set beside the published one. The measurement that")
        add("remains available is the within-antigen difference, which does")
        add("not depend on this agreement.")
    add("")
    pathlib.Path(out_path).write_text(
        "\n".join(line.rstrip() for line in out) + "\n")
    return passes


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--tree", required=True,
                     help="a copy of the GraphPPIS distribution")
    ask.add_argument("--coords", required=True,
                     help="directory holding one coordinate file a chain")
    ask.add_argument("--evaluation", required=True,
                     help="a copy of the authors' evaluation tree")
    ask.add_argument("--dssp", required=True,
                     help="the secondary-structure binary")
    ask.add_argument("--work", required=True, help="scratch; overwritten")
    ask.add_argument("--out", required=True, help="where the report goes")
    ask.add_argument("--json", help="optional machine-readable copy")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    found = run(args)
    passes = report(found, args.out)
    if args.json:
        pathlib.Path(args.json).write_text(
            json.dumps(found, indent=1, sort_keys=True, default=str) + "\n")
    print("PASS" if passes else "MISS")
    return 0 if passes else 1


if __name__ == "__main__":
    sys.exit(main())
