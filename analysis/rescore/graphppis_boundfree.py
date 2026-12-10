# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The published predictor, scored on bound and on free coordinates.

Stage three of three. Stage one prepared the coordinates and stage two scored
them; this reads those scores against the labels and the mask, and reports the
difference. The order matters and is not cosmetic: at the point the scores
were produced, no label, no mask and no case set was in the process that
produced them, so no score can have been conditioned on what it is now
compared against.

Nothing about the measurement is decided here. `../../docs/rescore_design.md`
fixed every choice in advance and this script calls the functions the rest of
the work already uses rather than writing new ones: the residue set and the
mask come from `../feat/freetable.py`, the per-antigen area under the curve
from `episieve.featscore.score_feature`, the interval from
`episieve.featscore.cluster_mean`, the test from `../db5/score.py`'s exact
sign test, and the benchmark arm's subset from the same `pick` the feature
tables are built on.

Two arms are reported and the design gives them different standing. The 389
antigens are the measurement. The docking benchmark's main arm is a
replication on a different collection of proteins in two coordinate states;
it is reported in its own table, it does not enter the family the p-values are
corrected over, and if the two disagree both are reported and the
disagreement is the finding.

Inside the benchmark arm two estimates are reported side by side with equal
standing - the full set, and the set with the cases whose bound entry the
method was fitted on removed. Neither is called the primary. The reason they
are reported together, and the reason the full one is not quietly preferred,
is that the overlap there is one-sided: it falls on the bound structures and
not at all on the unbound ones, so it does not cancel inside a within-case
difference the way an evenly spread overlap would.

No threshold-dependent figure appears anywhere below, on either arm. Not
accuracy, not precision, not recall, not F1, not the correlation coefficient,
and not the cut the method's prediction script carries. The design forbids
them here and gives its reason: features built from coordinates in this
environment reproduce the method's published ranking figure inside the band
fixed in advance, while disagreeing with the distributed features chain by
chain in exposure, in backbone angle and in secondary-structure letter. A
ranking measure absorbs that disagreement; a figure read off one cut does not.

The modules of this repository are loaded by file path rather than by name,
because two directories of it hold a module called `score` and a bare import
would silently take whichever one the path happened to reach first.
"""
import argparse
import csv
import gzip
import importlib.util
import json
import os
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from episieve.featscore import (CONTROL, AntigenFeatures,         # noqa: E402
                                cluster_mean, holm, score_feature)

#: The name the score is carried under. It is in `episieve.featscore.DIRECTION`
#: with +1, fixed there before any score of it was read.
METHOD = "graphppis"

#: The two coordinate states of each arm, named as each arm names them.
ANTIGEN_SIDES = ("bound", "free")
BENCH_READINGS = (("bound", "bound_single"), ("free", "free_single"))

#: The distributed file the method was fitted on.
FITTED = "Train_335"

#: The external yardstick this report was first written against: the
#: difference in area under the curve Rahman et al. 2016
#: (doi:10.1074/jbc.M116.729020) measured between the best-discriminating
#: algorithm and the next best.
#:
#: WITHDRAWN AS A STANDARD, and kept here only because the line it produced
#: is kept. The quotation that fixed it was read from an abstract-level
#: record; the full text is not reachable from this environment, so the
#: figure is not verified at the level a standard of the field needs. It is
#: printed as source-unverified, nothing is read against it, and the
#: comparisons the report makes are internal: the eleven features' own
#: increments and their own bound-free differences, from committed tables.
YARDSTICK = 0.05
#: Where the internal scale is read from. Each is a committed output of this
#: repository and none is recomputed here.
SCALES = (("antigen increments", "analysis/feat/increment_gains.tsv"),
          ("antigen bound-free", "analysis/feat/bftable.txt"),
          ("benchmark increments", "analysis/db5/db5_tables.txt"))
#: The control features, which are the ten the feature study reports beside
#: the displacement parameter. `bfactor_z` is named apart from them because
#: the comparison the report makes is against each separately.
SUBJECT = "bfactor_z"
CONTROLS = ("ellipsoid_pi", "cx", "hse_up", "hse_down", "hse_discotope2",
            "parker", "emini", "flexibility", "kolaskar_tongaonkar",
            "chou_fasman_turn")

#: The three subjects of the design and what became of each. Settled before
#: any bound-against-free figure of any of them was read; the two that are
#: absent are absent on installability, recorded in `docs/install_survey.md`.
FAMILY = (
    ("GraphPPIS", True,
     "ran; the simplified model, its reproduction check passed"),
    ("ScanNet", False,
     "not run; not installable as shipped, and the design forbids editing "
     "numerical code to port it"),
    ("EquiPPIS", False,
     "not run; its preprocessing needs a sequence database and an embedding "
     "release this environment cannot reach"))

#: Corrections to this report, each quoting what it corrects. The published
#: wording is not overwritten: it stays where it was and is answered here,
#: which is what a correction is. `report` checks that every quotation below
#: still occurs in the text it has just built, so a correction cannot be left
#: answering a sentence that is no longer there.
CORRECTIONS = (
    ("the ground on which one subject is out of the family",
     "the design forbids editing numerical code to port it",
     "The design forbids no edit. What it excludes is a subject: \"Our own "
     "implementation of a step of any method. It is not a substitute for the "
     "method, and no figure from it is ever reported as a figure from the "
     "tool.\" So a port may be written; what may not happen is that a figure "
     "produced through our rewrite of that method's numerical code is "
     "reported as a figure from that method, which is the only use a port "
     "would have had here. The row's standing does not change: the subject "
     "is out of the family because it could not be installed as shipped, "
     "which `docs/install_survey.md` records with the pinned dependencies "
     "and the two points where the compatibility stack breaks."),
    ("the external yardstick",
     "the yardstick this is read against",
     "Withdrawn as a standard of the field, and its source unverified. The "
     "bibliographic record is confirmed; the two values the figure is the "
     "difference of are not in the part of the record reachable from here, "
     "the abstract of PMID 27189949 carrying no area under the curve for "
     "any algorithm and the repository that holds the article, PMC4938180, "
     "serving no full text for it, so the quotation could not be checked "
     "at its source. Nothing in this report is read against it; it is "
     "printed as source-unverified because the line it produced is kept "
     "rather than overwritten. The comparisons that take its place are "
     "internal and are printed beside it. `analysis/corrections.txt` "
     "carries the same withdrawal for every other committed file that "
     "presents the figure, each quoted where it stands."),
)

def _mean(cell):
    return cell["mean"] if isinstance(cell, dict) else cell


def gains_of(path):
    """Mean incremental gain over accessibility per feature, cluster-robust
    on the antigen, from the committed per-antigen table. Not recomputed:
    the gains themselves are read."""
    held = {}
    with pathlib.Path(path).open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            held.setdefault(row["feature"], []).append(
                (row["antigen"], float(row["gain"])))
    return {f: (len(v), _mean(cluster_mean([g for _, g in v],
                                           [a for a, _ in v])))
            for f, v in held.items()}


def bound_free_of(path, heading):
    """Per-feature bound AUC, free AUC and their difference, from the block
    of the committed table under `heading`."""
    text = pathlib.Path(path).read_text()
    block = text[text.index(heading) + len(heading):]
    end = block.find("\n## ")
    out = {}
    for line in (block[:end] if end > 0 else block).splitlines():
        if not line.startswith("| ") or "---" in line or "feature" in line:
            continue
        cell = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cell) < 5:
            continue
        try:
            out[cell[0]] = (int(cell[1]), float(cell[2]), float(cell[3]),
                            float(cell[4]))
        except ValueError:
            continue
    return out


def drops_of(path, heading):
    """Per-feature bound reading, free reading and drop, from the block of
    the committed benchmark table under `heading`."""
    text = pathlib.Path(path).read_text()
    block = text[text.index(heading) + len(heading):]
    end = block.find("\n== ")
    out = {}
    for line in (block[:end] if end > 0 else block).splitlines():
        field = line.split()
        if len(field) < 4 or not line.startswith("  ") or field[0] == "feature":
            continue
        try:
            out[field[0]] = (float(field[1]), float(field[2]),
                             float(field[3]))
        except ValueError:
            continue
    return out


def internal_scales():
    """This work's own figures, which the withdrawn yardstick is replaced
    by. Every one is read from a committed output and none is recomputed.

    Three scales, because the quantity this report measures is not the
    quantity any of them measures and the difference is named rather than
    smoothed over: an incremental gain over accessibility is what a feature
    adds to a fit, a bound-free difference in AUROC is the same shape of
    figure as this report's, and the benchmark drop is that difference taken
    on the benchmark's own cases.
    """
    gains = gains_of(ROOT / "analysis" / "feat" / "increment_gains.tsv")
    paired = bound_free_of(
        ROOT / "analysis" / "feat" / "bftable.txt",
        "## What the bound coordinates appear to add: completed labels")
    drops = drops_of(ROOT / "analysis" / "db5" / "db5_tables.txt",
                     "== bound_single against free_single ==")
    out = {}
    for name, table, pick in (("gain", gains, lambda v: v[1]),
                              ("paired", paired, lambda v: v[3]),
                              ("drop", drops, lambda v: v[2])):
        missing = [f for f in (SUBJECT,) + CONTROLS if f not in table]
        if missing:
            raise SystemExit("%s: not in the committed table: %s"
                             % (name, ", ".join(missing)))
        control = sorted(pick(table[f]) for f in CONTROLS)
        out[name] = {"subject": pick(table[SUBJECT]),
                     "low": control[0], "high": control[-1],
                     "n": len(control),
                     "units": (table[SUBJECT][0]
                               if name != "drop" else None)}
    return out


_LOADED = {}


def module_from(name, relative):
    """One module of this repository, loaded from its path and cached."""
    if name not in _LOADED:
        path = ROOT / relative
        spec = importlib.util.spec_from_file_location(f"_bf_{name}", path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        _LOADED[name] = module
    return _LOADED[name]


def freetable():
    return module_from("freetable", "analysis/feat/freetable.py")


def db5():
    return module_from("db5score", "analysis/db5/score.py")


def folds():
    return module_from("fold_check", "analysis/db5/fold_check.py")


def overlap_module():
    return module_from("overlap", "analysis/rescore/graphppis_overlap.py")


def scores_of(path):
    """Every chain stage two scored, and every chain it refused.

    A refusal's text is put on one line: some of them arrive with the
    secondary-structure program's own newlines in them, and a report whose
    table is broken in half by a quoted error message is harder to read than
    the same message on one line.
    """
    scored, refused = {}, {}
    with open(path) as handle:
        for line in handle:
            rec = json.loads(line)
            if "error" in rec:
                refused[rec["key"]] = " ".join(rec["error"].split())
            else:
                scored[rec["key"]] = rec["score"]
    return scored, refused


def strat_records(path):
    """The committed per-residue table, by accession."""
    out = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            rec = json.loads(line)
            if "error" not in rec:
                out[rec["accession"]] = rec
    return out


def at_positions(frame, values, wanted):
    """One column on the residues asked for, with nothing where it is absent.

    `frame` is the position of each scored residue and `values` its score, in
    the same order; `wanted` is the residue set of the measurement. A residue
    the method did not score, or whose position could not be established, gets
    no value rather than a substituted one, and is then dropped by the finite
    filter inside the scorer.
    """
    place = {}
    for position, value in zip(frame, values):
        if position is not None:
            place.setdefault(int(position), float(value))
    return np.asarray([np.nan if p is None else place.get(int(p), np.nan)
                       for p in wanted], dtype=float)


def enough(data, feature, minimums):
    """The design's own two minimums, on the residues this column values."""
    least_positive, least_negative = minimums
    sel = data.mask(stratified=True)
    keep = sel & np.isfinite(np.asarray(data.values[feature], dtype=float))
    y = np.asarray(data.epitope, dtype=bool)[keep]
    return (int(y.sum()) >= least_positive
            and int((~y).sum()) >= least_negative)


def antigen_arm(index, scores, refused):
    """One row per antigen: the two areas under the curve and their difference."""
    ft = freetable()
    minimums = (ft.MIN_POSITIVE, ft.MIN_NEGATIVE)
    strat = antigen_arm.strat
    rows, dropped = [], []
    for entry in index.get("antigens", ()):
        accession = entry["accession"]
        rec = strat.get(accession)
        if rec is None:
            dropped.append((accession, "no committed per-residue record"))
            continue
        arr = ft.columns(rec)
        if arr is None:
            dropped.append((accession,
                            "the committed record values no column"))
            continue
        ok = ft.shared(arr)
        positions = np.asarray(rec["positions"])[ok]
        label = np.asarray(rec[ft.LABEL], dtype=bool)[ok]
        built, reason = {}, None
        for side in ANTIGEN_SIDES:
            block = entry["sides"][side]
            if block["key"] not in scores:
                reason = ("the method refused the " + side + " chain: "
                          + refused.get(block["key"], "no score written"))
                break
            values = scores[block["key"]]
            if len(values) != len(block["positions"]):
                reason = (f"the {side} score has {len(values)} of "
                          f"{len(block['positions'])} residues")
                break
            rsa = arr[(side, "rsa")][ok]
            data = AntigenFeatures(
                antigen=accession, pdb_id=block["entry"], chain=block["chain"],
                values={METHOD: at_positions(block["positions"], values,
                                             positions),
                        CONTROL: rsa},
                epitope=label, surface=rsa >= ft.GATE,
                source="complex" if side == "bound" else "free")
            if not enough(data, METHOD, minimums):
                reason = ("too few labelled or unlabelled residues the "
                          f"method scored, on the {side} side")
                break
            built[side] = data
        if reason is not None:
            dropped.append((accession, reason))
            continue
        got = {side: score_feature(built[side], METHOD, stratified=True,
                                   control=None)
               for side in ANTIGEN_SIDES}
        rows.append({
            "accession": accession,
            "pdb": entry["sides"]["bound"]["entry"],
            "chain": entry["sides"]["bound"]["chain"],
            "ref_pdb": entry["sides"]["free"]["entry"],
            "ref_chain": entry["sides"]["free"]["chain"],
            "auc_bound": got["bound"].auc, "auc_free": got["free"].auc,
            "difference": got["bound"].auc - got["free"].auc,
            "n_positive_bound": got["bound"].n_positive,
            "n_negative_bound": got["bound"].n_negative,
            "n_positive_free": got["free"].n_positive,
            "n_negative_free": got["free"].n_negative})
    return rows, dropped


def chain_lookup(features, keep, states):
    """Each kept case's sides and chains, with the metadata a subset needs."""
    out = {}
    for path in features:
        with open(path) as handle:
            for line in handle:
                rec = json.loads(line)
                if "error" in rec or rec["case"] not in keep:
                    continue
                for which in ("receptor", "ligand"):
                    block = rec[which]
                    out[(rec["case"], which)] = {
                        "case": rec["case"], "side": which,
                        "arm": rec["arm"], "difficulty": rec["difficulty"],
                        "scop_redundant": rec["scop_redundant"] == "1",
                        "generated": bool(block.get("multimer")
                                          or rec.get("multimer")),
                        "stratum": states.get((block["unbound_pdb"],
                                               block["unbound_chains"]),
                                              "unknown"),
                        "bound_pdb": block["bound_pdb"],
                        "bound_chains": block["bound_chains"],
                        "unbound_pdb": block["unbound_pdb"],
                        "chains": block["chains"]}
    return out


def benchmark_arm(index, scores, refused, lookup):
    """One row per side per coordinate state: its area under the curve.

    A side is one row because that is the shape `../db5/score.py` works in and
    the shape the feature tables of the same cases are in; the case is formed
    from its sides afterwards, by that file's own function.
    """
    ft = freetable()
    minimums = (ft.MIN_POSITIVE, ft.MIN_NEGATIVE)
    prepared = {}
    for block in index.get("benchmark", ()):
        prepared[(block["case"], block["side"], block["chain_index"],
                  block["state"])] = block
    rows = {state: [] for state, _ in BENCH_READINGS}
    dropped = []
    for (case, which), meta in sorted(lookup.items()):
        for state, reading in BENCH_READINGS:
            label, rsa, value, reason = [], [], [], None
            for position, chain in enumerate(meta["chains"]):
                block = prepared.get((case, which, position, state))
                if block is None:
                    reason = "no chain was prepared"
                    break
                if block["key"] not in scores:
                    reason = ("the method refused the chain: "
                              + refused.get(block["key"], "no score written"))
                    break
                values = scores[block["key"]]
                if len(values) != len(block["positions"]):
                    reason = (f"the score has {len(values)} of "
                              f"{len(block['positions'])} residues")
                    break
                frame = (chain["positions"] if state == "bound"
                         else chain.get("free_positions"))
                if frame is None:
                    reason = "no chain was paired on the free side"
                    break
                label.extend(chain["label"])
                rsa.extend(np.nan if v is None else v
                           for v in chain["readings"][reading]["rsa"])
                value.extend(at_positions(block["positions"], values, frame))
            if reason is not None:
                dropped.append((case, which, state, reason))
                continue
            exposure = np.asarray(rsa, dtype=float)
            data = AntigenFeatures(
                antigen=f"{case} {which}", pdb_id=meta["bound_pdb"],
                chain=which,
                values={METHOD: np.asarray(value, dtype=float),
                        CONTROL: exposure},
                epitope=np.asarray(label, dtype=bool),
                surface=np.nan_to_num(exposure, nan=-1.0) >= ft.GATE)
            if not enough(data, METHOD, minimums):
                dropped.append((case, which, state,
                                "too few labelled or unlabelled residues "
                                "the method scored inside the mask"))
                continue
            got = score_feature(data, METHOD, stratified=True, control=None)
            rows[state].append({
                "case": case, "side": which, "arm": meta["arm"],
                "difficulty": meta["difficulty"], "stratum": meta["stratum"],
                "generated": meta["generated"],
                "scop_redundant": meta["scop_redundant"],
                "bound_pdb": meta["bound_pdb"],
                "unbound_pdb": meta["unbound_pdb"],
                "auc": got.auc, "n_positive": got.n_positive,
                "n_negative": got.n_negative,
                "n_residues": got.n_positive + got.n_negative})
    return rows, dropped


def paired(by_state, unit):
    """The two states, the difference, the interval and the exact sign test."""
    bound, free = by_state["bound"], by_state["free"]
    shared = sorted(set(bound) & set(free))
    drop = [bound[c] - free[c] for c in shared]
    pos, neg, tie, p = db5().sign_test(drop)
    return {"bound": cluster_mean([bound[c] for c in shared], shared),
            "free": cluster_mean([free[c] for c in shared], shared),
            "difference": cluster_mean(drop, shared),
            "pos": pos, "neg": neg, "tie": tie, "p": p,
            "units": len(shared), "unit": unit}


def antigen_summary(rows, dropped_units=()):
    """The antigen arm, over the units it has, clustered on the antigen."""
    out = set(dropped_units)
    keep = [r for r in rows if r["accession"] not in out]
    return paired({"bound": {r["accession"]: r["auc_bound"] for r in keep},
                   "free": {r["accession"]: r["auc_free"] for r in keep}},
                  "antigen")


def benchmark_summary(rows, **kw):
    """The benchmark arm, over the cases it has, clustered on the case."""
    picked = {state: db5().pick(rows[state], **kw)
              for state, _ in BENCH_READINGS}
    out = paired({state: db5().per_case(picked[state], "auc")
                  for state in picked}, "case")
    out["sides"] = {state: len(picked[state]) for state in picked}
    return out


def fitted_set(datasets):
    """The entry-and-chain identifiers of the file the method was fitted on."""
    module = overlap_module()
    return {module.split(i) for i in module.chains_of(
        pathlib.Path(datasets) / f"{FITTED}.pkl")}


def benchmark_overlap(lookup, fitted):
    """Which kept cases share a structure with the fitted set, and on which side.

    The bound side is counted on the chains that were actually scored, which
    are the chains of the distributed coordinate file, so the count does not
    depend on the receptor-and-ligand labelling of the benchmark's own table.
    The unbound side is counted over a case's unbound entries pooled, for the
    same reason: pooled, the count is the same whichever way round the two
    sides of a case are labelled.
    """
    bound_cases, unbound_cases = set(), set()
    bound_chains, bound_entries, unbound_entries = set(), set(), set()
    for (case, _which), meta in lookup.items():
        entry = (meta["bound_pdb"] or "").lower()
        free_entry = (meta["unbound_pdb"] or "").lower()
        for chain in meta["chains"]:
            if (entry, chain["bound_chain"]) in fitted:
                bound_cases.add(case)
                bound_chains.add(f"{entry}{chain['bound_chain']}")
                bound_entries.add(entry)
            if chain["free_chain"] and (free_entry, chain["free_chain"]) \
                    in fitted:
                unbound_cases.add(case)
                unbound_entries.add(free_entry)
    return {"bound_cases": sorted(bound_cases),
            "unbound_cases": sorted(unbound_cases),
            "bound_chains": sorted(bound_chains),
            "bound_entries": sorted(bound_entries),
            "unbound_entries": sorted(unbound_entries)}


def antigen_overlap(rows, fitted):
    """Which of our antigens the method was fitted on, by identifier only."""
    return sorted(row["accession"] for row in rows
                  if (row["pdb"].lower(), row["chain"]) in fitted)


def swapped_sides(lookup, structures):
    """Cases whose table lists the two sides in the other order to the files.

    Found rather than assumed, and reported rather than corrected. The
    benchmark's own table names a receptor and a ligand; the coordinate files
    it distributes name an r side and an l side; for some cases the two
    namings are the other way round. It is recorded because the committed
    feature tables of these same cases read the features out of the file and
    the metadata out of the table, so for such a case the unbound entry name,
    the unbound state and the mapping loss printed against one side belong to
    the other side of the same case.
    """
    db5_features = module_from("db5features", "analysis/db5/features.py")
    cache = db5_features.chain_sets(pathlib.Path(structures))
    cases = {}
    for (case, which), meta in lookup.items():
        cases.setdefault(case, {})[which] = meta
    out = []
    for case, sides in sorted(cases.items()):
        if len(sides) != 2:
            continue
        want = {db5_features.SIDE_CODE[w]: set(m["bound_chains"])
                for w, m in sides.items()}
        code = case.split("_")[0].upper()
        for prefix in sorted(p for p in cache
                             if p == code or (len(p) == len(code)
                                              and p[1:] == code[1:])):
            got = cache[prefix]
            if all(got.get(s) == want[s] for s in want):
                break
            if got.get("r") == want.get("l") and got.get("l") == want.get("r"):
                out.append(case)
                break
    return out


def span(cell, places=4):
    lo, hi = cell["lo"], cell["hi"]
    if not np.isfinite(lo):
        return "-"
    return f"[{lo:+.{places}f},{hi:+.{places}f}]"


def wrap(text, indent, width=72):
    """Fill to `width`, every line indented by `indent` spaces."""
    lines, line = [], ""
    for word in text.split():
        if line and len(line) + 1 + len(word) > width - indent:
            lines.append(" " * indent + line)
            line = word
        else:
            line = (line + " " + word) if line else word
    if line:
        lines.append(" " * indent + line)
    return lines


def head():
    return (f"  {'set':<32s}{'n':>4s} {'bound':>7s} {'free':>7s} "
            f"{'difference':>11s} {'95% CI':>20s} {'+/-':>9s} {'p':>9s}")


def line(label, got):
    return (f"  {label:<32s}{got['units']:>4d} "
            f"{got['bound']['mean']:7.4f} {got['free']['mean']:7.4f} "
            f"{got['difference']['mean']:+11.4f} {span(got['difference']):>20s} "
            f"{got['pos']:>4d}/{got['neg']:<4d} {got['p']:9.2e}")


def report(found, out_path):
    """The whole measurement, written so that a reader can see its shape."""
    out = []

    def add(text=""):
        out.append(text)

    add("GraphPPIS, the simplified model, on bound and on free coordinates")
    add("=" * 72)
    add()
    add("One published method, one measure, two collections of proteins each")
    add("solved twice. The question is not whether the method is good. It is")
    add("whether the figure it earns depends on its being handed the")
    add("coordinates of the very complex it is asked to predict.")
    add()
    add("WHAT WAS RUN. The simplified model, which is the method's own")
    add("default and the only one that can run here: the full model needs two")
    add("sequence profiles from databases this environment cannot hold. The")
    add("weights are the distributed ones, unchanged, and the same file that")
    add("reproduced the published ranking figure on the method's own held-out")
    add("set inside the band fixed in advance.")
    add()
    add(f"  model                                {found['model']}")
    add(f"  weight file                          {found['weights']}")
    add()
    add("WHAT WAS GIVEN TO IT. One chain at a time, the antibody or the")
    add("partner gone, which is the isolated-chain convention the feature")
    add("study uses and the only form in which bound coordinates are a")
    add("possible input rather than an impossible one. The chain was cut out")
    add("by the method's own chain extractor. Three things in a deposited")
    add("chain make the method refuse it, and none of the three is a property")
    add("of the protein - a residue inserted under a letter, a numbering that")
    add("jumps, a residue modelled without its alpha carbon - so the prepared")
    add("file is renumbered from one and those residues are left out. No")
    add("coordinate, residue name, atom or order is changed by that, and the")
    add("original numbers are what every alignment below is keyed on.")
    add()
    for label, key in (("chains prepared", "prepared"),
                       ("  numbering rewritten", "renumbered"),
                       ("  carrying an inserted residue", "inserted"),
                       ("  a residue had no alpha carbon", "no_alpha_carbon"),
                       ("chains the method refused", "refused"),
                       ("  deposited as a bare backbone or less",
                        "backbone_only")):
        add(f"  {label:<38s}{found['inputs'][key]:>6d}")
    add()
    add("  A model deposited as alpha carbons alone, or as a backbone with")
    add("  no carbonyl oxygen, carries nothing for the secondary-structure")
    add("  program to find a hydrogen bond in, and that program is a step of")
    add("  the method rather than of ours. Such a chain is counted on the")
    add("  last line above and named where it costs a unit.")
    add()

    add("The antigens: the set solved twice")
    add("-" * 72)
    add()
    add("The residue set and the mask are the committed ones and are not")
    add("rebuilt here: a residue enters only where exposure and the")
    add("displacement parameter are valued in both readings, and the mask is")
    add("each structure's own exposure at or above the gate the feature study")
    add("fixed. The unit is the antigen, the interval is clustered on the")
    add("antigen, the test is the exact two-sided sign test over antigens,")
    add("and the absolute figure stands beside the difference everywhere")
    add("below so that a difference cannot be read without the level it moved")
    add("from.")
    add()
    add(head())
    add(line("every antigen scored both ways", found["antigen"]))
    if found["antigen_clean"] is not None:
        add(line("the one fitted-on unit dropped", found["antigen_clean"]))
    add()
    add(f"  the yardstick this is read against   {YARDSTICK:.2f} of AUC")
    add("  (Rahman et al. 2016, doi:10.1074/jbc.M116.729020: the gap that")
    add("  work measured between the best-discriminating algorithm and the")
    add("  next best)")
    add()
    add("  SOURCE UNVERIFIED, AND WITHDRAWN AS A STANDARD. The four lines")
    add("  above are kept as they were published rather than overwritten,")
    add("  and this is their correction. The bibliographic record is")
    add("  confirmed, but the two values that figure is the difference of")
    add("  are not in the part of the record this environment can read: the")
    add("  abstract carries no area under the curve for any algorithm, and")
    add("  the repository that holds the article, PMC4938180, serves no")
    add("  full text for it. So the quotation it was taken from could not")
    add("  be checked at its source, and a number used as a standard of the")
    add("  field has to be. Nothing below is read against it. What the")
    add("  differences of this report are read against instead is this")
    add("  work's own scale, from committed tables:")
    add()
    scale = found["scales"]
    add(f"  this method, the antigen arm                     "
        f"{found['antigen']['difference']['mean']:+8.4f}")
    add(f"  this method, the benchmark arm, the full set     "
        f"{found['bench_full']['difference']['mean']:+8.4f}")
    add(f"  this method, the benchmark arm, overlap removed  "
        f"{found['bench_clean']['difference']['mean']:+8.4f}")
    add()
    add(f"  the displacement parameter's incremental gain over")
    add(f"    accessibility, {scale['gain']['units']} antigens             "
        f"       {scale['gain']['subject']:+8.4f}")
    add(f"  the ten control features, the same gain  "
        f"{scale['gain']['low']:+8.4f} to {scale['gain']['high']:+8.4f}")
    add(f"  the displacement parameter's own bound-free difference")
    add(f"    in AUROC, {scale['paired']['units']} antigens                "
        f"       {scale['paired']['subject']:+8.4f}")
    add(f"  the ten control features, the same       "
        f"{scale['paired']['low']:+8.4f} to {scale['paired']['high']:+8.4f}")
    add(f"  the displacement parameter's bound-free drop on the")
    add(f"    benchmark's own cases                         "
        f"  {scale['drop']['subject']:+8.4f}")
    add(f"  the ten control features, the same       "
        f"{scale['drop']['low']:+8.4f} to {scale['drop']['high']:+8.4f}")
    add()
    add("  Read as sizes and not as the same measurement. An incremental")
    add("  gain is what a feature adds to a fit that already has")
    add("  accessibility; a bound-free difference in AUROC is the shape of")
    add("  figure this report computes; the drop is that difference taken on")
    add("  the benchmark's cases. The displacement parameter's difference")
    add("  runs the other way in sign, because its bound reading sits below")
    add("  chance, and its own tables say so. The sets are not identical")
    add("  either: the gains are on the larger survey set, the bound-free")
    add("  column on the antigen set of the feature study, and the drop on")
    add("  the benchmark cases. What the comparison supports is an order of")
    add("  magnitude: this method's difference is of the size of the control")
    add("  features' figures and an order below the displacement")
    add("  parameter's.")
    add()
    add(f"  units the arm was offered            "
        f"{found['antigen_offered']:>6d}")
    add(f"  units scored on both sides           "
        f"{found['antigen']['units']:>6d}")
    add(f"  units not scored                     "
        f"{len(found['antigen_dropped']):>6d}")
    add()
    if found["antigen_dropped"]:
        add("  Why each unit is absent. Every one of these is a refusal by")
        add("  the method or by its own input, and none is a unit removed for")
        add("  its result.")
        add()
        for accession, reason in found["antigen_dropped"]:
            add(f"    {accession:<10s} {reason}")
        add()
    add("OVERLAP ON THIS ARM. By identifier only, so it is a floor and not")
    add("an estimate: a close relative deposited under another code is not")
    add("counted at all.")
    add()
    add(f"  antigen chains the method was fitted on   "
        f"{len(found['antigen_fitted']):>4d}"
        + (f"   {', '.join(found['antigen_fitted_named'])}"
           if found["antigen_fitted"] else ""))
    add(f"  reference chains it was fitted on         "
        f"{found['reference_fitted']:>4d}")
    add()
    add("  The arm proceeds on the full set, with that unit in it, and the")
    add("  second row of the table reports the set without it. Neither")
    add("  replaces the other.")
    add()

    add("The docking benchmark: the same measure, different proteins")
    add("-" * 72)
    add()
    add("A replication, not a member of the family. It is reported here, it")
    add("does not enter the correction below, and its result neither confirms")
    add("nor overturns the antigen arm by arithmetic.")
    add()
    add(f"  cases the arm was put on             "
        f"{found['bench_cases']:>6d}")
    add("  which is the set the displacement-parameter figure of the feature")
    add("  study is reported on, so that the two are the same cases. The main")
    add("  arm of that study holds 190; the smaller number is the")
    add("  consequence of one column of ours not being valued for every")
    add("  structure. THAT IS A PROPERTY OF OUR FEATURE AND NOT A JUDGEMENT")
    add("  ABOUT THE COMPLEX, so the larger number is context here and every")
    add("  count below, the overlap included, is on the set actually used.")
    add()
    add(head())
    add(line("the full set", found["bench_full"]))
    add(line("the fitted-on cases removed", found["bench_clean"]))
    add()
    add("NEITHER OF THOSE TWO ROWS IS THE PRIMARY. The design reports both")
    add("with equal standing, and this says so rather than leaving a reader")
    add("to infer which one was meant.")
    add()
    add("AND THE FULL ROW IS BIASED UPWARD BY CONSTRUCTION. The overlap on")
    add("this arm is one-sided. It falls on the bound structures and not at")
    add("all on the unbound ones:")
    add()
    add(f"  bound entries the method was fitted on    "
        f"{len(found['bench_overlap']['bound_entries']):>4d}")
    add(f"  bound chains the method was fitted on     "
        f"{len(found['bench_overlap']['bound_chains']):>4d}")
    add(f"  cases touched on the bound side           "
        f"{len(found['bench_overlap']['bound_cases']):>4d}")
    add(f"  unbound entries the method was fitted on  "
        f"{len(found['bench_overlap']['unbound_entries']):>4d}")
    add(f"  cases touched on the unbound side         "
        f"{len(found['bench_overlap']['unbound_cases']):>4d}")
    add()
    add("  The measure is a difference within each case, bound minus free.")
    add("  If having been fitted on a structure helps that structure's score,")
    add("  it helps only the side it lands on. Here it lands on the bound")
    add("  side, so it enters the difference with a positive sign: the full")
    add("  row's difference is pushed UP by the overlap, and the row with")
    add("  those cases removed is the row the overlap cannot push. An")
    add("  overlap spread evenly over both sides would largely cancel inside")
    add("  a within-case difference. This one cannot.")
    add()
    add("  The direction above was fixed before any figure of this arm was")
    add("  read, and is stated because it is directional, not because the")
    add("  figures came out one way. Whether the two rows differ at all is a")
    add("  separate question, and the rows answer it.")
    add()
    add(f"  sides that entered, bound / free     "
        f"{found['bench_full']['sides']['bound']:>4d} / "
        f"{found['bench_full']['sides']['free']}")
    add(f"  readings not scored                  "
        f"{len(found['bench_dropped']):>6d}")
    add()
    if found["bench_dropped"]:
        add("  Why a reading is absent:")
        add()
        counted = {}
        for case, which, state, reason in found["bench_dropped"]:
            counted.setdefault(reason, []).append(f"{case} {which} {state}")
        for reason, which in sorted(counted.items(),
                                    key=lambda kv: -len(kv[1])):
            add(f"    {len(which):>4d}  {reason}")
            add(f"          {', '.join(which[:4])}"
                + (f" (+{len(which) - 4} more)" if len(which) > 4 else ""))
        add()

    add("One thing found in the benchmark's own labelling")
    add("-" * 72)
    add()
    add("Found while preparing the coordinates, reported rather than")
    add("corrected, and not a result of this measurement.")
    add()
    add(f"  cases whose table and files order the two sides alike  "
        f"{found['bench_cases'] - len(found['swapped']):>4d}")
    add(f"  cases where the two orderings are opposite             "
        f"{len(found['swapped']):>4d}")
    add()
    add("  The benchmark's table names a receptor and a ligand; the files it")
    add("  distributes name an r side and an l side. For the cases on the")
    add("  second line the two namings are opposite, so the features our")
    add("  pipeline reads out of the r file carry the metadata our table")
    add("  holds for the receptor, which for those cases is the other side's")
    add("  metadata: its unbound entry name, its unbound state and its")
    add("  mapping loss.")
    add()
    add("  WHAT IT DOES NOT CHANGE. A case's value is the mean over the")
    add("  sides it contributes, so where both sides are present the case")
    add("  value is the same whichever way round they are labelled. Every")
    add("  one of these cases contributes both sides to the reported set, so")
    add("  no case value and no difference reported anywhere moves because")
    add("  of it. What it could change is which side a per-side filter keeps,")
    add("  and the filter that could have done so - the unbound state - kept")
    add("  both sides of every one of them.")
    add()
    add("  It is recorded because it is a defect in the metadata our own")
    add("  pipeline attaches, it outlives this measurement, and a reader of")
    add("  the benchmark tables should know that it is there.")
    add()
    if found["swapped"]:
        add("  " + ", ".join(found["swapped"]))
        add()

    add("The test, and the family it is corrected over")
    add("-" * 72)
    add()
    add("The sign tests above are exact, two-sided, over units, with ties set")
    add("aside. The family the design corrects over is the methods that")
    add("actually ran, and what became of each of the three subjects was")
    add("settled before any bound-against-free figure was read:")
    add()
    for name, ran, why in found["family"]:
        add(f"  {name:<11s}{'in' if ran else 'out':<5s}{why}")
    add()
    add(f"  methods in the family                "
        f"{found['family_size']:>6d}")
    add(f"  the antigen arm's p, uncorrected     "
        f"{found['antigen']['p']:9.2e}")
    add(f"  the antigen arm's p, Holm-corrected  "
        f"{found['antigen_holm']:9.2e}   over a family of "
        f"{found['family_size']}")
    add()
    add("  With a family of one the correction leaves the figure where it")
    add("  was. That is stated rather than left for a reader to work out, and")
    add("  the family it was corrected over is printed beside it as the")
    add("  design requires. The benchmark arm carries no corrected p because")
    add("  it is not in the family; its uncorrected p is in its own table.")
    add()

    add("Corrections to this report")
    add("-" * 72)
    add()
    for i, (what, quoted, correction) in enumerate(CORRECTIONS, start=1):
        add(f"  {i}. {what}")
        add(f"     the line as published: \"{quoted}\"")
        for chunk in wrap(correction, 5):
            add(chunk)
        add()
    add("  A correction does not remove what it corrects. Both lines above")
    add("  stand where they were written, and a reader who has the earlier")
    add("  version of this file can see what changed and why. The figures of")
    add("  this report are untouched by either: neither correction is about")
    add("  a measurement.")
    add()
    add("What is not here")
    add("-" * 72)
    add()
    add("  No accuracy, precision, recall, F1 or correlation coefficient, on")
    add("  either arm. No figure read off the cut the method's prediction")
    add("  script carries. No area under a precision-recall curve.")
    add()
    add("  No parameter of the method was tuned, no model variant was")
    add("  exchanged for another after a figure was seen, no label was")
    add("  changed, and no unit was dropped for its result. Every absence")
    add("  above is a refusal with its reason beside it.")
    add()
    add("  The free side of the antigen arm is scored on the isolated chain,")
    add("  while the exposure that masks it was computed with the antigen's")
    add("  own oligomer present wherever the committed table had one. The")
    add("  mask is the committed one by design, so that this measurement runs")
    add("  on the residues the feature figures ran on; the asymmetry is")
    add("  between the mask and the input, it will be the same for every")
    add("  method put through this, and it is recorded rather than removed.")
    add()
    add("  The labels are ours and are not the method's. It was fitted on")
    add("  protein-protein interfaces; on the antigen arm it is asked about")
    add("  antibody contacts, which is a different quantity, and on the")
    add("  benchmark arm about protein-protein interfaces, which is the")
    add("  quantity it was fitted on. That difference between the two arms")
    add("  is a reason to read them apart and is not corrected for.")
    add()

    flat = " ".join(" ".join(out).split())
    for _, quoted, _ in CORRECTIONS:
        if " ".join(quoted.split()) not in flat:
            raise SystemExit("a correction answers a line this report no "
                             "longer carries: " + quoted)
    pathlib.Path(out_path).write_text("\n".join(out) + "\n")
    return out


def write_table(path, rows, columns):
    with open(path, "w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(columns)
        for row in rows:
            out.writerow([f"{row[c]:.4f}" if isinstance(row[c], float)
                          else row[c] for c in columns])


ANTIGEN_COLUMNS = ("accession", "pdb", "chain", "ref_pdb", "ref_chain",
                   "auc_bound", "auc_free", "difference",
                   "n_positive_bound", "n_negative_bound",
                   "n_positive_free", "n_negative_free")
BENCH_COLUMNS = ("case", "side", "state", "arm", "difficulty", "stratum",
                 "bound_pdb", "unbound_pdb", "auc", "n_positive",
                 "n_negative")


def run(args):
    os.environ.setdefault("EPISIEVE_WORK", str(ROOT / "work"))
    index = json.loads(pathlib.Path(args.index).read_text())
    scores, refused = scores_of(args.scores)

    antigen_arm.strat = strat_records(args.strat)
    rows, dropped = antigen_arm(index, scores, refused)
    fitted = fitted_set(args.datasets)
    on_fitted = antigen_overlap(rows, fitted)
    reference_fitted = sum(
        1 for r in rows if (r["ref_pdb"].lower(), r["ref_chain"]) in fitted)

    keep = set(folds().reported_cases(args.increments)[
        (args.case_feature, "bound_single")])
    lookup = chain_lookup(args.features, keep, db5().load_states(args.states))
    bench, bench_dropped = benchmark_arm(index, scores, refused, lookup)
    overlap = benchmark_overlap(lookup, fitted)

    blocks = [b for row in index["antigens"] for b in row["sides"].values()]
    blocks += index["benchmark"]
    by_key = {b["key"]: b for b in blocks}
    family_size = sum(1 for _, ran, _ in FAMILY if ran)
    found = {
        "model": "simplified (the method's own default)",
        "weights": "Model/fast_version/GraphPPIS_fast.pkl",
        "inputs": {
            "prepared": len(blocks),
            "renumbered": sum(1 for b in blocks if b["touched"]["renumbered"]),
            "inserted": sum(1 for b in blocks if b["touched"]["inserted"]),
            "no_alpha_carbon": sum(1 for b in blocks
                                   if b["touched"]["no_alpha_carbon"]),
            "refused": len(refused),
            "backbone_only": sum(
                1 for key in refused
                if by_key.get(key, {}).get("touched", {})
                .get("backbone_only"))},
        "antigen_offered": len(index["antigens"]),
        "antigen": antigen_summary(rows),
        "antigen_clean": (antigen_summary(rows, on_fitted)
                          if on_fitted else None),
        "antigen_dropped": dropped,
        "antigen_fitted": on_fitted,
        "antigen_fitted_named": [
            f"{r['pdb'].lower()}{r['chain']} ({r['accession']})"
            for r in rows if r["accession"] in set(on_fitted)],
        "reference_fitted": reference_fitted,
        "bench_cases": len(keep),
        "bench_full": benchmark_summary(bench),
        "bench_clean": benchmark_summary(
            bench, exclude_cases=tuple(overlap["bound_cases"])),
        "bench_overlap": overlap,
        "bench_dropped": bench_dropped,
        "swapped": swapped_sides(lookup, args.structures),
        "family": FAMILY,
        "scales": internal_scales(),
        "family_size": family_size}
    found["antigen_holm"] = holm([(METHOD, found["antigen"]["p"])])[0]

    write_table(args.per_antigen, rows, ANTIGEN_COLUMNS)
    write_table(args.per_side,
                [dict(r, state=state) for state, _ in BENCH_READINGS
                 for r in bench[state]], BENCH_COLUMNS)
    for text in report(found, args.out):
        print(text)
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--index", required=True)
    ask.add_argument("--scores", required=True)
    ask.add_argument("--strat", required=True)
    ask.add_argument("--features", nargs="+", required=True)
    ask.add_argument("--states", required=True)
    ask.add_argument("--increments", required=True)
    ask.add_argument("--structures", required=True)
    ask.add_argument("--datasets", required=True)
    ask.add_argument("--case-feature", default="bfactor_z")
    ask.add_argument("--per-antigen", required=True)
    ask.add_argument("--per-side", required=True)
    ask.add_argument("--out", required=True)
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
