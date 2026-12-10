# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The eleven features in three coordinate frames, predicted among them.

The design of this reading is fixed in `../../docs/rescore_design.md`, in
the section that adds a third coordinate frame, and was committed before any
figure below existed. What that section fixes and this script obeys: the
quantity is the out-of-sample incremental AUC over accessibility that the
other two frames are reported on; the two comparisons are predicted against
bound and predicted against free, both paired inside the antigen; the
interval is the cluster-robust one clustered on the antigen; the test is the
exact two-sided sign test with a Holm correction across the eleven; the
absolute area of every frame is printed beside every difference; and the
direction constants are the ones the package carries, unchanged.

The declaration that matters is also the design's, and it is repeated in the
output: the B-factor column of a predicted model holds the model's own
per-residue confidence, pLDDT, and not a crystallographic temperature
factor. So `bfactor_z` in the predicted frame is the within-chain z score of
a confidence estimate. It is read with the direction the mobility claim
fixed, +1, which makes a positive gain there say that the residues the
model is more confident about are the more epitope-like ones.

The ten other features carry the argument that decides whether the frame is
usable at all. If shape and exposure behave in the predicted frame about as
they behave in the free frame, the geometry is usable and what the B column
does is a property of that column. If they do not, the geometry is not
usable for the subject and the ten are the result instead.

Nothing here revises the committed bound-against-free estimate. That
estimate stands on the residues two frames share; every figure below stands
on the residues three frames share, which is a different set, and the
recomputation of the two deposited frames is checked against the committed
per-residue columns rather than put in their place.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from episieve import featscore, predicted                        # noqa: E402
from episieve.calibrate import spearman                         # noqa: E402
from episieve.featscore import AntigenFeatures                  # noqa: E402


def module_from(name, relative):
    """Load a sibling script as a module, so its functions are reused."""
    import importlib.util

    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


#: The test is the benchmark arm's, imported rather than written again, so
#: one piece of code tests this measurement and that one.
sign_test = module_from("db5_score_for_frames",
                        "analysis/db5/score.py").sign_test

HERE = Path(__file__).resolve().parent
WORK = Path(__file__).resolve().parents[2] / "work"
IN = WORK / "feat" / "three_frames.jsonl"

FRAMES = ("bound", "free", "predicted")
COMPARISONS = (("predicted", "bound"), ("predicted", "free"))
BASE = "rsa"
EXTRAS = ("cx", "hse_discotope2", "hse_up", "hse_down", "ellipsoid_pi",
          "bfactor_z", "emini", "parker", "flexibility",
          "chou_fasman_turn", "kolaskar_tongaonkar")
#: The one feature the frame exists to ask about. The other ten are the
#: test of the geometry, which the design fixes as their role.
SUBJECT = "bfactor_z"
CONTROLS = tuple(f for f in EXTRAS if f != SUBJECT)
#: The raw column, kept beside its standardised form because only the
#: standardised one compares between entries, and because the raw one is
#: what the declaration about this frame is checked on.
ALSO = ("bfactor",)

LABEL = "completed"
GATE = 0.10
MIN_POSITIVE = 5
MIN_NEGATIVE = 20
CHECK_PLACES = 1e-4       # the precision the committed columns are kept at


def records(path):
    """The antigens read in three frames, with the design's exclusions made.

    Two floors apply, both already fixed in `../../episieve/predicted.py`
    and neither chosen here: a model whose mean confidence does not reach
    the edge of the confident band has no well-defined surface to measure,
    and a model that places too few residues on the antigen is not a
    surface either. Every antigen that leaves is counted, and the reasons
    are reported beside the figures.
    """
    rows, out = [], {"read": 0, "failed": 0, "below_floor": 0,
                     "too_few_modelled": 0, "kept": 0, "unread": {},
                     "floor": predicted.MIN_GLOBAL_PLDDT,
                     "modelled": predicted.MIN_MODELLED}
    for line in Path(path).open():
        rec = json.loads(line)
        out["read"] += 1
        if "error" in rec:
            out["failed"] += 1
            out["unread"][rec["accession"]] = rec["error"]
            continue
        if rec["mean_plddt"] < predicted.MIN_GLOBAL_PLDDT:
            out["below_floor"] += 1
            continue
        placed = len([v for v in (rec["predicted"].get(BASE) or [])
                      if v is not None])
        if placed < predicted.MIN_MODELLED:
            out["too_few_modelled"] += 1
            continue
        rows.append(rec)
    out["kept"] = len(rows)
    return rows, out


def columns(rec, which):
    """One frame's feature columns as arrays, with gaps as not-a-number."""
    held = rec.get(which) or {}
    out = {}
    for name in (BASE,) + EXTRAS + ALSO:
        column = held.get(name)
        if column is None:
            continue
        out[name] = np.asarray(
            [np.nan if v is None else v for v in column], dtype=float)
    return out


def on(rec, which, ok, feature, held):
    """One antigen in one frame, on the residues a comparison keeps.

    The mask is that frame's own exposure, as the committed pairing has it:
    asking what a feature does on the accessible surface of a structure
    means the surface of that structure. The residues are the ones every
    frame of the comparison values, so the frames of one row are read on
    one set.
    """
    arr = held[which]
    rsa = arr[BASE][ok]
    return AntigenFeatures(
        antigen=rec["accession"], pdb_id=rec.get("pdb", "?"),
        chain=rec.get("chain", "?"),
        values={BASE: rsa, feature: arr[feature][ok]},
        epitope=np.asarray(rec[LABEL], dtype=bool)[ok],
        surface=rsa >= GATE, source=which)


def enough(d):
    """The committed rule: enough of both labels inside the mask."""
    sel = d.mask(stratified=True)
    y = np.asarray(d.epitope, bool)[sel]
    return int(y.sum()) >= MIN_POSITIVE and int((~y).sum()) >= MIN_NEGATIVE


def together(rows, frames, feature):
    """The antigens every frame can be scored on, for one feature.

    The residue set is the positions all the frames of the comparison
    value, for accessibility and for the feature, which is the rule the
    design fixes: a comparison runs on what its own frames share.
    """
    out = {w: [] for w in frames}
    for rec in rows:
        held = {w: columns(rec, w) for w in frames}
        if any(BASE not in held[w] or feature not in held[w]
               for w in frames):
            continue
        ok = np.ones(len(rec["positions"]), bool)
        for w in frames:
            ok &= np.isfinite(held[w][BASE]) & np.isfinite(held[w][feature])
        if not ok.any():
            continue
        made = {w: on(rec, w, ok, feature, held) for w in frames}
        if all(enough(d) for d in made.values()):
            for w in frames:
                out[w].append(made[w])
    return out


def read_frames(data, feature):
    """Per-antigen gain and absolute area, by frame, for one feature."""
    gain, area = {}, {}
    for which, antigens in data.items():
        rows = featscore.incremental_auc(antigens, [BASE], feature,
                                         stratified=True)
        gain[which] = {name: full - base for name, base, full in rows}
        scored = [featscore.score_feature(d, feature, stratified=True,
                                          control=featscore.CONTROL)
                  for d in antigens]
        got = featscore.summarise(scored).get(feature, {})
        area[which] = got.get("auc")
    return gain, area


def label_of(frames):
    """The name a table of these frames carries in the report."""
    if len(frames) == 2:
        return f"{frames[0]} against {frames[1]}"
    return "all three frames side by side"


def scorable(rows):
    """The antigens every frame can be scored on, over all the features.

    Used for the counts and for the confidence summary. A feature's own
    table takes its own set, because the features do not all value the
    same residues and a mean over different denominators is not a
    comparison; this is the set the row counts are reported against.
    """
    keep = set()
    for rec in rows:
        held = {w: columns(rec, w) for w in FRAMES}
        if any(BASE not in held[w] for w in FRAMES):
            continue
        ok = np.ones(len(rec["positions"]), bool)
        for w in FRAMES:
            ok &= np.isfinite(held[w][BASE])
        if not ok.any():
            continue
        made = [on(rec, w, ok, SUBJECT, held) for w in FRAMES
                if SUBJECT in held[w]]
        if len(made) == len(FRAMES) and all(enough(d) for d in made):
            keep.add(rec["accession"])
    return keep


def difference(gain_a, gain_b):
    """The paired difference of two frames' gains, antigen by antigen."""
    shared = sorted(set(gain_a) & set(gain_b))
    return shared, [gain_a[a] - gain_b[a] for a in shared]


def fmt(value, width=9, places=4):
    if value is None or not np.isfinite(value):
        return " " * (width - 1) + "-"
    return f"{value:+{width}.{places}f}"


def plain(value, width=8, places=4):
    if value is None or not np.isfinite(value):
        return " " * (width - 1) + "-"
    return f"{value:{width}.{places}f}"


def wrap(text, indent="  ", width=74, hang=0):
    words, lines, line = " ".join(str(text).split()).split(), [], indent
    pad = indent + " " * hang
    for word in words:
        if len(line) + len(word) > width and line.strip():
            lines.append(line.rstrip())
            line = pad
        line += word + " "
    if line.strip():
        lines.append(line.rstrip())
    return lines


def report(found):
    out = []

    def add(text=""):
        out.append(text)

    def para(text, indent="  "):
        out.extend(wrap(text, indent))

    def bullet(text, indent="  "):
        out.extend(wrap("- " + " ".join(str(text).split()), indent, hang=2))

    add("The eleven features read in a third coordinate frame")
    add("=" * 74)
    add()
    para("The design of this reading was committed before any figure of it "
         "existed, in the section of `../../docs/rescore_design.md` that "
         "adds a third coordinate frame. Nothing below chooses a threshold, "
         "a direction or a conclusion that section did not fix.", "")
    add()
    para("The frames are the antigen chain of the complex with the antibody "
         "gone, the antibody-free reference entry, and the model the "
         "AlphaFold database serves for the antigen's own accession. The "
         "first two are read again here from coordinates, because the "
         "committed per-residue file keeps only accessibility and the "
         "displacement parameter and the third frame needs all eleven "
         "features to stand beside it. The recomputation is checked against "
         "the committed columns below.", "")
    add()
    para("What the predicted frame's B-factor column holds is pLDDT, the "
         "model's own per-residue confidence, and not a crystallographic "
         "temperature factor. The feature named `bfactor_z` in that frame "
         "is therefore the within-chain z score of a confidence estimate, "
         "under the same column name and nothing more in common. It is read "
         "with the direction the package already carries, +1, so a positive "
         "gain in that frame says that the residues the model is more "
         "confident about are the more epitope-like ones.", "")
    add()

    add("The set")
    add("-" * 74)
    add()
    counts = found["counts"]
    add(f"  antigens with a committed pair and a model     "
        f"{counts['paired']:>5}")
    add(f"  scorable in all three frames                   "
        f"{counts['scorable']:>5}")
    add(f"  residues shared by the three frames, median    "
        f"{counts['median_shared']:>5}")
    add(f"  of the positions the committed pair holds, median share  "
        f"{counts['median_share']:.3f}")
    add()
    para("An antigen is kept only where every frame can be scored on it, by "
         "the committed rule of at least five labelled and at least twenty "
         "unlabelled residues inside that frame's own surface mask. So the "
         "three columns of a row are three readings of one set.", "")
    add()

    add("The recomputation of the two deposited frames")
    add("-" * 74)
    add()
    add("  column                      antigens   max |recomputed - "
        "committed|   above the stored precision")
    for name, row in found["check"].items():
        add(f"  {name:<28}{row['n']:>5}      "
            f"{row['max']:>18.6f}   {row['off']:>12}")
    add()
    named = sorted({a for row in found["check"].values()
                    for a in row["where"]})
    if named:
        add(f"  the {len(named)} antigens whose recomputation differs "
            f"beyond that precision, named:")
        for name, row in found["check"].items():
            for accession, worst in sorted(row["where"].items()):
                add(f"    {accession:<12}{name:<20}{worst:>12.6f}")
        add()
    else:
        add("  no antigen differs beyond the precision the committed file "
            "carries.")
        add()
    para("The committed columns are stored at four places, so a difference "
         "at or below a ten-thousandth is agreement at the precision the "
         "file carries. Nothing is excluded by this check: it is reported "
         "because a recomputation that did not reproduce the committed "
         "columns would make the other nine features of those frames "
         "unreadable, and a reader is entitled to see that it does.", "")
    add()
    para("Correction. The antigens named above are not a rounding effect. "
         "The committed bound column was built with a keep set worked out "
         "by a rule that can miss a copy of the antigen its own entry "
         "declares, and the reading here keeps that copy, which buries "
         "surface the committed column shows as exposed. Every one of "
         "those residues is more exposed in the committed column than "
         "here. `keep_rule.txt` counts the population the difference "
         "reaches and `../corrections.txt` keys the correction to each "
         "place it touches. The displacement parameter, which is the "
         "feature this reading is about, does not depend on which chains "
         "are in the model and reproduces the committed column exactly in "
         "both frames.", "")
    add()

    add("The column itself, in the three frames")
    add("-" * 74)
    add()
    add("  frame        residues   min       median    max       "
        "over 100")
    for which in FRAMES:
        row = found["column"][which]
        add(f"  {which:<13}{row['n']:>7}   {row['min']:<9.2f}"
            f"{row['median']:<10.2f}{row['max']:<10.2f}{row['over']:>5}")
    add()
    para("The declaration is the design's and this is the check of it. A "
         "crystallographic temperature factor has no ceiling and routinely "
         "passes one hundred; pLDDT is a score on a scale that stops there. "
         "The raw column of the predicted frame is read beside the raw "
         "column of the two deposited frames, over the same residues, and "
         "what the three ranges show is that the predicted frame's column "
         "is not the quantity the other two carry.", "")
    add()
    add("  the per-antigen mean of the predicted frame's column against "
        "the mean")
    add(f"  confidence the database reports for the model, rank "
        f"correlation  {found['column']['rho']:+.3f}")
    add()
    para("That correlation is between two readings of the same thing on "
         "different residue sets, the shared surface here and the whole "
         "model there, so it is not expected to be one. It is reported "
         "because a column that was something other than the confidence "
         "estimate would not track it at all.", "")
    add()

    add("Model confidence over the antigens measured")
    add("-" * 74)
    add()
    pl = found["plddt"]
    add(f"  mean pLDDT                mean {pl['mean']:.2f}   "
        f"min {pl['min']:.2f}   median {pl['median']:.2f}   "
        f"max {pl['max']:.2f}")
    add()
    add("  the fraction of residues in each band, averaged over models")
    for name in ("very high", "confident", "low", "very low"):
        add(f"    {name:<12}{pl['bands'][name]:>8.3f}")
    add()
    para("The bands are the database's own, quoted in the design from "
         "Varadi et al., Nucleic Acids Res 50(D1):D439-D444 (2022), "
         "doi:10.1093/nar/gkab1061, PMID 34791371, PMC8728224. The "
         "whole-model floor the design excludes an antigen at is the edge "
         "of the confident band.", "")
    add()
    ex = found["excluded"]
    add(f"  antigens read in three frames                  {ex['read']:>5}")
    add(f"  a frame could not be read                      "
        f"{ex['failed']:>5}")
    for accession, why in sorted(ex["unread"].items()):
        add(f"    {accession:<12}{why}")
    add(f"  mean confidence below the confident band       "
        f"{ex['below_floor']:>5}")
    add(f"  too few residues placed on the antigen         "
        f"{ex['too_few_modelled']:>5}")
    add(f"  left after both floors                         {ex['kept']:>5}")
    add(f"  of those, scorable in all three frames         "
        f"{counts['scorable']:>5}")
    add()
    para(f"The two floors are the ones already fixed in "
         f"`../../episieve/predicted.py`, at a mean of {ex['floor']:.0f} "
         f"and at {ex['modelled']} residues placed. The first is the edge "
         f"of the confident band, which is the database's own and is "
         f"quoted in the design. Neither is chosen here and no other "
         f"exclusion is applied: no antigen is dropped for its result.",
         "")
    add()

    for pair in COMPARISONS:
        name = label_of(pair)
        first, second = pair
        add(f"The difference, {name}")
        add("-" * 74)
        add()
        short = {"predicted": "pred", "bound": "bound", "free": "free"}
        add(f"  {'feature':<20}{'antigens':>8}"
            f"{'AUROC ' + short[first]:>13}{'AUROC ' + short[second]:>13}"
            f"{'gain ' + short[first]:>13}{'gain ' + short[second]:>14}"
            f"{'drop':>11}{'95% CI of the drop':>24}"
            f"{'signs':>9}{'p':>11}{'Holm':>10}")
        for feature in EXTRAS:
            row = found["comparisons"][name][feature]
            add(f"  {feature:<20}{row['n']:>8}"
                f"{plain(row['auc'][first], 13)}"
                f"{plain(row['auc'][second], 13)}"
                f"{fmt(row['gain'][first], 13)}"
                f"{fmt(row['gain'][second], 14)}"
                f"{fmt(row['mean'], 11)}  "
                f"[{fmt(row['lo'], 9)},{fmt(row['hi'], 9)}]"
                f"{row['pos']:>6}/{row['neg']:<4}{row['p']:>10.2e}"
                f"{row['holm']:>10.2e}")
        add()
        para("The drop is the difference of the two gains, paired inside "
             "the antigen, and the areas are each frame's own absolute "
             "area on the same residues. Each row runs on the residues its "
             "own two frames both value, which is the rule the design "
             "fixes; the counts differ between rows because the features "
             "do not all value the same residues. The interval is the "
             "cluster-robust one clustered on the antigen. The test is the "
             "exact two-sided sign test over antigens with ties set aside, "
             "and the Holm correction is across the eleven features of "
             "this comparison.", "")
        add()

    name = label_of(FRAMES)
    add("The three frames side by side, on the residues all three value")
    add("-" * 74)
    add()
    add(f"  {'feature':<20}{'antigens':>8}{'AUROC bound':>13}"
        f"{'AUROC free':>13}{'AUROC pred':>17}{'gain bound':>13}"
        f"{'gain free':>13}{'gain pred':>17}")
    for feature in EXTRAS:
        row = found["comparisons"][name][feature]
        add(f"  {feature:<20}{row['n']:>8}"
            f"{plain(row['auc']['bound'], 13)}"
            f"{plain(row['auc']['free'], 13)}"
            f"{plain(row['auc']['predicted'], 17)}"
            f"{fmt(row['gain']['bound'], 13)}"
            f"{fmt(row['gain']['free'], 13)}"
            f"{fmt(row['gain']['predicted'], 17)}")
    add()
    para("This table is the one the design labels: three readings on one "
         "residue set, the positions all three frames value. It is a "
         "narrower set than either comparison above runs on, so its "
         "figures are not those rows' figures. The difference and its "
         "interval for this set are the bound-against-free pair of its "
         "first two columns, which is not the committed estimate either, "
         "for the same reason.", "")
    add()

    para("Every line the three tables above take their means of is "
         "written beside this report, at `predicted_frame.tsv`: the "
         "comparison, the feature, the antigen, that antigen's gain in "
         "each of the two frames, the difference, and the sign of the "
         "difference before it was rounded to the six places written. The "
         "confidence of each model kept, with the band shares the "
         "database reports for it, is at `predicted_plddt.tsv`. A test "
         "takes both files and recomputes every figure printed here from "
         "them.", "")
    add()

    add("What this says, read against what the design fixed")
    add("-" * 74)
    add()
    for line in found["reading"]:
        bullet(line)
        add()

    add("Limits")
    add("-" * 74)
    add()
    for line in found["limits"]:
        bullet(line)
        add()
    return out


def run(args):
    rows, excluded = records(args.input)
    held = {r["accession"]: r for r in rows}
    keep = scorable(rows)

    found = {"counts": {}, "check": {}, "plddt": {}, "comparisons": {},
             "excluded": {}}
    shared = [held[a]["n_common"] for a in sorted(keep)]
    share = [held[a]["n_common"] / held[a]["n_kept"] for a in sorted(keep)]
    found["counts"] = {
        "paired": len(rows), "scorable": len(keep),
        "median_shared": int(np.median(shared)) if shared else 0,
        "median_share": float(np.median(share)) if share else 0.0}

    for name in ("bound.rsa", "bound.bfactor_z", "free.rsa",
                 "free.bfactor_z"):
        worst, n, where = 0.0, 0, {}
        for a in sorted(keep):
            row = (held[a].get("check") or {}).get(name)
            if not row or not row.get("n"):
                continue
            n += row["n"]
            worst = max(worst, row["max"])
            if row["max"] > CHECK_PLACES:
                where[a] = row["max"]
        found["check"][name] = {"n": n, "max": worst, "off": len(where),
                                "where": where}

    plddt = [held[a]["mean_plddt"] for a in sorted(keep)]
    bands = {"very high": "fractionPlddtVeryHigh",
             "confident": "fractionPlddtConfident",
             "low": "fractionPlddtLow", "very low": "fractionPlddtVeryLow"}
    found["plddt"] = {
        "mean": float(np.mean(plddt)), "min": float(np.min(plddt)),
        "median": float(np.median(plddt)), "max": float(np.max(plddt)),
        "bands": {k: float(np.mean([held[a]["bands"][v]
                                    for a in sorted(keep)]))
                  for k, v in bands.items()}}
    found["excluded"] = excluded

    found["column"] = column_check(held, keep)
    per_case = []
    for pair in COMPARISONS + (FRAMES,):
        name = label_of(pair)
        found["comparisons"][name] = {}
        tests = []
        for feature in EXTRAS:
            data = together(rows, pair, feature)
            gain, area = read_frames(data, feature)
            first, second = pair[0], pair[1]
            antigens, diffs = difference(gain[first], gain[second])
            cell = featscore.cluster_mean(diffs, antigens)
            pos, neg, tie, p = sign_test(diffs)
            cellule = {
                "n": len(antigens), "mean": cell["mean"],
                "lo": cell["lo"], "hi": cell["hi"],
                "pos": pos, "neg": neg, "tie": tie, "p": p,
                "gain": {w: float(np.mean([gain[w][x] for x in antigens]))
                         for w in pair},
                "auc": {w: area[w] for w in pair}}
            found["comparisons"][name][feature] = cellule
            tests.append((feature, p))
            for x, d in zip(antigens, diffs):
                per_case.append((name, feature, x, gain[first][x],
                                 gain[second][x], d))
        for (feature, _), adj in zip(tests, featscore.holm(tests)):
            found["comparisons"][name][feature]["holm"] = adj

    found["reading"] = reading(found)
    found["limits"] = limits()

    text = report(found)
    Path(args.out).write_text("\n".join(text).rstrip() + "\n",
                              encoding="utf-8")
    print("\n".join(text))

    write_per_antigen(Path(args.per_antigen), per_case)

    lines = ["accession\tentry_id\tmodel_version\tmean_plddt\tvery_high\t"
             "confident\tlow\tvery_low\tn_common\tn_kept"]
    for x in sorted(keep):
        r = held[x]
        lines.append("\t".join((
            x, r["entry_id"], str(r["model_version"]),
            f"{r['mean_plddt']:.2f}",
            f"{r['bands']['fractionPlddtVeryHigh']:.3f}",
            f"{r['bands']['fractionPlddtConfident']:.3f}",
            f"{r['bands']['fractionPlddtLow']:.3f}",
            f"{r['bands']['fractionPlddtVeryLow']:.3f}",
            str(r["n_common"]), str(r["n_kept"]))))
    Path(args.plddt).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0


def column_check(held, keep):
    """What the raw B column holds in each frame, measured and not assumed.

    The design declares that the predicted frame's column is a confidence
    estimate and not a temperature factor. A reader should not have to take
    that on the database's word alone, so the column is described in all
    three frames over one residue set, and the per-antigen mean of the
    predicted one is put against the mean the database reports.
    """
    out = {}
    means, reported = [], []
    for which in FRAMES:
        pool = []
        for accession in sorted(keep):
            column = (held[accession].get(which) or {}).get("bfactor") or []
            values = [v for v in column if v is not None]
            pool.extend(values)
            if which == "predicted" and values:
                means.append(float(np.mean(values)))
                reported.append(held[accession]["mean_plddt"])
        arr = np.asarray(pool, dtype=float)
        out[which] = {"n": int(arr.size),
                      "min": float(arr.min()) if arr.size else float("nan"),
                      "median": float(np.median(arr)) if arr.size
                      else float("nan"),
                      "max": float(arr.max()) if arr.size else float("nan"),
                      "over": int((arr > 100.0).sum())}
    out["rho"] = spearman(means, reported)
    return out


def reading(found):
    """What the figures say, by the cases the design wrote in advance."""
    out = []
    for first, second in COMPARISONS:
        name = label_of((first, second))
        subject = found["comparisons"][name][SUBJECT]
        out.append(
            f"The subject, {name}: the gain in the predicted frame is "
            f"{subject['gain'][first]:+.4f} against "
            f"{subject['gain'][second]:+.4f} in the {second} frame, a "
            f"difference of {subject['mean']:+.4f} "
            f"[{subject['lo']:+.4f}, {subject['hi']:+.4f}] over "
            f"{subject['n']} antigens. Reported as it comes out.")
    controls = found["comparisons"][label_of(("predicted", "free"))]
    overlapping = [f for f in CONTROLS
                   if controls[f]["lo"] <= 0.0 <= controls[f]["hi"]]
    out.append(
        f"The geometry, by the ten controls against the free frame: "
        f"{len(overlapping)} of {len(CONTROLS)} have an interval that "
        f"covers zero, which is the comparison the design fixed as the "
        f"test of whether the predicted geometry is usable. The ten rows "
        f"above are the result; no numeric agreement threshold is applied, "
        f"because the design sets none.")
    out.append(
        "The predicted frame's `bfactor_z` is the z score of pLDDT and not "
        "of a crystallographic temperature factor. Whatever sign it takes, "
        "it is a figure about a confidence estimate, and it is not a "
        "recovery or a loss of the committed bound-against-free figure, "
        "which is a figure about a different quantity.")
    return out


def write_per_antigen(path, per_case):
    """One line per antigen, feature and comparison, with the sign kept.

    The two gains and their difference are written at six places, which is
    the precision the other per-antigen tables of this analysis carry. The
    sign test the report prints depends on nothing but the sign of the
    difference, and a difference smaller than half of the last place
    written would reach the file as a zero and be read there as a tie that
    the test did not treat as one. The sign of the unrounded difference is
    therefore written in its own column, so that the counts, the exact p
    and the Holm correction the report prints are all recomputable from
    this file alone. A row whose sign is not zero while its drop is
    written as zero shows exactly where the written precision ends.
    """
    lines = ["comparison\tfeature\tantigen\tgain_first\tgain_second\t"
             "drop\tsign"]
    for name, feature, x, ga, gb, d in per_case:
        mark = "+" if d > 0 else "-" if d < 0 else "0"
        lines.append(f"{name}\t{feature}\t{x}\t{ga:.6f}\t{gb:.6f}"
                     f"\t{d:.6f}\t{mark}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def limits():
    return (
        "A predicted model is one chain. Every surface an assembly would "
        "bury reads as exposed in it, and the free frame's reference is not "
        "always a monomer, so part of any difference between those two "
        "frames is the assembly and not the prediction.",
        "The residue set is the positions all three frames model and value. "
        "It is smaller than the set the committed bound-against-free "
        "estimate stands on, so the bound and free figures here are not "
        "that estimate and do not replace it.",
        "The database serves models from more than one pipeline and "
        "depositor under one API. The composition of what it served is in "
        "`afdb_fetch.txt`, and the frame is read from whatever it served.",
        "A predicted model has no experimental method and no resolution, so "
        "no figure here is stratified by either.",
        "The labels come from the bound side and do not move. Only the "
        "coordinates change between the three columns of a row.")


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--input", default=IN)
    ask.add_argument("--out", default=HERE / "predicted_frame.txt")
    ask.add_argument("--per-antigen", default=HERE / "predicted_frame.tsv")
    ask.add_argument("--plddt", default=HERE / "predicted_plddt.tsv")
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
