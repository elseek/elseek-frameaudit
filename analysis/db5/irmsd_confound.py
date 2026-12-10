# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Does the bound-against-free difference follow how far the structure moves?

The displacement parameter loses what it appeared to have when the
coordinates are the free ones. One mechanism for that is conformational: the
unbound structure is a different shape, the interface is not where the bound
file put it, and the feature is read off residues that are no longer the
interface. If that is the mechanism, the loss has to grow with how far the
structure moves on binding, and this benchmark measures exactly that distance
per case.

So this is a confounder check and not a test. It reports the rank
correlation between a case's own bound-against-free difference and its
interface displacement, with a resampling interval and no p value, and the
same difference inside the displacement bands the benchmark itself cuts. The
bands are not ours: the thresholds and the sentence that sets them are quoted
below with their record.

Every quantity is read from the two committed per-side tables and formed with
the scoring module's own functions, so the unit, the subset and the
cluster-robust mean are the ones the design fixed. The absolute areas under
the curve are printed beside every difference, because a difference of
rankings says nothing about where either ranking stood.

*Into* `irmsd_confound.txt`.
"""
import argparse
import collections
import importlib.util
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from episieve.featscore import cluster_mean                     # noqa: E402

_LOADED = {}


def module_from(name, relative):
    if name not in _LOADED:
        spec = importlib.util.spec_from_file_location(
            f"_irmsd_{name}", ROOT / relative)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        _LOADED[name] = module
    return _LOADED[name]


#: The reading pair of the main analysis: one chain of the bound complex
#: against the same chain solved alone.
READING = ("bound_single", "free_single")
#: The subject and the ten controls, named apart because the subject is the
#: feature whose difference is the thing being explained.
SUBJECT = "bfactor_z"
CONTROLS = ("ellipsoid_pi", "cx", "hse_up", "hse_down", "hse_discotope2",
            "parker", "emini", "flexibility", "kolaskar_tongaonkar",
            "chou_fasman_turn")

#: The band edges, and the sentence they are taken from. The benchmark cuts
#: its own cases at these two values; no edge here was chosen by looking at
#: these data, and none of ours is introduced.
BANDS = (("below 1.5 A", None, 1.5),
         ("1.5 to 2.2 A", 1.5, 2.2),
         ("above 2.2 A", 2.2, None))
SOURCE = (
    "The benchmark's own publication, which the benchmark page committed at "
    "`benchmark_page.txt` is the table of: Vreven et al. 2015, "
    "doi:10.1016/j.jmb.2015.07.016, PMID 26231283, PMC4677049, J. Mol. Biol. "
    "427(19), 3031-3041. Its full text is served by the open-access "
    "repository and the two sentences below are quoted from it.",
    "On what the quantity is: \"The I-RMSD was calculated by superposing the "
    "unbound component proteins onto their bound forms, using the C-alpha "
    "atoms for residues that had any atom within 10 A of any atom of the "
    "binding partner.\"",
    "On where the cuts are: \"Complexes with I-RMSD > 2.2 A were considered "
    "difficult, and complexes with I-RMSD < 1.5 A were considered "
    "rigid-body if their f_non-nat were < 0.40. All other complexes were "
    "considered to be of medium docking difficulty.\"",
    "So the benchmark's three classes are not a cut on displacement alone: "
    "the rigid-body class carries a second condition, on the fraction of "
    "non-native contacts, which the committed tables do not hold. The bands "
    "below are the cut on displacement at the benchmark's two thresholds, "
    "and the benchmark's own classes are tabled beside them, with the cases "
    "the two groupings place differently counted rather than reconciled.",
)


def band_of(value):
    for name, low, high in BANDS:
        if (low is None or value >= low) and (high is None or value < high):
            return name
    return BANDS[-1][0]


def tables(increments, secondary):
    """The two committed per-side tables, indexed by feature and reading."""
    score = module_from("score", "analysis/db5/score.py")
    return (score.by(score.read_table(increments)),
            score.by(score.read_table(secondary)))


def per_case(feature, gains, aucs):
    """One record per case of the pair: the increment both ways, the
    difference the design takes the mean of, both absolute areas under the
    curve, the case's displacement and the class the benchmark gives it."""
    score = module_from("score", "analysis/db5/score.py")
    rb = score.pick(gains[(feature, READING[0])])
    rf = score.pick(gains[(feature, READING[1])])
    sb = score.pick(aucs[(feature, READING[0])])
    sf = score.pick(aucs[(feature, READING[1])])
    cb, cf = score.per_case(rb), score.per_case(rf)
    ab, af = score.per_case(sb, "auc"), score.per_case(sf, "auc")
    meta = {r["case"]: (r["irmsd"], r["difficulty"]) for r in rb}
    out = []
    for case in sorted(set(cb) & set(cf)):
        irmsd, difficulty = meta[case]
        out.append({"case": case, "bound": cb[case], "free": cf[case],
                    "drop": cb[case] - cf[case],
                    "auc_bound": ab.get(case), "auc_free": af.get(case),
                    "irmsd": irmsd, "difficulty": difficulty,
                    "band": band_of(irmsd)})
    return out


#: The per-case table's columns, in the order it writes them. The two
#: increments are named for what they are, a gain over accessibility read
#: from one coordinate state, because `bound` and `free` alone would read
#: as areas beside the two areas in the same row.
PER_CASE = ("case", "i_rmsd", "difficulty", "band", "auc_bound", "auc_free",
            "gain_bound", "gain_free", "drop")


def write_per_case(records, path):
    """The subject's cases, one per line, as the report's figures are formed.

    The report prints means; this is what it takes them of. Written at the
    precision the two committed per-side tables are stored at, six places,
    because a case's value is the mean over its sides of figures rounded
    there and a seventh place would be invented here.

    A case with no area on one side would leave that cell empty rather
    than drop the row, since the row's increments would still be real.
    None occurs on this set, and the test says so.

    Each of the three increment columns is the rounding of its own
    quantity, so the row's drop is not always the difference of the row's
    two gains: in the sixth place the two roundings can part, and on this
    set they do for some of the cases. The drop is written as the drop is
    formed, from the unrounded increments, rather than as the subtraction
    of two printed cells, because the figure the design takes the mean of
    is the former. The difference this leaves between the columns is one
    unit of the last place written.
    """
    def cell(value, places=6):
        return "" if value is None else f"{value:.{places}f}"

    lines = ["\t".join(PER_CASE)]
    for r in sorted(records, key=lambda r: r["case"]):
        lines.append("\t".join((
            r["case"], cell(r["irmsd"], 2), r["difficulty"], r["band"],
            cell(r["auc_bound"]), cell(r["auc_free"]),
            cell(r["bound"]), cell(r["free"]), cell(r["drop"]))))
    pathlib.Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return len(lines) - 1


def denominators(feature, gains, aucs):
    """How many cases and sides each path averages the area over.

    The two committed paths to one absolute area differ in nothing but
    this, so the counts are computed rather than written down: the paired
    path takes the cases that carry an increment in both readings, and the
    secondary table of `db5_tables.txt` takes each reading's own cases.
    The side counts say what the case counts do not, which is that the
    pairing matches cases and not sides.
    """
    score = module_from("score", "analysis/db5/score.py")
    out = {}
    paired = None
    for reading in READING:
        cases = {r["case"] for r in score.pick(gains[(feature, reading)])}
        paired = cases if paired is None else paired & cases
    for reading in READING:
        side_rows = score.pick(aucs[(feature, reading)])
        inside = [r for r in side_rows if r["case"] in paired]
        out[reading] = {
            "own_cases": len({r["case"] for r in side_rows}),
            "own_sides": len(side_rows),
            "paired_cases": len({r["case"] for r in inside}),
            "paired_sides": len(inside)}
    out["paired"] = len(paired)
    out["only"] = (out[READING[0]]["paired_sides"]
                   - out[READING[1]]["paired_sides"])
    return out


def rank(records, key):
    """The rank correlation of one column against displacement, with the
    interval the resolution analysis uses: the same function, the same
    number of draws and the same seed."""
    confound = module_from("resolution", "analysis/feat/resolution_confound.py")
    pairs = [(r["irmsd"], r[key]) for r in records
             if r[key] is not None and np.isfinite(r["irmsd"])]
    return confound.rank_interval([a for a, _ in pairs],
                                  [b for _, b in pairs])


def grouped(records, key):
    """Each group's cluster-robust mean of a column, the unit being the case."""
    out = {}
    for name, rows in records.items():
        values = [r[key] for r in rows if r[key] is not None]
        cases = [r["case"] for r in rows if r[key] is not None]
        out[name] = (len(values), cluster_mean(values, cases) if values
                     else None)
    return out


def split(records, key):
    groups = collections.defaultdict(list)
    for row in records:
        groups[row[key]].append(row)
    return groups


def mean_of(cell):
    return None if cell is None else (
        cell["mean"] if isinstance(cell, dict) else cell)


def bound_of(cell, edge):
    return None if cell is None or not isinstance(cell, dict) else cell[edge]


def wrap(text, indent, width=74, hang=""):
    """One paragraph broken to a width. `indent` is the margin, given either
    as the spaces themselves or as how many of them there are, and `hang` is
    what every line after the first adds to it, which is what a list item
    needs to keep its text out from under its own dash."""
    if isinstance(indent, int):
        indent = " " * indent
    if isinstance(hang, int):
        hang = " " * hang
    pad = indent + hang
    out, line = [], indent
    for word in " ".join(str(text).split()).split():
        if line.strip() and len(line) + 1 + len(word) > width:
            out.append(line)
            line = pad + word
        else:
            line = (line + " " + word) if line.strip() else line + word
    if line.strip():
        out.append(line)
    return out


def fmt(value, width=8, places=4):
    if value is None or not np.isfinite(value):
        return " " * (width - 1) + "-"
    return f"{value:+{width}.{places}f}"


def plain(value, width=7, places=4):
    if value is None or not np.isfinite(value):
        return " " * (width - 1) + "-"
    return f"{value:{width}.{places}f}"


def agreement(records):
    """Which cases the displacement cut and the benchmark's own class place
    differently, counted by the pair of names."""
    same = {"below 1.5 A": "Rigid-body", "1.5 to 2.2 A": "Medium Difficulty",
            "above 2.2 A": "Difficult"}
    out = collections.Counter()
    for row in records:
        if same[row["band"]] != row["difficulty"]:
            out[(row["band"], row["difficulty"])] += 1
    return out


#: One header for every table of figures below, so that a reader comparing
#: two of them is comparing columns that mean the same thing. The two areas
#: under the curve are the feature's own, read in each state; the two gains
#: are what it adds to a fit that already has accessibility, which is the
#: quantity the design measures; the drop is the difference of those two
#: gains, case by case, and is what the committed table prints.
HEAD = (f"  {'feature':<22}{'cases':>6}{'AUROC bound':>13}{'AUROC free':>12}"
        f"{'gain bound':>12}{'gain free':>11}{'drop':>10}"
        f"{'95% CI of the drop':>24}")


def row_of(name, width, n, cell):
    """One line of a table of figures, in the order the header names."""
    return (f"  {name:<{width}}{n:>6}"
            f"{plain(mean_of(cell['auc_bound']), 13)}"
            f"{plain(mean_of(cell['auc_free']), 12)}"
            f"{fmt(mean_of(cell['bound']), 12)}"
            f"{fmt(mean_of(cell['free']), 11)}"
            f"{fmt(mean_of(cell['drop']), 10)}"
            f"     [{fmt(bound_of(cell['drop'], 'lo'), 8)},"
            f"{fmt(bound_of(cell['drop'], 'hi'), 8)}]")


def report(found):
    out = []

    def add(text=""):
        out.append(text)

    def para(text, indent="  "):
        out.extend(wrap(text, indent))

    def bullet(text, indent="  "):
        out.extend(wrap("- " + " ".join(str(text).split()), indent, hang=2))

    add("The bound-against-free difference against how far the structure "
        "moves")
    add("=" * 74)
    add()
    para("One feature of the eleven loses its whole apparent contribution "
         "when the coordinates are the free ones. If what produces that is "
         "the change of shape on binding, the loss has to be larger where "
         "the shape changes more. The benchmark measures that change per "
         "case, so the question can be put to it directly. This is a "
         "confounder check: intervals and no test, and no p value is formed "
         "anywhere below.", "")
    add()
    para("The unit is the case, as the design fixes it: a case's increment "
         "is the mean over the sides it contributes, and its "
         "bound-against-free difference is the difference of those two "
         "means. That is the quantity whose cluster-robust mean the "
         "committed tables print, read back from them rather than "
         "recomputed.", "")
    add()
    para("Those per-case quantities are written out beside this report, at "
         "`irmsd_per_case.tsv`: one line per case of the subject, with its "
         "displacement, the class and the band that displacement puts it "
         "in, both absolute areas and both increments. Every mean in the "
         "tables below is a mean of that file's lines, and a test takes "
         "them to check that it is.", "")
    add()

    add("Where the bands come from")
    add("-" * 74)
    add()
    for item in SOURCE:
        bullet(item)
        add()
    counts = found["agreement"]
    add(f"  of the subject's cases, placed alike by both"
        f"{found['n_subject'] - sum(counts.values()):5}")
    add(f"  placed differently                         "
        f"{sum(counts.values()):5}")
    for (band, difficulty), n in sorted(counts.items()):
        add(f"    in the {band:14} band, called {difficulty:18} {n:4}")
    add()

    add("The rank correlation with displacement")
    add("-" * 74)
    add()
    add(f"  {'feature':<22}{'cases':>6}{'rho of the difference':>24}"
        f"{'rho of bound AUROC':>21}{'rho of free AUROC':>20}")
    for feature in found["order"]:
        cell = found["rank"][feature]
        add(f"  {feature:<22}{cell['drop']['n']:>6}"
            f"   {fmt(cell['drop']['rho'], 7, 3)} "
            f"[{fmt(cell['drop']['lo'], 6, 3)},{fmt(cell['drop']['hi'], 6, 3)}]"
            f"  {fmt(cell['auc_bound']['rho'], 6, 3)} "
            f"[{fmt(cell['auc_bound']['lo'], 6, 3)},"
            f"{fmt(cell['auc_bound']['hi'], 6, 3)}]"
            f" {fmt(cell['auc_free']['rho'], 6, 3)} "
            f"[{fmt(cell['auc_free']['lo'], 6, 3)},"
            f"{fmt(cell['auc_free']['hi'], 6, 3)}]")
    add()
    para("The interval is a percentile interval over resampled cases, "
         f"{found['draws']} draws, seed {found['seed']}, the same function "
         "the resolution check uses. It is an interval and not a test.", 2)
    add()
    para("Beside each correlation, what is being correlated, on the whole "
         "set and with the absolute figures first. The drop is the "
         "difference of the two gains and not of the two areas under the "
         "curve: the gain is what the design measures, and the areas are "
         "printed so that a drop is never read without knowing where "
         "either reading stood.", 2)
    add()
    bound_read, free_read = READING
    d, c = found["denominators"], found["control_denominators"]
    para("These areas are the paired ones, and they are the figures to "
         "carry wherever an absolute area is set beside a drop. Both "
         "readings are averaged over the cases that carry an increment in "
         f"both, {d['paired']} of them for the subject, so the pair is on "
         "one denominator. The secondary table of `db5_tables.txt` is the "
         "same estimator on each reading's own cases, which for the "
         f"subject is {d[bound_read]['own_cases']} cases read bound "
         f"against {d[free_read]['own_cases']} read free; that table "
         "stays what the design declares it, a secondary statistic read "
         "on its own. For the controls the two paths have the same "
         f"denominators, {c['paired']} cases and "
         f"{c[bound_read]['own_sides']} sides in both readings, and the "
         "choice does not reach them.", 2)
    add()
    para("What neither is: side-matched for the subject. Inside the "
         f"paired cases the bound reading has "
         f"{d[bound_read]['paired_sides']} sides and the free one "
         f"{d[free_read]['paired_sides']}, the {d['only']} that are "
         "bound-only being the sides whose free entry gives no "
         "within-chain z score. Nor is either on the residue mask the "
         "gain uses, which keeps the residues finite in both readings. So "
         "an area here says where a reading stands, and the drop is not "
         "re-derived from the pair: it is measured directly, on the "
         "shared mask, and it is the quantity the intervals are of.", 2)
    add()
    add(HEAD)
    for feature in found["order"]:
        whole = found["whole"][feature]
        add(row_of(feature, 22, whole["n"], whole))
    add()

    for title, key in (("The same difference inside the benchmark's "
                        "displacement bands", "band"),
                       ("And inside the benchmark's own difficulty classes",
                        "difficulty")):
        add(title)
        add("-" * 74)
        add()
        for feature in found["order"]:
            add(f"  {feature}")
            add("  " + HEAD.replace("feature", "group ", 1))
            for name in found["groups"][key]:
                cell = found[key][feature].get(name)
                if cell is None:
                    continue
                add("  " + row_of(name, 22, cell["drop"][0],
                                  {k: v[1] for k, v in cell.items()}))
            add()

    add("What this says")
    add("-" * 74)
    add()
    subject = found["rank"][SUBJECT]["drop"]
    controls = [found["rank"][f]["drop"] for f in CONTROLS]
    covers = subject["lo"] <= 0.0 <= subject["hi"]
    para(f"For the subject, the correlation between a case's difference and "
         f"its interface displacement is {subject['rho']:+.3f} on "
         f"{subject['n']} cases, interval "
         f"[{subject['lo']:+.3f},{subject['hi']:+.3f}], which "
         f"{'covers' if covers else 'does not cover'} zero. The ten "
         f"controls run from {min(c['rho'] for c in controls):+.3f} to "
         f"{max(c['rho'] for c in controls):+.3f} on their own "
         f"{controls[0]['n']} cases.", 2)
    add()
    out.extend(wrap(found["verdict"], 2))
    add()
    bound = found["rank"][SUBJECT]["auc_bound"]
    free = found["rank"][SUBJECT]["auc_free"]
    para(f"Which of the two readings moves is in the same table. The bound "
         f"area under the curve correlates with the displacement at "
         f"{bound['rho']:+.3f} "
         f"[{bound['lo']:+.3f},{bound['hi']:+.3f}] and the free one at "
         f"{free['rho']:+.3f} [{free['lo']:+.3f},{free['hi']:+.3f}]. The "
         f"bound reading of this feature sits below chance in the declared "
         f"direction, so a correlation of that sign is the bound reading "
         f"drifting towards chance as the structure moves more, with the "
         f"free reading staying where it is.", 2)
    add()
    para(found["reading"], 2)
    add()
    para("The band tables say it in the benchmark's own units, and they "
         "carry the absolute areas under the curve beside every difference, "
         "so that a band whose difference is small because both readings "
         "are poor cannot pass for a band where the feature holds up.", 2)
    add()

    add("What is not here")
    add("-" * 74)
    add()
    for item in found["limits"]:
        bullet(item)
        add()
    return out


def run(args):
    gains, aucs = tables(args.increments, args.secondary)
    order = (SUBJECT,) + CONTROLS
    records = {f: per_case(f, gains, aucs) for f in order}
    confound = module_from("resolution", "analysis/feat/resolution_confound.py")

    found = {
        "order": order,
        "draws": confound.DRAWS,
        "seed": confound.SEED,
        "n_subject": len(records[SUBJECT]),
        "denominators": denominators(SUBJECT, gains, aucs),
        "control_denominators": denominators(CONTROLS[0], gains, aucs),
        "agreement": agreement(records[SUBJECT]),
        "rank": {f: {key: rank(rows, key)
                     for key in ("drop", "auc_bound", "auc_free")}
                 for f, rows in records.items()},
        "whole": {},
        "band": {},
        "difficulty": {},
        "groups": {"band": [name for name, _, _ in BANDS],
                   "difficulty": ["Rigid-body", "Medium Difficulty",
                                  "Difficult"]},
    }
    for feature, rows in records.items():
        whole = {"n": len(rows)}
        for key in ("bound", "free", "drop", "auc_bound", "auc_free"):
            values = [r[key] for r in rows if r[key] is not None]
            cases = [r["case"] for r in rows if r[key] is not None]
            whole[key] = cluster_mean(values, cases)
        found["whole"][feature] = whole
        for grouping in ("band", "difficulty"):
            groups = split(rows, grouping)
            found[grouping][feature] = {
                name: {key: grouped({name: rows_in}, key)[name]
                       for key in ("bound", "free", "drop",
                                   "auc_bound", "auc_free")}
                for name, rows_in in groups.items()}

    subject = found["rank"][SUBJECT]["drop"]
    bands = found["band"][SUBJECT]
    largest = max((mean_of(bands[n]["drop"][1]), n)
                  for n in found["groups"]["band"] if n in bands)
    rising = [mean_of(bands[n]["drop"][1]) for n in found["groups"]["band"]
              if n in bands]
    ordered = all(a <= b for a, b in zip(rising, rising[1:]))
    if subject["lo"] > 0 and ordered:
        verdict = ("SO THE DIFFERENCE GROWS WITH THE DISPLACEMENT, AND THE "
                   "CHANGE OF SHAPE IS WHAT THE BAND TABLE ORDERS IT BY")
    elif subject["hi"] < 0:
        verdict = ("SO THE DIFFERENCE IS LARGER WHERE THE STRUCTURE MOVES "
                   "LESS, WHICH IS THE OPPOSITE OF THE CONFORMATIONAL "
                   "ACCOUNT")
    else:
        verdict = ("SO THE SIZE OF THE DIFFERENCE IS NOT ORDERED BY THE "
                   "DISPLACEMENT ON THIS SET, AND THE LARGEST BAND MEAN IS "
                   f"THE {largest[1].upper()} BAND")
    found["verdict"] = verdict
    if subject["hi"] < 0:
        found["reading"] = (
            "The sign is the other way round from the conformational "
            "account, which predicts the largest difference where the "
            "structure moves most. What it is consistent with is a "
            "refinement signature: the better ordered the interface, the "
            "more of that order the temperature column records, and a case "
            "whose two structures are most alike is a case whose interface "
            "is tight. Consistent with, and not evidence for: this "
            "measurement was not designed to separate a refinement "
            "signature from a rearrangement, and it does not.")
    elif subject["lo"] > 0:
        found["reading"] = (
            "The sign is the one the conformational account predicts, so on "
            "this set the size of the difference does follow the size of "
            "the displacement, and that account is not ruled out by it.")
    else:
        found["reading"] = (
            "The interval covers zero, so the size of the difference is not "
            "ordered by the displacement on this set. That is not a finding "
            "that the change of shape is irrelevant; it is the absence of "
            "the ordering the conformational account predicts.")
    found["limits"] = (
        "The displacement is the benchmark's own figure for the case, one "
        "number for the pair of partners, and it is not resolved per side. "
        "A case whose one side moves and whose other does not carries the "
        "same number on both, so a per-side account of the difference is "
        "not available here.",
        "The rigid-body class of the benchmark carries a second condition, "
        "on the fraction of non-native contacts, which the committed tables "
        "do not hold. The displacement bands are therefore a cut on "
        "displacement alone, and the cases the two groupings place "
        "differently are counted above rather than reconciled.",
        "No main estimate is recomputed. Every figure here is formed from "
        "the two committed per-side tables with the scoring module's own "
        "functions, and the whole-set rows reproduce the committed ones.",
        "The resolutions of the benchmark entries are not collected, so "
        "resolution cannot be held constant inside a displacement band. "
        "The antigen arm's resolution check is the one place that question "
        "is answered, and it is answered on that arm's own entries.",
        "This is a confounder check on one benchmark. It is not a test, no "
        "p value is formed from it, and the intervals are percentile "
        "intervals over resampled cases.",
    )

    text = report(found)
    pathlib.Path(args.out).write_text("\n".join(text).rstrip() + "\n",
                                      encoding="utf-8")
    print("\n".join(text))
    n = write_per_case(records[SUBJECT], args.per_case)
    print(f"\n{n} cases of {SUBJECT} -> {args.per_case}")
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--increments", default=HERE / "db5_increments.tsv.gz")
    ask.add_argument("--secondary", default=HERE / "db5_secondary.tsv.gz")
    ask.add_argument("--out", default=HERE / "irmsd_confound.txt")
    ask.add_argument("--per-case", default=HERE / "irmsd_per_case.tsv")
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
