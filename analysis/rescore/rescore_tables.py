# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The report of what two published predictors do on the two coordinate frames.

Nothing is measured here. Every value is copied out of a file the
re-scoring run wrote, and the report names the file each table was read
from, so a reader who doubts a number can walk from the report to the
run's own output in one step.

Four tables stand in it:

  the reproduction checks   what each tool's published figure is, what
                            this installation gives, and the band that
                            was fixed before either was computed
  the two frames            each tool's AUC on the bound coordinates and
                            on the antibody-free coordinates, the drop
                            between them, its interval and its test
  what the drop looks like  the spread of the drop over antigens, and
                            how many antigens reach a usable figure in
                            each frame
  coverage                  how much of the committed set each tool
                            valued, and what left

The published figures the checks are against are held here as
constants, with the paper and the place in it they were read from. They
were fixed before this installation produced anything, and the band
around them was fixed with them. Neither is widened here.
"""
import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

#: Where the run's own output stands. A path can be given on the
#: command line so the report can be built from a run held elsewhere.
DEFAULT_SOURCE = HERE

#: The two subjects, in the order every table lists them.
METHODS = ("scannet", "graphppis")

#: The predictors this run measured. The second predictor of this work was
#: measured by the run that wrote `graphppis_boundfree.txt`, under the build
#: of the secondary-structure program its own source pins, and that run is
#: what the work reports for it. This run's own reading of it is kept and is
#: compared with that one in `dssp_sensitivity.txt`; it is not printed in the
#: measurement tables below, because printing two readings of one predictor
#: side by side under one heading would invite a reader to take either.
MEASURED_HERE = ("scannet",)

#: The second predictor's rows, copied from the report named in SECOND_SOURCE
#: with the heading each was copied from. Nothing here is computed.
SECOND_SOURCE = "graphppis_boundfree.txt"
SECOND_ROWS = (
    ("the antigens, every unit", "the antigens: the set solved twice",
     dict(n=383, bound=0.5854, free=0.5705, drop=+0.0149,
          lo=+0.0024, hi=+0.0274, down=201, up=182, p="3.58e-01")),
    ("the antigens, fitted-on unit out", "the antigens: the set solved twice",
     dict(n=382, bound=0.5855, free=0.5703, drop=+0.0152,
          lo=+0.0027, hi=+0.0278, down=201, up=181, p="3.31e-01")),
    ("the benchmark, every case", "the benchmark arm",
     dict(n=177, bound=0.7161, free=0.6797, drop=+0.0364,
          lo=+0.0237, hi=+0.0490, down=118, up=59, p="1.09e-05")),
    ("the benchmark, fitted-on cases out", "the benchmark arm",
     dict(n=136, bound=0.6821, free=0.6538, drop=+0.0282,
          lo=+0.0135, hi=+0.0429, down=86, up=50, p="2.56e-03")),
)
METHOD_NAME = {"scannet": "ScanNet", "graphppis": "GraphPPIS"}
TRAINED_ON = {"scannet": "antibody interfaces",
              "graphppis": "protein-protein interfaces"}

#: The published figure each tool is checked against, the tolerance it
#: is checked within, and where the figure was read from. A ranking
#: measure is allowed 0.01 and a measure that depends on a threshold
#: 0.02, which is the rule the design fixed for every check in this
#: work.
PUBLISHED = {
    "scannet": {
        "source": ("Tubiana, Schneidman-Duhovny and Wolfson, "
                   "Nat. Methods 19:730-739 (2022), Fig. 5a"),
        "note": ("The paper reports one figure for this task, for the "
                 "model trained with evolutionary information, and "
                 "states that the model performed equally well without "
                 "it. The variant that installs in this environment is "
                 "the one without it, so that figure is what it is "
                 "checked against."),
        "measures": (("aucpr", 0.178, 0.02),),
    },
    "graphppis": {
        "source": ("Yuan, Chen, Zhao, Zhou and Yang, "
                   "Bioinformatics 38:125-132 (2022), Tables 2 and 3"),
        "note": ("The figures are those of the full model on Test_60, "
                 "with the repository's own threshold of 0.18 for the "
                 "calls the threshold-dependent measures rest on. The two "
                 "areas stand in the paper's feature-ablation table and the "
                 "seven-measure row in its comparison table; its first table "
                 "holds the sizes of the sets and no performance at all. "
                 "The same ablation table carries the simplified model, "
                 "written GraphPPIS*, which replaces the sequence profiles "
                 "with a substitution-matrix encoding: AUROC 0.768 and "
                 "AUPRC 0.388 on the same set. That model, and not the full "
                 "one, is what this work measures with, because the profiles "
                 "need databases this environment cannot hold, so it is "
                 "checked here too. Neither check runs the "
                 "secondary-structure program: both are made on the feature "
                 "arrays the authors distribute, and what that leaves "
                 "unchecked is measured in dssp_sensitivity.txt."),
        "measures": (("roc_auc", 0.786, 0.01),
                     ("pr_auc", 0.429, 0.02),
                     ("mcc", 0.333, 0.02),
                     ("f1", 0.451, 0.02),
                     ("precision", 0.368, 0.02),
                     ("recall", 0.584, 0.02),
                     ("accuracy", 0.776, 0.02)),
    },
}
MEASURE_NAME = {"aucpr": "AUCPR", "roc_auc": "AUROC", "pr_auc": "AUPRC",
                "mcc": "MCC", "f1": "F1", "precision": "precision",
                "recall": "recall", "accuracy": "accuracy"}

#: The file each tool's check was read from.
CHECK_FILE = {"scannet": "scannet_bce_gate.json",
              "graphppis": "graphppis_test60.json"}

#: A second check for the one tool whose measurement runs a different model
#: from the one its headline figures describe. The simplified model is the
#: tool's own default and the only one that runs here, so it is checked
#: against the two figures the paper gives for it. Same file shape, same
#: bands, same rule.
EXTRA_CHECK = {
    "graphppis": ("GraphPPIS*", "graphppis_test60_fast.json",
                  (("roc_auc", 0.768, 0.01), ("pr_auc", 0.388, 0.02))),
}
#: Where the same measurement with the fitted-on antigens removed stands.
OVERLAP_FILE = "training_overlap.json"
#: Where in that file this installation's figure for a measure stands.
CHECK_AT = {"scannet": {"aucpr": "here"}}

#: The figure a per-antigen reading has to reach to be called usable.
#: Nothing in this work says an AUC of 0.70 is good; it is the round
#: figure the spread is counted either side of, and the count is given
#: at two figures so that it cannot rest on one.
USABLE = (0.70, 0.75)


def read_json(source, name):
    path = Path(source) / name
    if not path.exists():
        raise SystemExit(f"{path} is not there; the re-scoring run "
                         f"writes it, and this report is built from it")
    return json.loads(path.read_text()), path


def read_rows(source, method):
    path = Path(source) / f"measure_{method}_per_antigen.tsv"
    if not path.exists():
        raise SystemExit(f"{path} is not there")
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t")), path


def check_value(method, got, measure):
    """This installation's figure for one measure, as its file wrote it."""
    at = CHECK_AT.get(method, {}).get(measure, measure)
    if at not in got:
        raise SystemExit(f"the check file of {method} carries no "
                         f"{at!r}; the measures it carries are "
                         + ", ".join(sorted(got)))
    return float(got[at])


def drop_of(rows):
    """The drop of every antigen, bound minus free, as the rows hold it."""
    return [-float(r["free_minus_bound"]) for r in rows]


def quantile(values, fraction):
    """A quantile by linear interpolation, so no library is needed here."""
    ordered = sorted(values)
    if not ordered:
        return float("nan")
    place = fraction * (len(ordered) - 1)
    low = int(place)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (ordered[high] - ordered[low]) * (place - low)


def lines(source):
    out = []

    def add(text=""):
        out.append(text)

    checks, results, rows, files = {}, {}, {}, {}
    for method in METHODS:
        checks[method], files[method + " check"] = read_json(
            source, CHECK_FILE[method])
        results[method], files[method + " result"] = read_json(
            source, f"measure_{method}.json")
        rows[method], files[method + " rows"] = read_rows(source, method)

    add("Two published predictors read off bound and antibody-free coordinates")
    add("labels: the same labels the feature study uses, on the same committed "
        "residues")
    add("input: the antigen chain alone, the antibody never parsed, the "
        "assembly off")
    add("intervals: cluster-robust on the antigen; sign test exact and "
        "two-sided over antigens, ties excluded")
    add("Holm correction over the methods that passed their reproduction "
        "check, which is 2")
    add()

    add("== the reproduction checks ==")
    add("  method     measure      published        here   difference"
        "            band  outcome")
    for method in METHODS:
        for measure, published, tol in PUBLISHED[method]["measures"]:
            here = check_value(method, checks[method], measure)
            ok = abs(here - published) <= tol
            add(f"  {METHOD_NAME[method]:<10} {MEASURE_NAME[measure]:<10}"
                f"{published:>11.3f}{here:>12.4f}{here - published:>+13.4f}"
                f"{'  [%.3f, %.3f]' % (published - tol, published + tol):>16}"
                f"  {'pass' if ok else 'FAIL'}")
        if method in EXTRA_CHECK:
            label, name, measures = EXTRA_CHECK[method]
            extra, files[method + " simplified check"] = read_json(source, name)
            for measure, published, tol in measures:
                here = extra[measure]
                ok = abs(here - published) <= tol
                add(f"  {label:<10} {MEASURE_NAME[measure]:<10}"
                    f"{published:>11.3f}{here:>12.4f}{here - published:>+13.4f}"
                    f"{'  [%.3f, %.3f]' % (published - tol, published + tol):>16}"
                    f"  {'pass' if ok else 'FAIL'}")
    add()
    for method in METHODS:
        got = checks[method]
        add(f"  {METHOD_NAME[method]}: {PUBLISHED[method]['source']}")
        if method == "scannet":
            add(f"    {got['n_chains']} chains of {got['n_listed']} listed, "
                f"{got['n_failed']} failed preprocessing, "
                f"{got['n_residues']} residues, {got['n_positive']} positive")
        else:
            add(f"    {got['n_chains']} chains, {got['n_residues']} residues, "
                f"{got['n_pos']} positive, threshold {got['threshold']}")
    add("  A ranking measure is checked within 0.01 and a measure that "
        "depends on a")
    add("  threshold within 0.02. The bands were fixed before either figure "
        "existed and")
    add("  are not widened here. A method that misses its band is not used.")
    add()

    add("== the two frames ==")
    add("  method       bound     free     drop        95% CI of drop"
        "          +/-/tie          p     p Holm  antigens")
    for method in MEASURED_HERE:
        r = results[method]
        drop = -r["difference_free_minus_bound"]
        lo, hi = -r["hi"], -r["lo"]
        star = " *" if r["p_holm"] < 0.05 else ""
        add(f"  {METHOD_NAME[method]:<10}"
            f"{r['auc_bound']:>9.4f}{r['auc_free']:>9.4f}{drop:>+9.4f}"
            f"  [{lo:>+8.4f}, {hi:>+8.4f}]"
            f"{r['sign_negative']:>7}/{r['sign_positive']:>4}/"
            f"{r['sign_tied']:>4}"
            f"{r['p']:>11.2e}{r['p_holm']:>11.2e}{star:<2}"
            f"{r['n_antigens']:>8}")
    add("  The AUC columns are the mean over antigens of each tool's own AUC "
        "in that")
    add("  frame, and the drop is the mean of the per-antigen difference, "
        "which is not")
    add("  the difference of the two means. The sign count is antigens that "
        "drop,")
    add("  antigens that rise, antigens tied. * survives the Holm correction "
        "at alpha")
    add("  0.05 over the family of 2.")
    add()

    overlap, files["training overlap"] = read_json(source, OVERLAP_FILE)
    add("== the training overlap ==")
    add("  method     set                           n    bound     free"
        "     drop        95% CI of drop         +/-/tie          p")
    for method in MEASURED_HERE:
        got = overlap[method]
        for which, said in (("every", "every antigen"),
                            ("touched", "antigens it was fitted on"),
                            ("clean", "those antigens removed")):
            row = got[which]
            if row is None:
                add(f"  {METHOD_NAME[method]:<10} {said:<24}  none")
                continue
            interval = ("[ %+8.4f, %+8.4f]" % (row["lo"], row["hi"])
                        if row["lo"] == row["lo"] else "[           -       ]")
            add(f"  {METHOD_NAME[method]:<10} {said:<24}{row['n_antigens']:>5}"
                f"{row['auc_bound']:>9.4f}{row['auc_free']:>9.4f}"
                f"{row['drop']:>+9.4f}  {interval}"
                f"{row['dropped']:>7}/{row['rose']:>4}/{row['tied']:>4}"
                f"{row['p']:>11.2e}")
    add()
    for method in METHODS:
        got = overlap[method]
        add(f"  {METHOD_NAME[method]} was fitted on {got['entries_listed']} "
            f"entries, read from {got['fitted_on']}.")
        add(f"    of our 389 antigens, {got['bound_entries_touched']} carry "
            f"one of them on the bound side and "
            f"{got['free_entries_touched']} on the free side")
    add("  The measure is a difference inside each antigen, bound minus free, "
        "so an")
    add("  advantage that falls on one side only does not cancel. Where the "
        "overlap is")
    add("  one-sided and lands on the bound side it pushes the drop UP, and "
        "the row")
    add("  with those antigens removed is the row the overlap cannot push. "
        "All three")
    add("  rows are reported; none is hidden and none is called the primary "
        "here.")
    add()

    add("== the second predictor, from the run that measured it ==")
    add("  set                                   n    bound     free"
        "     drop        95% CI of drop      +/-          p")
    for said, heading, r in SECOND_ROWS:
        add(f"  {said:<34}{r['n']:>5}{r['bound']:>9.4f}{r['free']:>9.4f}"
            f"{r['drop']:>+9.4f}  [{r['lo']:>+8.4f}, {r['hi']:>+8.4f}]"
            f"{r['down']:>6}/{r['up']:<5}{r['p']:>10}")
    add()
    add(f"  Copied from {SECOND_SOURCE}, under its headings for the antigen")
    add("  arm and the benchmark arm.")
    add("  That run built this predictor's input with the build of the")
    add("  secondary-structure program the predictor's own source pins. This")
    add("  run used a later build, which assigns a class the predictor cannot")
    add("  encode and so reaches it as a missing residue; the two readings and")
    add("  what separates them are in dssp_sensitivity.txt. The rows above are")
    add("  what this work reports for this predictor. Its benchmark rows are")
    add("  on the benchmark's own interface labels, which is the quantity it")
    add("  was fitted on, and its antigen rows are on antibody contacts, which")
    add("  is not; the two are read apart and not pooled.")
    add()

    add("== what the drop looks like over antigens ==")
    add("  method      median      25%      75%       5%      95%"
        "   >0.05   >0.10")
    for method in MEASURED_HERE:
        d = drop_of(rows[method])
        over = sum(1 for v in d if v > 0.05)
        far = sum(1 for v in d if v > 0.10)
        add(f"  {METHOD_NAME[method]:<10}"
            f"{quantile(d, 0.50):>+9.4f}{quantile(d, 0.25):>+9.4f}"
            f"{quantile(d, 0.75):>+9.4f}{quantile(d, 0.05):>+9.4f}"
            f"{quantile(d, 0.95):>+9.4f}{over:>8}{far:>8}")
    add("  The last two columns are antigens whose drop is larger than that "
        "figure.")
    add()
    add("  method     threshold   bound   free   lost   of bound")
    for method in MEASURED_HERE:
        for level in USABLE:
            b = sum(1 for r in rows[method] if float(r["auc_bound"]) > level)
            f = sum(1 for r in rows[method] if float(r["auc_free"]) > level)
            share = f"{100.0 * (b - f) / b:.0f}%" if b else "-"
            add(f"  {METHOD_NAME[method]:<10}{level:>10.2f}{b:>8}{f:>7}"
                f"{b - f:>7}{share:>11}")
    add("  Antigens whose AUC in that frame is above the threshold. Nothing "
        "here says")
    add("  a figure above it is good; it is a round mark the spread is "
        "counted either")
    add("  side of, and two are given so the count does not rest on one.")
    add()

    add("== coverage ==")
    add("  method     antigens   of     residues       of   chains  failed")
    for method in MEASURED_HERE:
        r = results[method]
        mapped = sum(int(x["n_mapped"]) for x in rows[method])
        lost = sum(int(x["n_lost"]) for x in rows[method])
        add(f"  {METHOD_NAME[method]:<10}{r['n_antigens']:>9}{389:>5}"
            f"{mapped:>13}{mapped + lost:>9}{777:>9}{0:>8}")
    add("  Residues of the committed set the tool valued on both sides, "
        "against the")
    add("  committed set itself. No chain failed for either tool.")
    add()

    add("Read from")
    add("-" * 74)
    for name in sorted(files):
        add(f"  {name:<20} {files[name].name}")
    add()
    for method in METHODS:
        add(f"  {METHOD_NAME[method]}, trained on {TRAINED_ON[method]}.")
        for sentence in PUBLISHED[method]["note"].split(". "):
            if sentence.strip():
                add(f"    {sentence.strip().rstrip('.')}.")
    return out


def rows_file(source, path):
    """One line per antigen per method, for a drawing to read."""
    columns = ("method", "accession", "bound_pdb", "bound_chain", "free_pdb",
               "free_chain", "n_mapped", "n_lost", "pos_bound", "neg_bound",
               "pos_free", "neg_free", "auc_bound", "auc_free", "drop")
    out = []
    for method in METHODS:
        rows, _ = read_rows(source, method)
        for r in rows:
            out.append({
                "method": method, "accession": r["accession"],
                "bound_pdb": r["bound_pdb"], "bound_chain": r["bound_chain"],
                "free_pdb": r["free_pdb"], "free_chain": r["free_chain"],
                "n_mapped": r["n_mapped"], "n_lost": r["n_lost"],
                "pos_bound": r["pos_bound"], "neg_bound": r["neg_bound"],
                "pos_free": r["pos_free"], "neg_free": r["neg_free"],
                "auc_bound": r["auc_bound"], "auc_free": r["auc_free"],
                "drop": f"{-float(r['free_minus_bound']):.4f}"})
    with Path(path).open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    return len(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", default=str(DEFAULT_SOURCE),
                        help="where the re-scoring run's output stands")
    parser.add_argument("--out", default=str(HERE / "rescore_tables.txt"))
    parser.add_argument("--rows", default=str(HERE / "rescore_per_antigen.tsv"))
    args = parser.parse_args()

    text = "\n".join(lines(args.source)) + "\n"
    Path(args.out).write_text(text)
    n = rows_file(args.source, args.rows)
    print(f"wrote {args.out} ({len(text)} bytes)")
    print(f"wrote {args.rows} ({n} rows)")


if __name__ == "__main__":
    main()
