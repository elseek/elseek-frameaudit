# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The subject feature per antigen, on the paired set, in both readings.

The committed tables carry this comparison as means: the increment over
accessibility read from the complex and read from an antibody-free
structure of the same protein, over the antigens both readings can be
scored on. The per-antigen values behind those means were computed when
the table was built and not written down, so a drawing of them has
nothing to read. They are written here.

Two things are measured here and not copied, and the output says so.
The per-antigen increments are recomputed, from the same records and by
the same functions the committed table was built with, and checked
against what that table printed. And the difference of the two readings
is given an interval and an exact sign test, which the committed table
does not carry for this quantity: it prints the difference alone. Both
are post hoc, in the plain sense that the primary analysis was
committed first.

The set is the one the committed table calls every comparable antigen.
It is not the three-frame set and not the survey's own: a figure of one
is not a figure of another, and each carries its own count.
"""
import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT))

from episieve import featscore                                  # noqa: E402

_LOADED = {}


def module_from(name, relative):
    """Load a sibling script as a module, so its code is reused."""
    if name not in _LOADED:
        spec = importlib.util.spec_from_file_location(
            f"_paired_{name}", ROOT / relative)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        _LOADED[name] = module
    return _LOADED[name]


#: The measurement itself, imported rather than written again: the pair
#: selection, the surface mask, the scorability rule and the fit all come
#: from the script that built the committed table.
paired = module_from("freetable", "analysis/feat/freetable.py")
#: The test is the benchmark arm's, as the other reports here import it.
sign_test = module_from("score", "analysis/db5/score.py").sign_test

REPORT = ROOT / "analysis" / "feat" / "freetable.txt"
PER_ANTIGEN = ROOT / "analysis" / "feat" / "freetable_per_antigen.tsv"

#: The subset of the committed report this reads, and the three lines of
#: it the recomputation is checked against.
SUBSET = "every comparable antigen"
HEADING = f"=== {SUBSET} ==="
COUNT_LINE = "antigens comparable both ways"
FIGURE_LINE = "incremental AUC over RSA"
IMPROVED_LINE = "improved antigens"

READINGS = ("bound", "free")
PLACES = 6
PRINTED = 4

COLUMNS = ("accession", "bound", "free", "source")


def rel(path):
    """A file, named as this repository's own tree names it."""
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def where(path, line):
    return f"{rel(path)}:{line}"


def committed(path=None):
    """The three committed figures of the subset, as the report prints them."""
    path = REPORT if path is None else path
    lines = path.read_text(encoding="utf-8").splitlines()
    start = next((i for i, text in enumerate(lines)
                  if text.strip() == HEADING), None)
    if start is None:
        raise SystemExit(f"{rel(path)} no longer carries \"{HEADING}\"")
    got = {}
    for i in range(start + 1, len(lines)):
        text = lines[i].strip()
        if text.startswith("=== "):
            break
        if text.startswith(COUNT_LINE):
            got["n"] = text.split()[-1]
            got["n_at"] = where(path, i + 1)
        elif text.startswith(FIGURE_LINE):
            field = text[len(FIGURE_LINE):].split()
            got["bound"], got["free"], got["difference"] = field[:3]
            got["at"] = where(path, i + 1)
        elif text.startswith(IMPROVED_LINE):
            field = text[len(IMPROVED_LINE):].split()
            got["improved"] = (field[0].split("/")[0],
                               field[2].split("/")[0])
            got["improved_at"] = where(path, i + 1)
    missing = [k for k in ("n", "bound", "free", "difference", "improved")
               if k not in got]
    if missing:
        raise SystemExit(f"{rel(path)} no longer carries, under "
                         f"\"{HEADING}\": " + ", ".join(missing))
    return got


def anchors(path=None):
    """The committed per-antigen line of each antigen of this subset."""
    path = PER_ANTIGEN if path is None else path
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    if header[:2] != ["subset", "accession"]:
        raise SystemExit(f"{rel(path)} no longer opens with the two "
                         f"columns this script reads")
    out = {}
    for i, line in enumerate(lines[1:], start=2):
        field = line.split("\t")
        if len(field) < 2 or field[0] != SUBSET:
            continue
        out[field[1]] = where(path, i)
    if not out:
        raise SystemExit(f"{rel(path)} holds no row of \"{SUBSET}\"")
    return out


def pairs_of():
    """The antigens both readings can be scored on, as the table's own."""
    if not paired.IN.exists():
        raise SystemExit(
            f"{rel(paired.IN)} is not here. It is rebuilt from the "
            f"committed archive: `mkdir -p work/feat && gunzip -c "
            f"analysis/feat/freestrat.jsonl.gz > "
            f"work/feat/freestrat.jsonl`.")
    rows = paired.load()
    good = [r for r in rows if "error" not in r]
    pairs, _ = paired.figures(good)
    if not pairs:
        raise SystemExit(f"{rel(paired.IN)} yields no comparable pair")
    return pairs


def gains_of(pairs):
    """Per-antigen increment over accessibility, in each reading."""
    out = {}
    for which, index in (("bound", 1), ("free", 2)):
        rows = featscore.incremental_auc([p[index] for p in pairs],
                                         ["rsa"], paired.FEATURE,
                                         stratified=True)
        out[which] = {name: full - base for name, base, full in rows}
    shared = sorted(set(out["bound"]) & set(out["free"]))
    return out, shared


def verify(gain, shared, want):
    """Stop unless the recomputation is the committed table's own."""
    if str(len(shared)) != want["n"]:
        raise SystemExit(
            f"the committed subset holds {want['n']} antigens and this "
            f"run holds {len(shared)}. Nothing was written.")
    for which in READINGS:
        mean = float(np.mean([gain[which][a] for a in shared]))
        here = f"{mean:.{PRINTED}f}"
        if here != want[which]:
            raise SystemExit(
                f"the committed {which} figure is {want[which]} and this "
                f"run gives {here}. No committed estimate is replaced "
                f"here, so nothing was written.")
    for which, printed in zip(READINGS, want["improved"]):
        count = sum(1 for a in shared if gain[which][a] > 0)
        if str(count) != printed:
            raise SystemExit(
                f"the committed count of antigens the {which} reading "
                f"improves is {printed} and this run counts {count}. "
                f"Nothing was written.")
    return True


def difference(gain, shared):
    """The committed orientation of the difference, and the loss.

    The committed table takes free less bound, so that is what is
    checked against it. The loss, bound less free, is the orientation
    the benchmark tables and the per-case table carry, and it is the
    same interval with its ends exchanged and their signs turned.
    """
    minus = [gain["free"][a] - gain["bound"][a] for a in shared]
    loss = [gain["bound"][a] - gain["free"][a] for a in shared]
    got = featscore.cluster_mean(minus, shared)
    lost = featscore.cluster_mean(loss, shared)
    pos, neg, tie, p = sign_test(loss)
    return {"difference": got, "loss": lost, "higher": pos, "lower": neg,
            "equal": tie, "p": p}


def table_rows(gain, shared, anchor):
    """One row per antigen: both readings, and its committed anchor line."""
    out = []
    for accession in shared:
        if accession not in anchor:
            raise SystemExit(f"{accession} has no committed per-antigen "
                             f"row in {rel(PER_ANTIGEN)}")
        out.append((accession,
                    f"{gain['bound'][accession]:.{PLACES}f}",
                    f"{gain['free'][accession]:.{PLACES}f}",
                    anchor[accession]))
    return out


def notes(want):
    """The provenance block the table carries above its header."""
    return (
        f"the antigens are the committed subset \"{SUBSET}\", {want['n']}"
        f" of them, at",
        f"{want['n_at']}",
        "accession: the antigen, which is the unit of this comparison",
        "bound: its increment over accessibility read from the complex",
        "free: the same, read from an antibody-free structure of the same"
        " protein",
        "  on the same labels and the same shared residues",
        "MEASURED HERE, NOT COPIED. The two columns are recomputed by the"
        " functions",
        "  that built the committed table, from"
        " work/feat/freestrat.jsonl, which is",
        "  rebuilt from the committed analysis/feat/freestrat.jsonl.gz."
        " Their means and",
        "  the counts they improve are checked against"
        f" {want['at']}",
        "  before anything is written.",
        "source: that antigen's committed per-antigen row, which names"
        " the same",
        "  antigen, the same two entries and the same shared residues,"
        " and does not",
        "  itself carry these two columns",
    )


def wrap(text, indent="  ", width=74):
    out, line = [], indent
    for word in str(text).split():
        if line.strip() and len(line) + len(word) + 1 > width:
            out.append(line.rstrip())
            line = indent
        line += word + " "
    if line.strip():
        out.append(line.rstrip())
    return out


def report(rows, want, got):
    """The record: the counts, the interval, the test, and their standing."""
    out = []

    def add(text=""):
        out.append(text)

    def para(text):
        out.extend(wrap(text))
        add()

    def bullet(text):
        body = wrap(text, indent="    ")
        body[0] = "  - " + body[0].strip()
        out.extend(body)
        add()

    add("The subject feature per antigen, on the paired set")
    add("=" * 74)
    add()
    para(f"The set is the committed subset \"{SUBSET}\": the antigens "
         f"that both readings can be scored on, by the committed rule of "
         f"at least five labelled and at least twenty unlabelled "
         f"residues inside that reading's own surface mask. The "
         f"committed table prints its means and its improved counts; "
         f"this file holds the value behind each of them, one line per "
         f"antigen.")

    add("What was checked before anything was written")
    add("-" * 74)
    add()
    add("  figure                       committed       this run"
        "   read from")
    for which in READINGS:
        mean = f"{got['mean'][which]:.{PRINTED}f}"
        add(f"  mean increment, {which:<12}{want[which]:>9}"
            f"{mean:>15}   {want['at']}")
    for which, printed in zip(READINGS, want["improved"]):
        add(f"  antigens improved, {which:<9}{printed:>9}"
            f"{got['improved'][which]:>15}   {want['improved_at']}")
    add(f"  antigens in the set          {want['n']:>9}"
        f"{len(rows):>15}   {want['n_at']}")
    add()
    para("The run stops and writes nothing if any of these differs. So a "
         "reader who holds this file knows the per-antigen values in it "
         "are the ones the committed means were taken of, and not a "
         "second reading of the same data.")

    add("The difference, with an interval and a test the table lacks")
    add("-" * 74)
    add()
    para("READ THIS BEFORE THE FIGURES. The committed table prints this "
         "difference as a number with nothing beside it. The interval "
         "and the test below were computed after that table was "
         "committed, for a drawing of it, and they are an addition to "
         "the record rather than a revision of it. The estimator is "
         "`featscore.cluster_mean`, clustered on the antigen, and the "
         "test is the exact two-sided sign test over antigens with ties "
         "set aside, which are the two instruments the designs of this "
         "work already fix for this kind of comparison.")
    cell, lost = got["difference"], got["loss"]
    add("  orientation          mean           95% CI        antigens")
    add(f"  free less bound  {cell['mean']:+.{PLACES}f}  "
        f"[{cell['lo']:+.{PLACES}f}, {cell['hi']:+.{PLACES}f}]"
        f"{cell['clusters']:>10}")
    add(f"  bound less free  {lost['mean']:+.{PLACES}f}  "
        f"[{lost['lo']:+.{PLACES}f}, {lost['hi']:+.{PLACES}f}]"
        f"{lost['clusters']:>10}")
    add()
    para(f"The committed table takes free less bound and prints "
         f"{want['difference']}, which the first line reproduces at the "
         f"precision it carries. The second line is the same quantity in "
         f"the orientation the benchmark tables and the per-case table "
         f"use, the loss on substituting the coordinates, and it is the "
         f"first line with its ends exchanged and their signs turned.")
    add(f"  antigens whose bound reading gains more     "
        f"{got['higher']:>5}")
    add(f"  antigens whose free reading gains more      "
        f"{got['lower']:>5}")
    add(f"  antigens where the two gain the same        "
        f"{got['equal']:>5}")
    add(f"  exact two-sided sign test over antigens     "
        f"{got['p']:>5.3g}")
    add()
    para("A tie here is an exact equality of the two unrounded gains and "
         "not a difference too small to print. The three counts are of "
         "the unrounded difference, so they are the counts the test was "
         "formed from.")

    add("Limits")
    add("-" * 74)
    add()
    for text in LIMITS:
        bullet(text)
    return out


LIMITS = (
    "The increment of each antigen is fitted with that antigen held out "
    "and every other antigen of its own reading pooled, which is the "
    "committed rule. So a value in this file is not a property of its "
    "antigen alone: it depends on the set, and a subset of these lines "
    "is not the same measurement on a smaller set.",
    "The two readings differ in the coordinates and in nothing else: one "
    "antigen set, one set of labels, one set of shared residues. What "
    "they do not control is the assembly, because an antibody-free "
    "reference is not always a monomer of the same oligomeric state, and "
    "the committed report subsets by reference state for that reason.",
    "This set is not the set the survey's headline stands on, and not "
    "the three-frame set either. Its mean is a figure about antigens "
    "that have an antibody-free reference, which is a condition on the "
    "antigen.",
    "The interval and the test below the table are on the difference. "
    "Neither reading's own increment is given an interval here: those "
    "are in `intervals.tsv`, for the two tables that need them.",
)


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=HERE,
                     help="where the table and the record go")
    ask.add_argument("--quiet", action="store_true",
                     help="write the files without the summary")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    want = committed()
    gain, shared = gains_of(pairs_of())
    verify(gain, shared, want)
    rows = table_rows(gain, shared, anchors())
    got = difference(gain, shared)
    got["mean"] = {w: float(np.mean([gain[w][a] for a in shared]))
                   for w in READINGS}
    got["improved"] = {w: sum(1 for a in shared if gain[w][a] > 0)
                       for w in READINGS}
    table = args.out / "paired_gains.tsv"
    lines = [f"# {text}" for text in notes(want)]
    lines.append("\t".join(COLUMNS))
    lines.extend("\t".join(row) for row in rows)
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")
    record = args.out / "paired_gains.txt"
    record.write_text("\n".join(report(rows, want, got)) + "\n",
                      encoding="utf-8")
    if not args.quiet:
        print(f"{len(rows)} antigens written")
        print(f"written to {table}")
        print(f"written to {record}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
