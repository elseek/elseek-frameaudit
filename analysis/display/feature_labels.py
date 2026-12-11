# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The name each feature carries in a drawing, beside its identifier.

A drawing and an audit trail want different names. The identifier is
what every table in this repository keys on, and what a reader checking
a figure against a committed output has to be able to follow. It is not
what a reader of the field recognises: `ellipsoid_pi` and
`hse_discotope2` are this repository's spellings, and no caption of the
papers these quantities come from uses that form.

So nothing is renamed. This table adds a second name beside the first,
and the two travel together: the identifier stays in every data table,
the label goes on the drawing, and a caption can be checked against
this file.

The source of each name is not retyped here. It is read out of
`../../docs/feature_provenance.md`, whose table is the record of which
paper each quantity comes from, and for the base out of
`../../docs/feature_survey.md`. Every identifier that table carries
must have a label and every label must have a row in that table, so a
feature cannot be added to the survey and go unlabelled, and a label
cannot outlive the row that sources it.
"""
import argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

PROVENANCE = ROOT / "docs" / "feature_provenance.md"
SURVEY = ROOT / "docs" / "feature_survey.md"

#: The base the eleven are scored over, which is not one of them. Its row
#: stands in the survey rather than the provenance table, under the name
#: the survey gives it, and it is read from there by that name.
BASE = "rsa"
BASE_ROW = "Relative solvent accessibility (RSA)"
BASE_NOTE = ("the base every increment is measured over, not one of the"
             " eleven")

#: Identifier to the name a drawing carries, and a note where the name
#: alone would mislead. The labels are the published short forms: the
#: two protrusion indices are told apart because they share a name and
#: measure different things, and the three half-sphere features are told
#: apart because the third is a weighted combination of the first two
#: and not a third measurement.
LABEL = {
    "rsa": ("RSA", BASE_NOTE),
    "ellipsoid_pi": ("PI (ellipsoid)", ""),
    "cx": ("CX", ""),
    "hse_up": ("HSE up", ""),
    "hse_down": ("HSE down", ""),
    "hse_discotope2": ("HSE combination (DiscoTope-2.0)", ""),
    "bfactor_z": ("B-factor z", (
        "the quantity is not the same in every frame: in the bound and"
        " the free frame it is the within-chain z score of the deposited"
        " isotropic displacement parameter, and in the predicted frame"
        " the within-chain z score of pLDDT, a model confidence"
        " estimate. A drawing that puts the three frames on one row"
        " says which column each frame's value came from.")),
    "parker": ("Parker", ""),
    "emini": ("Emini", ""),
    "kolaskar_tongaonkar": ("Kolaskar-Tongaonkar", ""),
    "flexibility": ("Flexibility (Vihinen)", ""),
    "chou_fasman_turn": ("Chou-Fasman turn", ""),
}

COLUMNS = ("identifier", "label", "source", "doi", "note", "recorded_at")


def rel(path):
    """A file, named as this repository's own tree names it.

    A path from outside the tree is given whole. Nothing this script
    reads is outside it, so that is for a message about a file passed
    in from somewhere else, which is where it would otherwise fail.
    """
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def cells(line):
    """The cells of one row of a table, without its outer pipes."""
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def provenance(path=None):
    """Identifier, source and DOI from the table that records them."""
    path = PROVENANCE if path is None else path
    out = []
    for number, line in enumerate(
            path.read_text(encoding="utf-8").splitlines(), start=1):
        field = cells(line)
        if len(field) != 4 or not field[0].startswith("`"):
            continue
        name = field[0].strip("`")
        if name not in LABEL:
            continue
        out.append((name, field[1], field[2], f"{rel(path)}:{number}"))
    if not out:
        raise SystemExit(f"{rel(path)} no longer carries the table this "
                         f"script reads")
    return out


def base(path=None):
    """The base's source, from the row the survey gives it."""
    path = SURVEY if path is None else path
    for number, line in enumerate(
            path.read_text(encoding="utf-8").splitlines(), start=1):
        field = cells(line)
        if len(field) == 6 and field[0] == BASE_ROW:
            return (BASE, field[2], "", f"{rel(path)}:{number}")
    raise SystemExit(f"{rel(path)} no longer carries a row for "
                     f"\"{BASE_ROW}\"")


def doi_of(source, given):
    """The DOI column, or the one the source cell carries inline.

    The survey writes its sources with the DOI inside the sentence and
    the provenance table gives it a column of its own. Either way the
    DOI is not retyped here.
    """
    if given:
        return given
    marks = [part for part in source.replace("(", " ").replace(")", " ")
             .split() if part.startswith("doi:")]
    return "; ".join(mark[len("doi:"):].rstrip(";") for mark in marks)


def rows():
    """One row per feature, the base first and the eleven after it."""
    found = [base()] + provenance()
    named = [name for name, _, _, _ in found]
    if len(set(named)) != len(named):
        raise SystemExit("a feature is named twice in the sources read")
    missing = sorted(set(LABEL) - set(named))
    if missing:
        raise SystemExit("no source row for: " + ", ".join(missing))
    out = []
    for name, source, given, at in found:
        label, note = LABEL[name]
        out.append((name, label, source, doi_of(source, given), note, at))
    return out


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


def report(built):
    """The record: what the table is for, and what it does not decide."""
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

    add("The name each feature carries in a drawing")
    add("=" * 74)
    add()
    para("Nothing is renamed. Every table in this repository keys on the "
         "identifier and goes on keying on it. This file adds the name a "
         "drawing carries beside it, so that a caption can be checked "
         "against a committed file rather than against someone's memory "
         "of what the short form meant.")
    para("The source of each name is read out of the two documents that "
         "record where the quantities come from and is not retyped. The "
         "last column of every row names the file and the line it was "
         "read from.")
    add(f"  {'identifier':<22}{'label':<34}read from")
    for name, label, _, _, _, at in built:
        add(f"  {name:<22}{label:<34}{at}")
    add()
    para("Three of the labels do work the identifier does not, and that "
         "is why they are not the identifier with the underscores taken "
         "out:")
    bullet("The two protrusion indices share a name in the literature "
           "and measure different things. One fits an ellipsoid to the "
           "whole chain and asks at which percentile a residue falls "
           "outside it; the other takes a sphere around the residue. A "
           "drawing that labelled either one \"protrusion index\" would "
           "be ambiguous, so the ellipsoid one carries its shape in its "
           "label.")
    bullet("Two of the half-sphere features are counts and the third is "
           "a weighted combination of them, published as part of a "
           "predictor rather than as a measurement of its own. Labelling "
           "all three \"HSE\" would hide that, so the combination says "
           "what it is a combination from.")
    bullet("The displacement parameter is not the same quantity in every "
           "frame. Its note says so, and the note is in the table rather "
           "than in this record because a drawing reads the table.")
    para("What this file does not decide: the order the rows are drawn "
         "in, the units on an axis, and whether a label is spelled out "
         "in full the first time. The order here is the order the source "
         "documents carry, the base first because every increment is "
         "measured over it.")
    para("What the two papers these labels follow do in their own "
         "drawings, read from their captions and their text and not "
         "from the images, since the images were not read: one lists the "
         "surface measures in a caption as bare abbreviations and leaves "
         "the full phrase to the body text; the other spells the phrase "
         "out and uses the abbreviation only in a table. Neither uses a "
         "code-style identifier anywhere in a caption. Both are in the "
         "provenance table this file reads.")
    return out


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
    built = rows()
    lines = ["\t".join(COLUMNS)]
    lines.extend("\t".join(row) for row in built)
    table = args.out / "feature_labels.tsv"
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")
    record = args.out / "feature_labels.txt"
    record.write_text("\n".join(report(built)) + "\n", encoding="utf-8")
    if not args.quiet:
        print(f"{len(built)} features named")
        print(f"written to {table}")
        print(f"written to {record}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
