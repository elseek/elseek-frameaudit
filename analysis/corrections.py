# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Corrections to committed files, each quoting the line it corrects.

A correction does not overwrite what it corrects. Where a committed file
can be regenerated, the correction is printed in the file itself beside
the published line; where it cannot be, or where the file is a design
document that was fixed before the measurement, the line stays as it was
and this ledger answers it. Either way the earlier wording stays
readable, so a reader who has an older copy can see what changed.

One withdrawal runs through most of the entries: a number that was used
as an external standard of the field, and whose source cannot be checked
from this environment. The withdrawal is of the standard, not of any
measurement: every figure printed beside it stands, and the columns that
divided a figure by it still hold that division - what they no longer
carry is a meaning outside this work. The scale read instead is internal
and is printed here from the committed table that carries it.

`main` fails rather than writes if any quotation below is no longer in
the file it is attributed to, so this ledger cannot be left answering a
sentence that has been edited away.
"""

import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episieve.featscore import cluster_mean                      # noqa: E402

#: Where the ledger is written.
OUT = ROOT / "analysis" / "corrections.txt"

#: The committed table the internal scale is read from, and the features
#: it is read for. `bfactor_z` is named apart from the ten controls
#: because the comparison asked for is against each separately.
GAINS = "analysis/feat/increment_gains.tsv"
SUBJECT = "bfactor_z"
CONTROLS = ("ellipsoid_pi", "cx", "hse_up", "hse_down", "hse_discotope2",
            "parker", "emini", "flexibility", "kolaskar_tongaonkar",
            "chou_fasman_turn")

#: What is established about the source, and what is not. The first two
#: are from the bibliographic record; the third is what the part of the
#: record this environment can read actually carries.
RECORD = (
    "the record is confirmed: PMID 27189949, PMC4938180, "
    "doi:10.1074/jbc.M116.729020, J. Biol. Chem. 291(28), 14585-14599",
    "the abstract of that record carries no area under the curve for any "
    "algorithm. Its one figure of performance is an accuracy, and it names "
    "the disorder scale as the recommended one without a figure beside it",
    "the repository that holds the article, PMC4938180, serves no full "
    "text for it, and no further host was tried: the decision below does "
    "not turn on one",
)

#: The quantity itself, and what it is made of.
MADE_OF = (
    "the figure is a difference of two areas under the curve quoted in one "
    "sentence of that article, taken here. Nothing in the quotation reports "
    "that difference as a distance between methods; the subtraction is ours",
    "so what could not be checked at its source is both the sentence the "
    "two values come from and, with it, the difference taken from them",
)

#: Each place the withdrawn standard stands in a committed file: the
#: file, the line as published, and what has been done about it.
IN_FILE = "corrected in the file itself, beside the published line"
NO_RUN = ("left as published: regenerating it needs coordinates this "
          "container does not hold")
NO_MAIN = ("left as published: it carries a main estimate, and no main "
           "estimate is recomputed here")
DESIGN = ("left as written: a design document, fixed before the "
          "measurement it governs")
FIXED = ("left as written: pre-registered, and nothing in it may be "
         "edited again")
POINTER = "a pointer to this ledger stands beside the line"

WITHDRAWN = (
    ("analysis/rescore/graphppis_boundfree.txt",
     "the yardstick this is read against",
     IN_FILE),
    ("analysis/feat/signtest.txt",
     "'of gap' is the mean gain as a percentage of 0.05 of AUC, the "
     "measured distance between the best and the next-best algorithm in "
     "Rahman et al. 2016 (IUPred-L 0.75 against BepiPred 0.70). It is "
     "their scale, not a threshold of ours.",
     IN_FILE),
    ("analysis/feat/hse_radius.txt",
     "-0.0037 of AUC, 7% of the 0.05 external yardstick",
     NO_RUN),
    ("analysis/db5/hse_radius.txt",
     "'of gap' is the drop as a percentage of 0.05 of AUC, the distance "
     "between the best two algorithms in Rahman et al. 2016.",
     NO_RUN),
    ("analysis/db5/db5_tables.txt",
     "'of gap' is the drop as a percentage of 0.05 of AUC, the measured "
     "distance between the best-discriminating algorithm and the next "
     "best in Rahman et al. 2016. Their scale, not a threshold of ours.",
     NO_MAIN),
    ("docs/db5_design.md",
     "beside it the gain as a percentage of 0.05 of AUC, the measured "
     "distance between the best-discriminating algorithm and the next "
     "best in Rahman et al. 2016 (doi:10.1074/jbc.M116.729020), 0.75 for "
     "IUPred-L against 0.70 for BepiPred. That scale is external and "
     "published.",
     DESIGN),
    ("docs/rescore_design.md",
     "the same external yardstick the rest of this work uses, the 0.05 of "
     "AUC that Rahman et al. 2016 (doi:10.1074/jbc.M116.729020) measured "
     "between the best-discriminating algorithm and the next best",
     FIXED),
    ("docs/feature_survey.md",
     "A gap of 0.05 of AUC is therefore what one method beating another "
     "looked like in the literature these quantities come from, and the "
     "table reports each gain as a percentage of it.",
     POINTER),
    ("docs/feature_survey.md",
     "One yardstick that can be checked is worth more than a second one "
     "reconstructed from memory.",
     POINTER),
    ("docs/BENCHMARK.md",
     "\"Of gap\" is the drop as a percentage of 0.05 of AUC, the measured "
     "distance between the best-discriminating algorithm and the next "
     "best in Rahman et al. (2016)",
     POINTER),
    ("docs/CHANGELOG.md",
     "the quoted figures are verbatim in that paper, but no such count "
     "is, so the gloss is gone and the quotation stands on its own",
     POINTER),
)

#: The same paper supplies one further quotation, used for a mechanism
#: and not for a figure. It is in the same position: unchecked at its
#: source from here. No measurement of this work rests on it, and the
#: statement it supports is argued from the measurements themselves.
MECHANISM = (
    ("docs/feature_survey.md",
     "in the same paper that supplies the yardstick used above",
     POINTER),
)

#: One further committed place uses the number without presenting it as a
#: standard of anything: as a dividing line between two groups of
#: antigens. It is listed so that no use of the number is unlisted, and it
#: stands, because the split it makes is argued from the figures beside it
#: rather than from the source that is withdrawn.
STANDS = (
    ("docs/BENCHMARK.md",
     "Taking a gap to be 0.05 or more",
     "stands: the sentence names the two values nothing falls between, so "
     "the line is drawn from the distribution in front of it and not from "
     "an external standard. Nothing is read off the number itself."),
)

#: Corrections that stand in their own report rather than here, with the
#: line each answers. Listed so that this ledger is the one place from
#: which every correction can be found.
ELSEWHERE = (
    ("analysis/rescore/graphppis_boundfree.txt",
     "the design forbids editing numerical code to port it",
     "corrected in that report: what the design excludes is a subject, "
     "not an edit, and the row's standing is unchanged"),
    ("analysis/feat/pair_sensitivity.txt",
     "needs a refit from the residue-level records, which are not in this "
     "container",
     "corrected in that report: true of the repository's working tree, "
     "wrong about the machine, and the refit it called for is in "
     "`analysis/feat/pair_refit.txt`"),
)

#: What this round does not do, each a limit and not a finding.
LIMITS = (
    "No main estimate is recomputed. Every figure quoted here is the "
    "committed one, and the withdrawal changes none of them.",
    "The crystallographic free residual of the antigen entries is not "
    "collected: the host that serves it is refused from this "
    "environment, and the cache holds it for a small minority of the "
    "entries. The resolution confound is therefore read on resolution "
    "alone.",
    "The resolutions of the benchmark entries are not collected either, "
    "for the same reason, so the benchmark arm carries no resolution "
    "stratification.",
)


def flat(text):
    """One line of text, with every run of white space a single space."""
    return " ".join(str(text).split())


def quoted(path, quote):
    """Whether a file still carries a quotation, white space aside."""
    full = ROOT / path
    return full.exists() and flat(quote) in flat(full.read_text())


def gains_of(path):
    """Mean incremental gain over accessibility per feature, cluster-robust
    on the antigen, read from the committed per-antigen table."""
    held = {}
    with (ROOT / path).open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            held.setdefault(row["feature"], []).append(
                (row["antigen"], float(row["gain"])))
    out = {}
    for feature, rows in held.items():
        cell = cluster_mean([g for _, g in rows], [a for a, _ in rows])
        out[feature] = (len(rows),
                        cell["mean"] if isinstance(cell, dict) else cell)
    return out


def wrap(text, indent, width=72, hang=""):
    """One paragraph broken to a width, with every line indented.

    `hang` is added to the indent of every line after the first, which is
    what a list item needs so that its text stays under its own text and
    not under its dash.
    """
    out, line, pad = [], indent, indent + hang
    for word in flat(text).split():
        if line.strip() and len(line) + 1 + len(word) > width:
            out.append(line)
            line = pad + word
        else:
            line = (line + " " + word) if line.strip() else line + word
    if line.strip():
        out.append(line)
    return out


def entries():
    """Every quotation this ledger carries, in one sequence."""
    return (tuple(WITHDRAWN) + tuple(MECHANISM) + tuple(STANDS)
            + tuple((p, q, w) for p, q, w in ELSEWHERE))


def report(scale):
    """The ledger, as lines."""
    out = []

    def add(text=""):
        out.append(text)

    def para(text, indent="  "):
        out.extend(wrap(text, indent))

    def bullet(text, indent="  "):
        out.extend(wrap("- " + flat(text), indent, hang="  "))

    add("Corrections to committed files")
    add("=" * 72)
    add()
    para("A correction does not remove what it corrects. Each entry below "
         "quotes the line as it was published, says what is wrong with it, "
         "and says what has been done about it. Where a file could be "
         "regenerated, the correction is in the file as well as here.")
    add()
    add("1. The external standard of 0.05 of AUC: source unverified, and")
    add("   withdrawn as a standard of the field")
    add("-" * 72)
    add()
    for item in RECORD:
        bullet(item)
    add()
    for item in MADE_OF:
        bullet(item)
    add()
    para("A number used as a standard of a field has to be verifiable at "
         "its source, and this one is not from here. It is therefore "
         "withdrawn as a standard. What is not withdrawn is any figure "
         "printed beside it: the means, the intervals and the sign tests "
         "stand as committed. The columns headed 'of gap' in the tables "
         "listed below are each figure divided by that number; the "
         "division is still what it was, and what it no longer carries is "
         "a meaning outside this work.")
    add()
    para("What the sizes are read against instead is this work's own "
         "scale, from the committed table "
         f"`{GAINS}`: the incremental gain over accessibility of the ten "
         "control features, and of the displacement parameter read from "
         "the complex. Cluster-robust on the antigen, and read rather "
         "than recomputed.")
    add()
    add("   feature                     units      gain over accessibility")
    units, gain = scale[SUBJECT]
    add(f"   {SUBJECT:26} {units:6}{gain:+28.4f}")
    for feature in CONTROLS:
        units, gain = scale[feature]
        add(f"   {feature:26} {units:6}{gain:+28.4f}")
    add()
    low = min(scale[f][1] for f in CONTROLS)
    high = max(scale[f][1] for f in CONTROLS)
    add(f"   the ten controls span            {low:+.4f} to {high:+.4f}")
    add(f"   the displacement parameter       {scale[SUBJECT][1]:+.4f}")
    add()
    para("So a difference of this work's own order is one of the size of "
         "the control features' figures, and a difference an order larger "
         "is one of the size of the displacement parameter's. That is a "
         "comparison of size and not of the same measurement: an "
         "incremental gain is what a feature adds to a fit that already "
         "has accessibility, and the quantities the withdrawn standard "
         "was applied to are differences between two coordinate states. "
         "The difference is named rather than smoothed over.")
    add()
    add("   where the withdrawn standard stands")
    add()
    for path, quote, what in WITHDRAWN:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    para("The same paper supplies one further quotation, used for a "
         "mechanism and not for a figure. It is unchecked at its source "
         "in the same way, and it is listed so that the two are not "
         "treated differently. No measurement rests on it.")
    add()
    for path, quote, what in MECHANISM:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    add("   where the number is used without being a standard")
    add()
    for path, quote, what in STANDS:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    add("2. Corrections that stand in their own report")
    add("-" * 72)
    add()
    for path, quote, what in ELSEWHERE:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    add("What is not done here, and is a limit")
    add("-" * 72)
    add()
    for item in LIMITS:
        bullet(item)
        add()
    add("How this file is kept honest")
    add("-" * 72)
    add()
    para("Every quotation above is checked against the file it is "
         "attributed to before this file is written, white space aside. "
         "If one of them is edited away, the run fails and this ledger is "
         "not rewritten, so it cannot come to answer a sentence that is "
         "no longer there.")
    return out


def main():
    missing = [(path, flat(quote)) for path, quote, _ in entries()
               if not quoted(path, quote)]
    if missing:
        for path, quote in missing:
            print(f"not in {path}: \"{quote}\"")
        raise SystemExit("a correction quotes a line its file no longer "
                         "carries")
    lines = report(gains_of(GAINS))
    OUT.write_text("\n".join(lines) + "\n")
    print(f"{len(entries())} quotations checked, all found")
    print(f"{len(WITHDRAWN)} places carry the withdrawn standard")
    print(f"written to {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
