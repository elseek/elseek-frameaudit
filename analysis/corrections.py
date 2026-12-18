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
NOT_OUT = ("marked in the file as source unverified and not carried into "
           "the manuscript, beside the published line")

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
     NOT_OUT),
    ("docs/feature_survey.md",
     "disordered segments crystallized together with binding antibodies "
     "are usually classified as ordered structure in the antigen-antibody "
     "complex, despite their lack of ordered structure in the unbound "
     "state. Thus, datasets generated by crystallography may inherently "
     "under-represent B-cell epitopes with high disorder tendency.",
     NOT_OUT),
    ("docs/feature_survey.md",
     "biased toward proteins of common interest that are easy to produce "
     "and crystallize",
     NOT_OUT),
    ("docs/feature_survey.md",
     "disordered protein regions are removed from expressed proteins",
     NOT_OUT),
    ("docs/feature_survey.md",
     "crystal packing is thought to enforce certain disordered regions to "
     "become ordered, resulting in incorrect characterization of "
     "disordered protein residues.",
     NOT_OUT),
)

#: The single statement those quotations were used for. It is a statement
#: about what had been said before this work measured anything, and no
#: figure of this work rests on it.
SUPPORTS = ("that the mechanism had been named in words before this work "
            "measured it, so that the measurement is reported as a number "
            "for something already said rather than as a new idea")

#: Sources already cited in these documents that can be checked at their
#: source, and the part of that statement each one carries. Both were read
#: at the record named beside them.
INSTEAD = (
    ("Westhof et al. 1984, doi:10.1038/311123a0, PMID 6206398",
     "the premise and the adaptive mechanism, from the abstract the record "
     "serves: antigenic determinants correspond to surface regions that "
     "\"possess a run of high-temperature factors along the polypeptide "
     "backbone, that is, a high segmental mobility\", and \"the mobility of "
     "an antigenic determinant may make it easier to adjust to a "
     "pre-existing antibody site not fashioned to fit the exact geometry "
     "of a protein\""),
    ("Ren et al. 2015, doi:10.1186/1471-2105-16-S18-S12, PMC4682424",
     "the bound-state half, from the full text the record serves: bound "
     "structures \"may contain unfair binding information such as "
     "bound-state B-factors and protrusion index which could exaggerate "
     "the epitope prediction performance\""),
)

#: What neither of them carries, and what therefore cannot be asserted
#: from this work at all.
UNCARRIED = ("the disorder claim, that a set built from crystallography "
             "under-represents epitopes with a high disorder tendency. No "
             "checked source in these documents carries it, and no "
             "measurement here rests on it")

#: Every file that defines the 'of gap' column, each marked where the
#: column is defined. The mark is one phrase, so it can be checked.
GAP_MARK = "not for a table outside this repository"
GAP = (
    ("docs/BENCHMARK.md", "the column of the headline table"),
    ("analysis/feat/signtest.py", "printed by the run, and in its output"),
    ("analysis/db5/score.py",
     "printed by the run; its output carries a main estimate and is not "
     "regenerated here, so the mark reaches it at its next run"),
    ("analysis/db5/hse_radius.py",
     "printed by the run; regenerating its output needs coordinates this "
     "container does not hold"),
    ("analysis/feat/hse_radius.py",
     "printed by the run; regenerating its output needs coordinates this "
     "container does not hold"),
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

#: The second correction: the keep set the committed bound column was
#: built with. The tables its figures are read from, so that no figure of
#: it is written out here.
KEEP_TABLE = "analysis/feat/keep_rule.tsv"
KEEP_RESIDUES = "analysis/feat/keep_rule_residues.tsv"
#: Where the size of this correction is measured, and the table that
#: measurement writes. Every figure of it quoted below is read from there.
KEEP_SIZE = "analysis/feat/keep_sensitivity.txt"
KEEP_SIZE_TABLE = "analysis/feat/keep_sensitivity.tsv"

#: The rule the featuriser's own docstring states, quoted from it. This is
#: the regulation the committed bound column does not meet.
KEEP_RULE = (
    "episieve/featurise.py",
    "pass the antigen's own copies within its declared assembly to "
    "measure the native particle",
    "the rule itself, quoted from the function that takes the argument",
)

#: What is wrong, where it comes from, and which way it goes. Each is a
#: statement about code or about a committed table, not a figure.
KEEP_CAUSE = (
    "the driver of the bound column works the argument out in "
    "`analysis/feat/build_features.py`: it keeps the chains of the "
    "subject's declared assembly whose recorded sequence equals the "
    "subject's, and the sequences it compares come from `row[\"ags\"]`, "
    "which `collect` restricts to the entry's antigen chains that pass "
    "the antigen filter. A copy that is in the assembly and is not itself "
    "a passing antigen chain is not in that dictionary and is not kept",
    "the rule that built the free column, `freestrat.own_copies`, keeps "
    "the chains of the declared assembly whose entity id equals the "
    "subject's, read from the entry, with no antigen filter in between. "
    "It is that rule, not the driver's, that meets the regulation above",
    "a third path answers it a third way: the predictor's own structure "
    "module keeps every chain SIFTS maps to the antigen, with no "
    "assembly condition, which is what `docs/METHODS.md` describes where "
    "it says that all copies of the antigen are kept. That sentence is "
    "true of the module it is about and is not corrected here",
    "the direction is one-sided. Where the two keep sets differ the "
    "entity rule keeps a superset, so the copy buries surface and the "
    "committed column is the more exposed of the two readings for every "
    "moved residue",
    "the feature under test is not affected. The displacement parameter "
    "is a per-residue property of the entry, it moves for no residue in "
    "the count, and the three-frame reading reproduces the committed "
    "column of both frames exactly for every residue it covers",
)

#: What could not be established, and why. Not a finding.
KEEP_UNKNOWN = (
    "why a copy that is present was not among the entry's passing "
    "antigen chains cannot be read from here: the field that records it "
    "is in the per-entry table, and neither that table nor the "
    "per-antigen feature table built from it is in this container",
    "the scored set of the bound-only arm is larger than the population "
    "counted, and those same two files are what would settle the count "
    "for the rest of it. No figure is extrapolated to that set",
)

#: Each place the column or the rule stands, and what has been done.
KEEP_PLACES = (
    ("analysis/feat/predicted_frame.txt",
     "the 6 antigens whose recomputation differs beyond that precision, "
     "named:",
     IN_FILE),
    ("docs/feature_survey.md",
     "the driver passes the same-sequence chains of the antigen's "
     "declared assembly, so the particle measured is the one the "
     "depositor declared",
     POINTER),
    ("analysis/feat/freetable.txt",
     "incremental AUC over RSA        0.0997    0.0031     -0.0966",
     NO_MAIN + ", and the corrected column is measured beside it in "
     f"`{KEEP_SIZE}`"),
    ("analysis/feat/hse_radius.txt",
     "An identical accessibility column means the chain, its assembly "
     "copies and the numbering are what the published run used",
     ("left as published: it passes the keep set the record carries, so "
      "it reproduces the driver's column and the sentence is true of "
      "what it did")),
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


def table(path):
    """One committed table, as a list of dictionaries."""
    lines = (ROOT / path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, row.split("\t"))) for row in lines[1:]]


def keep_size():
    """The two estimates on both readings, read from the sensitivity table.

    Each figure is taken from the committed table rather than written
    here, so this ledger says how large the question is without becoming
    a second place where the figures live. Each is passed on exactly as
    that table writes it, at six places, because a figure of this size
    sits on the boundary of the four the reports print and rounding it
    again here would put two spellings of one number in the repository.
    """
    rows = table(KEEP_SIZE_TABLE)

    def drop(where, feature, reading, subset=None):
        for row in rows:
            if (row["table"] == where and row["feature"] == feature
                    and row["reading"] == reading
                    and (subset is None or row["subset"] == subset)):
                return row["drop"]
        raise SystemExit(f"{KEEP_SIZE_TABLE} carries no {where} "
                         f"{feature} {reading}")

    paired = "bound against free"
    every = "every comparable antigen"
    frames = "predicted against bound"
    return {"paired_published": drop(paired, SUBJECT, "preregistered",
                                     every),
            "paired_corrected": drop(paired, SUBJECT, "corrected", every),
            "frames_committed": drop(frames, SUBJECT, "as committed"),
            "frames_driver": drop(frames, SUBJECT, "driver keep set")}


def keep_counts():
    """The population of the keep-set correction, read from its table."""
    rows = table(KEEP_TABLE)
    off = [r for r in rows if r["same_rule"] == "no"]
    moved = [r for r in off if int(r["rsa_moved"])]
    residues = table(KEEP_RESIDUES)
    return {"read": len(rows), "differ": len(off), "moved": len(moved),
            "comparable": sum(1 for r in off if r["comparable"] == "yes"),
            "residues": len(residues),
            "lower": sum(1 for r in residues
                         if float(r["drop"]) > 0),
            "footprint": sum(1 for r in residues if r["footprint"] == "yes"),
            "named": sorted(r["accession"] for r in moved),
            "largest": max(residues, key=lambda r: float(r["drop"]))}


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
            + tuple((p, q, w) for p, q, w in ELSEWHERE)
            + (KEEP_RULE,) + tuple(KEEP_PLACES))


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
    para("An external scale has since been recovered, from another source "
         "and checked in that source's own table. On one recent common "
         "evaluation of structure-based epitope predictors, the four "
         "highest-scoring partner-agnostic methods span 0.0480 of AUC: "
         "0.7038, 0.7245, 0.7369 and 0.7518 (Wu, Xuan, Leskovec, Choi and "
         "Li, Proc. 32nd ACM SIGKDD, 12408-12419 (2026), "
         "doi:10.1145/3770855.3818825, its Table 1, where the figures are "
         "printed as percentages). That table holds eleven such methods "
         "and the other seven run from 0.4385 to 0.6673, so the whole "
         "table spans 0.3133; the narrower figure is the spread among the "
         "methods a reader would weigh against each other, and both are "
         "given because taking the four is a choice.")
    add()
    para("This recovery changes nothing that is committed. The columns "
         "headed 'of gap' divide by 0.05, which is neither of those two "
         "numbers, and no column is recomputed: they remain a division by "
         "0.05 and carry no meaning outside this work, exactly as the "
         "withdrawal left them. What the recovered scale is for is the "
         "writing, where a difference in AUC has to be given a size a "
         "reader outside this work can hold it against.")
    add()
    add("   where the withdrawn standard stands")
    add()
    for path, quote, what in WITHDRAWN:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    para("The same paper supplies a further set of quotations, used for a "
         "mechanism and not for a figure. They are unchecked at their "
         "source in the same way, and they are listed so that the two "
         "uses are not treated differently. No measurement rests on them, "
         "and what they support is one statement: " + SUPPORTS + ".")
    add()
    for path, quote, what in MECHANISM:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    para("They stay in the file and go no further. What can be checked, "
         "and is already cited in these documents, is this.")
    add()
    for who, carries in INSTEAD:
        add(f"   {who}")
        out.extend(wrap(carries, "     ", hang="  "))
        add()
    para("Not carried by either, and so not asserted from this work at "
         "all: " + UNCARRIED + ".")
    add()
    para("The columns formed by dividing by the withdrawn standard stay "
         "in the repository as published, and each is marked where the "
         "column is defined: \"" + GAP_MARK + "\". A run prints the mark, "
         "so the next regeneration of its output carries it; where the "
         "output is not regenerated here, that is said beside the file.")
    add()
    for path, how in GAP:
        add(f"   {path}")
        out.extend(wrap(how, "     ", hang="  "))
        add()
    add("   where the number is used without being a standard")
    add()
    for path, quote, what in STANDS:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    keep = keep_counts()
    add("2. The keep set the committed bound column was built with does")
    add("   not meet the rule the featuriser's own docstring states")
    add("-" * 72)
    add()
    add(f"   {KEEP_RULE[0]}")
    out.extend(wrap("the rule: \"" + flat(KEEP_RULE[1]) + "\"", "     ",
                    hang="  "))
    add()
    para("Two committed scripts work that argument out and they do not "
         "agree. Over the antigens whose committed keep set is in a file "
         f"this container holds, {keep['read']} of them, the two answers "
         f"differ for {keep['differ']}, and accessibility moves for "
         f"{keep['moved']} of those; {keep['comparable']} of the "
         "disagreements are inside the subset the main estimate is taken "
         f"over. {keep['residues']} residues of the accessibility column "
         f"move, {keep['lower']} of them to a lower value, and "
         f"{keep['footprint']} of those residues are inside the antibody "
         "footprint. The count is in "
         f"`{KEEP_TABLE}` and the residues are in "
         f"`{KEEP_RESIDUES}`.")
    add()
    for item in KEEP_CAUSE:
        bullet(item)
        add()
    add("   the antigens whose accessibility moves")
    add()
    out.extend(wrap(", ".join(keep["named"]), "     ", hang="  "))
    add()
    big = keep["largest"]
    add(f"   the largest single move: {big['accession']} at UniProt "
        f"{big['position']}, accessibility")
    add(f"   {big['rsa_driver']} with the driver's keep set against "
        f"{big['rsa_entity']} with the rule's")
    add()
    add("   what could not be established")
    add()
    for item in KEEP_UNKNOWN:
        bullet(item, "     ")
        add()
    size = keep_size()
    para("How far that reaches the two estimates which read the column is "
         f"measured in `{KEEP_SIZE}`, which puts the two readings beside "
         "each other and changes no committed figure. The paired "
         "estimate, whose committed column is the driver's, is "
         f"{size['paired_published']} as published and "
         f"{size['paired_corrected']} on the column the rule prescribes. "
         "The three-frame difference against the bound frame, whose "
         "committed column already follows the rule, is "
         f"{size['frames_committed']} as committed and "
         f"{size['frames_driver']} with the driver's set put back, each "
         "at the six places that table carries. "
         "The pre-registered figure stays the estimate in both, and the "
         "corrected reading stands beside it as a sensitivity.")
    add()
    add("   where the column or the rule stands")
    add()
    for path, quote, what in KEEP_PLACES:
        add(f"   {path}")
        out.extend(wrap("as published: \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        out.extend(wrap(what, "     ", hang="  "))
        add()
    add("3. Corrections that stand in their own report")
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
    # Case is folded because the mark opens a sentence in the documents
    # and sits mid-sentence in the scripts; the phrase is what is checked.
    unmarked = [path for path, _ in GAP
                if GAP_MARK not in flat((ROOT / path).read_text()).lower()]
    if unmarked:
        for path in unmarked:
            print(f"not marked in {path}: \"{GAP_MARK}\"")
        raise SystemExit("a file that defines the 'of gap' column does not "
                         "carry the mark this ledger reports")
    lines = report(gains_of(GAINS))
    OUT.write_text("\n".join(lines) + "\n")
    print(f"{len(entries())} quotations checked, all found")
    print(f"{len(WITHDRAWN)} places carry the withdrawn standard")
    print(f"{len(GAP)} places define the divided column, all marked")
    print(f"written to {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
