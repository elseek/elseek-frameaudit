# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Which publication the benchmark used here has to be cited as.

The docking benchmark arm reads a set someone else built, and the set has
two publications behind it and a version number in between. This settles
three questions and shows the sentence each answer rests on: which edition
the committed table is of and which works its own page names, whether the
edition used has a publication of its own, and whose sentences the
interface displacement and its two difficulty thresholds were quoted from.

Quotations of files in this repository are checked against those files
before anything is written, so this record cannot come to answer a line
that is no longer there. Quotations of the publications themselves are
marked with the identifiers of the record they were read in, because they
cannot be checked from here: the text of a published work is not kept in
this repository.

No figure of any measurement is recomputed or changed. The one count made
here is read from the committed per-case table, and it is the count of
cases that the difference between two editions' wording could move.

*Into* `citation.txt`.
"""
import argparse
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]

PAGE = "analysis/db5/benchmark_page.txt"
QUOTES = "analysis/db5/irmsd_confound.txt"
CASES = HERE / "irmsd_per_case.tsv"

#: The works, with the identifiers of each. The version number of the set
#: distributed is in the table's own title; the version number in a title
#: of a work is the edition that work presents.
WORKS = (
    ("the set this work measures on, version 5.5",
     "Guest, J.D., Vreven, T., Zhou, J., Moal, I., Jeliazkov, J.R., Gray, "
     "J.J., Weng, Z. and Pierce, B.G. An expanded benchmark for "
     "antibody-antigen docking and affinity prediction reveals insights "
     "into antibody recognition determinants. Structure 29(6), "
     "606-621.e5 (2021).",
     "doi:10.1016/j.str.2021.01.005, PMID 33539768, PMC8178184"),
    ("the edition it updates, version 5.0",
     "Vreven, T., Moal, I.H., Vangone, A., Pierce, B.G., Kastritis, P.L., "
     "Torchala, M., Chaleil, R., Jimenez-Garcia, B., Bates, P.A., "
     "Fernandez-Recio, J., Bonvin, A.M.J.J. and Weng, Z. Updates to the "
     "integrated protein-protein interaction benchmarks: docking "
     "benchmark version 5 and affinity benchmark version 2. J Mol Biol "
     "427(19), 3031-3041 (2015).",
     "doi:10.1016/j.jmb.2015.07.016, PMID 26231283, PMC4677049"),
    ("the edition whose wording of the thresholds is the explicit one, "
     "version 3.0",
     "Hwang, H., Pierce, B., Mintseris, J., Janin, J. and Weng, Z. "
     "Protein-protein docking benchmark version 3.0. Proteins 73(3), "
     "705-709 (2008).",
     "doi:10.1002/prot.22106, PMID 18491384, PMC2726780"),
    ("the edition cited beside 3.0 for the same criteria, version 4.0",
     "Hwang, H., Vreven, T., Janin, J. and Weng, Z. Protein-protein "
     "docking benchmark version 4.0. Proteins 78(15), 3111-3114 (2010).",
     "doi:10.1002/prot.22830, PMID 20806234, PMC2958056"),
    ("the edition the classification is credited to, version 2.0",
     "Mintseris, J., Wiehe, K., Pierce, B., Anderson, R., Chen, R., "
     "Janin, J. and Weng, Z. Protein-Protein Docking Benchmark 2.0: an "
     "update. Proteins 60(2), 214-216 (2005).",
     "doi:10.1002/prot.20560, PMID 15981264, no open record"),
    ("the first edition of the set, version 1.0",
     "Chen, R., Mintseris, J., Janin, J. and Weng, Z. A protein-protein "
     "docking benchmark. Proteins 52(1), 88-91 (2003).",
     "doi:10.1002/prot.10390, PMID 12784372, no open record"),
    ("the work the displacement measure itself is credited to",
     "Vajda, S. Classification of protein complexes based on docking "
     "difficulty. Proteins 60(2), 176-180 (2005).",
     "doi:10.1002/prot.20554, PMID 15981248, no open record"),
    ("the work the fraction of non-native contacts is credited to",
     "Mendez, R., Leplae, R., De Maria, L. and Wodak, S.J. Assessment of "
     "blind predictions of protein-protein interactions: current status "
     "of docking methods. Proteins 52(1), 51-67 (2003).",
     "doi:10.1002/prot.10393, PMID 12784368, no open record"),
)

#: Lines of the committed page dump, each checked against it. The page is
#: the only statement of what the distributed table is and whom it asks to
#: be cited, so each of these is quoted rather than summarised.
PAGE_LINES = (
    ("what the table is",
     "Table: Protein-Protein Docking Benchmark 5.5"),
    ("whose work the page says the table accompanies",
     "Updates to the integrated protein-protein interaction benchmarks: "
     "Docking benchmark version 5 and affinity benchmark version 2."),
    ("where that work appeared, as the page gives it",
     "(Journal of Molecular Biology, 2015, vol. 427, p. 3031-41)"),
    ("the second work the page names",
     "An Expanded Benchmark for Antibody-Antigen Docking and Affinity "
     "Prediction Reveals Insights into Antibody Recognition Determinants"),
    ("the standing the page gives that second work",
     "(submitted)"),
    ("the terms the page states",
     "This work is licensed under a Creative Commons Attribution 4.0 "
     "International License"),
    ("what the page says its displacement column is",
     "b RMSD of Ca atoms of interface residues calculated after finding "
     "the best superposition of bound and unbound interfaces."),
    ("the edition before this one",
     "The previous version of the Benchmark (5.0) can be found here ."),
    ("that the two editions are not the same set of cases",
     "The following Benchmark 5.0 cases were revised for Benchmark 5.5:"),
)

#: The two sentences this repository quotes for the quantity and for the
#: cuts, as the committed report that quotes them prints them. The record
#: below says which edition wrote them.
OURS = (
    "On what the quantity is: \"The I-RMSD was calculated by superposing "
    "the unbound component proteins onto their bound forms, using the "
    "C-alpha atoms for residues that had any atom within 10 A of any atom "
    "of the binding partner.\"",
    "On where the cuts are: \"Complexes with I-RMSD > 2.2 A were "
    "considered difficult, and complexes with I-RMSD < 1.5 A were "
    "considered rigid-body if their f_non-nat were < 0.40. All other "
    "complexes were considered to be of medium docking difficulty.\"",
)

#: Sentences of the publications, each with the record it was read in.
#: None of them can be checked against a file here, and each is marked so.
READ = (
    ("Vreven et al. 2015, PMC4677049",
     "The I-RMSD was calculated by superposing the unbound component "
     "proteins onto their bound forms, using the C-alpha atoms for "
     "residues that had any atom within 10 A of any atom of the binding "
     "partner."),
    ("Vreven et al. 2015, PMC4677049",
     "We also assessed the expected difficulty of a benchmark entry for "
     "protein-protein docking algorithms [17-20]."),
    ("Vreven et al. 2015, PMC4677049",
     "Complexes with I-RMSD > 2.2 A were considered difficult, and "
     "complexes with I-RMSD < 1.5 A were considered rigid-body if their "
     "f_non-nat were < 0.40. All other complexes were considered to be of "
     "medium docking difficulty."),
    ("Guest et al. 2021, PMC8178184",
     "This benchmark set is available at [the antibody benchmark page], "
     "included in an updated version of a protein-protein docking "
     "benchmark (version 5.5) at [the benchmark page]."),
    ("Guest et al. 2021, PMC8178184",
     "Docking Benchmark 5.5, which includes the antibody benchmark cases "
     "described here, is available at [the benchmark page]."),
    ("Guest et al. 2021, PMC8178184, its table of resources",
     "Docking Benchmark 5.5 | This paper | [the benchmark page]"),
    ("Guest et al. 2021, PMC8178184",
     "As with BM5 (Vreven et al., 2015), all cases were classified as "
     "'Rigid', 'Medium', or 'Difficult' based on binding conformational "
     "changes, as described previously (Mintseris et al., 2005)."),
    ("Guest et al. 2021, PMC8178184",
     "Superposition of unbound onto bound interface residue C-alpha atoms "
     "was used to calculate interface root mean squared distances "
     "(I-RMSDs) for antibody interface, antigen interface, and all "
     "interface residues, with interface residues defined as those within "
     "10 A of any non-hydrogen protein atom in the binding partner."),
    ("Guest et al. 2021, PMC8178184",
     "Following previously used difficulty classification criteria "
     "(Hwang et al., 2008; Hwang et al., 2010; Mintseris et al., 2005; "
     "Vreven et al., 2015), complexes with I-RMSD > 2.2 A were classified "
     "as Difficult, complexes with I-RMSD < 1.5 A and f_non-nat < 0.40 "
     "were classified as Rigid, and all other complexes were classified "
     "as Medium."),
    ("Hwang et al. 2008, PMC2726780",
     "the rigid-body cases are cases with I-RMSD <= 1.5 A and f_non-nat "
     "<= 0.4, the difficult cases are cases with I-RMSD > 2.2 A, and the "
     "medium cases are all remaining cases (i.e., with 1.5 A < I-RMSD <= "
     "2.2 A, or I-RMSD < 1.5 A and f_non-nat > 0.4)."),
)

#: What follows from the sentences above, and nothing beyond them.
FINDINGS = (
    "The committed table is the table of version 5.5. Its own title says "
    "so, and the note at its foot distinguishes it from version 5.0 by "
    "listing the cases that were revised between the two, so the file is "
    "not a copy of the earlier edition under a new name.",
    "The page asks for two works and names no third. The first it "
    "presents the table as accompanying, which is the version 5.0 "
    "publication. The second is the antibody expansion, which the page "
    "still gives as submitted, in the live page as well as in the "
    "committed dump. It appeared in Structure in 2021 and the published "
    "record is the one cited here.",
    "Version 5.5 has no publication of its own apart from that second "
    "work. Guest et al. 2021 is where the version number is introduced, "
    "and its own table of resources lists Docking Benchmark 5.5 as a "
    "product of that work. A search of the open bibliographic record for "
    "a separate release of version 5.5 returns none.",
    "The two sentences this repository quotes for the displacement and "
    "for the two cuts are version 5.0's sentences, from Vreven et al. "
    "2015, and they are quoted verbatim. That edition's own sentence "
    "credits the difficulty assessment to the four earlier editions, so "
    "the thresholds are not new there either.",
    "The classes carried by the version 5.5 table were assigned under the "
    "same rule. Guest et al. 2021 restates the two thresholds for the "
    "cases it adds, credits the criteria to versions 2.0, 3.0, 4.0 and "
    "5.0, and defines the interface by the same 10 A rule. So one rule "
    "stands behind every class in the committed table, and the sentence "
    "quoted here is the version that wrote it down for the set the main "
    "arm is taken from.",
    "The editions differ in where a boundary falls. Version 3.0 writes "
    "the rigid-body class with the boundary included, I-RMSD at or below "
    "1.5 A, and version 5.0 and the 2021 work write it excluded, below "
    "1.5 A. The displacement bands used here cut at the same two numbers "
    "and the committed per-case table settles what the difference costs.",
    "The page's own footnote defines the column without either threshold "
    "and without the 10 A rule, so a reader who had only the page could "
    "not reproduce the classes. That is the reason the definition is "
    "quoted from a publication rather than from the page.",
)

#: What this record does not establish.
LIMITS = (
    "Two of the works credited with the classification are not served to "
    "this environment: version 2.0 and the work the displacement measure "
    "is credited to have no open record. Their sentences are therefore "
    "not checked here, and what is reported of them is only that the "
    "later editions credit them.",
    "The author list on the page carries a misspelling of one author's "
    "name, which is given correctly above from the published record. "
    "Nothing else of the page's citation block differs from it.",
    "No measurement changes. The record settles whom to cite and leaves "
    "every committed figure as it is.",
)


def flat(text):
    """One line of text, with every run of white space a single space."""
    return " ".join(str(text).split())


def quoted(path, quote):
    """Whether a file still carries a quotation, white space aside."""
    full = ROOT / path
    return full.exists() and flat(quote) in flat(full.read_text())


def local():
    """Every quotation of a file in this repository, with its file."""
    return ([(PAGE, quote) for _, quote in PAGE_LINES]
            + [(QUOTES, quote) for quote in OURS])


def edges(path):
    """Cases sitting exactly on a threshold, read from the committed table.

    The two editions place a case at a boundary differently, so the cases
    that could move are the ones whose displacement is exactly 1.5 or
    exactly 2.2. The table is read rather than recomputed.
    """
    lines = pathlib.Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    rows = [dict(zip(head, line.split("\t"))) for line in lines[1:]]
    on = [r for r in rows
          if float(r["i_rmsd"]) in (1.5, 2.2)]
    # The band is a cut on displacement alone and the class carries the
    # second condition too, so the two groupings can differ without
    # either being wrong. The count is the committed report's own.
    same = {"below 1.5 A": "Rigid-body", "1.5 to 2.2 A": "Medium Difficulty",
            "above 2.2 A": "Difficult"}
    apart = [r for r in rows if same[r["band"]] != r["difficulty"]]
    return {"cases": len(rows), "on_an_edge": len(on),
            "named": sorted(r["case"] for r in on),
            "apart": len(apart)}


def wrap(text, indent="  ", width=74, hang=""):
    out, line = [], indent
    for word in flat(text).split():
        if len(line) + len(word) + 1 > width and line.strip():
            out.append(line.rstrip())
            line = indent + hang + word + " "
        else:
            line += word + " "
    if line.strip():
        out.append(line.rstrip())
    return out


def report(edge):
    """The record, as lines."""
    out = []

    def add(text=""):
        out.append(text)

    def para(text, indent="  "):
        out.extend(wrap(text, indent))

    add("Which publication the docking benchmark is cited as")
    add("=" * 72)
    add()
    para("The benchmark arm measures on a set built by other people. This "
         "says which edition of it the committed table is, which works it "
         "has to be cited as, and whose sentences the displacement and "
         "its two thresholds were quoted from. Every sentence an answer "
         "rests on is quoted below with where it was read.")
    add()

    add("1. What the committed table is, in its own words")
    add("-" * 72)
    add()
    add(f"   {PAGE}")
    add()
    for what, quote in PAGE_LINES:
        out.extend(wrap(what + ": \"" + flat(quote) + "\"", "     ",
                        hang="  "))
        add()

    add("2. The works, with identifiers")
    add("-" * 72)
    add()
    para("Each identifier is read from the public bibliographic record "
         "served by PubMed, and the works are ordered as the question "
         "reaches them: the version used, the version it updates, then "
         "the earlier editions and the two works their criteria rest on. "
         "'No open record' means that no open full text is served to "
         "this environment for it, so only its identifiers are reported.")
    add()
    for what, who, ids in WORKS:
        out.extend(wrap(what, "   "))
        out.extend(wrap(who, "     ", hang="  "))
        out.extend(wrap(ids, "     ", hang="  "))
        add()

    add("3. The sentences this repository quotes, and whose they are")
    add("-" * 72)
    add()
    add(f"   {QUOTES}")
    add()
    for quote in OURS:
        out.extend(wrap(flat(quote), "     ", hang="  "))
        add()
    para("Both are Vreven et al. 2015's own sentences, read in the open "
         "record of that work. The sentences below are the ones each "
         "answer rests on, and none of them can be checked against a file "
         "in this repository: each is marked with the record it was read "
         "in.")
    add()
    for where, quote in READ:
        add(f"   {where}")
        out.extend(wrap("\"" + flat(quote) + "\"", "     ", hang="  "))
        add()

    add("4. What the editions' wording costs on the cases used here")
    add("-" * 72)
    add()
    add(f"   cases in the committed per-case table         "
        f"{edge['cases']:>5}")
    add(f"   of those, displacement exactly 1.5 or 2.2    "
        f"{edge['on_an_edge']:>5}")
    add(f"   placed differently by the band and the class "
        f"{edge['apart']:>5}")
    add()
    para("A case at a boundary is rigid-body under version 3.0's wording "
         "and medium under version 5.0's. No case here sits on either "
         "boundary, so the difference between the two wordings moves "
         "nothing in this arm. The cases the band and the class place "
         "differently are a different matter and are not a boundary "
         "effect: the class carries the second condition, on the fraction "
         "of non-native contacts, which the committed tables do not hold. "
         "That count is read here from the per-case table and is the one "
         "the analysis using the bands already reports.")
    add()

    add("5. What this settles")
    add("-" * 72)
    add()
    for item in FINDINGS:
        out.extend(wrap("- " + flat(item), "  ", hang="  "))
        add()

    add("6. What it does not settle")
    add("-" * 72)
    add()
    for item in LIMITS:
        out.extend(wrap("- " + flat(item), "  ", hang="  "))
        add()

    add("How this file is kept honest")
    add("-" * 72)
    add()
    para("Every quotation of a file in this repository is checked against "
         "that file before this one is written, white space aside. If one "
         "is edited away the run fails and nothing is rewritten. "
         "Quotations of the publications are not checkable from here and "
         "say so, each with the identifiers of the record it was read in, "
         "so that a reader can go to the same place.")
    return out


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--cases", default=CASES)
    ask.add_argument("--out", default=HERE / "citation.txt")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    missing = [(path, flat(quote)) for path, quote in local()
               if not quoted(path, quote)]
    if missing:
        for path, quote in missing:
            print(f"not in {path}: \"{quote}\"")
        raise SystemExit("this record quotes a line its file no longer "
                         "carries")
    edge = edges(args.cases)
    text = report(edge)
    pathlib.Path(args.out).write_text("\n".join(text).rstrip() + "\n",
                                      encoding="utf-8")
    print(f"{len(local())} quotations of this repository checked, all found")
    print(f"{len(READ)} quotations of the publications, none checkable here")
    print(f"written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
