# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The record of what three published reports measured, pinned to its sources.

This section asserts things about other people's work, which is the one
kind of claim the runs in `analysis` cannot check: nothing here recomputes
what another group reported. So the check that stands in for a run is the
quotation. Each sentence the section rests on is held here word for word,
as the article serves it, and the identifiers that locate the article are
held beside it. An edit that rewords a quotation, drops an identifier or
moves a figure fails, which is the only mechanical guard a record of
someone else's measurement can have.

Two of the three were read at their source and the third could not be, and
that asymmetry is pinned too. A reader who cannot tell which of the three
was checked has been given a worse record than one who can.

The last check is about the audit rather than about the sources. The
numbers in this section are other people's, so `analysis/claims.py` passes
them on the strength of the identifier in their sentence. Rewrapping a
paragraph can separate a figure from its identifier and would then hand
the audit a figure it reports as unaccounted for, or, worse, one it
answers out of some unrelated output that happens to share the value. The
invariant is therefore stated here directly, in the audit's own terms: no
sentence of this section states a figure without naming the article it
came from.
"""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


claims = load("claims_for_record", "analysis/claims.py")
DOCUMENT = (ROOT / "docs" / "feature_survey.md").read_text(encoding="utf-8")
HEADING = "### What three other reports measured, and on what unit"


def section():
    """The new section alone, from its heading to the next one."""
    assert DOCUMENT.count(HEADING) == 1
    rest = DOCUMENT.split(HEADING, 1)[1]
    out = []
    for line in rest.splitlines():
        if line.startswith("#"):
            break
        out.append(line)
    return "\n".join(out)


def lines_of_section():
    """The document line numbers the section occupies, counted from one."""
    lines = DOCUMENT.splitlines()
    first = lines.index(HEADING) + 2
    for n, line in enumerate(lines[first - 1:], first):
        if line.startswith("#"):
            return range(first, n)
    return range(first, len(lines) + 1)


SECTION = section()
FLAT = " ".join(SECTION.split())

#: Quoted word for word from the full text each identifier locates. The
#: wrapping of the document is not part of a quotation, so these are
#: compared against the section with its line breaks collapsed.
QUOTED = (
    # Ren et al., doi:10.1186/1471-2105-16-S18-S12, read at PMC4682424
    ("PMC4682424",
     "These bound structures may contain unfair binding information such "
     "as bound-state B-factors and protrusion index which could exaggerate "
     "the epitope prediction performance"),
    ("PMC4682424",
     "Traditional feature analysis has usually been conducted on "
     "bound-state structure data sets which introduced bias to the "
     "investigation of structural features such as RSA, ASA, PI and "
     "B-factor"),
    ("PMC4682424",
     "All the results were assessed on a newly-established data set of "
     "antigen structures not bound by antibodies, instead of on "
     "antibody-bound antigen structures"),
    ("PMC4682424",
     "Normalized B-factor on each antigen was used here, because B-factor "
     "may be influenced by the experimental conditions, such as resolution"),
    ("PMC4682424",
     "if it has more than 70% sequence similarity to any antigen in bound "
     "state (i.e., the 598 bound structures)"),
    # Zhang et al., doi:10.1186/1471-2105-12-341, read at PMC3228550
    ("PMC3228550", "the dataset published by Rubinstein"),
    ("PMC3228550", "consists of 66 non-redundant Ag-Ab structures"),
    ("PMC3228550",
     "a total of 48 complexes and their unbound structures were retained"),
    ("PMC3228550",
     "can be represented as a feature vector of 7 dimensions (1 for "
     "relative accessible surface area, evolutionary conservation, the "
     "adjacent residue distance, and amino acid composition, respectively, "
     "3 for secondary structure)"),
)

#: Every identifier the section has to carry, so that each article can be
#: found from the document alone.
IDENTIFIERS = (
    "doi:10.1186/1471-2105-16-S18-S12", "PMID 26681157", "PMC4682424",
    "doi:10.1186/1471-2105-12-341", "PMID 21846404", "PMC3228550",
    "arXiv 2606.23830",
)

#: Each figure as the section states it, with what it is. A figure here is
#: someone else's result and is never recomputed, so the guard is that it
#: cannot change without this list changing with it.
FIGURES = (
    ("308", "the epitopes Ren et al.'s mapping step places"),
    ("92", "the structures it places them onto"),
    ("598", "the bound structures their candidates are matched against"),
    ("0.633", "the mean AUC Zhang et al. report on their bound set"),
    ("0.654", "the mean AUC they report on their unbound set"),
    ("6.7%", "the overall fall Wu et al. are reported to give"),
    ("15.6%", "the fall they are reported to give on flexible antigens"),
    ("0.886", "their reported AUC-ROC on rigid cases"),
    ("0.793", "their reported AUC-ROC on flexible cases"),
)


@pytest.mark.parametrize("where,quotation", QUOTED)
def test_each_quotation_is_the_article_s_own_words(where, quotation):
    assert quotation in FLAT
    assert where in FLAT


@pytest.mark.parametrize("identifier", IDENTIFIERS)
def test_every_article_can_be_found_from_the_section(identifier):
    assert identifier in FLAT


@pytest.mark.parametrize("figure,what", FIGURES)
def test_each_published_figure_stands_as_recorded(figure, what):
    assert figure in FLAT, what


def test_the_one_that_could_not_be_read_says_so():
    """The third is marked as supplied, and the refusal stays a refusal."""
    assert "recorded as supplied and was not checked at its source" in FLAT
    assert "does not resolve from this container" in FLAT
    assert "no other host, mirror" in FLAT
    assert "or proxy was tried" in FLAT


def test_the_two_that_were_read_are_not_marked_as_supplied():
    """Only one paragraph of the three carries the unchecked mark."""
    supplied = [p for p in SECTION.split("\n\n")
                if "was not checked at its source" in " ".join(p.split())]
    assert len(supplied) == 1
    assert "arXiv 2606.23830" in " ".join(supplied[0].split())


def test_the_section_states_what_none_of_the_three_measured():
    assert ("None of the three measures one descriptor's frame dependence "
            "on antigens paired with themselves." in FLAT)
    for name in ("Ren et al.", "Zhang et al.", "Wu et al."):
        assert name in FLAT


def test_the_section_sends_this_work_s_own_band_table_to_a_committed_run():
    assert "../analysis/db5/irmsd_confound.txt" in FLAT
    assert (ROOT / "analysis" / "db5" / "irmsd_confound.txt").exists()


def test_no_figure_in_the_section_is_stated_without_its_article():
    """The invariant `analysis/claims.py` passes this section on.

    Stated in the audit's own terms and with its own functions, so that
    the two cannot drift apart. The audit splits a document by physical
    line, so a figure is accounted for by the identifier on its own line
    and rewrapping a paragraph can part the two. Almost every figure here
    is another group's and is answered, in the audit, only by that
    identifier: among the hundreds of thousands of numbers the committed
    outputs hold, an unmarked one of these would as likely be answered by
    an unrelated run as reported, which is the worse of the two outcomes.
    So the coupling is pinned rather than trusted.
    """
    want = set(lines_of_section())
    loose = []
    for block in claims.blocks_of_markdown(ROOT / "docs"
                                           / "feature_survey.md"):
        for line, text in block:
            if line not in want:
                continue
            for sentence in claims.sentences(text):
                if any(mark in sentence for mark in claims.BIBLIOGRAPHIC):
                    continue
                if claims.numbers(sentence):
                    loose.append((line, sentence))
    assert not loose, loose
