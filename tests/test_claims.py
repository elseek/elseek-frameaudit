# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The audit that keeps a number in prose tied to the run that measured it.

A docstring in this package once went on asserting a figure that had been
retracted and corrected everywhere else, because nothing connected the
prose to the run. `analysis/claims.py` makes that connection, and these
tests make it a condition of the build rather than something to remember
to do before submitting.

The condition is narrow on purpose. It is not that every number be
traceable: a citation's page range, a design constant and a figure rounded
for a column are all untraceable and all correct. It is that every number
no committed output carries be *written down* in
`analysis/claims_accounted.tsv`, with what it is. A new one appearing is
then a failure, and the only way to clear it is to read the sentence.
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "analysis" / "claims.py"


def load():
    """`analysis/claims.py` as a module; it is a script, not a package."""
    spec = importlib.util.spec_from_file_location("episieve_claims", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


claims = load()


def outputs():
    return [p for p in claims.tracked("analysis/**/*", "data/**/*")
            if p not in claims.OWN
            and (p.suffix in claims.OUTPUT_SUFFIXES
                 or (p.suffix == ".gz"
                     and p.suffixes[-2] in claims.OUTPUT_SUFFIXES))]


def prose():
    return (sorted(ROOT.glob("episieve/**/*.py"))
            + sorted(ROOT.glob("analysis/**/*.py"))
            + sorted(ROOT.glob("docs/*.md"))
            + sorted(ROOT.glob("data/footprints/*.md"))
            + [ROOT / "README.md"])


# --- the matcher ----------------------------------------------------------
#
# Two spellings of one value have to agree. The first version of this
# compared the strings, so a document writing 0.680 to keep a column even
# never met the 0.68 its run wrote, and thirty-one correct figures were
# reported as unaccounted for. The lesson is cheap to keep.

@pytest.mark.parametrize("written,value", [
    ("0.680", "0.68"),
    ("0.500", "0.5"),
    ("1.000", "1"),
    ("0.4995", "0.4995"),
    ("12,537", "12537"),
])
def test_a_number_is_compared_by_value(written, value):
    assert claims.numbers(f"the figure is {written}.") >= {value}


def test_the_claim_rule_is_the_documented_one():
    """Any decimal, or an integer of at least a hundred."""
    assert claims.numbers("it rose 0.123 over the set") == {"0.123"}
    assert claims.numbers("over 440 antigens") == {"440"}
    assert claims.numbers("in 47 of the chains") == set()
    assert claims.numbers("published in 2015") == set()


def test_a_one_place_decimal_below_the_floor_is_checked():
    """The first blind spot, and the one that cost the most.

    The rule used to ask a decimal below the floor for three decimal
    places, which was meant to keep design constants out of the report and
    kept measurements out instead. The surface gate's headline -- one
    touched residue in twelve never labelled, written as a one-place
    percentage -- was never checked once, although the integers in the same
    sentence were. A rule that cannot see a percentage is no use to a
    manuscript written in percentages; design constants are named in the
    ledger instead.
    """
    assert claims.numbers("8.0% are already below the gate") == {"8"}
    assert claims.numbers("a weight of 0.30 in the composite") == {"0.3"}
    # and the floor still excludes a bare small integer
    assert claims.numbers("8 of the chains") == set()


def test_an_output_number_is_collected_without_the_claim_rule():
    """The floor says which integer claims to check, not which measured
    numbers may answer one."""
    assert "47" in claims.every_number("chains\t47\n")
    assert "47" not in claims.numbers("in 47 of the chains")


@pytest.mark.parametrize("own", [claims.REPORT, claims.ACCOUNTS])
def test_the_audit_reads_neither_of_its_own_files(own):
    """Each quotes the numbers it is about, so either would answer every
    claim it names and the check would pass by reading itself.

    Both are `.txt` or `.tsv` under `analysis/`, so both fall inside the
    glob that finds the outputs. The ledger passed for one commit because
    an untracked file is not an output either, and committing it was what
    made the check start agreeing with itself.
    """
    assert own.exists(), f"{own.name} is missing"
    assert own in claims.tracked("analysis/**/*")
    assert own not in outputs()


def test_only_committed_files_count_as_outputs():
    """A reviewer gets what the repository holds.

    Running the minimal example writes a feature table of seven thousand
    residues beside itself; while that counted, tens of thousands of
    uncommitted values could stand in as evidence.
    """
    listed = subprocess.run(
        ["git", "-C", str(ROOT), "ls-files", "-z"],
        capture_output=True, text=True, check=True).stdout
    have = {(ROOT / name).resolve() for name in listed.split("\0") if name}
    assert outputs(), "no committed outputs found"
    assert all(p in have for p in outputs())


# --- what the check reads -------------------------------------------------

def test_table_cells_are_read():
    """The second blind spot. A manuscript's numbers live in tables.

    Cells were skipped on the grounds that a cell is usually a figure
    copied from an output rather than a sentence asserting one. True, and
    beside the point: a figure copied from an output matches it and is
    never reported, so what the skipping hid was the cells that match
    nothing. One table held the surface gate's whole quantitative record
    and the check looked at no part of it.
    """
    doc = ROOT / "docs" / "CONVENTIONS.md"
    chunks = claims.prose_of_markdown(doc)
    assert any("|" not in text and text.strip() == text
               for _, text in chunks)
    got = claims.prose_of_markdown.__doc__
    assert "Table cells are read" in got


def test_a_table_cell_becomes_its_own_chunk(tmp_path):
    """So that the report points at a cell, not at a row of them."""
    doc = tmp_path / "t.md"
    doc.write_text("| a | b |\n| --- | --- |\n| 0.123 | 4567 |\n",
                   encoding="utf-8")
    chunks = claims.prose_of_markdown(doc)
    assert ("0.123" in [c for _, c in chunks]
            and "4567" in [c for _, c in chunks]), chunks
    assert not any("---" in c for _, c in chunks)


def test_an_identifier_is_not_a_quantity():
    """Reading cells brought in digit runs that are names.

    Accounting for each one by hand would have filled the ledger with
    noise, so the matcher knows the two shapes: a letter and a hyphen
    before the digits, and a slash before them.
    """
    assert claims.numbers("AF-0000000365760093 models the chain") == set()
    assert claims.numbers("RFC-5988 defines the Link header") == set()
    assert claims.numbers("HPIV-3 strain Wash/47885/57 F") == set()
    assert claims.numbers("over 47885 residues") == {"47885"}


def test_a_bare_doi_is_bibliographic():
    """A cell carries a DOI without the "doi:" the prose uses."""
    assert claims.DOI.search("10.1021/bi00367a013")
    assert not claims.DOI.search("10.5% of the chains")


# --- the condition --------------------------------------------------------

def test_every_unmatched_number_is_accounted_for():
    """The one that matters. A claim no committed output carries has to be
    written down in `claims_accounted.tsv`, with what it is."""
    _, _, unmatched, _, _ = claims.audit(outputs(), prose())
    listing = [f"  {path.relative_to(ROOT)}:{line}  {' '.join(missing)}\n"
               f"    {sentence[:120]}"
               for path, rows in sorted(unmatched.items(), key=lambda kv:
                                        str(kv[0]))
               for line, missing, sentence in sorted(rows)]
    assert not listing, (
        "numbers no committed output carries and nothing accounts for; "
        "read each sentence, then add a line to "
        "analysis/claims_accounted.tsv:\n" + "\n".join(listing))


def test_the_accounts_all_still_match_a_claim():
    """A stale account is an account nobody can check."""
    _, _, _, _, stale = claims.audit(outputs(), prose())
    assert not stale, (
        "accounts in analysis/claims_accounted.tsv that no claim now "
        "asserts; delete them:\n"
        + "\n".join(f"  {where}  {number}" for where, number in stale))


def test_the_script_fails_when_something_is_unaccounted_for():
    """The exit status is what a pre-submission check reads."""
    done = subprocess.run([sys.executable, str(SCRIPT), "--quiet"],
                          capture_output=True, text=True, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr
