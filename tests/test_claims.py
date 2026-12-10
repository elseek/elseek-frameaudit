# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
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
import re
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


@pytest.mark.parametrize("own", [claims.REPORT, claims.ACCOUNTS,
                                 claims.CITED, claims.CORRECTIONS])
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


@pytest.mark.skipif(
    subprocess.run(["git", "-C", str(ROOT), "rev-parse",
                    "--is-inside-work-tree"],
                   capture_output=True).returncode != 0,
    reason="no history here: these files are an archive of the tracked "
           "set, and the check ran in the repository it came from")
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

# --- a rate is checked by its denominator ---------------------------------

def test_a_rate_needs_a_decimal_place_to_count():
    """A round percentage in this repository is a parameter, not a result.

    The limit is deliberate: asking every round percentage for a denominator
    reported twenty-five thresholds against fourteen measurements.
    """
    assert claims.RATE.search("66.7% were bound to a protein partner")
    assert claims.RATE.search("1.35배 높다")
    assert not claims.RATE.search("a template below 60 % identity")
    assert not claims.RATE.search("the 90% ellipsoid")


def test_a_denominator_is_read_in_either_language():
    """The Korean overview states its denominators as "N개 중"."""
    def found(text):
        return {m.group(1) or m.group(3)
                for m in claims.DENOMINATOR.finditer(text)}

    assert found("1,632 of the 1,682 reconstructions") == {"1,682"}
    assert found("292 out of 1455 refused") == {"1455"}
    assert found("스파이크 잔기 481개 중") == {"481"}


def test_a_number_a_korean_particle_follows_is_still_a_number():
    r"""``\w`` is Unicode-aware, so the guard against identifiers rejected
    every number a particle follows, and backtracked off a decimal to a
    position it allowed: ``0.25는`` was read as the integer 0."""
    assert claims.numbers("잔기 481개 중") == {"481"}
    # 42 is an integer below the floor, so only the decimal is a claim --
    # and before the fix the decimal was read as 0 and dropped as well.
    assert claims.numbers("RSA 0.25는 42%만 남긴다") == {"0.25"}
    assert claims.numbers("항원 1,122개를") == {"1122"}
    assert claims.numbers("AF-0000000365760093") == set()
    assert claims.numbers("strain Wash/47885/57") == set()


def test_a_p_value_in_scientific_notation_is_a_number():
    """The fourth blind spot, and the worst: the `e` of an exponent tripped
    the trailing guard, so every sign-test p-value in the headline tables
    was invisible. Those are the figures a referee reads first."""
    assert claims.numbers("Holm-adjusted p 4.82e-14, on") == {"4.82e-14"}
    # 143 is a count beside it and is a claim in its own right
    assert claims.numbers("| 143/34 | 4.61e-16 |") == {"143", "4.61e-16"}
    # the exponent's spelling is normalised, its mantissa is not
    assert claims.numbers("p 7.51e-03") == claims.every_number("7.51e-3")
    assert claims.numbers("p 1e+6") == set()      # integer mantissa
    assert claims.every_number("1e+6") == {"1e6"}


def test_the_exponent_does_not_make_an_identifier_a_number():
    """A hex colour and an accession survive on the guards they had."""
    assert claims.numbers("color=\"#1f4e79\"") == set()
    assert claims.every_number("#1f4e79") == set()
    assert claims.numbers("originally catalogued, A0A0E3Y") == set()
    assert claims.numbers("1E6J_HL:P ligand") == set()
    assert claims.numbers("E <= 1e-5 with a bit score") == set()


def test_no_measured_figure_abuts_a_character_the_matcher_stops_at():
    """The sweep behind the fourth blind spot, kept as a test.

    Every digit run in the prose that the matcher does not match should be
    part of a longer token -- an accession, a PDB entry, a protein name, a
    citation year letter, an ordinal, a hex colour -- and not a quantity.
    What is checked is the shape the exponent had, and the only one that is
    hard to tell apart by eye: a decimal that begins cleanly, with
    whitespace or punctuation before it, and runs into an ASCII letter. A
    decimal with a letter or digit already in front of it belongs to a DOI,
    an accession, a version or a filename, and those are many and
    obviously not quantities.
    """
    suspicious = []
    for path in prose():
        chunks = (claims.prose_of_python(path) if path.suffix == ".py"
                  else claims.prose_of_markdown(path))
        for line, text in chunks:
            seen = [(m.start(), m.end())
                    for m in claims.NUMBER.finditer(text)]
            for m in re.finditer(r"(?<![0-9A-Za-z_.])[0-9]+\.[0-9]+[A-Za-z]",
                                 text):
                if any(s <= m.start() and m.end() - 1 <= e for s, e in seen):
                    continue
                suspicious.append(
                    f"  {path.relative_to(ROOT)}:{line}  {m.group(0)}\n"
                    f"    {text[max(0, m.start() - 40):m.end() + 20]}")
    assert not suspicious, (
        "decimals that start cleanly and run into a letter, which the "
        "matcher cannot see; an exponent looked exactly like this:\n"
        + "\n".join(suspicious))


def test_consecutive_comment_lines_are_one_block():
    """A comment that runs to several lines is a paragraph, so a rate on one
    line may have its denominator two lines above it."""
    source = ROOT / "episieve" / "complexes.py"
    runs = [b for b in claims.blocks(source) if len(b) > 1]
    assert runs, "no multi-line comment run found in episieve/complexes.py"
    assert max(len(b) for b in runs) > 3


def one_block(tmp_path, text):
    """One throwaway document, read with nothing traceable in it."""
    doc = tmp_path / "d.md"
    doc.write_text(text, encoding="utf-8")
    found, _ = claims.rates(set(), {}, [doc], outputs())
    return [why for _, why, _ in found.get(doc, [])]


def test_a_rate_whose_denominator_is_stated_and_traceable_passes(tmp_path):
    doc = tmp_path / "d.md"
    doc.write_text("Of the 15043 contacts, 1455 (9.67%) cross a boundary.")
    found, _ = claims.rates({"15043"}, {}, [doc], outputs())
    assert not found


def test_a_rate_whose_stated_denominator_is_untraceable_is_reported(tmp_path):
    assert one_block(
        tmp_path,
        "Of the 15043 contacts, 1455 (9.67%) cross a boundary.") == [
            "denominator 15043"]


def test_a_rate_with_no_other_number_beside_it_is_reported(tmp_path):
    assert one_block(tmp_path, "Only 10.0% of candidates were usable.") == [
        "no denominator stated"]


def test_the_rate_itself_never_answers_for_the_denominator(tmp_path):
    """The defect this exists for. The rate matches a committed output and
    the count it is a rate of appears in none, which is the developability
    enrichment exactly."""
    doc = tmp_path / "d.md"
    doc.write_text("Enrichment over the catalogue of 4949 sequences: 1.35배.")
    found, _ = claims.rates({"1.35"}, {}, [doc], outputs())
    assert [why for _, why, _ in found[doc]] == ["denominator 4949"]


def test_a_block_that_cites_its_output_is_not_asked_to_restate_it(tmp_path):
    """Naming the committed output is the strongest traceability there is,
    and it is the convention these documents already follow. The script
    beside an output counts: the documents cite `trendtest.py` for figures
    that are in `trendtest.txt`."""
    assert one_block(tmp_path, "The rate is 9.67%.") == ["no denominator "
                                                        "stated"]
    assert one_block(
        tmp_path,
        "The rate is 9.67%. From `analysis/full/trendtest.py`.") == []
    assert one_block(
        tmp_path,
        "The rate is 9.67%. See `assembly_boundary.txt`.") == []


def test_a_figure_quoted_in_order_to_withdraw_it_is_not_a_rate_claim(
        tmp_path):
    """A retraction cannot be asked for a denominator: the figure it
    corrects never had one, which is usually why it was wrong."""
    assert one_block(tmp_path, "The share is 10.0%.") == [
        "no denominator stated"]
    assert one_block(
        tmp_path,
        "An earlier draft gave the share as 10.0%; it was wrong.") == []


# --- the condition --------------------------------------------------------

def test_every_unmatched_number_is_accounted_for():
    """The one that matters. A claim no committed output carries has to be
    written down in `claims_accounted.tsv`, with what it is."""
    unmatched = claims.findings(outputs(), prose()).unmatched
    listing = [f"  {path.relative_to(ROOT)}:{line}  {' '.join(missing)}\n"
               f"    {sentence[:120]}"
               for path, rows in sorted(unmatched.items(), key=lambda kv:
                                        str(kv[0]))
               for line, missing, sentence in sorted(rows)]
    assert not listing, (
        "numbers no committed output carries and nothing accounts for; "
        "read each sentence, then add a line to "
        "analysis/claims_accounted.tsv:\n" + "\n".join(listing))


def test_no_rate_is_left_without_a_traceable_denominator():
    """The second condition. A rate's value is derived, so matching it
    proves nothing; the count it is a rate of is what has to be traceable."""
    loose = claims.findings(outputs(), prose()).loose
    listing = [f"  {path.relative_to(ROOT)}:{line}  {why}\n    {text[:120]}"
               for path, rows in sorted(loose.items(), key=lambda kv:
                                        str(kv[0]))
               for line, why, text in sorted(rows)]
    assert not listing, (
        "rates whose denominator no committed output carries; state the "
        "counts beside the rate, cite the output, or delete the claim:\n"
        + "\n".join(listing))


def test_the_accounts_all_still_match_a_claim():
    """A stale account is an account nobody can check."""
    stale = claims.findings(outputs(), prose()).stale
    assert not stale, (
        "accounts in analysis/claims_accounted.tsv that no claim now "
        "asserts; delete them:\n"
        + "\n".join(f"  {where}  {number}" for where, number in stale))


def test_the_script_fails_when_something_is_unaccounted_for():
    """The exit status is what a pre-submission check reads."""
    done = subprocess.run([sys.executable, str(SCRIPT), "--quiet"],
                          capture_output=True, text=True, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr
