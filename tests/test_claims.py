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
    """At least three decimal places, or a value of a hundred."""
    assert claims.numbers("it rose 0.123 over the set") == {"0.123"}
    assert claims.numbers("a weight of 0.30 in the composite") == set()
    assert claims.numbers("over 440 antigens") == {"440"}
    assert claims.numbers("in 47 of the chains") == set()
    assert claims.numbers("published in 2015") == set()


def test_an_output_number_is_collected_without_the_claim_rule():
    """The thresholds say which claims to check, not which may answer one.

    A claim of 0.430 is answered by an output's 0.43, which the claim rule
    would itself have discarded.
    """
    assert "0.43" in claims.every_number("auc\t0.43\n")
    assert "0.43" not in claims.numbers("the AUC is 0.43")
    assert claims.numbers("the AUC is 0.430") == {"0.43"}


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
