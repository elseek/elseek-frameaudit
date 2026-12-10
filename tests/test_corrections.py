# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The ledger of corrections to committed files.

A correction that quotes a line is only worth reading while the line is
still there to be read. So the thing pinned down here is the quotation:
every entry of the ledger must be found, white space aside, in the file
it is attributed to, and the committed ledger must be the one the
generator writes from the committed tables rather than a stale copy of
an earlier run.

The withdrawal the ledger carries is of a standard, not of a
measurement, and that too is checked: the constant whose column the
tables print is still at the value it was published at, and the internal
scale the ledger prints is the one the committed table carries.
"""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


corr = load("corrections", "analysis/corrections.py")
LEDGER = (ROOT / "analysis" / "corrections.txt").read_text()


def test_every_quotation_is_still_in_the_file_it_is_attributed_to():
    missing = [(path, corr.flat(quote)) for path, quote, _ in corr.entries()
               if not corr.quoted(path, quote)]
    assert missing == []


def test_the_committed_ledger_is_what_the_generator_writes_now():
    fresh = "\n".join(corr.report(corr.gains_of(corr.GAINS))) + "\n"
    assert fresh == LEDGER


def test_the_ledger_quotes_each_line_verbatim():
    for _, quote, _ in corr.entries():
        assert corr.flat(quote) in corr.flat(LEDGER)


def test_the_internal_scale_is_read_from_the_committed_table():
    scale = corr.gains_of(corr.GAINS)
    assert set(scale) == {corr.SUBJECT, *corr.CONTROLS}
    units, gain = scale[corr.SUBJECT]
    assert units == 1054
    assert f"{gain:+.4f}" == "+0.1087"
    for feature in corr.CONTROLS:
        assert scale[feature][0] == 1055
        assert abs(scale[feature][1]) < abs(gain) / 10.0


def test_the_withdrawal_names_a_source_and_not_a_measurement():
    assert "withdrawn as a standard of the field" in LEDGER
    assert "source unverified" in LEDGER
    flat = corr.flat(LEDGER)
    for word in ("the means, the intervals and the sign tests stand",
                 "No main estimate is recomputed"):
        assert word in flat


def test_the_value_the_tables_divided_by_is_unchanged():
    score = load("db5_score_for_corrections", "analysis/db5/score.py")
    signtest = load("signtest_for_corrections", "analysis/feat/signtest.py")
    radius = load("hse_radius_for_corrections", "analysis/feat/hse_radius.py")
    assert score.YARDSTICK == 0.05
    assert signtest.YARDSTICK == 0.05
    assert radius.YARDSTICK == 0.05


def test_a_quotation_that_has_been_edited_away_fails_the_run():
    kept = corr.WITHDRAWN
    try:
        corr.WITHDRAWN = (("docs/CHANGELOG.md",
                           "a sentence no document of this work carries",
                           corr.POINTER),)
        try:
            corr.main()
        except SystemExit as stop:
            assert "no longer carries" in str(stop)
        else:
            raise AssertionError("a missing quotation did not stop the run")
    finally:
        corr.WITHDRAWN = kept
    assert (ROOT / "analysis" / "corrections.txt").read_text() == LEDGER
