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


SURVEY = (ROOT / "docs" / "feature_survey.md").read_text()
BENCHMARK = (ROOT / "docs" / "BENCHMARK.md").read_text()


def test_every_mechanism_quotation_is_listed_and_marked():
    """The quotations used for the mechanism, each one and all of them.

    They come from the source whose sentence could not be checked, and
    they are the one use of that source that is not a figure. The ledger
    has to carry each of them, and each has to carry the mark that keeps
    it out of what is written from these documents; a bare pointer to the
    ledger is what they carried before and is no longer enough.
    """
    assert len(corr.MECHANISM) == 5
    for path, quote, what in corr.MECHANISM:
        assert path == "docs/feature_survey.md"
        assert corr.quoted(path, quote), quote
        assert what == corr.NOT_OUT
        assert corr.flat(quote) in corr.flat(LEDGER)
    assert "not carried into the manuscript" in corr.NOT_OUT


def test_the_document_carries_the_mark_beside_the_quotations():
    flat = corr.flat(SURVEY)
    assert "Source unverified: not carried into the manuscript." in flat
    assert corr.flat(corr.SUPPORTS) in corr.flat(LEDGER)
    for phrase in ("they stay in", "go no further"):
        assert phrase in flat.lower()


def test_the_checked_sources_offered_in_place_are_in_the_documents():
    """Both substitutes are cited in these documents and were read.

    Westhof et al. is the source the descriptor itself rests on and was
    already cited here; Ren et al. was read at its record for the section
    that follows. Each is held to the part of the statement it carries, so
    that neither is made to cover the part that nothing checked covers.
    """
    flat = corr.flat(SURVEY)
    assert len(corr.INSTEAD) == 2
    westhof, ren = corr.INSTEAD
    assert "doi:10.1038/311123a0" in westhof[0] and "6206398" in westhof[0]
    assert "doi:10.1186/1471-2105-16-S18-S12" in ren[0]
    assert "PMC4682424" in ren[0]
    for quote in ("possess a run of high-temperature factors along the "
                  "polypeptide backbone, that is, a high segmental mobility",
                  "may make it easier to adjust to a pre-existing antibody "
                  "site not fashioned to fit the exact geometry of a protein",
                  "may contain unfair binding information such as bound-state "
                  "B-factors and protrusion index which could exaggerate the "
                  "epitope prediction performance"):
        assert quote in flat, quote
        assert quote in corr.flat(LEDGER), quote
    # The provenance table writes the bare identifier, the prose the
    # prefixed form; what matters is that the source was cited here
    # before it was offered in place of the unchecked one.
    assert "10.1038/311123a0" in (ROOT / "docs"
                                  / "feature_provenance.md").read_text()


def test_the_part_nothing_checked_carries_is_named_as_such():
    for text in (corr.flat(LEDGER), corr.flat(SURVEY)):
        assert "under-represents epitopes with a high disorder tendency" in text
    assert "not asserted from this work" in corr.flat(SURVEY)
    assert "no measurement here rests on it" in corr.flat(corr.UNCARRIED)


def test_the_divided_column_is_marked_wherever_it_is_defined():
    assert corr.GAP_MARK == "not for a table outside this repository"
    assert len(corr.GAP) == 5
    for path, _ in corr.GAP:
        text = corr.flat((ROOT / path).read_text()).lower()
        assert corr.GAP_MARK in text, path
    assert corr.GAP_MARK in corr.flat(LEDGER).lower()


def test_the_divided_column_is_marked_and_not_removed():
    """The mark does not delete the column. Both halves are pinned.

    The column is a committed figure divided by a published number, and
    the division is what was published, so removing it would be a second
    change on top of the withdrawal. What the mark changes is where the
    column may go, not whether it is here.
    """
    for path in ("analysis/feat/signtest.txt", "analysis/db5/db5_tables.txt",
                 "analysis/db5/hse_radius.txt",
                 "analysis/feat/hse_radius.txt"):
        assert "of gap" in (ROOT / path).read_text(), path
    assert "| of gap |" in BENCHMARK
    assert "Not for a table outside this repository." in BENCHMARK


def test_the_run_stops_when_a_file_loses_the_mark():
    kept = corr.GAP
    try:
        corr.GAP = (("docs/CHANGELOG.md", "a file that never defined it"),)
        try:
            corr.main()
        except SystemExit as stop:
            assert "does not carry the mark" in str(stop)
        else:
            raise AssertionError("a missing mark did not stop the run")
    finally:
        corr.GAP = kept
    assert (ROOT / "analysis" / "corrections.txt").read_text() == LEDGER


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


def test_the_keep_set_correction_is_read_from_the_committed_tables():
    """Its figures are the tables' figures, not text written in the ledger."""
    got = corr.keep_counts()
    rows = corr.table(corr.KEEP_TABLE)
    assert got["read"] == len(rows)
    assert got["differ"] == sum(1 for r in rows if r["same_rule"] == "no")
    assert got["moved"] == sum(1 for r in rows if int(r["rsa_moved"]))
    assert got["residues"] == sum(int(r["rsa_moved"]) for r in rows)
    assert got["lower"] == got["residues"]
    assert f"holds, {got['read']} of them, the two answers differ for " \
        f"{got['differ']}" in corr.flat(LEDGER)
    assert f"{got['residues']} residues of the accessibility column move" \
        in corr.flat(LEDGER)


def test_the_keep_set_correction_names_the_antigens_and_the_largest_move():
    got = corr.keep_counts()
    rows = corr.table(corr.KEEP_TABLE)
    assert got["named"] == sorted(r["accession"] for r in rows
                                  if int(r["rsa_moved"]))
    for accession in got["named"]:
        assert accession in LEDGER
    big = got["largest"]
    assert f"{big['accession']} at UniProt {big['position']}" in LEDGER
    assert float(big["rsa_driver"]) > float(big["rsa_entity"])
    assert f"{big['rsa_driver']} with the driver's keep set against " \
        f"{big['rsa_entity']}" in corr.flat(LEDGER)


def test_the_keep_set_correction_states_the_rule_it_is_measured_against():
    path, quote, _ = corr.KEEP_RULE
    assert path == "episieve/featurise.py"
    assert corr.quoted(path, quote)
    assert corr.flat(quote) in corr.flat(
        (ROOT / "episieve" / "featurise.py").read_text())
    assert "does\n   not meet the rule the featuriser's own docstring " \
        "states" in LEDGER


def test_the_keep_set_correction_leaves_the_feature_under_test_alone():
    cells = corr.table("analysis/feat/keep_rule_features.tsv")
    subject = [r for r in cells if r["feature"] == "bfactor_z"]
    assert subject
    assert sum(int(r["moved"]) for r in subject) == 0
    assert "the feature under test is not affected" in corr.flat(LEDGER)
    assert "it moves for no residue in the count" in corr.flat(LEDGER)


def test_the_keep_set_correction_marks_each_place_and_says_what_was_done():
    done = {path: what for path, _, what in corr.KEEP_PLACES}
    assert done["analysis/feat/predicted_frame.txt"] == corr.IN_FILE
    assert done["docs/feature_survey.md"] == corr.POINTER
    assert done["analysis/feat/freetable.txt"].startswith(corr.NO_MAIN)
    assert corr.KEEP_SIZE in done["analysis/feat/freetable.txt"]
    report = (ROOT / "analysis" / "feat" / "predicted_frame.txt").read_text()
    assert "Correction." in report
    assert "keep_rule.txt" in report and "../corrections.txt" in report
    survey = (ROOT / "docs" / "feature_survey.md").read_text()
    assert "**Correction.**" in survey
    assert "../analysis/feat/keep_rule.txt" in survey
    assert "../analysis/corrections.txt" in survey


def test_the_keep_set_correction_points_at_where_its_size_is_measured():
    """The sentence of sizes is the sensitivity table's own figures."""
    got = corr.keep_size()
    said = corr.flat(LEDGER)
    assert corr.KEEP_SIZE in said
    rows = corr.table(corr.KEEP_SIZE_TABLE)
    held = {(r["table"], r["reading"], r["subset"]): r["drop"] for r in rows
            if r["feature"] == corr.SUBJECT}
    assert got["paired_published"] == held[
        ("bound against free", "preregistered", "every comparable antigen")]
    assert got["paired_corrected"] == held[
        ("bound against free", "corrected", "every comparable antigen")]
    assert got["frames_committed"] == held[
        ("predicted against bound", "as committed",
         "scorable in all three frames")]
    assert got["frames_driver"] == held[
        ("predicted against bound", "driver keep set",
         "scorable in all three frames")]
    for figure in got.values():
        assert figure in said
        assert len(figure.split(".")[1]) == 6
    assert "The pre-registered figure stays the estimate in both" in said


def test_the_keep_set_correction_says_what_it_could_not_establish():
    said = corr.flat(LEDGER)
    assert "why a copy that is present was not among the entry's passing " \
        "antigen chains cannot be read from here" in said
    assert "No figure is extrapolated to that set" in said
    assert "no main estimate is recomputed here" in said
