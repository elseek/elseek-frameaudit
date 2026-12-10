# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Table 1, and the naming of the accessibility scale column.

Both are materials read off documents rather than measurements, so what has
to be guarded is the reading. For the grid that means three things: every
cell is filled and carries a mark the legend defines, every cell's evidence
is a quotation that still occurs in the document it was taken from, and the
committed table is the table the script builds now. For the scale column it
means that the name and the correction travelled together - the document no
longer carries the sentence that was wrong about the feature column, and the
figure the new sentence quotes is in the output that measured it.
"""
import importlib.util
import re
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


one = load("feat_table_one", "analysis/feat/table_one.py")
forms = load("feat_emini_forms", "analysis/feat/emini_forms.py")
score = load("db5_score_for_table", "analysis/db5/score.py")

TABLE = (ROOT / "analysis" / "feat" / "table_one.txt").read_text()
TSV = (ROOT / "analysis" / "feat" / "table_one.tsv").read_text()
EMINI = (ROOT / "analysis" / "feat" / "emini_forms.txt").read_text()
SURVEY = (ROOT / "docs" / "feature_survey.md").read_text()


def flat(text):
    return re.sub(r"\s+", " ", text)


# --- the grid is complete and its marks are the legend's ----------------

def test_the_grid_is_ten_methods_by_eleven_features():
    assert len(one.METHODS) == 10
    assert len(one.FEATURES) == 11
    cells = [(m, f) for m in one.METHODS for f in one.FEATURES]
    assert len(cells) == 110
    for method, feature in cells:
        assert feature in one.GRID[method]


def test_every_column_is_a_tested_feature_and_the_control_is_not_one():
    assert tuple(score.TESTED) == one.FEATURES
    assert "rsa" not in one.FEATURES


def test_every_mark_is_one_the_legend_defines():
    legend = {mark for mark, _ in one.MARKS}
    assert len(legend) == len(one.MARKS)
    for method in one.METHODS:
        for feature in one.FEATURES:
            assert one.GRID[method][feature][0] in legend


def test_the_marks_tally_to_the_cell_count():
    counts = one.tally()
    assert sum(counts.values()) == 110
    assert counts["+"] + counts["?"] + counts["t"] + counts["c"] < counts["-"]


# --- every cell's evidence is still in the document it came from --------

def test_every_quotation_occurs_in_the_document_it_names():
    bodies = {name: flat(path.read_text(encoding="utf-8"))
              for name, path in one.DOCS.items()}
    for key, (document, locator, quote) in one.EVIDENCE.items():
        assert document in bodies, key
        assert flat(quote) in bodies[document], key
        assert locator.strip(), key


def test_every_cell_names_evidence_and_every_entry_is_used():
    used = set()
    for method in one.METHODS:
        for feature in one.FEATURES:
            key = one.GRID[method][feature][1]
            assert key in one.EVIDENCE, (method, feature)
            used.add(key)
    assert used == set(one.EVIDENCE)


def test_the_whole_check_passes():
    one.check()


# --- the two statements the source document makes about the ten ---------

def test_one_method_carries_the_ellipsoid_index_and_none_carries_cx():
    carried = [m for m in one.METHODS
               if one.GRID[m]["ellipsoid_pi"][0] == "+"]
    assert carried == ["ElliPro"]
    assert "+" not in {one.GRID[m]["cx"][0] for m in one.METHODS}


def test_the_b_column_is_carried_by_no_method_as_a_b_factor():
    marks = {m: one.GRID[m]["bfactor_z"][0] for m in one.METHODS}
    assert "+" not in marks.values()
    assert marks["DiscoTope-3.0"] == "c"


def test_an_unreached_source_is_neither_a_presence_nor_an_absence():
    for method in ("BEpro (PEPITO)", "epitope3D"):
        assert one.GRID[method]["cx"][0] == "?"
        assert one.GRID[method]["bfactor_z"][0] == "?"


def test_the_half_sphere_cells_split_the_documents_one_verdict():
    row = one.GRID["DiscoTope-2.0"]
    assert row["hse_up"][0] == "+"
    assert row["hse_down"][0] == "t"
    assert row["hse_discotope2"][0] == "+"
    assert one.EVIDENCE[row["hse_discotope2"][1]][0] == "feature_survey"


# --- the method list is read off the document's own tables --------------

def test_the_other_table_of_the_document_is_not_read_as_methods(tmp_path):
    doc = ("| 방법 | x | 근거 |\n| --- | --- | --- |\n"
           "| Only-2.0 | - | doi:1 |\n\n"
           "| 무엇 | 왜 | 무엇을 하면 확인되나 |\n| --- | --- | --- |\n"
           "| Only-2.0 의 입력 특징 목록 | host refused | open it |\n")
    assert one.tabled_methods(doc) == ("Only-2.0",)


# --- the committed table is the table the script builds now ------------

def test_the_committed_table_is_not_stale():
    mark_of = one.letters()
    assert "\n".join(one.report(mark_of)).rstrip() + "\n" == TABLE
    assert "".join("\t".join(r) + "\n" for r in one.rows(mark_of)) == TSV


def test_the_table_has_three_rules_and_one_line_per_method():
    grid = one.table(one.letters())
    rules = [line for line in grid if set(line) in ({"="}, {"-"})]
    assert len(rules) == 3
    assert len(grid) == 3 + 1 + len(one.METHODS)
    for line in grid:
        assert len(line) == len(grid[0])


def test_the_table_carries_no_colour_and_no_markup():
    assert "\x1b" not in TABLE
    for line in one.table(one.letters()):
        assert "*" not in line and "#" not in line


def test_the_tsv_carries_one_row_per_cell_with_its_locator():
    rows = [line.split("\t") for line in TSV.rstrip("\n").split("\n")]
    assert rows[0] == ["method", "feature", "mark", "note", "document",
                       "locator"]
    assert len(rows) == 1 + 110
    for row in rows[1:]:
        assert len(row) == 6
        assert row[0] in one.METHODS
        assert row[1] in one.FEATURES
        assert row[4].startswith("docs/")
        assert row[5].strip()


# --- the scale column was renamed and the wrong sentence was fixed ------

def test_the_feature_is_named_for_the_combination_it_computes():
    assert forms.LABEL == "Emini accessibility (window mean)"
    assert "Emini accessibility (window mean)" in EMINI
    assert "| Emini accessibility (window mean) |" in SURVEY
    assert "| Emini surface accessibility |" not in SURVEY


def test_the_document_no_longer_says_the_column_is_the_published_form():
    assert ("multiplicative by construction and is standardised on the log"
            not in flat(SURVEY))
    note = flat(SURVEY)
    assert "window's arithmetic mean of Emini's per-residue values" in note


def test_the_renaming_sentence_quotes_the_measurement_that_was_made():
    note = flat(SURVEY)
    assert "analysis/feat/emini_forms.txt" in note
    for figure in ("0.9740", "0.7985", "778"):
        assert figure in note
        assert figure in flat(EMINI)


def test_one_column_in_the_grid_is_the_renamed_feature():
    named = dict((key, full) for key, _, full in one.HEAD)
    assert named["emini"] == "Emini accessibility (window mean)"


def test_the_two_forms_differ_only_in_the_combination():
    import numpy as np
    from episieve import bcell, featurise, scales

    sequence = "MKVLAWGTDEQNRSPYFIHCKLMNDEQWRTYGAVSILPFHKCMEDQNRTWYA"
    ours, theirs = forms.two_forms(sequence)
    assert len(ours) == len(theirs) == len(sequence)
    # At a window of one neither form combines anything, so what is left
    # between them is the published divisor and nothing else.
    raw = [scales.SCALES[forms.FEATURE][residue] for residue in sequence]
    single = np.asarray(featurise.window_mean(raw, 1), dtype=float)
    published = np.asarray(bcell.emini_surface_probability(sequence, 1),
                           dtype=float)
    assert np.allclose(single, published * bcell.EMINI_MEAN_SURFACE_PROB,
                       atol=1e-12)


def test_both_forms_are_taken_over_the_same_window():
    import numpy as np
    from episieve import bcell, featurise

    window = featurise.PROPENSITY_WINDOW[forms.FEATURE]
    sequence = "A" * 21
    changed = sequence[:10] + "W" + sequence[11:]
    moved = []
    for form in (lambda s: np.asarray(
                     featurise.propensity_tracks(s)[forms.FEATURE],
                     dtype=float),
                 lambda s: np.asarray(
                     bcell.emini_surface_probability(s, window),
                     dtype=float)):
        before, after = form(sequence), form(changed)
        moved.append(tuple(np.nonzero(~np.isclose(before, after))[0]))
    assert moved[0] == moved[1]
    # Both take `half = window // 2` on each side, so a published window of
    # six is implemented as a span of seven in both. That is the same span
    # in both forms, which is what this test is about; it is also not the
    # published length, which is recorded and not changed here.
    assert len(moved[0]) == 2 * (window // 2) + 1


def test_the_per_chain_table_holds_one_rank_correlation_per_chain():
    rows = [line.split("\t") for line in
            (ROOT / "analysis" / "feat"
             / "emini_forms.tsv").read_text().rstrip("\n").split("\n")]
    assert rows[0] == ["accession", "side", "pdb", "chain", "residues", "rho"]
    assert len(rows) - 1 == 778
    for row in rows[1:]:
        assert row[1] in ("bound", "free")
        assert -1.0 <= float(row[5]) <= 1.0
