# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The drawing label of each feature, checked against its source row.

A second name for a thing is a liability: it can drift from the first,
and a caption carrying the drifted one is wrong in a way no figure
shows. So the label table is pinned from both ends. Every identifier
the survey's provenance table carries has to have a label, every label
has to have a row in that table, and the row each source was read from
has to still carry what was read from it.

The labels themselves are checked for the two things that would make
them useless on a drawing: a code-style spelling, which no caption of
the papers these quantities come from uses, and a name that does not
tell two features apart.
"""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

OUT = ROOT / "analysis" / "display"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


named = load("display_feature_labels",
             "analysis/display/feature_labels.py")

COLUMNS = ("identifier", "label", "source", "doi", "note", "recorded_at")
ELEVEN = 11


def table():
    lines = (OUT / "feature_labels.tsv").read_text(
        encoding="utf-8").splitlines()
    header = tuple(lines[0].split("\t"))
    return header, [dict(zip(header, line.split("\t")))
                    for line in lines[1:] if line]


def test_the_table_carries_the_columns_asked_for_in_order():
    header, _ = table()
    assert header == COLUMNS


def test_every_feature_has_one_row_and_the_base_opens_the_table():
    _, rows = table()
    assert len(rows) == ELEVEN + 1
    assert rows[0]["identifier"] == named.BASE
    assert len({row["identifier"] for row in rows}) == len(rows)
    assert {row["identifier"] for row in rows} == set(named.LABEL)


def test_the_eleven_are_the_eleven_the_drawing_tables_carry():
    _, rows = table()
    drawn = set()
    for line in (OUT / "fig2a.tsv").read_text(
            encoding="utf-8").splitlines()[1:]:
        if not line.startswith("#"):
            drawn.add(line.split("\t")[0])
    drawn.discard("feature")
    assert len(drawn) == ELEVEN
    assert drawn == {row["identifier"] for row in rows
                     if row["identifier"] != named.BASE}


def test_every_row_was_read_from_the_line_it_names():
    _, rows = table()
    for row in rows:
        path, number = row["recorded_at"].rsplit(":", 1)
        line = (ROOT / path).read_text(
            encoding="utf-8").splitlines()[int(number) - 1]
        if row["identifier"] == named.BASE:
            assert named.BASE_ROW in line
        else:
            assert f"`{row['identifier']}`" in line
        assert row["source"] in line
        for doi in row["doi"].split("; "):
            assert doi in line, (row["identifier"], doi)


def test_every_row_carries_a_source_and_a_published_identifier():
    _, rows = table()
    for row in rows:
        assert row["source"].strip()
        assert row["doi"].strip()
        assert row["doi"].startswith("10.")


def test_no_label_is_a_code_style_identifier():
    _, rows = table()
    for row in rows:
        assert "_" not in row["label"], row["identifier"]
        assert row["label"] != row["identifier"], row["identifier"]


def test_the_labels_tell_the_features_apart():
    _, rows = table()
    label = {row["identifier"]: row["label"] for row in rows}
    assert len(set(label.values())) == len(label)
    assert label["cx"] != label["ellipsoid_pi"]
    for name in ("hse_up", "hse_down", "hse_discotope2"):
        assert label[name].startswith("HSE")
    assert len({label[n] for n in ("hse_up", "hse_down",
                                   "hse_discotope2")}) == 3


def test_the_subject_row_says_the_quantity_changes_by_frame():
    _, rows = table()
    note = {row["identifier"]: row["note"] for row in rows}
    assert "pLDDT" in note["bfactor_z"]
    assert "displacement parameter" in note["bfactor_z"]
    assert note["rsa"]
    assert not any(note[n] for n in note
                   if n not in ("bfactor_z", "rsa"))


def test_a_provenance_table_that_moved_stops_the_run(tmp_path):
    other = tmp_path / "moved.md"
    other.write_text("a document with no table\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        named.provenance(other)
    with pytest.raises(SystemExit):
        named.base(other)


def test_a_feature_with_no_source_row_stops_the_run(monkeypatch):
    widened = dict(named.LABEL)
    widened["a_feature_no_document_records"] = ("Nobody", "")
    monkeypatch.setattr(named, "LABEL", widened)
    with pytest.raises(SystemExit):
        named.rows()


def test_the_record_names_every_feature_and_its_label():
    record = (OUT / "feature_labels.txt").read_text(encoding="utf-8")
    _, rows = table()
    for row in rows:
        assert row["identifier"] in record
        assert row["label"] in record
    assert "Nothing is renamed" in record
