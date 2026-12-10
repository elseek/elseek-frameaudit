# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The keep-set sensitivity, against the committed reports it stands beside.

The sensitivity's job is to leave every committed figure where it is and
put a second reading next to it, so the checks here are of that discipline
rather than of any number. That the reading labelled as committed
reproduces the committed report it is drawn from, figure for figure, in
both estimates. That the substitution which makes the other reading is the
one the committed residue table carries, and that it reaches the bound
accessibility column and nothing else. That the two readings of the
three-frame file differ in the bound frame alone. That the statistics are
the benchmark arm's own functions, imported rather than restated. And that
the moves the report states are the moves its own table carries.

No figure is written down here. Each is read from a committed file and
checked against another committed file or against the code.
"""
import copy
import importlib.util
import json
import os
import re
import sys
from decimal import Decimal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

FEAT = ROOT / "analysis" / "feat"
REPORT = (FEAT / "keep_sensitivity.txt").read_text()
FLAT = " ".join(REPORT.split())
SOURCE = (FEAT / "keep_sensitivity.py").read_text()
WORK = Path(os.environ.get("EPISIEVE_WORK") or ROOT / "work")


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


sens = load("keep_sensitivity", "analysis/feat/keep_sensitivity.py")


def rows_of(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


TABLE = rows_of(FEAT / "keep_sensitivity.tsv")
RESIDUES = rows_of(FEAT / "keep_rule_residues.tsv")
NUMBER = re.compile(r"[-+]?\d+\.\d+|\b\d+\b")


def cell(table, feature, reading, subset=None):
    """One row of the committed sensitivity table."""
    for row in TABLE:
        if (row["table"] == table and row["feature"] == feature
                and row["reading"] == reading
                and (subset is None or row["subset"] == subset)):
            return row
    raise AssertionError(f"{table} {feature} {reading}")


def numbers(text):
    return [float(v) for v in NUMBER.findall(text)]


def same(stored, printed, places):
    """Whether a figure printed at so many places is the figure stored.

    The table keeps every figure at six places and a report prints it at
    four, so the test of one against the other is that the printed figure
    is the stored one rounded. A stored figure that sits exactly on the
    boundary of two printed ones can be read either way, which is why the
    comparison is of the distance and not of a chosen rounding. It is
    taken in decimal, because the boundary itself is a decimal quantity
    and a binary subtraction misses it by its own last bit.
    """
    gap = abs(Decimal(str(stored)) - Decimal(str(printed)))
    return gap <= Decimal(5) / 10 ** (places + 1)


def table_of(path, header):
    """The rows of a report table, keyed by the label that opens each."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    start = [i for i, row in enumerate(lines) if row.strip() == header]
    assert len(start) == 1, header
    out = {}
    for row in lines[start[0] + 1:]:
        if not row.strip():
            break
        out[row.split()[0]] = numbers(row)
    return out


def report_blocks(header):
    """Each table the report opens with this header, in the order printed.

    A block is keyed by the label that opens a row and the reading named
    in it, so a row is found by the two words a reader would look for.
    """
    lines = REPORT.splitlines()
    out = []
    for i, row in enumerate(lines):
        if row.strip() != header:
            continue
        block = {}
        for text in lines[i + 1:]:
            if text.strip() and not text.startswith(" " * 4):
                break
            if not text.strip():
                continue
            name = text.split()[0]
            for tag in sens.READINGS + ("preregistered", "corrected"):
                if tag in text:
                    block[(name, tag)] = numbers(text.split(tag)[1])
                    break
        out.append(block)
    assert out, header
    return out


def test_the_committed_reading_reproduces_the_three_frame_report():
    """Every figure of the committed frames, as that report printed it."""
    other = FEAT / "predicted_frame.txt"
    pairs = (("predicted against bound",
              "feature             antigens   AUROC pred  AUROC bound"
              "    gain pred    gain bound       drop"
              "      95% CI of the drop    signs          p      Holm",
              ("antigens", "auc_predicted", "auc_bound", "gain_predicted",
               "gain_bound", "drop", "lo", "hi")),
             ("predicted against free",
              "feature             antigens   AUROC pred   AUROC free"
              "    gain pred     gain free       drop"
              "      95% CI of the drop    signs          p      Holm",
              ("antigens", "auc_predicted", "auc_free", "gain_predicted",
               "gain_free", "drop", "lo", "hi")),
             ("all three frames side by side",
              "feature             antigens  AUROC bound   AUROC free"
              "       AUROC pred   gain bound    gain free        gain pred",
              ("antigens", "auc_bound", "auc_free", "auc_predicted",
               "gain_bound", "gain_free", "gain_predicted")))
    for name, header, columns in pairs:
        committed = table_of(other, header)
        assert committed
        for feature, values in committed.items():
            row = cell(name, feature, "as committed")
            for i, column in enumerate(columns):
                places = 0 if column == "antigens" else 4
                assert same(row[column], values[i], places), (
                    name, feature, column)


def test_the_committed_reading_reproduces_the_sign_counts():
    other = FEAT / "predicted_frame.txt"
    for name, header in (
        ("predicted against bound",
         "feature             antigens   AUROC pred  AUROC bound"
         "    gain pred    gain bound       drop"
         "      95% CI of the drop    signs          p      Holm"),
        ("predicted against free",
         "feature             antigens   AUROC pred   AUROC free"
         "    gain pred     gain free       drop"
         "      95% CI of the drop    signs          p      Holm")):
        lines = (other).read_text().splitlines()
        start = lines.index("  " + header)
        for row in lines[start + 1:]:
            if not row.strip():
                break
            feature, signs = row.split()[0], row.split()[-3]
            assert cell(name, feature, "as committed")["signs"] == signs


def test_the_preregistered_reading_reproduces_the_paired_report():
    """The paired estimate, as the committed table of it printed it."""
    lines = (FEAT / "freetable.txt").read_text().splitlines()
    want = {}
    subset = None
    for row in lines:
        if row.startswith("=== "):
            subset = None
            for name in sens.SUBSETS:
                if row.strip() == f"=== {name} ===":
                    subset = name
        if subset and row.strip().startswith("AUC (stratified)"):
            want.setdefault(subset, {})["auc"] = numbers(row)[:2]
        if subset and row.strip().startswith("incremental AUC over RSA"):
            want.setdefault(subset, {})["gain"] = numbers(row)
    assert set(want) == set(sens.SUBSETS)
    for subset, found in want.items():
        row = cell("bound against free", "bfactor_z", "preregistered",
                   subset=subset)
        assert same(row["auc_bound"], found["auc"][0], 4)
        assert same(row["auc_free"], found["auc"][1], 4)
        assert same(row["gain_bound"], found["gain"][0], 4)
        assert same(row["gain_free"], found["gain"][1], 4)
        assert same(row["drop"], found["gain"][2], 4)


def test_every_paired_figure_the_report_prints_is_a_figure_of_its_table():
    header = ("reading          antigens  AUROC bound   AUROC free"
              "   gain bound    gain free   difference")
    blocks = report_blocks(header)
    assert len(blocks) == len(sens.SUBSETS)
    columns = ("antigens", "auc_bound", "auc_free", "gain_bound",
               "gain_free", "drop")
    for subset, block in zip(sens.SUBSETS, blocks):
        assert block
        for (tag, _), values in block.items():
            row = cell("bound against free", "bfactor_z", tag, subset=subset)
            for i, column in enumerate(columns):
                places = 0 if column == "antigens" else 4
                assert same(row[column], values[i], places), (
                    subset, tag, column)


def test_every_frame_figure_the_report_prints_is_a_figure_of_its_table():
    header = ("feature              reading            antigens"
              "   gain bound    gain free    gain pred")
    blocks = report_blocks(header)
    assert len(blocks) == 1
    columns = ("antigens", "gain_bound", "gain_free", "gain_predicted")
    for (feature, tag), values in blocks[0].items():
        row = cell("all three frames side by side", feature, tag)
        for i, column in enumerate(columns):
            places = 0 if column == "antigens" else 4
            assert same(row[column], values[i], places), (
                feature, tag, column)


def test_the_substitution_is_the_committed_residue_table():
    swap = sens.moved()
    assert sum(len(v) for v in swap.values()) == len(RESIDUES)
    for row in RESIDUES:
        was, now = swap[row["accession"]][int(row["position"])]
        assert was == float(row["rsa_driver"])
        assert now == float(row["rsa_entity"])
    label = "accessibility values replaced in the paired file"
    printed = int(FLAT.split(label)[1].split()[0])
    assert printed == len(RESIDUES)


def test_the_substitution_touches_the_bound_accessibility_and_nothing_else():
    row = next(r for r in RESIDUES)
    rec = {"accession": row["accession"], "positions": [row["position"]],
           "bound": {"rsa": [float(row["rsa_driver"])], "cx": [1.5]},
           "free": {"rsa": [float(row["rsa_driver"])]}}
    before = copy.deepcopy(rec)
    out, hit = sens.corrected([rec], sens.moved())
    assert hit == 1
    assert out[0]["bound"]["rsa"] == [float(row["rsa_entity"])]
    assert out[0]["bound"]["cx"] == before["bound"]["cx"]
    assert out[0]["free"] == before["free"]
    assert rec == before


def test_the_substitution_refuses_a_cell_the_residue_table_contradicts():
    row = next(r for r in RESIDUES)
    rec = {"accession": row["accession"], "positions": [row["position"]],
           "bound": {"rsa": [float(row["rsa_driver"]) / 2]}}
    with pytest.raises(SystemExit):
        sens.corrected([rec], sens.moved())


def test_the_two_readings_of_the_frames_differ_in_the_bound_frame_alone():
    one, two = WORK / "feat" / "three_frames.jsonl", sens.DRIVER
    if not (one.exists() and two.exists()):
        pytest.skip("the held frame files are not in this checkout")
    left = [json.loads(line) for line in one.open()]
    right = [json.loads(line) for line in two.open()]
    assert len(left) == len(right)
    put_back = 0
    for a, b in zip(left, right):
        assert a.get("accession") == b.get("accession")
        assert a.get("positions") == b.get("positions")
        assert a.get("completed") == b.get("completed")
        for frame in ("free", "predicted"):
            assert a.get(frame) == b.get(frame)
        if "keep_put_back" in b:
            put_back += 1
            assert b["bound"].keys() == a["bound"].keys()
        else:
            assert a.get("bound") == b.get("bound")
    label = "antigens of the three-frame file read again"
    assert int(FLAT.split(label)[1].split()[0]) == put_back


def test_the_statistics_are_the_benchmark_arms_own_functions():
    assert "def sign_test" not in SOURCE
    assert "def cluster_mean" not in SOURCE
    assert "def difference" not in SOURCE
    assert "scored.sign_test(" in SOURCE
    assert "featscore.cluster_mean(" in SOURCE
    assert "scored.difference(" in SOURCE
    frame = sys.modules["db5_score_for_frames"]
    assert Path(frame.sign_test.__code__.co_filename).resolve() == (
        ROOT / "analysis" / "db5" / "score.py")


def test_the_reading_against_the_free_frame_cannot_move():
    for row in TABLE:
        if row["table"] != "predicted against free":
            continue
        other = cell(row["table"], row["feature"],
                     [t for t in sens.READINGS if t != row["reading"]][0])
        assert row == {**other, "reading": row["reading"]}


def test_the_moves_the_report_states_are_the_moves_the_table_carries():
    pairs = ((("bound against free", "bfactor_z"),
              ("preregistered", "corrected"),
              "every comparable antigen"),
             (("predicted against bound", "bfactor_z"),
              sens.READINGS, None))
    moves = []
    for (name, feature), tags, subset in pairs:
        one = cell(name, feature, tags[0], subset=subset)
        two = cell(name, feature, tags[1], subset=subset)
        moves.append(float(two["drop"]) - float(one["drop"]))
    for move in moves:
        assert f"a move of {move:+.6f}" in FLAT
    assert f"moves by {moves[0]:+.6f}" in FLAT


def test_the_antigens_are_the_same_set_in_both_readings():
    for row in TABLE:
        if row["estimate"] != "three frames":
            continue
        other = cell(row["table"], row["feature"],
                     [t for t in sens.READINGS if t != row["reading"]][0])
        assert row["antigens"] == other["antigens"]


def test_the_report_leaves_the_estimate_where_the_design_put_it():
    assert "The pre-registered figure stays the estimate" in FLAT
    assert "is a sensitivity and is labelled" in FLAT
    assert "No direction, threshold or conclusion is changed here" in FLAT
