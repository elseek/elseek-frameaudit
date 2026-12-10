# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The status that records an installation this environment cannot make.

A status is worth no more than what it is pinned to. `실행 불가` is pinned to
four things, and each of them can drift without anyone noticing: the pinned
dependencies as the repository ships them, the two points where the
compatibility stack breaks, the sentence of the design that decides what a
port could be reported as, and the fact that the container route was left to
the user. The sentence of the design is checked against the design itself, so
that an edit there cannot leave this document quoting a rule that no longer
exists.

Nothing here reads a figure, because the status carries none.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

SURVEY = (ROOT / "docs" / "install_survey.md").read_text(encoding="utf-8")
DESIGN = (ROOT / "docs" / "rescore_design.md").read_text(encoding="utf-8")

LABEL = "실행 불가"


def flat(text):
    return re.sub(r"\s+", " ", text)


def section(heading, text=None):
    """One section of the survey, from its heading to the next of its level
    or the end."""
    body = SURVEY if text is None else text
    start = body.index(heading)
    rest = body[start + len(heading):]
    end = re.search(r"\n## ", rest)
    return rest[:end.start()] if end else rest


STATUS = section("## 실행 불가, as a status")


def test_the_status_says_what_it_asserts_and_what_it_does_not():
    said = flat(STATUS)
    assert "cannot be run in this environment as its authors published it" \
        in said
    assert ("not a statement about the method, its correctness or its "
            "standing" in said)
    assert "not a statement that the method cannot be run elsewhere" in said


def test_the_status_table_carries_one_row_per_subject():
    rows = [line for line in STATUS.splitlines()
            if line.startswith("| ") and "---" not in line]
    named = [row.split("|")[1].strip() for row in rows]
    assert named[0] == "Method"
    assert named[1:] == ["GraphPPIS", "EquiPPIS", "ScanNet"]
    for row in rows[1:]:
        assert len(row.split("|")) == 5
    body = {row.split("|")[1].strip(): row for row in rows[1:]}
    assert LABEL in body["ScanNet"]
    assert LABEL in body["EquiPPIS"]
    assert LABEL not in body["GraphPPIS"]


def test_the_pinned_dependencies_are_quoted_as_the_file_ships_them():
    block = section("### The pinned dependencies, as the repository ships "
                    "them", STATUS)
    quoted = block.split("```")[1].strip().splitlines()
    pins = [line for line in quoted if "==" in line]
    assert len(pins) >= 10
    for line in pins:
        name, _, version = line.partition("==")
        assert re.fullmatch(r"[a-z0-9-]+", name), line
        assert re.fullmatch(r"\d+(\.\d+)*", version), line
    assert any(line.startswith("tensorflow==1.") for line in pins)
    assert any("README" in line and "Python 3." in line for line in quoted)


def test_the_two_break_points_are_recorded_with_their_locations():
    block = section("### Where the compatibility port breaks", STATUS)
    quoted = block.split("```")[1]
    locations = re.findall(r"network/\S+\.py:\d+", quoted)
    assert len(locations) == 2
    assert len(set(locations)) == 2
    assert quoted.count("TypeError") == 2
    assert "numerical path and not in a wrapper" in flat(block)


def test_the_rule_quoted_from_the_design_is_the_design_s_own_sentence():
    block = section("### Why a port is not simply made", STATUS)
    quoted = " ".join(line.lstrip("> ").strip()
                      for line in block.splitlines()
                      if line.startswith(">"))
    assert quoted.strip()
    assert flat(quoted) in flat(DESIGN)
    assert "forbids is not the act of editing" in flat(block)


def test_the_container_decision_is_recorded_as_the_user_s_and_not_made():
    block = section("### What this status does not decide", STATUS)
    said = flat(block)
    assert "decision for the user and it is not made in this document" in said
    assert "Not begun, not planned here" in said
    assert "no refusal was retried" in said
    assert "pull was refused by this session's permission layer" in said
