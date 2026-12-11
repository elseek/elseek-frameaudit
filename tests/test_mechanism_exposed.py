# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The mechanism comparison read against the exposed residues alone.

What is pinned down here is the discipline of a sensitivity, not any
figure of it. The ungated row has to reproduce the committed comparison
exactly, because it is the same comparison on the same residues, and the
committed cross-check area recomputed from the committed per-side table
has to be the area the committed report prints. The two thresholds have
to be the ones already in the repository rather than values written into
this analysis, and each place their standing is recorded has to still
carry the line quoted from it. The gate has to remove residues and add
none. And every figure the report prints has to be a figure of the table
beside it.

No figure is written down here. Each is read from a committed table and
checked against another committed file or against the code.
"""
import importlib.util
import re
import sys
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

DB5 = ROOT / "analysis" / "db5"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


exposed = load("db5_mechanism_exposed", "analysis/db5/mechanism_exposed.py")
REPORT = (DB5 / "db5_mechanism_exposed.txt").read_text()
FLAT = exposed.flat(REPORT)


def rows_of(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


TABLE = rows_of(DB5 / "db5_mechanism_exposed.tsv")
MECH = [r for r in rows_of(DB5 / "db5_mechanism.tsv") if r["unit"] == "all"]
READINGS = ("bound_single", "free_single")


def cell(name, reading, threshold="", frame="", group=""):
    for row in TABLE:
        if (row["set"] == name and row["reading"] == reading
                and row["threshold"] == threshold
                and row["exposure_frame"] == frame
                and row["gated_group"] == group):
            return row
    raise AssertionError(f"{name} {threshold} {frame} {group} {reading}")


def test_the_ungated_row_reproduces_the_committed_comparison():
    """The same residues and the same split, so the figures must agree."""
    for row in MECH:
        got = cell("as committed", row["reading"])
        assert got["n_interface"] == row["n_interface"]
        assert got["n_other"] == row["n_other"]
        for ours, theirs in (("diff_mean", "diff_mean"),
                             ("ci_lo", "ci_lo"), ("ci_hi", "ci_hi"),
                             ("interface_mean", "interface_mean"),
                             ("other_mean", "other_mean"),
                             ("interface_median", "interface_median"),
                             ("other_median", "other_median")):
            assert round(float(got[ours]), 4) == float(row[theirs]), ours


def test_the_committed_cross_check_area_is_the_area_the_report_prints():
    """Recomputed from the committed per-side table, not retyped here."""
    tables = (DB5 / "db5_tables.txt").read_text().splitlines()
    line = [r for r in tables
            if r.strip().startswith("bfactor_z")
            and len(r.split()) == 8][0].split()
    assert line[0] == "bfactor_z"
    for i, reading in enumerate(READINGS):
        printed = f"{reading:14} cross-check area {line[1 + i]}"
        assert printed in REPORT, printed


def test_the_thresholds_are_the_ones_the_repository_already_carries():
    gate = exposed.threshold_of(exposed.GATE_SOURCE)
    module = (ROOT / exposed.GATE_SOURCE).read_text()
    assert f"SURFACE_RSA = {gate:.2f}" in module
    assert "SURFACE_RSA" not in (DB5 / "mechanism_exposed.py").read_text(
    ).split("def threshold_of")[0].split("GATE_SOURCE")[0]
    used = {float(r["threshold"]) for r in TABLE if r["threshold"]}
    assert used == {gate, exposed.SUPPLIED}
    assert exposed.SUPPLIED == 0.15
    assert f"{gate:.2f}" in FLAT and f"{exposed.SUPPLIED:.2f}" in FLAT


def test_each_place_the_standing_of_a_threshold_is_recorded_still_says_it():
    missing = [(path, exposed.flat(quote)) for path, quote in exposed.PLACES
               if not exposed.quoted(path, quote)]
    assert missing == []
    for _, quote in exposed.PLACES:
        assert exposed.flat(quote) in FLAT


def test_a_quotation_that_has_been_edited_away_stops_the_run():
    kept = exposed.PLACES
    try:
        exposed.PLACES = (("docs/CHANGELOG.md",
                           "a sentence no document of this work carries"),)
        try:
            exposed.main([])
        except SystemExit as stop:
            assert "no longer carries" in str(stop)
        else:
            raise AssertionError("a missing quotation did not stop the run")
    finally:
        exposed.PLACES = kept
    assert (DB5 / "db5_mechanism_exposed.txt").read_text() == REPORT


def test_the_record_of_the_unverified_threshold_is_not_softened():
    assert "supplied, not read at its source" in FLAT
    assert "the attribution is recorded and the paper's own sentence is " \
        "not quoted" in FLAT
    survey = (ROOT / "docs" / "feature_survey.md").read_text()
    assert "was not checked at its source" in exposed.flat(survey)


def test_the_gate_removes_residues_and_adds_none():
    base = {r["reading"]: r for r in TABLE if r["set"] == "as committed"}
    for row in TABLE:
        if not row["threshold"]:
            continue
        whole = base[row["reading"]]
        assert int(row["n_other"]) < int(whole["n_other"])
        if row["gated_group"] == "the comparison group":
            assert row["n_interface"] == whole["n_interface"]
        else:
            assert int(row["n_interface"]) < int(whole["n_interface"])
        assert int(row["cases"]) == int(whole["cases"])


def test_a_gate_read_in_the_unbound_frame_gives_both_readings_one_set():
    for threshold in sorted({r["threshold"] for r in TABLE if r["threshold"]}):
        for group in ("the comparison group", "both groups"):
            rows = [r for r in TABLE if r["threshold"] == threshold
                    and r["exposure_frame"] == "unbound"
                    and r["gated_group"] == group]
            assert len(rows) == 2
            assert len({r["n_other"] for r in rows}) == 1
            assert len({r["n_interface"] for r in rows}) == 1


def test_a_gate_read_in_each_frame_is_reported_beside_it():
    frames = {r["exposure_frame"] for r in TABLE if r["threshold"]}
    assert frames == {"unbound", "own"}
    for threshold in sorted({r["threshold"] for r in TABLE if r["threshold"]}):
        one = cell("exposed in the own frame", "bound_single", threshold,
                   "own", "the comparison group")
        two = cell("exposed in the unbound frame", "bound_single", threshold,
                   "unbound", "the comparison group")
        assert one["n_other"] != two["n_other"]


#: What the report's comparison table prints, in the order it prints it.
PRINTED = ("cases", "sides", "n_interface", "n_other", "interface_mean",
           "other_mean", "diff_mean", "ci_lo", "ci_hi", "auc", "auc_lo",
           "auc_hi")


def same(stored, printed, places):
    """Whether a figure printed at so many places is the figure stored.

    The table keeps every figure at six places and the report prints it
    at four, so the test is that the printed figure is the stored one
    rounded. A stored figure exactly on the boundary of two printed ones
    can be read either way, and the comparison is taken in decimal
    because the boundary itself is a decimal quantity.
    """
    gap = abs(Decimal(str(stored)) - Decimal(str(printed)))
    return gap <= Decimal(5) / 10 ** (places + 1)


def table_lines():
    """The report's comparison rows, each as the numbers it prints."""
    out = []
    body = REPORT.split("The comparison\n")[1].split(
        "The committed figures")[0]
    for line in body.splitlines():
        for reading in READINGS:
            if line.startswith("   ") and f" {reading} " in line:
                tail = line.split(f" {reading} ", 1)[1]
                out.append((reading, [float(v) for v in re.findall(
                    r"[-+]?\d+\.\d+|\b\d+\b", tail)]))
                break
    return out


def test_every_figure_the_report_prints_is_a_figure_of_its_table():
    lines = table_lines()
    assert len(lines) == len(TABLE)
    for row, (reading, values) in zip(TABLE, lines):
        assert row["reading"] == reading
        assert len(values) == len(PRINTED)
        for key, value in zip(PRINTED, values):
            places = 0 if row[key].isdigit() else 4
            assert same(row[key], value, places), (row["set"], reading, key)


def test_the_counts_of_the_buried_part_are_in_the_report():
    whole = {r["reading"]: r for r in TABLE if r["set"] == "as committed"}
    row = whole["bound_single"]
    total = int(row["n_interface"]) + int(row["n_other"])
    assert str(total) in FLAT
    for key in ("n_interface", "n_other"):
        assert row[key] in FLAT
    assert re.search(r"not in contact, unbound accessibility 0\s+\d+",
                     REPORT)


def test_the_report_says_this_is_not_the_headline_quantity():
    assert "The headline of this work is a different quantity, the " \
        "out-of-fold incremental area over accessibility" in FLAT
    assert "no figure here is comparable with one of those" in FLAT
    assert "it changes no committed number" in FLAT
    assert "chosen in the knowledge of what the committed table says" in FLAT
