# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The paired set per antigen, held against the table it was taken of.

This file is a recomputation, so the tests that matter are the ones a
recomputation can fail. Two independent committed records carry the same
means: the report, to four places, and the sensitivity table, to six.
The per-antigen values here have to average to both. If the fit, the
pair selection or the surface mask ever moves, one of those two will
catch it, and the six-place one will catch a move far smaller than the
report alone would show.
"""
import importlib.util
import sys
from decimal import Decimal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

OUT = ROOT / "analysis" / "display"
KEEP = ROOT / "analysis" / "feat" / "keep_sensitivity.tsv"
ANTIGENS = 389
PLACES = Decimal("0.000001")
SUBSET = "every comparable antigen"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


measured = load("display_paired_gains", "analysis/display/paired_gains.py")

COLUMNS = ("accession", "bound", "free", "source")


def rows():
    lines = (OUT / "paired_gains.tsv").read_text(
        encoding="utf-8").splitlines()
    body = [line for line in lines if line and not line.startswith("#")]
    header = tuple(body[0].split("\t"))
    return header, [dict(zip(header, line.split("\t")))
                    for line in body[1:]]


def record():
    return (OUT / "paired_gains.txt").read_text(encoding="utf-8")


def mean(got, column):
    return (sum(Decimal(row[column]) for row in got)
            / len(got)).quantize(PLACES)


def kept():
    """The one row of the sensitivity table this comparison stands in."""
    lines = KEEP.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    want = {"estimate": "paired", "subset": SUBSET,
            "table": "bound against free", "feature": "bfactor_z",
            "reading": "preregistered"}
    for line in lines[1:]:
        row = dict(zip(header, line.split("\t")))
        if all(row.get(k) == v for k, v in want.items()):
            return row
    raise AssertionError("the sensitivity table no longer carries the "
                         "preregistered row of this comparison")


def test_the_table_carries_one_row_for_every_antigen_of_the_subset():
    header, got = rows()
    assert header == COLUMNS
    assert header == measured.COLUMNS
    assert len(got) == ANTIGENS
    assert len({row["accession"] for row in got}) == ANTIGENS


def test_the_table_opens_with_the_block_that_says_what_it_is():
    lines = (OUT / "paired_gains.tsv").read_text(
        encoding="utf-8").splitlines()
    marked = [line for line in lines if line.startswith("#")]
    assert lines[:len(marked)] == marked
    block = " ".join(" ".join(marked).split())
    assert f"\"{SUBSET}\", {ANTIGENS} of them" in block
    assert "MEASURED HERE, NOT COPIED" in block
    assert "freestrat.jsonl.gz" in block


def test_every_row_names_the_committed_line_of_its_own_antigen():
    _, got = rows()
    for row in got:
        path, number = row["source"].rsplit(":", 1)
        text = (ROOT / path).read_text(encoding="utf-8").splitlines()
        field = text[int(number) - 1].split("\t")
        assert field[0] == SUBSET, row
        assert field[1] == row["accession"], row


def test_the_committed_line_does_not_itself_carry_these_columns():
    """The reason the table exists: the values were not written down."""
    path = measured.PER_ANTIGEN
    header = path.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert "subset" in header and "accession" in header
    assert not {"bound", "free"} & set(header)


def test_the_two_columns_average_to_the_report_the_run_checked():
    want = measured.committed()
    _, got = rows()
    assert str(len(got)) == want["n"]
    for which in measured.READINGS:
        here = f"{mean(got, which):.{measured.PRINTED}f}"
        assert here == want[which]


def test_the_two_columns_average_to_the_sensitivity_table_at_six_places():
    row, (_, got) = kept(), rows()
    assert row["antigens"] == str(len(got))
    assert mean(got, "bound") == Decimal(row["gain_bound"])
    assert mean(got, "free") == Decimal(row["gain_free"])


def test_the_counts_the_report_prints_are_the_counts_of_these_rows():
    want = measured.committed()
    _, got = rows()
    for which, printed in zip(measured.READINGS, want["improved"]):
        count = sum(1 for row in got if Decimal(row[which]) > 0)
        assert str(count) == printed


def test_the_record_prints_the_committed_drop():
    row = kept()
    assert f"free less bound  {Decimal(row['drop']):+f}" in record()
    assert (Decimal(row["gain_free"]) - Decimal(row["gain_bound"])
            == Decimal(row["drop"]))


def test_the_difference_of_the_two_columns_is_that_drop():
    """Held to one unit of the last place, and here is why.

    Both columns are stored rounded to six places, so a difference
    taken of them is not the difference the record measured of the
    unrounded values. This quantity happens to sit within a few parts in
    a hundred million of the half-unit boundary at the sixth place, so
    the two land on opposite sides of it. One unit at that place is the
    whole of the disagreement, and a real change in the fit would be
    orders of magnitude larger.
    """
    row, (_, got) = kept(), rows()
    here = sum(Decimal(r["free"]) - Decimal(r["bound"])
               for r in got) / len(got)
    assert abs(here - Decimal(row["drop"])) <= PLACES
    assert f"{here:+.4f}" == f"{Decimal(row['drop']):+.4f}"


def test_the_record_prints_the_sign_counts_of_these_rows():
    _, got = rows()
    higher = sum(1 for row in got
                 if Decimal(row["bound"]) > Decimal(row["free"]))
    lower = sum(1 for row in got
                if Decimal(row["bound"]) < Decimal(row["free"]))
    assert higher + lower == len(got)
    text = record()
    assert f"bound reading gains more       {higher}" in text
    assert f"free reading gains more        {lower}" in text
    assert "the two gain the same            0" in text


def test_the_two_orientations_are_one_interval():
    text = [line.split() for line in record().splitlines()
            if line.strip().startswith(("free less bound",
                                        "bound less free"))]
    assert len(text) == 2
    minus, loss = text
    assert Decimal(minus[3]) == -Decimal(loss[3])
    assert Decimal(minus[4].strip("[,")) == -Decimal(loss[5].strip("]"))
    assert Decimal(minus[5].strip("]")) == -Decimal(loss[4].strip("[,"))


def test_the_record_says_the_interval_and_the_test_are_post_hoc():
    text = " ".join(record().split())
    assert "READ THIS BEFORE THE FIGURES" in text
    assert "prints this difference as a number with nothing beside it" \
        in text
    assert "an addition to the record rather than a revision of it" in text
    assert "exact two-sided sign test" in text
    assert "A tie here is an exact equality" in text


def test_the_record_keeps_the_three_sets_apart():
    text = " ".join(record().split())
    assert ("not the set the survey's headline stands on, and not the "
            "three-frame set either") in text
    assert "a condition on the antigen" in text


def test_a_mean_that_moved_stops_the_run():
    want = measured.committed()
    gain = {"bound": {"A": 0.5}, "free": {"A": 0.5}}
    with pytest.raises(SystemExit):
        measured.verify(gain, ["A"] * int(want["n"]), want)


def test_a_count_that_moved_stops_the_run():
    _, got = rows()
    gain = {w: {row["accession"]: float(row[w]) for row in got}
            for w in measured.READINGS}
    shared = sorted(gain["bound"])
    want = dict(measured.committed())
    assert measured.verify(gain, shared, want)
    want["improved"] = ("1", "1")
    with pytest.raises(SystemExit):
        measured.verify(gain, shared, want)


def test_a_moved_report_stops_the_run(tmp_path):
    moved = tmp_path / "freetable.txt"
    moved.write_text("nothing here\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        measured.committed(moved)
