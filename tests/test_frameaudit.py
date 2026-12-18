# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The audit must return the paper's figures from the paper's own tables.

A reader who doubts a reported drop will run the audit on the source
data that ships with the work. If the two ever disagree, the reported
figure is the one that loses, so the agreement is checked here rather
than left to a reader to discover.

The expected values are the ones the work reports. They are written out
here rather than read from a file, so that a change to a table cannot
quietly move both sides at once.
"""
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "analysis" / "frameaudit.py"
DISPLAY = ROOT / "analysis" / "display"


def load():
    spec = importlib.util.spec_from_file_location("frameaudit", AUDIT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


#: table, the name of the arm, antigens, bound, free, drop, lo, hi,
#: antigens down, antigens up. Every figure is one the work reports.
REPORTED = [
    ("fig3b.tsv", "ScanNet on the antigens",
     389, 0.6532, 0.6050, +0.0482, +0.0337, +0.0627, 241, 148),
    ("fig3c.tsv", "GraphPPIS on the antigens",
     383, 0.5854, 0.5705, +0.0149, +0.0024, +0.0274, 201, 182),
    ("fig4a.tsv", "the normalized B factor on the docking benchmark",
     177, None, None, +0.0833, None, None, 143, 34),
]


@pytest.mark.parametrize("case", REPORTED, ids=[c[1] for c in REPORTED])
def test_audit_returns_the_reported_figures(case):
    name, _, n, bound, free, drop, lo, hi, down, up = case
    mod = load()
    rows, _, _ = mod.read(DISPLAY / name)
    got = mod.audit(rows)
    assert got["antigens"] == n
    assert round(got["drop"], 4) == drop
    assert (got["down"], got["up"]) == (down, up)
    if bound is not None:
        assert round(got["bound"], 4) == bound
        assert round(got["free"], 4) == free
    if lo is not None:
        assert round(got["lo"], 4) == lo
        assert round(got["hi"], 4) == hi


def test_the_shipped_tables_subtract_the_way_they_say():
    """Every paired table's drop is its two areas subtracted, one way."""
    import csv
    for name in ("fig3b.tsv", "fig3c.tsv", "fig4a.tsv"):
        with (DISPLAY / name).open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        wrong = [r for r in rows
                 if abs((float(r["bound"]) - float(r["free"]))
                        - float(r["drop"])) > 0.0011]
        assert not wrong, (
            f"{name}: {len(wrong)} of {len(rows)} rows carry a drop that is "
            f"not bound minus free; the first is {wrong[0]}")


def test_the_audit_reuses_the_committed_scorer():
    """It must not hold a second copy of the mean or of the test."""
    source = AUDIT.read_text(encoding="utf-8")
    assert "def cluster_mean" not in source
    assert "def sign_test" not in source
    assert "featscore.cluster_mean(" in source
    assert "db5.sign_test(" in source


def test_the_audit_runs_from_the_command_line():
    out = subprocess.run(
        [sys.executable, str(AUDIT), str(DISPLAY / "fig3b.tsv")],
        capture_output=True, text=True, check=True).stdout
    assert "+0.0482" in out
    assert "389" in out


def test_a_table_with_one_row_per_frame_is_folded():
    """The long form gives the same answer as the wide form."""
    mod = load()
    wide, _, _ = mod.read(DISPLAY / "fig3b.tsv")
    long_rows = []
    for antigen, bound, free, _, _ in wide:
        long_rows.append({"accession": antigen, "state": "bound",
                          "auc": f"{bound!r}"})
        long_rows.append({"accession": antigen, "state": "free",
                          "auc": f"{free!r}"})
    folded, missing = mod.fold(long_rows, key="accession", state="state",
                               bound_value="bound", free_value="free",
                               area="auc")
    assert missing == 0
    assert len(folded) == len(wide)
    got = mod.audit([(r["accession"], float(r["__bound"]),
                      float(r["__free"]), r["accession"],
                      float(r["__bound"]) - float(r["__free"]))
                     for r in folded])
    assert got["antigens"] == 389
    assert round(got["bound"], 4) == 0.6532
    assert round(got["free"], 4) == 0.6050
