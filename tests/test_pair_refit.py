# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The refitted pair sensitivity, and the same fit by connected component.

The run itself cannot be repeated in a test: it needs the residue-level
records and an hour of four processors. What can be checked, and is
checked here, is that the report says what its own table says, that the
column it calls pre-registered is read from the committed table and not
from the run, and that the two groupings group what they claim to.

The grouping tests are on invented records, because the question they
ask is about bookkeeping rather than about any protein: one chain
carrying two units is already inside the group its entry makes, and an
entry with one unit makes no group at all.
"""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episieve.featscore import cluster_mean                     # noqa: E402


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


refit = load("pair_refit", "analysis/feat/pair_refit.py")
GAINS = ROOT / "analysis" / "feat" / "increment_gains.tsv"
TABLE = ROOT / "analysis" / "feat" / "pair_refit.tsv"
REPORT = (ROOT / "analysis" / "feat" / "pair_refit.txt").read_text()
AUDITED = ("P07700", "P0AA25")


class Unit:
    """One record of the corpus, as the two groupings read it."""

    def __init__(self, pdb_id, chain, antigen):
        self.pdb_id = pdb_id
        self.chain = chain
        self.antigen = antigen


def measured_from_table():
    """Each run's mean gain, recomputed from the committed per-antigen table."""
    held = {}
    with TABLE.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            held.setdefault((row["run"], row["feature"]), []).append(
                (row["antigen"], float(row["gain"])))
    out = {}
    for key, rows in held.items():
        cell = cluster_mean([g for _, g in rows], [a for a, _ in rows])
        out[key] = (len(rows), refit.mean_of(cell))
    return out


def printed_rows(heading):
    """The feature rows of one table of the report."""
    block = REPORT[REPORT.index(heading):]
    out = []
    for line in block.splitlines()[5:]:
        field = line.split()
        if len(field) < 3:
            break
        out.append(field)
    return out


def test_an_entry_with_one_unit_makes_no_group():
    group_of, size = refit.components([Unit("1abc", "A", "P1")])
    assert group_of == {} and size == {}


def test_units_sharing_an_entry_are_one_group_however_they_are_chained():
    data = [Unit("1abc", "A", "P1"), Unit("1abc", "B", "P2"),
            Unit("2def", "A", "P3"), Unit("2def", "A", "P4"),
            Unit("3ghi", "A", "P5")]
    group_of, size = refit.components(data)
    assert group_of == {"P1": "1abc", "P2": "1abc",
                        "P3": "2def", "P4": "2def"}
    assert size == {"1abc": 2, "2def": 2}
    assert refit.doubled_chains(data) == {("2def", "A"): ["P3", "P4"]}


def test_the_case_letters_of_an_entry_do_not_split_a_group():
    group_of, _ = refit.components([Unit("1ABC", "A", "P1"),
                                    Unit("1abc", "B", "P2")])
    assert set(group_of) == {"P1", "P2"}


def test_the_committed_column_is_read_from_the_committed_table():
    full = refit.committed_gains(GAINS)
    less = refit.committed_gains(GAINS, AUDITED)
    assert set(full) == set(less)
    for feature, (n, _) in full.items():
        assert less[feature][0] == n - len(AUDITED)
    assert full["bfactor_z"][0] == 1054
    assert f"{refit.mean_of(full['bfactor_z'][1]):+.4f}" == "+0.1087"
    assert f"{refit.mean_of(less['bfactor_z'][1]):+.4f}" == "+0.1090"


def test_dropping_a_unit_the_table_does_not_hold_changes_nothing():
    full = refit.committed_gains(GAINS)
    same = refit.committed_gains(GAINS, ("no-such-accession",))
    assert {f: (n, refit.mean_of(c)) for f, (n, c) in full.items()} == \
        {f: (n, refit.mean_of(c)) for f, (n, c) in same.items()}


def test_the_report_tables_are_what_the_committed_table_says():
    got = measured_from_table()
    assert len(got) == 22
    for heading, run, column in (
            ("The pair out of the pool as well as out of the average",
             "pair", 5),
            ("Each antigen scored by a fit that excludes its whole entry",
             "component", 3)):
        rows = printed_rows(heading)
        assert len(rows) == 11
        for field in rows:
            n, mean = got[(run, field[0])]
            assert int(field[column]) == n
            assert field[column + 1] == f"{mean:+.4f}"


def test_the_audited_pair_is_the_one_the_other_report_names():
    assert "6ibl chain A  P07700, P0AA25  <- the audited pair" in REPORT
    for other in ("5xez chain A  P00720, P47871",
                  "6os0 chain A  P0ABE7, P30556"):
        assert other in REPORT


def test_the_report_says_what_the_two_runs_cannot_remove():
    flat = " ".join(REPORT.split())
    assert "homologues of any kind, are invisible to both groupings" in flat
    assert "No identity threshold was introduced" in flat
    assert "They do not touch the primary estimate" in flat
