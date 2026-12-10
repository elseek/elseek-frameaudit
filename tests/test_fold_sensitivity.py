# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The sensitivity that enlarges the held-out unit, and the one that drops a pair.

Two claims are made by the scripts these tests cover. The first is that the
component-level fit really does withhold every case of a component, not only
the scored one; a sensitivity that quietly kept the leakage it was written to
remove would agree with the primary estimate for the wrong reason, so the test
has to show the fit changing. The second is that dropping the doubly-mapped
pair removes exactly those two units and nothing else.
"""
import csv
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis" / "db5"))
sys.path.insert(0, str(ROOT / "analysis" / "feat"))

import fold_sensitivity                                        # noqa: E402
import pair_sensitivity                                        # noqa: E402
import score                                                   # noqa: E402

BENCH = (ROOT / "analysis" / "db5" / "fold_sensitivity.txt").read_text()
PAIR = (ROOT / "analysis" / "feat" / "pair_sensitivity.txt").read_text()
BENCH_FLAT = re.sub(r"\s+", " ", BENCH)
PAIR_FLAT = re.sub(r"\s+", " ", PAIR)

COMPONENT_HEAD = ("case\tarm\tbound_pdb\tbound_chains\tunbound_pdb\t"
                  "unbound_chains\tscop_redundant\n")


def components(tmp_path, *rows):
    path = tmp_path / "c.tsv"
    path.write_text(COMPONENT_HEAD + "".join(r + "\n" for r in rows))
    return path


def sides(n=12, residues=60, seed=3):
    """Synthetic sides, one case each, with a usable base and feature."""
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        label = np.zeros(residues, dtype=bool)
        label[: residues // 3] = True
        rng.shuffle(label)
        values = {}
        for reading in ("bound_single", "free_single"):
            values[(reading, "rsa")] = rng.random(residues)
            values[(reading, "cx")] = (label * 0.4 + rng.random(residues))
        out.append(score.Side(
            case=f"C{i}", side="receptor", arm="main", difficulty="Rigid-body",
            stratum="apo", generated=False, scop_redundant=False,
            irmsd=1.0, dasa=100.0, label=label, values=values,
            n_bound=residues, n_mapped=residues, chains=1))
    return out


def run(built, group):
    """The two drivers over one set of sides, with one grouping."""
    score._SIDES = built
    fold_sensitivity._GROUP = group
    task = ("cx", "bound_single", ("bound_single", "free_single"))
    return (score.increments(task), fold_sensitivity.increments(task))


# --- the component as the held-out unit --------------------------------------

def test_the_grouping_comes_from_the_audits_own_components(tmp_path):
    group, audit = fold_sensitivity.components(components(
        tmp_path,
        "X\tmain\t1aaa\tA\t1zzz\tQ\t0",
        "Y\tmain\t2bbb\tB\t1zzz\tQ\t0",
        "Z\tmain\t3ccc\tC\t4ddd\tD\t0"), "main")
    assert group["X"] == group["Y"]
    assert "Z" not in group
    assert audit["cases"] == 3 and audit["alone"] == 1


def test_every_case_of_a_component_is_withheld_together():
    built = sides()
    _, grouped = run(built, {"C0": "g0", "C1": "g0"})
    units = {r["case"]: (r["unit"], r["unit_cases"]) for r in grouped}
    assert units["C0"] == units["C1"] == ("g0", 2)
    assert units["C2"] == ("C2", 1)


def test_enlarging_the_unit_changes_the_fit_it_was_written_to_change():
    """The grouped cases must be scored by a different fit, or nothing moved.

    A sensitivity that returns the primary numbers unchanged would pass a
    weaker test while having withheld nothing extra, so the requirement here
    is that the grouped cases move and the ungrouped ones do not.
    """
    built = sides()
    primary, grouped = run(built, {"C0": "g0", "C1": "g0"})
    first = {r["case"]: r["gain"] for r in primary}
    second = {r["case"]: r["gain"] for r in grouped}
    assert first["C0"] != second["C0"]
    assert first["C1"] != second["C1"]
    for case in ("C2", "C5", "C11"):
        assert first[case] == second[case]


def test_the_evaluation_units_are_the_same_in_both():
    built = sides()
    primary, grouped = run(built, {"C0": "g0", "C1": "g0"})
    assert ({(r["case"], r["side"]) for r in primary}
            == {(r["case"], r["side"]) for r in grouped})
    assert ({(r["case"], r["n_residues"], r["n_contact"]) for r in primary}
            == {(r["case"], r["n_residues"], r["n_contact"])
                for r in grouped})


def test_the_committed_report_calls_neither_estimate_the_others_correction():
    assert "NEITHER ROW IS THE OTHER'S CORRECTION" in BENCH
    assert "it is not withdrawn, restated or re-cut" in BENCH_FLAT


def test_the_committed_report_says_only_the_training_pool_changed():
    assert "ONE THING CHANGES" in BENCH
    assert "the pre-registered row is read back from the committed table" \
        in BENCH_FLAT


def test_the_committed_report_keeps_the_component_a_floor_too():
    assert "the component is itself a floor" in BENCH_FLAT
    assert "No identity threshold was introduced" in BENCH_FLAT


def test_the_committed_report_carries_both_units_folds():
    assert "folds, case level" in BENCH
    assert "folds, component level" in BENCH


# --- the doubly-mapped pair --------------------------------------------------

def table(tmp_path, *rows):
    head = ("subset\taccession\tpdb\tchain\tref_pdb\tref_chain\tref_state\t"
            "n_shared\tauc_bound\tauc_free\tcond_bound\tcond_free\t"
            "rho_bound\trho_free\n")
    path = tmp_path / "t.tsv"
    path.write_text(head + "".join(r + "\n" for r in rows))
    return path


def test_a_chain_carrying_two_units_is_found_not_named(tmp_path):
    rows = [r for r in pair_sensitivity.read(table(
        tmp_path,
        "s\tP1\t1abc\tA\t9xyz\tA\tapo\t50\t0.6\t0.5\t0.6\t0.5\t0.1\t0.0",
        "s\tP2\t1abc\tA\t8xyz\tA\tapo\t40\t0.7\t0.5\t0.7\t0.5\t0.2\t0.0",
        "s\tP3\t2def\tB\t7xyz\tA\tapo\t60\t0.4\t0.5\t0.4\t0.5\t0.0\t0.1"))]
    assert pair_sensitivity.doubled(rows) == {("1abc", "A"): ["P1", "P2"]}


def test_no_such_chain_is_reported_as_none(tmp_path):
    rows = pair_sensitivity.read(table(
        tmp_path,
        "s\tP1\t1abc\tA\t9xyz\tA\tapo\t50\t0.6\t0.5\t0.6\t0.5\t0.1\t0.0",
        "s\tP3\t2def\tB\t7xyz\tA\tapo\t60\t0.4\t0.5\t0.4\t0.5\t0.0\t0.1"))
    assert pair_sensitivity.doubled(rows) == {}


def test_the_difference_is_bound_minus_free_and_the_test_counts_signs(
        tmp_path):
    rows = pair_sensitivity.read(table(
        tmp_path,
        "s\tP1\t1abc\tA\t9xyz\tA\tapo\t50\t0.6\t0.5\t0.6\t0.5\t0.1\t0.0",
        "s\tP2\t2abc\tA\t8xyz\tA\tapo\t40\t0.7\t0.5\t0.7\t0.5\t0.2\t0.0",
        "s\tP3\t3def\tB\t7xyz\tA\tapo\t60\t0.4\t0.5\t0.4\t0.5\t0.0\t0.1"))
    got = pair_sensitivity.paired(rows, "AUC", "auc_bound", "auc_free")
    assert got["n"] == 3 and got["pos"] == 2 and got["neg"] == 1
    assert round(got["difference"]["mean"], 6) == round(
        (0.1 + 0.2 - 0.1) / 3, 6)


def test_dropping_the_pair_removes_those_units_and_no_others(tmp_path):
    path = tmp_path / "g.tsv"
    path.write_text("feature\tantigen\tgain\n"
                    + "".join(f"f\tP{i}\t0.0{i}\n" for i in range(1, 6)))
    rows = pair_sensitivity.read(path)
    full = pair_sensitivity.gains(rows)
    less = pair_sensitivity.gains(rows, dropped={"P1", "P2"})
    assert full["f"]["n"] == 5 and less["f"]["n"] == 3


def test_the_committed_pair_report_says_the_fitted_half_is_not_run():
    assert "HALF of the" in PAIR
    assert "that half is not run" in PAIR_FLAT


def test_the_committed_pair_report_does_not_claim_one_measurement_twice():
    assert "not one measurement entered twice" in PAIR_FLAT
    assert "each has its own reference" in PAIR_FLAT


def test_the_committed_pair_report_keeps_the_set_at_its_full_size():
    assert "The set is not reduced" in PAIR
    assert "units in the set                       389" in PAIR
    assert "units dropped by the sensitivity       2" in PAIR


def test_the_committed_pair_report_refuses_a_meaningless_overlap():
    assert "in different frames" in PAIR_FLAT
    assert "would produce a number that means nothing" in PAIR_FLAT
