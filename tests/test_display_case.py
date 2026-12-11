# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The three coordinate frames written out for a display.

What is pinned down here is that the files say what they are and are the
frames they claim to be. The superposition has to be rigid, so every
distance inside a frame has to survive it; the three files have to agree
residue for residue on the positions all three hold, because a figure
drawn from them reads one residue number as one residue; the numbering
has to be the antigen's own; the labels and values beside them have to be
the committed ones rather than a recomputation; and the record has to say
that the predicted file's temperature-factor column is pLDDT.

No figure is written down here. Each is read from a committed file and
checked against another committed file or against the code.
"""
import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

CASE = ROOT / "analysis" / "feat" / "display_case"
ACCESSION = "P61823"


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


shown = load("feat_display_case", "analysis/feat/display_case.py")
REPORT = (CASE / "display_case.txt").read_text()
FLAT = " ".join(REPORT.split())


def atoms(path):
    """Every atom of a written file, keyed by residue and atom name."""
    out = {}
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        key = (int(line[22:26]), line[12:16].strip())
        assert key not in out, f"{path.name} writes {key} twice"
        out[key] = np.asarray(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
        assert line[16] == " ", f"{path.name} keeps an alternate conformer"
    return out


#: The coordinate files are not committed, because this repository commits
#: no coordinates: the rule and the reason are in `.gitignore`. They are
#: one command away, named in the record, so the checks that read them are
#: skipped where they have not been written rather than dropped.
PATHS = {name: CASE / f"{ACCESSION.lower()}_{name}.pdb"
         for name in ("bound", "free", "predicted")}
HELD = all(path.exists() for path in PATHS.values())
written = pytest.mark.skipif(
    not HELD, reason="the coordinate files have not been written here")

BOUND = atoms(PATHS["bound"]) if HELD else {}
FREE = atoms(PATHS["free"]) if HELD else {}
MODEL = atoms(PATHS["predicted"]) if HELD else {}


def values():
    with open(CASE / "display_case_values.tsv", newline="",
              encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


VALUES = values()


def record():
    path = ROOT / "work" / "feat" / "three_frames.jsonl"
    if not path.exists():
        pytest.skip("the three-frame reading is not in this container")
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            rec = json.loads(line)
            if rec.get("accession") == ACCESSION:
                return rec
    pytest.fail(f"no three-frame record for {ACCESSION}")


# --- the files are the frames they claim to be -------------------------------

def test_the_three_files_carry_the_entries_the_record_names():
    assert "2p45 chain A" in FLAT
    assert "9fyw chain A" in FLAT
    assert "AF-P61823-F1 version 6" in FLAT


@written
def test_every_file_is_numbered_on_the_antigen_s_own_positions():
    for held in (BOUND, FREE, MODEL):
        positions = {p for p, _ in held}
        assert min(positions) >= 1
        assert max(positions) <= 150
    assert {p for p, _ in BOUND} == {p for p, _ in FREE}


@written
def test_the_predicted_file_covers_what_the_deposited_ones_do_not():
    extra = {p for p, _ in MODEL} - {p for p, _ in BOUND}
    assert extra == set(range(1, 27))
    assert "26 residues, at 1 to 26" in FLAT


@written
def test_each_file_holds_one_chain_under_one_letter():
    for name in ("bound", "free", "predicted"):
        path = CASE / f"{ACCESSION.lower()}_{name}.pdb"
        letters = {line[21] for line in path.read_text().splitlines()
                   if line.startswith("ATOM")}
        assert letters == {shown.LETTER}


# --- the superposition is rigid ----------------------------------------------

def spread(held, positions):
    """Every pairwise C-alpha distance, in the order of `positions`."""
    points = np.asarray([held[(p, "CA")] for p in positions])
    return np.linalg.norm(points[:, None, :] - points[None, :, :], axis=2)


@written
def test_the_superposition_leaves_every_distance_inside_a_frame_alone():
    """The written frame against the cached entry it was read from."""
    rec = record()
    free, at_free = shown.deposited(
        rec["ref_pdb"], rec["ref_chain"], ACCESSION)
    positions = sorted(p for p in at_free if (p, "CA") in FREE
                       and "CA" in at_free[p])
    before = np.asarray([at_free[p]["CA"].coord for p in positions])
    was = np.linalg.norm(before[:, None, :] - before[None, :, :], axis=2)
    assert np.allclose(was, spread(FREE, positions), atol=1e-2)


@written
def test_the_bound_frame_was_moved_by_nothing():
    rec = record()
    bound, at_bound = shown.deposited(rec["pdb"], rec["chain"], ACCESSION)
    for position, res in at_bound.items():
        if (position, "CA") in BOUND:
            assert np.allclose(np.asarray(res["CA"].coord),
                               BOUND[(position, "CA")], atol=1e-3)


@written
def test_the_deviation_the_record_prints_is_the_deviation_of_the_files():
    shared = sorted({p for p, _ in BOUND} & {p for p, _ in MODEL})
    for held, name in ((FREE, "the free frame"),
                       (MODEL, "the predicted frame")):
        one = np.asarray([BOUND[(p, "CA")] for p in shared])
        two = np.asarray([held[(p, "CA")] for p in shared])
        got = float(np.sqrt(((one - two) ** 2).sum(1).mean()))
        line = [ln for ln in REPORT.splitlines() if name in ln
                and "deviation" in ln]
        assert line
        assert float(line[0].split()[-2]) == pytest.approx(got, abs=5e-4)


def test_a_rigid_motion_is_what_the_turn_returns():
    one = np.random.default_rng(5).normal(size=(20, 3))
    turn, _, _ = shown.turn_onto(
        {i: {"CA": type("A", (), {"coord": c})()}
         for i, c in enumerate(one)},
        {i: {"CA": type("A", (), {"coord": c})()}
         for i, c in enumerate(one)}, list(range(20)))
    assert np.allclose(turn @ turn.T, np.eye(3), atol=1e-9)
    assert np.linalg.det(turn) == pytest.approx(1.0, abs=1e-9)


def test_an_alternate_conformer_is_reduced_to_the_one_the_reading_used():
    """The written file must carry one atom per name, moved with the rest."""
    from Bio.PDB.Atom import Atom, DisorderedAtom
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Residue import Residue

    chain = Chain("A")
    res = Residue((" ", 1, " "), "SER", "")
    held = DisorderedAtom("CA")
    for altloc, coord in (("A", [0.0, 0, 0]), ("B", [60.0, 0, 0])):
        atom = Atom("CA", np.asarray(coord), 0.0, 0.5, altloc, "CA", 1, "C")
        atom.disordered_flag = 1
        held.disordered_add(atom)
    res.add(held)
    chain.add(res)
    flat, touched = shown.flatten(chain)
    atoms = list(flat[(" ", 1, " ")])
    assert touched == 1
    assert len(atoms) == 1
    assert atoms[0].is_disordered() == 0
    assert atoms[0].altloc == " "


def test_the_conformer_counts_are_above_zero_where_the_entry_has_them():
    """The deposited frames of this antigen do carry alternates."""
    section = FLAT.split("one atom per name")[1]
    for name in ("bound", "free"):
        line = [ln for ln in REPORT.splitlines()
                if f"_{name}.pdb" in ln and ln.strip().split()[-1].isdigit()]
        assert line
        assert int(line[0].split()[-1]) > 0
    assert "p61823_predicted.pdb" in section


# --- the table beside them ---------------------------------------------------

def test_every_row_of_the_table_is_the_committed_reading():
    rec = record()
    assert len(VALUES) == len(rec["positions"])
    for row, position, completed, curated in zip(
            VALUES, rec["positions"], rec["completed"], rec["curated"]):
        assert int(row["position"]) == position
        assert int(row["completed"]) == int(bool(completed))
        assert int(row["curated"]) == int(bool(curated))
        for frame in ("bound", "free", "predicted"):
            for name in shown.VALUES:
                held = rec[frame][name][rec["positions"].index(position)]
                got = row[f"{frame}_{name}"]
                if held is None:
                    assert got == ""
                else:
                    assert float(got) == pytest.approx(
                        round(float(held), 6), abs=0)


def test_the_counts_the_record_prints_are_the_table_s_counts():
    for name, column in (("labelled, the completed set", "completed"),
                         ("labelled, the curated set", "curated"),
                         ("held by all three frames", "in_all_three")):
        count = sum(int(row[column]) for row in VALUES)
        line = [ln for ln in REPORT.splitlines() if name in ln]
        assert line
        assert int(line[0].split()[-1]) == count


@written
def test_every_position_of_the_table_is_a_residue_of_a_file():
    written = {p for p, _ in BOUND} | {p for p, _ in MODEL}
    for row in VALUES:
        assert int(row["position"]) in written


# --- what the record says about the files ------------------------------------

def test_the_record_says_the_model_s_column_is_not_a_displacement():
    assert "temperature-factor column is pLDDT" in FLAT
    assert "not a crystallographic displacement parameter" in FLAT


def test_the_record_separates_this_from_the_benchmark_s_displacement():
    assert "is not the interface displacement" in FLAT
    assert "case_candidates.tsv" in FLAT


def test_the_record_names_the_label_set_the_main_arm_runs_on():
    assert "completed set is the label the main arm of this work runs on" \
        in FLAT


def test_the_record_does_not_restate_terms_it_has_not_read():
    assert "They are not restated here" in FLAT


def test_the_record_measures_nothing():
    assert "No measurement" in FLAT
