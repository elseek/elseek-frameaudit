# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The reading of the third coordinate frame, against its own design.

Three kinds of check. That the measurement uses the committed pipeline's
own constants and the committed pipeline's own test, so this reading cannot
quietly become a different measurement. That every figure in the report is a
figure of the committed per-antigen file beside it, recomputed here. And
that the declaration the frame exists for holds in the numbers: the raw
column of a predicted model stays inside the scale a confidence estimate
lives on, while the same column of the two deposited frames does not.

No figure is written down here. Each is read from the committed output and
checked against another committed output or against the code, so a pinned
value cannot drift out of date while the test still passes.
"""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episieve import featscore, predicted                        # noqa: E402

FEAT = ROOT / "analysis" / "feat"
REPORT = (FEAT / "predicted_frame.txt").read_text()
FLAT = " ".join(REPORT.split())


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


frame = load("predicted_frame", "analysis/feat/predicted_frame.py")
table = load("feat_freetable_for_frames", "analysis/feat/freetable.py")
increment = load("feat_increment2_for_frames", "analysis/feat/increment2.py")
#: The module the measurement itself loaded, reached rather than loaded
#: again, so the identity below is the identity the run had.
db5 = sys.modules["db5_score_for_frames"]


def rows_of(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


PER = rows_of(FEAT / "predicted_frame.tsv")
PLDDT = rows_of(FEAT / "predicted_plddt.tsv")


def printed(heading):
    """The feature rows of one table of the report, by feature name."""
    out = {}
    body = REPORT[REPORT.index(heading):]
    for line in body.splitlines()[3:]:
        field = line.split()
        if not field or field[0] not in frame.EXTRAS:
            if out:
                break
            continue
        out[field[0]] = field[1:]
    return out


def test_the_measurement_uses_the_committed_pipelines_own_constants():
    assert frame.BASE == increment.BASE
    assert frame.EXTRAS == increment.EXTRAS
    assert len(frame.EXTRAS) == 11
    assert frame.SUBJECT == table.FEATURE == "bfactor_z"
    assert len(frame.CONTROLS) == 10
    assert frame.GATE == table.GATE
    assert (frame.MIN_POSITIVE, frame.MIN_NEGATIVE) == (
        table.MIN_POSITIVE, table.MIN_NEGATIVE)
    assert frame.LABEL == table.LABEL


def test_the_test_is_the_benchmark_arms_own_function():
    """The design says imported, not written again. Both halves checked."""
    assert frame.sign_test is db5.sign_test
    source = Path(frame.sign_test.__code__.co_filename).resolve()
    assert source == (ROOT / "analysis" / "db5" / "score.py").resolve()
    assert "def sign_test" not in (FEAT / "predicted_frame.py").read_text()


def test_the_two_floors_are_the_ones_the_code_already_carries():
    assert f"at a mean of {predicted.MIN_GLOBAL_PLDDT:.0f} and at " \
        f"{predicted.MIN_MODELLED} residues placed" in FLAT
    assert "Neither is chosen here and no other exclusion is applied" in FLAT
    for row in PLDDT:
        assert float(row["mean_plddt"]) >= predicted.MIN_GLOBAL_PLDDT


def test_every_row_of_the_per_antigen_file_subtracts_its_own_two_gains():
    assert PER
    for row in PER:
        d = float(row["drop"]) - (float(row["gain_first"])
                                  - float(row["gain_second"]))
        assert round(abs(d), 6) <= 1e-6, row


def test_each_printed_difference_is_the_mean_of_that_files_own_rows():
    """Every drop in the report is the mean of the rows it stands for."""
    seen = 0
    for heading, columns in (
            ("The difference, predicted against bound", (0, 5)),
            ("The difference, predicted against free", (0, 5))):
        name = heading.split(", ", 1)[1]
        for feature, field in printed(heading).items():
            rows = [r for r in PER
                    if r["comparison"] == name and r["feature"] == feature]
            assert len(rows) == int(field[columns[0]]), (name, feature)
            mean = sum(float(r["drop"]) for r in rows) / len(rows)
            assert f"{mean:+.4f}" == field[columns[1]], (name, feature)
            seen += 1
    assert seen == 2 * len(frame.EXTRAS)


def test_each_printed_gain_is_the_mean_of_that_files_own_columns():
    for heading in ("The difference, predicted against bound",
                    "The difference, predicted against free"):
        name = heading.split(", ", 1)[1]
        for feature, field in printed(heading).items():
            rows = [r for r in PER
                    if r["comparison"] == name and r["feature"] == feature]
            for column, at in (("gain_first", 3), ("gain_second", 4)):
                mean = sum(float(r[column]) for r in rows) / len(rows)
                assert f"{mean:+.4f}" == field[at], (name, feature, column)


def test_the_sign_test_and_its_correction_come_out_of_the_same_file():
    """Counts, exact p and Holm, all recomputed from the committed rows.

    The sign column carries the sign the measurement saw, so the test is
    reproducible from the file even where the written drop rounds to zero.
    """
    seen = 0
    for heading in ("The difference, predicted against bound",
                    "The difference, predicted against free"):
        name = heading.split(", ", 1)[1]
        got = printed(heading)
        pairs = []
        for feature in frame.EXTRAS:
            rows = [r for r in PER
                    if r["comparison"] == name and r["feature"] == feature]
            marks = [{"+": 1.0, "-": -1.0, "0": 0.0}[r["sign"]]
                     for r in rows]
            pos, neg, tie, p = frame.sign_test(marks)
            assert f"{pos}/{neg}" == got[feature][9], (name, feature)
            assert pos + neg + tie == len(rows)
            assert f"{p:.2e}" == got[feature][10], (name, feature)
            pairs.append((feature, p))
            seen += 1
        for (feature, _), adjusted in zip(pairs, featscore.holm(pairs)):
            assert f"{adjusted:.2e}" == got[feature][11], (name, feature)
    assert seen == 2 * len(frame.EXTRAS)


def test_the_sign_column_is_the_sign_the_written_drop_cannot_always_carry():
    """Why the column exists, stated as a check rather than a comment."""
    rounded = 0
    for row in PER:
        mark = row["sign"]
        drop = float(row["drop"])
        assert mark in ("+", "-", "0")
        if drop > 0:
            assert mark == "+", row
        elif drop < 0:
            assert mark == "-", row
        elif mark != "0":
            rounded += 1
    assert rounded, "the column would be redundant if this never happened"
    said = " ".join(frame.write_per_antigen.__doc__.split())
    assert "shows exactly where the written precision ends" in said
    assert "`predicted_frame.tsv`" in FLAT
    assert "`predicted_plddt.tsv`" in FLAT


def test_the_side_by_side_table_is_the_narrower_set():
    three = printed("The three frames side by side")
    for pair in ("The difference, predicted against bound",
                 "The difference, predicted against free"):
        two = printed(pair)
        for feature in frame.EXTRAS:
            assert int(three[feature][0]) <= int(two[feature][0]), feature


def test_the_raw_column_of_a_predicted_model_stays_on_its_own_scale():
    """The design's declaration, checked in the numbers it is about.

    A crystallographic temperature factor has no ceiling; pLDDT is a score
    that stops at one hundred. So the predicted frame must put no residue
    above that ceiling, and the two deposited frames must put some there,
    or the column would be the same quantity in all three.
    """
    body = REPORT[REPORT.index("The column itself, in the three frames"):]
    seen = {}
    for line in body.splitlines()[3:]:
        field = line.split()
        if not field or field[0] not in frame.FRAMES:
            if seen:
                break
            continue
        seen[field[0]] = [float(v) for v in field[1:]]
    assert set(seen) == set(frame.FRAMES)
    assert seen["predicted"][3] <= 100.0
    assert seen["predicted"][4] == 0
    for which in ("bound", "free"):
        assert seen[which][3] > 100.0
        assert seen[which][4] > 0


def test_the_report_carries_the_declaration_and_what_it_does_not_claim():
    assert "is pLDDT, the model's own per-residue confidence, and not a " \
        "crystallographic temperature factor" in FLAT
    assert "the within-chain z score of a confidence estimate" in FLAT
    assert "It is read with the direction the package already carries, +1" \
        in FLAT
    assert "no antigen is dropped for its result" in FLAT
    assert "it is not a recovery or a loss of the committed " \
        "bound-against-free figure" in FLAT
    assert "A predicted model is one chain." in FLAT


def test_the_confidence_table_covers_the_antigens_measured():
    assert f"of those, scorable in all three frames         {len(PLDDT):>5}" \
        in REPORT
    assert len({r["accession"] for r in PLDDT}) == len(PLDDT)
    inventory = rows_of(FEAT / "afdb_inventory.tsv")
    served = {r["accession"]: r for r in inventory}
    for row in PLDDT:
        assert served[row["accession"]]["status"] == "obtained"
        assert served[row["accession"]]["mean_plddt"] == row["mean_plddt"]
        assert served[row["accession"]]["entry_id"] == row["entry_id"]
