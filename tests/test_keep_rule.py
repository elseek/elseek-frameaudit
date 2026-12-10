# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The keep-rule count, against its own tables and against the code.

Three kinds of check. That the rule counted is the committed rule, imported
from the script that defines it rather than written again here or there.
That every figure in the report is a figure of the two tables beside it,
recomputed from them. And that the statements the report makes about other
parts of the repository are true of those parts: that the benchmark arm
keeps the chains its own files hold, and that the feature under test does
not depend on which chains are in the model.

No figure is written down here. Each is read from a committed table and
checked against another committed file or against the code.
"""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

FEAT = ROOT / "analysis" / "feat"
REPORT = (FEAT / "keep_rule.txt").read_text()
FLAT = " ".join(REPORT.split())


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


keep = load("keep_rule", "analysis/feat/keep_rule.py")
increment = load("feat_increment2_for_keep_test",
                 "analysis/feat/increment2.py")


def rows_of(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


PER = rows_of(FEAT / "keep_rule.tsv")
CELLS = rows_of(FEAT / "keep_rule_features.tsv")
OFF = [r for r in PER if r["same_rule"] == "no"]


def line(text):
    """The report line that starts with a label, as a list of fields."""
    for row in REPORT.splitlines():
        if row.strip().startswith(text):
            return row.strip()[len(text):].split()
    raise AssertionError(text)


def test_the_rule_counted_is_the_committed_rule_imported_not_rewritten():
    freestrat = sys.modules["feat_freestrat_for_keep"]
    assert keep.own_copies is freestrat.own_copies
    source = Path(keep.own_copies.__code__.co_filename).resolve()
    assert source == (FEAT / "freestrat.py").resolve()
    said = (FEAT / "keep_rule.py").read_text()
    assert "def own_copies" not in said


def test_the_features_are_the_committed_pipelines_own():
    assert keep.BASE == increment.BASE == "rsa"
    assert keep.EXTRAS == increment.EXTRAS
    assert len(keep.EXTRAS) == 11
    assert keep.PLACES == 1e-4


def test_the_population_counts_are_the_tables_own():
    got = line("antigens whose committed keep set is in a held file")
    assert int(got[0]) == len(PER)
    assert int(line("of those, in the subset the main estimate is taken "
                    "over")[0]) == sum(1 for r in PER
                                       if r["comparable"] == "yes")
    assert int(line("entries read from cache, none fetched")[0]) == \
        len({r["pdb"] for r in PER})


def test_the_disagreement_counts_are_the_tables_own():
    moved = [r for r in OFF if int(r["rsa_moved"])]
    assert int(line("the two keep sets are identical")[0]) == \
        len(PER) - len(OFF)
    assert int(line("they differ")[0]) == len(OFF)
    assert int(line("they differ and accessibility moves")[0]) == len(moved)
    assert int(line("they differ and nothing moves")[0]) == \
        len(OFF) - len(moved)
    assert int(line("they differ inside the subset the main estimate "
                    "uses")[0]) == sum(1 for r in OFF
                                       if r["comparable"] == "yes")
    assert len(OFF) > len(moved)


def test_the_residue_counts_are_the_tables_own():
    assert int(line("residues where accessibility moves")[0]) == \
        sum(int(r["rsa_moved"]) for r in PER)
    hot = [r for r in PER if int(r["rsa_moved"])]
    assert int(line("of the residues the committed column holds for "
                    "them")[0]) == sum(int(r["n_shared"]) for r in hot)
    assert int(line("moved residues inside the antibody footprint")[0]) == \
        sum(int(r["footprint_moved"]) for r in PER)


def test_every_disagreement_is_the_entity_rule_keeping_more():
    for row in OFF:
        driver = set() if row["keep_driver"] == "-" else set(
            row["keep_driver"].split(","))
        entity = set() if row["keep_entity"] == "-" else set(
            row["keep_entity"].split(","))
        assert driver < entity, row["accession"]
        assert int(row["rsa_lower"]) == int(row["rsa_moved"]), row["accession"]
    assert "keeping a superset of what the driver kept" in FLAT


def test_the_feature_table_is_the_per_feature_files_own_sums():
    held = {}
    for row in CELLS:
        held.setdefault(row["feature"], []).append(row)
    assert set(held) == {keep.BASE, *keep.EXTRAS}
    assert {r["accession"] for r in CELLS} == {r["accession"] for r in OFF}
    for feature, rows in held.items():
        got = line(feature)
        assert int(got[0]) == sum(int(r["moved"]) for r in rows), feature
        assert int(got[1]) == sum(int(r["lower"]) for r in rows), feature
        assert int(got[2]) == sum(int(r["footprint"]) for r in rows), feature
        worst = max(float(r["worst"]) for r in rows)
        assert f"{worst:.4f}" == got[3], feature


def test_the_feature_under_test_does_not_move_and_the_report_says_why():
    rows = [r for r in CELLS if r["feature"] == "bfactor_z"]
    assert rows
    assert sum(int(r["moved"]) for r in rows) == 0
    assert "does not depend on which chains are in the model, which is " \
        "why it moves for no residue" in FLAT
    for feature in ("emini", "parker", "flexibility", "chou_fasman_turn",
                    "kolaskar_tongaonkar"):
        got = [r for r in CELLS if r["feature"] == feature]
        assert sum(int(r["moved"]) for r in got) == 0, feature
    for feature in ("rsa", "cx", "hse_up", "hse_down", "hse_discotope2",
                    "ellipsoid_pi"):
        got = [r for r in CELLS if r["feature"] == feature]
        assert sum(int(r["moved"]) for r in got) > 0, feature


def test_the_claim_about_the_benchmark_arm_is_true_of_that_code():
    said = (ROOT / "analysis" / "db5" / "features.py").read_text()
    assert "present = tuple(c.id for c in model) if whole else (subject,)" \
        in said
    assert "own_copies" not in said
    assert "no assembly declaration and no polymer sequence" in FLAT


def test_the_free_side_is_reported_as_a_rule_agreeing_with_itself():
    got = line("antigens whose free keep set the entity rule reproduces")
    assert int(got[0]) == len(PER)
    assert int(got[2]) == len(PER)
    assert "agreement of a rule with itself and not evidence about either " \
        "rule" in FLAT


def test_the_report_names_what_it_cannot_count_and_recomputes_nothing():
    assert "the per-antigen feature table and the per-entry table it is " \
        "built from, are not in this container" in FLAT
    assert "no figure here is extrapolated to it" in FLAT
    assert "This is a count of a population, not a re-estimate." in FLAT
