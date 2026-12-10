# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The guard that keeps the wrong ScanNet model out of the measurement.

The point of `analysis/rescore/scannet.py` is that a run which loads anything
but the protein-antibody model fails instead of returning a number. These
tests put that claim under the conditions it is meant to catch: a mapping
that points the epitope mode at another network, a mapping that points every
mode at the same one, a model folder missing a file, a log that names the
wrong network, and an output file with somebody else's header.
"""
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis" / "rescore"))

import scannet                                                 # noqa: E402

#: The mapping as the distributed prediction script writes it.
REAL = """
interface_model_name_MSA = 'ScanNet_interface'
interface_model_MSA = 'ScanNet_PPI'

interface_model_name_noMSA = 'ScanNet_interface_noMSA'
interface_model_noMSA = 'ScanNet_PPI_noMSA'

epitope_model_name_MSA = 'ScanNet_epitope'
epitope_model_MSA = ['ScanNet_PAI_%s'%index for index in range(5)]

epitope_model_name_noMSA = 'ScanNet_epitope_noMSA'
epitope_model_noMSA = ['ScanNet_PAI_noMSA_%s'%index for index in range(5)]

idp_model_noMSA = ['ScanNet_PIDPI_noMSA_%s'%index for index in range(5)]

default_model = interface_model_MSA
"""


def write(tmp_path, source, name="predict_bindingsites.py"):
    path = tmp_path / name
    path.write_text(source)
    return path


def models_on_disk(tmp_path, names):
    folder = tmp_path / "models"
    folder.mkdir(exist_ok=True)
    for name in names:
        for suffix in scannet.SUFFIXES:
            (folder / f"{name}{suffix}").write_bytes(name.encode())
    return folder


def test_the_real_mapping_resolves_to_the_antibody_folds(tmp_path):
    names = scannet.epitope_models(write(tmp_path, REAL))
    assert names == tuple(f"ScanNet_PAI_noMSA_{index}" for index in range(5))


def test_a_mode_pointed_at_the_protein_protein_model_is_refused(tmp_path):
    source = REAL.replace(
        "epitope_model_noMSA = ['ScanNet_PAI_noMSA_%s'%index for index in range(5)]",
        "epitope_model_noMSA = 'ScanNet_PPI_noMSA'")
    with pytest.raises(scannet.WrongModel, match="begins ScanNet_PAI"):
        scannet.epitope_models(write(tmp_path, source))


def test_one_wrong_fold_among_the_right_ones_is_refused(tmp_path):
    source = REAL.replace(
        "epitope_model_noMSA = ['ScanNet_PAI_noMSA_%s'%index for index in range(5)]",
        "epitope_model_noMSA = ['ScanNet_PAI_noMSA_0', 'ScanNet_PIDPI_noMSA_1']")
    with pytest.raises(scannet.WrongModel, match="ScanNet_PIDPI_noMSA_1"):
        scannet.epitope_models(write(tmp_path, source))


def test_a_mapping_that_does_not_separate_the_modes_is_refused(tmp_path):
    source = REAL.replace("interface_model_noMSA = 'ScanNet_PPI_noMSA'",
                          "interface_model_noMSA = 'ScanNet_PAI_noMSA_0'")
    with pytest.raises(scannet.WrongModel, match="does not distinguish"):
        scannet.epitope_models(write(tmp_path, source))


def test_a_source_without_the_mapping_is_refused(tmp_path):
    with pytest.raises(scannet.WrongModel, match="assigns no"):
        scannet.epitope_models(write(tmp_path, "x = 1\n"))


def test_a_mapping_assigned_twice_is_refused(tmp_path):
    source = REAL + "\nepitope_model_noMSA = ['ScanNet_PPI_noMSA']\n"
    with pytest.raises(scannet.WrongModel, match="more than once"):
        scannet.epitope_models(write(tmp_path, source))


def test_an_unreadable_script_is_refused(tmp_path):
    with pytest.raises(scannet.WrongModel, match="not readable"):
        scannet.read_mapping(tmp_path / "absent.py", scannet.MODE_VARIABLE)


def test_the_prepared_folder_holds_the_named_models_and_nothing_else(tmp_path):
    names = tuple(f"ScanNet_PAI_noMSA_{index}" for index in range(5))
    source = models_on_disk(tmp_path, names + ("ScanNet_PPI_noMSA",
                                               "ScanNet_PIDPI_noMSA_0"))
    files = scannet.prepare_model_folder(source, names, tmp_path / "run")
    present = sorted(item.name for item in (tmp_path / "run").iterdir())
    assert present == sorted(f"{name}{suffix}" for name in names
                             for suffix in scannet.SUFFIXES)
    assert not any("PPI" in name or "PIDPI" in name for name in present)
    assert len(files) == len(names) * len(scannet.SUFFIXES)
    assert all(len(record["sha256"]) == 64 for record in files)


def test_a_missing_model_file_is_refused(tmp_path):
    source = models_on_disk(tmp_path, ("ScanNet_PAI_noMSA_0",))
    (source / "ScanNet_PAI_noMSA_0.data").unlink()
    with pytest.raises(scannet.WrongModel, match="is missing"):
        scannet.prepare_model_folder(source, ("ScanNet_PAI_noMSA_0",),
                                     tmp_path / "run")


def test_the_prepared_folder_is_rebuilt_rather_than_added_to(tmp_path):
    names = ("ScanNet_PAI_noMSA_0",)
    source = models_on_disk(tmp_path, names)
    run = tmp_path / "run"
    run.mkdir()
    (run / "ScanNet_PPI_noMSA.h5").write_bytes(b"left over")
    scannet.prepare_model_folder(source, names, run)
    assert not (run / "ScanNet_PPI_noMSA.h5").exists()


def test_the_command_carries_the_mode_and_the_alignment_free_flag(tmp_path):
    built = scannet.argv(tmp_path / "predict_bindingsites.py",
                         "/x/y.pdb_A", tmp_path / "predictions")
    assert "--mode" in built
    assert built[built.index("--mode") + 1] == "epitope"
    assert "--noMSA" in built and "--pdb" in built
    assert "--assembly" not in built


def test_the_command_line_offers_no_way_to_change_the_mode():
    offered = {option for action in scannet.parser()._actions
               for option in action.option_strings}
    assert offered
    assert not any("mode" in option for option in offered)
    assert not any("model" in option for option in offered)
    assert scannet.MODE == "epitope"


def test_a_log_naming_the_wrong_network_is_refused():
    with pytest.raises(scannet.WrongModel, match="ScanNet_interface"):
        scannet.check_log("Loading model ScanNet_interface_noMSA\n")
    with pytest.raises(scannet.WrongModel, match="ScanNet_idp"):
        scannet.check_log("Loading model ScanNet_idp_noMSA\n")


def test_a_log_naming_no_network_is_refused():
    with pytest.raises(scannet.WrongModel, match="did not say"):
        scannet.check_log("Predicting binding sites from pdb structures\n")


def test_a_log_naming_the_antibody_network_passes():
    lines = scannet.check_log("something\nLoading model ScanNet_epitope_noMSA\n")
    assert lines == ["Loading model ScanNet_epitope_noMSA"]


def test_the_wrong_output_header_is_refused(tmp_path):
    path = tmp_path / "predictions_x.csv"
    path.write_text("Model,Chain,Residue Index,Sequence,Output 0\n")
    with pytest.raises(scannet.WrongModel, match="not the one"):
        scannet.check_header(path)
    assert scannet.check_header(
        write(tmp_path, scannet.EXPECTED_HEADER + "\n", "good.csv")
    ) == scannet.EXPECTED_HEADER


def test_a_missing_output_file_is_refused(tmp_path):
    with pytest.raises(scannet.WrongModel, match="wrote no per-residue file"):
        scannet.check_header(tmp_path / "absent.csv")


def test_the_checks_run_and_record_without_the_tool_installed(tmp_path):
    checkout = tmp_path / "ScanNet"
    checkout.mkdir()
    write(checkout, REAL)
    names = tuple(f"ScanNet_PAI_noMSA_{index}" for index in range(5))
    models_on_disk(checkout, names + ("ScanNet_PPI_noMSA",))
    pdb = tmp_path / "antigen.pdb"
    pdb.write_text("ATOM\n")
    out = tmp_path / "out"
    code = scannet.main(["--scannet", str(checkout), "--pdb", str(pdb),
                         "--chain", "A", "--out", str(out), "--checks-only"])
    assert code == 0
    record = json.loads((out / "scannet_record.json").read_text())
    assert record["mode"] == "epitope"
    assert record["models"] == list(names)
    assert record["executed"] is False
    assert all(entry["file"].startswith("ScanNet_PAI")
               for entry in record["model_files"])
    assert "--mode" in record["command"]
    assert record["chain"] == "A"


def test_the_query_names_the_chain_the_way_the_tool_does(tmp_path):
    pdb = tmp_path / "antigen.pdb"
    pdb.write_text("ATOM\n")
    assert scannet.query_name(pdb, "B").endswith("antigen.pdb_B")
