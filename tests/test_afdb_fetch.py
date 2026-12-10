# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""What was fetched for the third coordinate frame, and what was not.

The inventory is one line per antigen of the committed subset, obtained or
not, and the report's figures are means over it. Both are checked against
each other and against the committed table the accessions come from, so a
count in the report cannot drift from the file it counts, and the set cannot
quietly become a different set.

Nothing here reaches the network. The inventory is the record of the run
that did, and the report is remade from it.
"""
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from episieve import predicted                                   # noqa: E402

FEAT = ROOT / "analysis" / "feat"
REPORT = (FEAT / "afdb_fetch.txt").read_text()
FLAT = " ".join(REPORT.split())


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


fetch = load("afdb_fetch", "analysis/feat/afdb_fetch.py")
ROWS = fetch.replay(FEAT / "afdb_inventory.tsv")
GOT = [r for r in ROWS if r["status"] == "obtained"]


def test_the_inventory_is_the_committed_subset_once_each():
    asked = fetch.accessions()
    assert len(asked) == 389
    assert [r["accession"] for r in ROWS] == asked
    assert len({r["accession"] for r in ROWS}) == len(ROWS)
    assert {r["status"] for r in ROWS} <= {"obtained", "metadata_only",
                                           "no_coordinates", "no_metadata"}


def test_the_counts_in_the_report_are_the_counts_in_the_inventory():
    assert f"asked for                       {len(ROWS)}" in REPORT
    assert f"obtained                        {len(GOT)}" in REPORT
    missing = len(ROWS) - len(GOT)
    assert f"{missing} the database serves no entry for this accession" \
        in FLAT
    assert len([r for r in ROWS if r["status"] == "no_metadata"]) == missing


def test_every_obtained_row_carries_the_figures_the_frame_is_read_at():
    for row in GOT:
        assert row["entry_id"].startswith("AF-")
        assert int(row["version"]) >= 1
        assert int(row["residues"]) > 0
        assert int(row["cif_bytes"]) > 1000
        assert 0.0 < float(row["mean_plddt"]) <= 100.0
        for _, band in fetch.BANDS:
            assert 0.0 <= float(row[band.replace(" ", "_")]) <= 1.0


def test_the_mean_and_the_quartiles_are_means_over_the_inventory():
    values = [float(r["mean_plddt"]) for r in GOT]
    mean = sum(values) / len(values)
    assert f"mean pLDDT over the models obtained    {mean:.2f}" in REPORT
    q = fetch.quantiles(values)
    assert (f"its quartiles    min {q['min']:.2f}  q1 {q['q1']:.2f}  "
            f"median {q['median']:.2f}  q3 {q['q3']:.2f}  "
            f"max {q['max']:.2f}") in REPORT
    for _, band in fetch.BANDS:
        key = band.replace(" ", "_")
        share = sum(float(r[key]) for r in GOT) / len(GOT)
        assert f"{band:<12}{share:>8.3f}" in REPORT


def test_the_excluded_count_is_read_at_the_floor_the_code_carries():
    assert fetch.CONFIDENT_EDGE == predicted.MIN_GLOBAL_PLDDT
    low = len([r for r in GOT
               if float(r["mean_plddt"]) < fetch.CONFIDENT_EDGE])
    assert f"models whose mean does not reach the confident band  {low:>5}" \
        in REPORT
    assert "Those are the ones the design excludes" in FLAT
    assert "They are fetched and listed all the same." in FLAT


def test_the_four_fractions_are_reported_as_given_and_not_renormalised():
    span = [sum(float(r[b.replace(" ", "_")]) for _, b in fetch.BANDS)
            for r in GOT]
    assert (f"the four fractions sum to between {min(span):.3f} and "
            f"{max(span):.3f}") in FLAT
    assert "are not renormalised" in FLAT


def test_the_bands_are_the_database_fields_and_the_source_is_named():
    assert [field for field, _ in fetch.BANDS] == [
        "fractionPlddtVeryHigh", "fractionPlddtConfident",
        "fractionPlddtLow", "fractionPlddtVeryLow"]
    for mark in ("doi:10.1093/nar/gkab1061", "PMID 34791371", "PMC8728224"):
        assert mark in REPORT


def test_a_refusal_would_be_recorded_as_a_refusal():
    """The reason a run writes is grouped into one phrase per cause.

    A policy denial has to read as a refusal, because the rule is that a
    refusal is recorded and no other host is tried. Checked on the
    function rather than on a run, since no run here was refused.
    """
    assert fetch.plain("... 404 Client Error: Not Found for url: x") == \
        "the database serves no entry for this accession"
    assert fetch.plain("... 403 Client Error") == \
        "the host refused the request, recorded as a refusal"
    assert fetch.plain("... 407 Proxy Authentication Required") == \
        "the host refused the request, recorded as a refusal"
    assert "no mirror, proxy or other host is tried" in \
        " ".join(fetch.__doc__.split())


def test_the_report_says_nothing_is_excluded_or_measured_at_this_step():
    assert "Nothing is excluded at this step" in FLAT
    assert "Nothing here is measured." in FLAT
    assert "A model is one chain." in FLAT


def test_the_models_are_not_all_of_one_pipeline_and_the_report_says_so():
    """What the database served, counted by pipeline and by depositor.

    The frame is named for a prediction, and the database serves
    predictions of more than one kind under one API keyed on the same
    accessions. The composition is a fact about what was obtained, so it
    is in the record and in the report; nothing is excluded for it,
    because the design excludes an antigen by the published confidence
    bands and by the floors in the code, and by nothing else.
    """
    pipelines, depositors = {}, {}
    for row in GOT:
        pipelines[row["tool"]] = pipelines.get(row["tool"], 0) + 1
        depositors[row["provider"]] = depositors.get(row["provider"], 0) + 1
    assert len(pipelines) > 1 and len(depositors) > 1
    for name, n in pipelines.items():
        assert f"pipeline  {n:>5}  {name}" in REPORT
    for name, n in depositors.items():
        assert f"depositor {n:>5}  {name}" in REPORT
    assert "the composition is what it gave and not a choice made here" \
        in FLAT
    # An entry id carries the accession only where the database's own
    # pipeline made it; the others are keyed on their own identifier.
    own = [r for r in GOT if r["accession"] in r["entry_id"]]
    assert len(own) == len([r for r in GOT if r["provider"] == "GDM"])
    assert len(own) < len(GOT)
