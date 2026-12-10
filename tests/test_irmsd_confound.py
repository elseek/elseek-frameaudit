# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The confounder check against how far each structure moves on binding.

Three things are pinned. The band edges are the benchmark's own and are
quoted from the publication that sets them, so an edge cannot drift into
a threshold of ours. The figures the report prints on the whole set and
inside the benchmark's own classes are the committed ones, read back from
the committed table and from the document that carries the class table,
so the new report cannot quietly disagree with what is already published
here. And the report forms no p value, because what it is is a
confounder check.

The correlation itself is pinned on the subject alone. It is a
resampling interval at a fixed seed, so it is reproducible, but each
column costs a second of processor time and eleven features times three
columns is not a test.
"""
import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


irmsd = load("irmsd_confound", "analysis/db5/irmsd_confound.py")
score = load("db5_score_for_irmsd", "analysis/db5/score.py")
REPORT = (ROOT / "analysis" / "db5" / "irmsd_confound.txt").read_text()
TABLES = (ROOT / "analysis" / "db5" / "db5_tables.txt").read_text()
BENCHMARK = (ROOT / "docs" / "BENCHMARK.md").read_text()
FLAT = " ".join(REPORT.split())


def records(feature):
    gains, aucs = irmsd.tables(ROOT / "analysis/db5/db5_increments.tsv.gz",
                               ROOT / "analysis/db5/db5_secondary.tsv.gz")
    return irmsd.per_case(feature, gains, aucs)


def test_the_band_edges_are_the_two_the_quoted_sentence_names():
    quoted = [s for s in irmsd.SOURCE if "considered difficult" in s]
    assert len(quoted) == 1
    assert "I-RMSD > 2.2 A" in quoted[0]
    assert "I-RMSD < 1.5 A" in quoted[0]
    assert [low for _, low, _ in irmsd.BANDS] == [None, 1.5, 2.2]
    assert [high for _, _, high in irmsd.BANDS] == [1.5, 2.2, None]


def test_a_case_falls_in_the_band_its_displacement_puts_it_in():
    assert irmsd.band_of(0.29) == "below 1.5 A"
    assert irmsd.band_of(1.49) == "below 1.5 A"
    assert irmsd.band_of(1.5) == "1.5 to 2.2 A"
    assert irmsd.band_of(2.19) == "1.5 to 2.2 A"
    assert irmsd.band_of(2.2) == "above 2.2 A"
    assert irmsd.band_of(8.38) == "above 2.2 A"


def test_the_report_quotes_its_source_and_names_the_record():
    for mark in ("doi:10.1016/j.jmb.2015.07.016", "PMID 26231283",
                 "PMC4677049"):
        assert mark in FLAT
    for quoted in irmsd.SOURCE:
        assert " ".join(quoted.split()) in FLAT


def test_the_unit_is_the_case_and_the_drop_is_the_two_gains_subtracted():
    rows = records(irmsd.SUBJECT)
    assert len(rows) == 177
    assert len(records("cx")) == 180
    assert len({r["case"] for r in rows}) == len(rows)
    for row in rows:
        assert abs(row["drop"] - (row["bound"] - row["free"])) < 1e-12
        assert row["band"] == irmsd.band_of(row["irmsd"])


def test_the_whole_set_rows_are_the_committed_ones():
    block = TABLES[TABLES.index("== bound_single against free_single =="):]
    committed = {}
    for line in block.splitlines()[2:]:
        field = line.split()
        if len(field) < 6 or not line.startswith("  "):
            break
        committed[field[0]] = (field[1], field[2], field[3])
    assert committed["bfactor_z"] == ("+0.0829", "-0.0005", "+0.0833")
    for line in REPORT.splitlines():
        field = line.split()
        if len(field) == 10 and field[0] in committed:
            assert tuple(field[4:7]) == committed[field[0]]


def test_the_class_rows_are_the_ones_the_benchmark_document_carries():
    row = [l for l in BENCHMARK.splitlines()
           if l.startswith("| `bfactor_z` | +0.09")]
    assert len(row) == 1
    cells = [c.strip() for c in row[0].strip().strip("|").split("|")]
    assert [c.split()[0] for c in cells[1:]] == ["+0.0934", "+0.0628",
                                                 "+0.0698"]
    lines = REPORT.splitlines()
    start = lines.index("And inside the benchmark's own difficulty classes")
    at = lines.index(f"  {irmsd.SUBJECT}", start)
    got = {}
    for line in lines[at + 2:at + 5]:
        field = line.split()
        got[" ".join(field[:-9])] = field[-4]
    assert got == {"Rigid-body": "+0.0934", "Medium Difficulty": "+0.0628",
                   "Difficult": "+0.0698"}


def test_the_report_forms_no_p_value():
    assert "no p value is formed" in FLAT
    assert not re.search(r"\bp\s*[0-9]", REPORT)
    assert not re.search(r"\d\.\d+e[-+]\d", REPORT)
    assert " p " not in REPORT.replace("no p value", "")


def test_the_interval_is_the_one_the_resolution_check_uses():
    confound = irmsd.module_from("resolution",
                                 "analysis/feat/resolution_confound.py")
    assert confound.DRAWS == 2000 and confound.SEED == 17
    assert f"{confound.DRAWS} draws, seed {confound.SEED}" in FLAT


def test_the_correlation_on_the_subject_is_what_the_report_prints():
    got = irmsd.rank(records(irmsd.SUBJECT), "drop")
    assert got["n"] == 177
    printed = [l for l in REPORT.splitlines()
               if l.strip().startswith(irmsd.SUBJECT) and "[" in l]
    assert printed
    assert f"{got['rho']:+.3f}" in printed[0]
    assert f"{got['lo']:+.3f}" in printed[0]
    assert f"{got['hi']:+.3f}" in printed[0]


def test_the_cases_the_two_groupings_place_differently_are_counted():
    rows = records(irmsd.SUBJECT)
    counts = irmsd.agreement(rows)
    assert sum(counts.values()) == 6
    assert set(counts) == {("below 1.5 A", "Medium Difficulty")}
    assert "placed differently                             6" in REPORT


def test_the_two_paths_to_one_absolute_area_are_counted_not_asserted():
    """The denominators of both paths, computed from the committed tables.

    Two committed figures exist for the same absolute area, and they are
    the same estimator: the point estimate of the cluster mean is the mean
    of the case means, so the unit is the case in both. What differs is
    which cases each averages, and these counts are what say so. They are
    recomputed here rather than read out of the report, so a report that
    stated them wrongly would fail rather than be confirmed by itself.
    """
    gains, aucs = irmsd.tables(ROOT / "analysis/db5/db5_increments.tsv.gz",
                               ROOT / "analysis/db5/db5_secondary.tsv.gz")
    d = irmsd.denominators(irmsd.SUBJECT, gains, aucs)
    bound, free = irmsd.READING
    assert d["paired"] == 177
    assert d[bound]["own_cases"] == 178
    assert d[free]["own_cases"] == 179
    assert d[bound]["paired_cases"] == d[free]["paired_cases"] == 177
    assert d[bound]["paired_sides"] == 353
    assert d[free]["paired_sides"] == 328
    assert d["only"] == 25
    c = irmsd.denominators(irmsd.CONTROLS[0], gains, aucs)
    assert c["paired"] == 180
    for reading in irmsd.READING:
        assert c[reading]["own_cases"] == 180
        assert c[reading]["own_sides"] == c[reading]["paired_sides"] == 359


def test_the_report_says_which_of_the_two_is_the_one_to_carry():
    assert ("These areas are the paired ones, and they are the figures to "
            "carry wherever an absolute area is set beside a drop." in FLAT)
    assert "that table stays what the design declares it" in FLAT
    assert "What neither is: side-matched for the subject." in FLAT
    assert "the drop is not re-derived from the pair" in FLAT


def test_the_other_path_carries_the_same_decision():
    """Both ends of the split say the same thing, so neither can be met
    alone and read as the only figure there is."""
    benchmark = (ROOT / "docs" / "BENCHMARK.md").read_text()
    flat = " ".join(benchmark.split())
    assert ("**The paired figure is the one to carry wherever an absolute "
            "AUC is set beside the drop**" in flat)
    assert "0.3773 bound against 0.5655 free on that one denominator" in flat
    script = (ROOT / "analysis" / "db5" / "score.py").read_text()
    assert "the paired figures" in script
    assert "irmsd_confound.txt" in script


def test_the_unpaired_figures_are_the_committed_ones():
    """The figures named in the note are the ones the other table prints.

    Read from `db5_tables.txt` rather than restated, so that the note
    cannot come to describe a row that has changed.
    """
    row = [line for line in TABLES.splitlines()
           if line.strip().startswith("bfactor_z")
           and line.strip().endswith("178")]
    assert len(row) == 1
    field = row[0].split()
    assert field[1] == "0.3772" and field[2] == "0.5650"
