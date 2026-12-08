# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The machine-readable table must carry what the prose claims is reported.

Shielding, measured exposure and the drift penalty are computed for every
candidate and described in the methods paragraph as reported beside the score.
A column the prose names and the table omits cannot be checked by a reader,
so these tests pin the columns and the one distinction that matters in them:
an unmodelled residue is blank, not zero.
"""
from pathlib import Path
from types import SimpleNamespace as NS

from episieve import report as report_mod
from episieve.score import ScoredEpitope


def _epitope(**kw) -> ScoredEpitope:
    base = dict(
        virus="sars2", virus_name="SARS-CoV-2", gene="S", antigen_name="Spike",
        role="surface", reference="YP_009724390.1", start=10, end=19,
        peptide="ABCDEFGHIK", composite=0.8, components={}, zone="ectodomain",
        conservation=0.9, identity=0.95, combined_z=1.2,
        n_methods_supporting=3, hydropathy=-0.5, hydropathy_penalty=1.0,
    )
    base.update(kw)
    return ScoredEpitope(**base)


def _run(epitopes):
    return NS(virus=NS(key="sars2"), antigen=NS(gene="S"), epitopes=epitopes,
              developability=None, selfsim=None)


def _table(tmp_path: Path, epitopes):
    path = tmp_path / "epitopes.tsv"
    report_mod.write_epitope_table([_run(epitopes)], path)
    lines = path.read_text().rstrip("\n").split("\n")
    header = lines[0].split("\t")
    return [dict(zip(header, row.split("\t"))) for row in lines[1:]]


def test_glycan_and_exposure_columns_are_written(tmp_path):
    rows = _table(tmp_path, [_epitope(
        rsa=0.42, protrusion=1.7, accessibility_source="structure:7DWY",
        glycan_shielding=0.25, n_sequons=2, n_sequons_annotated=1,
        glycan_penalty=0.9, drift=0.03, drift_penalty=0.97)])
    assert rows[0]["rsa"] == "0.420"
    assert rows[0]["protrusion"] == "1.700"
    assert rows[0]["accessibility_source"] == "structure:7DWY"
    assert rows[0]["glycan_shielding"] == "0.250"
    assert rows[0]["n_sequons"] == "2"
    assert rows[0]["n_sequons_annotated"] == "1"
    assert rows[0]["glycan_penalty"] == "0.900"
    assert rows[0]["drift"] == "0.0300"
    assert rows[0]["drift_penalty"] == "0.970"


def test_unmodelled_exposure_is_blank_not_zero(tmp_path):
    """A residue with no coordinates must not read as measured and buried."""
    rows = _table(tmp_path, [_epitope(rsa=None, protrusion=None)])
    assert rows[0]["rsa"] == ""
    assert rows[0]["protrusion"] == ""


def test_annotated_sequons_never_exceed_the_sequons_counted(tmp_path):
    rows = _table(tmp_path, [_epitope(n_sequons=3, n_sequons_annotated=3)])
    assert int(rows[0]["n_sequons_annotated"]) <= int(rows[0]["n_sequons"])
