# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The command line, end to end and offline.

Every other test module exercises one module. These run the entry point the way
a user runs it, because that is the only way to catch a flag that no longer
reaches its destination, a writer that raises on a run with no structure, and a
report that cannot be rendered, none of which a unit test sees.

The `--fasta` route is used because it needs no network: no sequence harvest,
no PDBe, no IEDB and no MHC prediction.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from episieve import cli

# The first 160 residues of the SARS-CoV-2 spike reference YP_009724390.1: the
# signal peptide and the start of the N-terminal domain. Real sequence rather
# than a random one, because the propensity windows and the topology heuristic
# both behave differently on a composition no protein has.
FRAGMENT = (
    "MFVFLVLLPLVSSQCVNLTTRTQLPPAYTNSFTRGVYYPDKVFRSSVLHSTQDLFLPFFS"
    "NVTWFHAIHVSGTNGTKRFDNPVLPFNDGVYFASTEKSNIIRGWIFGTTLDSKTQSLLIV"
    "NNATNVVIKVCEFQFCNDPFLGVYYHKNNKSWMESEFRVY"
)

# One substitution each, at spread-out positions, so the conservation track is
# not uniformly 1.0 and the identity column has something to report.
VARIANTS = {"s1": 30, "s2": 61, "s3": 95, "s4": 118, "s5": 140}


def _fasta(tmp_path: Path) -> Path:
    lines = [f">YP_009724390.1 spike fragment\n{FRAGMENT}\n"]
    for name, pos in VARIANTS.items():
        seq = FRAGMENT[:pos] + ("A" if FRAGMENT[pos] != "A" else "G") + FRAGMENT[pos + 1:]
        lines.append(f">{name} variant\n{seq}\n")
    path = tmp_path / "antigen.fasta"
    path.write_text("".join(lines))
    return path


def _run(tmp_path: Path, *extra: str) -> tuple[int, Path]:
    tmp_path.mkdir(parents=True, exist_ok=True)
    out = tmp_path / "out"
    argv = ["screen", "--fasta", str(_fasta(tmp_path)), "--out", str(out),
            "--no-structure", "--no-topology-filter", "--no-figures",
            "--percentile", "60", "--quiet", *extra]
    return cli.main(argv), out


def test_a_fasta_run_writes_every_output(tmp_path):
    code, out = _run(tmp_path)
    assert code == 0
    for name in ("epitopes.tsv", "antigens.tsv", "patches.tsv",
                 "candidate_peptides.fasta", "report.html", "methods.txt"):
        assert (out / name).exists(), name
    assert (out / "tracks").is_dir()
    assert (out / "report.html").stat().st_size > 2000
    page = (out / "report.html").read_text()
    assert "YP_009724390.1" in page
    # The page names its author in the head as well as in the visible
    # sub-line, so a file served or saved on its own still carries it.
    assert "<meta name='author' content='Kwangkook Lee'>" in page


def test_the_epitope_table_has_rows_and_a_full_header(tmp_path):
    _, out = _run(tmp_path)
    lines = (out / "epitopes.tsv").read_text().splitlines()
    assert len(lines) > 1
    header = lines[0].split("\t")
    assert header == cli.report_mod.EPITOPE_COLUMNS
    assert all(len(line.split("\t")) == len(header) for line in lines[1:])


def test_reported_peptides_are_positions_of_the_first_record(tmp_path):
    # The frame a user reads against. A candidate must be the substring of the
    # reference that its own start and end name, or every number in the table
    # points somewhere else.
    _, out = _run(tmp_path)
    lines = (out / "epitopes.tsv").read_text().splitlines()
    idx = {name: i for i, name in enumerate(lines[0].split("\t"))}
    for line in lines[1:]:
        f = line.split("\t")
        start, end = int(f[idx["start"]]), int(f[idx["end"]])
        assert f[idx["peptide"]] == FRAGMENT[start - 1:end]
        assert f[idx["reference"]] == "YP_009724390.1"


def test_the_track_file_covers_every_residue(tmp_path):
    _, out = _run(tmp_path)
    track = next((out / "tracks").iterdir())
    lines = track.read_text().splitlines()
    assert len(lines) == len(FRAGMENT) + 1
    assert lines[1].split("\t")[:2] == ["1", FRAGMENT[0]]


def test_the_methods_paragraph_names_the_run(tmp_path):
    _, out = _run(tmp_path)
    text = (out / "methods.txt").read_text()
    assert "YP_009724390.1" in text or "user input" in text
    assert len(text.split()) > 60


def test_a_conservation_floor_can_empty_the_shortlist_without_failing(tmp_path):
    # A floor no candidate meets must leave a run that still reports, because a
    # filter that removes everything is an answer, not a crash.
    code, out = _run(tmp_path, "--min-conservation", "1.1")
    assert code == 0
    assert len((out / "epitopes.tsv").read_text().splitlines()) == 1


def test_screen_without_a_target_is_a_usage_error(tmp_path, capsys):
    assert cli.main(["screen", "--out", str(tmp_path / "x")]) == 2
    assert "--viruses or --fasta" in capsys.readouterr().err


def test_an_unknown_virus_key_is_reported_not_raised(tmp_path, capsys):
    assert cli.main(["screen", "--viruses", "notavirus",
                     "--out", str(tmp_path / "x")]) == 2
    assert "notavirus" in capsys.readouterr().err


def test_list_names_the_catalogue(capsys):
    assert cli.main(["list"]) == 0
    text = capsys.readouterr().out
    assert "sars2" in text and "flua" in text


def test_an_empty_fasta_is_reported_not_raised(tmp_path):
    path = tmp_path / "empty.fasta"
    path.write_text("")
    with pytest.raises(SystemExit):
        cli.main(["screen", "--fasta", str(path), "--out", str(tmp_path / "x")])


# --- flags with an observable effect ---------------------------------------

def _peptides(out: Path) -> list[str]:
    lines = (out / "epitopes.tsv").read_text().splitlines()
    idx = lines[0].split("\t").index("peptide")
    return [line.split("\t")[idx] for line in lines[1:]]


def test_length_bounds_are_obeyed(tmp_path):
    _, out = _run(tmp_path, "--min-length", "12", "--max-length", "16")
    peptides = _peptides(out)
    assert peptides
    assert all(12 <= len(p) <= 16 for p in peptides)


def test_a_stricter_percentile_shortlists_less(tmp_path):
    loose = _peptides(_run(tmp_path / "loose", "--percentile", "50")[1])
    tight = _peptides(_run(tmp_path / "tight", "--percentile", "90")[1])
    assert sum(len(p) for p in tight) < sum(len(p) for p in loose)


def test_an_option_that_cannot_apply_is_reported(tmp_path):
    # --avoid-escape needs an accession to query IEDB with. On a supplied
    # sequence it cannot run, and silence would read as "no escape sites here".
    _, out = _run(tmp_path, "--avoid-escape")
    assert "--avoid-escape" in (out / "report.html").read_text()


def test_the_methods_paragraph_records_the_alignment_actually_used(tmp_path):
    _, out = _run(tmp_path, "--align", "pairwise")
    assert "reference-anchored pairwise" in (out / "methods.txt").read_text()


def test_developability_can_be_switched_off(tmp_path):
    with_dev = (_run(tmp_path / "on")[1] / "epitopes.tsv").read_text()
    without = (_run(tmp_path / "off", "--no-developability")[1] / "epitopes.tsv").read_text()
    idx = with_dev.splitlines()[0].split("\t").index("gravy")
    assert any(row.split("\t")[idx] for row in with_dev.splitlines()[1:])
    assert not any(row.split("\t")[idx] for row in without.splitlines()[1:])


# --------------------------------------------------------------------------
# The predicted tier's flags have to reach the config, not just parse.
# --------------------------------------------------------------------------

def _config(*extra: str):
    """The RunConfig the screen parser actually builds for these arguments."""
    parser = cli.build_parser()
    args = parser.parse_args(
        ["screen", "--viruses", "sars2", "--out", "x", *extra])
    return cli._config_from_args(args)


def test_the_predicted_tier_is_off_unless_it_is_asked_for():
    """A prediction is evidence of a different kind, so it is opt-in.

    This is the one default in the structural stack whose value changes what
    kind of claim the output makes, so it is pinned by a test rather than
    left to whoever edits RunConfig next.
    """
    assert _config().use_predicted is False
    assert _config("--predicted-structure").use_predicted is True


def test_the_confidence_floor_reaches_the_config():
    assert _config().min_plddt == 70.0
    assert _config("--min-plddt", "85").min_plddt == 85.0


def test_the_benchmark_parser_takes_the_same_two_flags():
    """Measuring the tier means being able to turn it on where it is measured."""
    parser = cli.build_parser()
    args = parser.parse_args(
        ["benchmark", "--viruses", "sars2", "--predicted-structure",
         "--min-plddt", "60"])
    assert args.predicted_structure is True
    assert args.min_plddt == 60.0


def test_calibrate_defaults_to_the_whole_catalogue():
    """The calibration's value is the set it covers, so the default is all of it.

    A figure quoted from two antigens is an anecdote. The command exists to
    reproduce a median over everything that can referee the comparison, so
    restricting the set has to be the explicit choice.
    """
    args = cli.build_parser().parse_args(["calibrate"])
    assert args.viruses == ["broad"]
    assert set(cli.PANELS["broad"]) == set(cli.VIRUSES)
    assert args.genes is None
    assert args.burial is False
    assert args.min_plddt == 70.0


def test_calibrate_takes_a_narrower_set_and_the_burial_split():
    args = cli.build_parser().parse_args(
        ["calibrate", "--viruses", "sars2", "flua", "--genes", "S", "HA",
         "--burial", "--min-plddt", "90"])
    assert args.viruses == ["sars2", "flua"]
    assert args.genes == ["S", "HA"]
    assert args.burial is True
    assert args.min_plddt == 90.0


def test_calibrate_measures_the_predicted_tier_unless_told_otherwise():
    """Three substitutions can be measured; the default is the newest one.

    The transfer and control tiers were calibrated before they shipped and
    their figures have not moved since, so the tier a reader is most likely to
    be checking is the predicted one.
    """
    assert cli.build_parser().parse_args(["calibrate"]).tier == "predicted"
    for tier in ("transfer", "control"):
        args = cli.build_parser().parse_args(["calibrate", "--tier", tier])
        assert args.tier == tier
