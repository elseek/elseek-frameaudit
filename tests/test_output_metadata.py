# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""A file written by a run names its author in its own metadata.

Figures are detached from the directory they were written in as soon as they
are dropped into a manuscript or a slide, and a page is served on its own, so
the author has to travel inside the file rather than beside it. The keys the
writers accept are not interchangeable, and a key a writer does not know is
either dropped in silence or raised on, so the round trip is tested against a
real file rather than the mapping alone.
"""
from pathlib import Path

import pytest

from episieve import __author__
from episieve import report as report_mod


def test_each_written_format_has_the_key_its_writer_accepts():
    assert report_mod.file_metadata(Path("f.png")) == {"Author": __author__}
    assert report_mod.file_metadata(Path("f.pdf")) == {"Author": __author__}
    # Dublin Core, which is what the SVG writer validates against.
    assert report_mod.file_metadata(Path("f.svg")) == {"Creator": __author__}
    assert report_mod.file_metadata(Path("f.PNG")) == {"Author": __author__}


def test_a_format_with_no_metadata_is_given_none():
    # Not an empty mapping: a writer that does not take the keyword raises on
    # it, so the caller has to be able to leave it out.
    assert report_mod.file_metadata(Path("f.tsv")) == {}
    assert report_mod.file_metadata(Path("f.jpg")) == {}


def test_the_author_survives_the_round_trip_into_a_png(tmp_path):
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = tmp_path / "figure.png"
    fig = plt.figure(figsize=(1, 1))
    fig.savefig(path, metadata=report_mod.file_metadata(path))
    plt.close(fig)

    png = pytest.importorskip("PIL.Image",
                              reason="Pillow reads the tEXt chunk")
    with png.open(path) as img:
        assert img.text.get("Author") == __author__
