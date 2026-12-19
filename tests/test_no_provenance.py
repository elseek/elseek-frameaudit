# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""No tool writes its own provenance into a figure of this work.

A drawing written here carries its author and nothing else. Two kinds of
marking arrive without being asked for and are refused.

The first is a content credential: a signed manifest, carried in a PNG's
`caBX` chunk, that records which program produced or last handled the
file and who vouches for that record. A manifest of this kind is added by
the path a file travels, not by the code that drew it, so a figure can
acquire one between being drawn and being filed. It says nothing about
the measurement and it names a party that took no part in it.

The second is the raster writer naming itself and its own version. That
ties the bytes of a figure to whichever version of the drawing library
happened to run, so the same checkout drawn on another machine differs in
a header while every pixel agrees. `palette.save` and `display/supp.py`
both tell the writer to leave it out; this test is what keeps a figure
that was written another way from being filed.

The check covers the working tree and every object in the store, because
a file can be replaced in the tree and its bytes go on living in the
object that held it.
"""

import struct
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

#: What a chunk may not be, and what it would mean if it were.
REFUSED = {
    b"caBX": "a signed content-credential manifest",
}
#: A text chunk whose keyword is refused, for the reason given above.
REFUSED_TEXT = {
    b"Software": "the name and version of the program that wrote the file",
}


def chunks(data):
    """Each chunk of a PNG as (keyword or kind, length), in file order."""
    if not data.startswith(b"\x89PNG\r\n\x1a\n"):
        return
    i = 8
    while i + 8 <= len(data):
        length = struct.unpack(">I", data[i:i + 4])[0]
        kind = data[i + 4:i + 8]
        if i + 12 + length > len(data):
            return
        keyword = (data[i + 8:i + 8 + length].split(b"\x00")[0]
                   if kind in (b"tEXt", b"iTXt") else None)
        yield kind, keyword
        i += 12 + length


def complaint(data):
    """What is wrong with this file's chunks, or None."""
    for kind, keyword in chunks(data):
        if kind in REFUSED:
            return f"{kind.decode()}: {REFUSED[kind]}"
        if keyword in REFUSED_TEXT:
            return f"tEXt {keyword.decode()}: {REFUSED_TEXT[keyword]}"
    return None


def tracked_drawings():
    out = subprocess.run(["git", "ls-files", "-z", "*.png"], cwd=ROOT,
                         capture_output=True, text=True, check=True).stdout
    return [p for p in out.split("\0") if p]


def every_blob():
    """Each blob in the store, as (name, bytes).

    One `--batch` stream rather than a process for each object: the store
    holds thousands, and a drawing is only a few hundred of them.
    """
    listing = subprocess.run(
        ["git", "cat-file", "--batch-all-objects",
         "--batch-check=%(objectname) %(objecttype)"],
        cwd=ROOT, capture_output=True, text=True, check=True).stdout
    names = [line.split()[0] for line in listing.splitlines()
             if line.endswith(" blob")]
    stream = subprocess.run(["git", "cat-file", "--batch"], cwd=ROOT,
                            input="\n".join(names).encode(),
                            capture_output=True, check=True).stdout
    at = 0
    for name in names:
        head = stream.index(b"\n", at)
        size = int(stream[at:head].split()[2])
        start = head + 1
        yield name, stream[start:start + size]
        at = start + size + 1


@pytest.mark.parametrize("name", tracked_drawings())
def test_a_filed_drawing_carries_no_tool_provenance(name):
    said = complaint((ROOT / name).read_bytes())
    assert said is None, f"{name} carries {said}"


def test_no_object_in_the_store_carries_tool_provenance():
    bad = []
    for name, data in every_blob():
        said = complaint(data)
        if said is not None:
            bad.append(f"{name} carries {said}")
    assert not bad, "\n".join(bad)
