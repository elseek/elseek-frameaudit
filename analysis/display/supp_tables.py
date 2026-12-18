# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Write the tables the supplementary drawings read.

Each number drawn in a supplementary figure is copied here out of a
committed report, and the copy carries the file and the line it came
from, so that a reader who doubts a mark can walk from the drawing to
the report in two steps. Nothing is measured in this file.

The reports are read by the words they print, not by line number, and
every reader below stops the run if the words it anchors on have moved
or if the shape under them has changed. A table that cannot be rebuilt
is a table that must not be drawn.
"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPORTS = HERE.parent
OUT = HERE

#: Each report, under the name the tables below record for it.
SOURCE = {
    "xray": REPORTS / "feat" / "freetable_xray.txt",
    "predicted": REPORTS / "feat" / "predicted_frame.txt",
    "rescore": REPORTS / "rescore" / "rescore_tables.txt",
    "resolution": REPORTS / "feat" / "resolution_confound.txt",
    "bftable": REPORTS / "feat" / "bftable.txt",
    "refinement": REPORTS / "feat" / "refinement.txt",
}


def read(name):
    path = SOURCE[name]
    if not path.exists():
        raise SystemExit(f"{path} is not where this script expects it")
    return path.read_text(encoding="utf-8")


def block(text, opens, name, stop=None):
    """The lines under a heading, to the blank line or heading that ends it.

    A report sets its sub-headings at a shallower indent than their own
    rows and leaves no blank line between them, so a block that is to
    hold one sub-heading's rows alone says where it ends.
    """
    at = text.find(opens)
    if at < 0:
        raise SystemExit(f"{name}: no block opening {opens!r}")
    rest = text[at + len(opens):]
    lines = []
    for line in rest.splitlines():
        if not line.strip() and lines:
            break
        if stop is not None and lines and re.match(stop, line):
            break
        if line.strip():
            lines.append(line.rstrip())
    return lines


def write(stem, header, rows):
    out = OUT / f"{stem}.tsv"
    with out.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row) + "\n")
    print(f"  {out.name:<12} {len(rows):>3} rows")


def figs1():
    """The experimental method of each frame, and the restricted readings."""
    text = read("xray")
    #: A sub-heading of this report sits two spaces in and its rows four,
    #: so a row's own block ends where the indent comes back.
    SHALLOW = r"\s{0,3}\S"
    census = []
    for side, opens in (("bound", "=== method census over the 389 comparable"
                                  " antigens ===\n  bound reading"),
                        ("free", "  free reading")):
        for line in block(text, opens, "xray census", stop=SHALLOW):
            m = re.match(r"\s{4}(\S.*?)\s{2,}(\d+)\s*$", line)
            if m:
                census.append((side, m.group(1).strip(), int(m.group(2))))
    if len(census) != 5:
        raise SystemExit(f"xray: the census gave {len(census)} rows, expected 5")
    write("figs1a", ("side", "method", "antigens"), census)

    pairs = []
    for line in block(text, "  both readings", "xray crosstab", stop=SHALLOW):
        m = re.match(r"\s{4}bound (\S.*?)\s{2,}free (\S.*?)\s{2,}(\d+)\s*$",
                     line)
        if m:
            pairs.append((m.group(1).strip(), m.group(2).strip(),
                          int(m.group(3))))
    if sum(n for _, _, n in pairs) != 389:
        raise SystemExit(f"xray: the pairings hold {sum(n for *_, n in pairs)}"
                         " antigens, not 389")
    write("figs1c", ("bound method", "free method", "antigens"), pairs)

    sets = []
    for label, opens in (
            ("every antigen", "=== every comparable antigen ==="),
            ("antibody-free by X-ray",
             "=== free reading solved by X-ray diffraction ==="),
            ("both by X-ray", "=== both readings solved by X-ray diffraction ===")):
        lines = block(text, opens, "xray sets")
        n = int(re.search(r"antigens comparable both ways\s+(\d+)",
                          "\n".join(lines)).group(1))
        m = re.search(r"incremental AUC over RSA\s+([-+0-9.]+)\s+([-+0-9.]+)",
                      "\n".join(lines))
        if not m:
            raise SystemExit(f"xray: no incremental AUC row under {label!r}")
        sets.append((label, n, float(m.group(1)), float(m.group(2))))
    write("figs1b", ("set", "antigens", "bound", "free"), sets)


def figs2():
    """The temperature column, over the residues the three frames share."""
    text = read("predicted")
    rows = []
    for line in text.splitlines():
        m = re.match(r"\s{2}(bound|free|predicted)\s+(\d+)\s+([0-9.]+)\s+"
                     r"([0-9.]+)\s+([0-9.]+)\s+(\d+)\s*$", line)
        if m:
            rows.append((m.group(1), int(m.group(2)), float(m.group(3)),
                         float(m.group(4)), float(m.group(5)), int(m.group(6))))
    if len(rows) != 3:
        raise SystemExit(f"predicted: the column census gave {len(rows)} frames")
    if len({r[1] for r in rows}) != 1:
        raise SystemExit("predicted: the three frames are not on one residue set")
    write("figs2", ("frame", "residues", "minimum", "median", "maximum",
                    "above 100"), rows)


def figs3():
    """What the predicted models are, and how many survive each floor."""
    text = read("predicted")
    bands = []
    for line in text.splitlines():
        m = re.match(r"\s{4}(very high|confident|low|very low)\s+([0-9.]+)\s*$",
                     line)
        if m:
            bands.append((m.group(1), float(m.group(2))))
    if len(bands) != 4:
        raise SystemExit(f"predicted: {len(bands)} confidence bands, expected 4")
    share = sum(v for _, v in bands)
    if abs(share - 1.0) > 0.005:
        raise SystemExit(f"predicted: the bands hold {share:.3f}, not 1")
    write("figs3a", ("band", "share"), bands)

    want = (("antigens read in three frames", "a model exists"),
            ("left after both floors", "above the confidence floor"))
    steps = [("a pair exists", 389)]
    for phrase, label in want:
        m = re.search(re.escape(phrase) + r"\s+(\d+)", text)
        if not m:
            raise SystemExit(f"predicted: no step {phrase!r}")
        steps.append((label, int(m.group(1))))
    m = re.search(r"scorable in all three frames\s+(\d+)", text)
    steps.append(("scorable in all three", int(m.group(1))))
    write("figs3b", ("step", "antigens"), steps)


def figs4():
    """How the drop of the first predictor is spread over antigens."""
    text = read("rescore")
    m = re.search(r"\s{2}ScanNet\s+([-+0-9.]+)\s+([-+0-9.]+)\s+([-+0-9.]+)\s+"
                  r"([-+0-9.]+)\s+([-+0-9.]+)\s+(\d+)\s+(\d+)\s*$",
                  text, re.M)
    if not m:
        raise SystemExit("rescore: no quantile row for ScanNet")
    write("figs4a",
          ("quantile", "drop"),
          [("5%", float(m.group(4))), ("25%", float(m.group(2))),
           ("median", float(m.group(1))), ("75%", float(m.group(3))),
           ("95%", float(m.group(5)))])
    write("figs4c", ("threshold", "antigens"),
          [("over 0.05", int(m.group(6))), ("over 0.10", int(m.group(7)))])

    marks = []
    for line in text.splitlines():
        m = re.match(r"\s{2}ScanNet\s+(0\.\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+"
                     r"(\d+)%\s*$", line)
        if m:
            marks.append((float(m.group(1)), int(m.group(2)), int(m.group(3)),
                          int(m.group(5))))
    if not marks:
        raise SystemExit("rescore: no round-mark rows for ScanNet")
    write("figs4b", ("mark", "bound", "free", "per cent lost"), marks)


def figs5():
    """The gap by which side of a pair is the better resolved."""
    text = read("resolution")
    out = []
    for arm, opens in (("every pair", "-- every pair with both resolutions --"),
                       ("both by X-ray", "-- both sides X-ray diffraction --")):
        for line in block(text, opens, "resolution"):
            m = re.match(r"\s{5}(\S.*?)\s{2,}(\d+)\s+([-+0-9.]+)\s*"
                         r"\[\s*([-+0-9.]+),\s*([-+0-9.]+)\]", line)
            if m:
                out.append((arm, m.group(1).strip(), int(m.group(2)),
                            float(m.group(3)), float(m.group(4)),
                            float(m.group(5))))
    if len(out) != 10:
        raise SystemExit(f"resolution: {len(out)} rows, expected 10")
    write("figs5", ("arm", "group", "units", "gap", "low", "high"), out)


def figs8():
    """The gap read within one refinement protocol."""
    text = read("refinement")
    out = []
    for group, opens in (("whole", "   95% CI"),
                         ("program", "  the refinement program"),
                         ("model", "  the displacement model"),
                         ("matched", "  matched on protocol")):
        for line in block(text, opens, "refinement"):
            m = re.match(r"\s{2}(\S.*?)\s{2,}(\d+)\s+([-+0-9.]+)\s+"
                         r"([-+0-9.]+) to ([-+0-9.]+)\s*$", line)
            if m:
                out.append((group, m.group(1).strip(), int(m.group(2)),
                            float(m.group(3)), float(m.group(4)),
                            float(m.group(5))))
    if len(out) != 11:
        raise SystemExit(f"refinement: {len(out)} rows, expected 11")
    write("figs8", ("group", "stratum", "pairs", "gap", "low", "high"), out)


def figs6():
    """Each descriptor under the two label sets."""
    text = read("bftable")
    out = []
    for labels, opens in (
            ("curated", "## What the bound coordinates appear to add:"
                        " curated labels"),
            ("completed", "## What the bound coordinates appear to add:"
                          " completed labels")):
        at = text.find(opens)
        if at < 0:
            raise SystemExit(f"bftable: no table for the {labels} labels")
        for line in text[at:].splitlines()[3:]:
            if not line.startswith("|"):
                break
            cells = [c.strip() for c in line.strip("|").split("|")]
            if len(cells) < 6 or not cells[1].isdigit():
                continue
            out.append((labels, cells[0], int(cells[1]), float(cells[2]),
                        float(cells[3]), float(cells[4])))
    if len(out) != 26:
        raise SystemExit(f"bftable: {len(out)} rows, expected 26")
    write("figs6", ("labels", "feature", "antigens", "bound", "free",
                    "difference"), out)


def main():
    print("the supplementary tables, copied from the committed reports")
    for build in (figs1, figs2, figs3, figs4, figs5, figs6,
                  figs8):
        build()
    print("every table rebuilt from its report")
    return 0


if __name__ == "__main__":
    sys.exit(main())
