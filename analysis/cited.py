# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Where each figure the prose states was read from, to the line.

`claims.py` answers whether every number asserted in prose is carried by some
committed run. It does not say which run, or which line of it, and a reader
checking a table cell against the output that produced it should not have to
grep for the value. This walks the sections that carry the quantitative
argument and, for every number in them, prints the committed output lines that
hold that number, or the ledger entry that accounts for it, or the fact that
neither exists.

Nothing is computed here and nothing is copied by hand: every location is
found by reading the committed files at the moment the script runs, so a
figure that moves without its source moving shows up as a changed line number
or as a figure with no location at all.

Two limits of the lookup, stated so that it is not read as more than it is.
The match is on the number's value with its trailing zeros dropped, which is
`claims.py`'s own comparison, so a location is a line that holds the same
number and not a proof that the prose took it from there: one figure quoted in
two places lists both. And the sign is not part of the match, because the
pattern that finds numbers does not capture it, so a drop of +0.0833 and a
loss of -0.0833 are one value here.
"""
import argparse
import collections
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import claims                                                  # noqa: E402

ROOT = claims.ROOT

#: The sections whose numbers are the quantitative argument, each named by
#: the heading it opens with and the heading that ends it. Slicing by heading
#: rather than by line number means a section that moves is still found.
SECTIONS = (
    ("what each feature adds to accessibility",
     "docs/feature_survey.md",
     "## What each feature adds to accessibility",
     "### The three controlled statistics"),
    ("what the bound state was worth, on the antigen set",
     "docs/feature_survey.md",
     "## The bound state is a confound for every feature",
     "### What counts as antibody-free"),
    ("the same comparison on a benchmark built by other people",
     "docs/BENCHMARK.md",
     "### Changing only the coordinates removes the whole effect",
     "## Limits that remain"),
)
#: How many output locations to print for one number before saying how many
#: more there are. A figure in a headline table is also in the per-side table
#: it came from and in any sensitivity that repeats it.
SHOWN = 3


def lines_of(path):
    """Every line of an output, gzipped or not, numbered from one."""
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read().splitlines()
    return path.read_text(encoding="utf-8", errors="replace").splitlines()


def index(outputs):
    """Number to the output lines holding it, the readable tables first.

    A figure printed in a headline table is also in the per-side table it
    was computed from and in every sensitivity that repeats it, so the
    order matters: a reader checking a cell wants the plain-text table it
    is printed in, not line 266 of a gzipped per-side dump. Plain text
    first, then path, then line, and the count of the rest is printed.
    """
    out = collections.defaultdict(list)
    for path in outputs:
        rel = claims.named(path)
        for n, text in enumerate(lines_of(path), start=1):
            for number in claims.every_number(text):
                out[number].append((rel, n))
    for number, places in out.items():
        places.sort(key=lambda item: (0 if item[0].endswith(".txt") else 1,
                                      item[0], item[1]))
    return out


def slice_of(path, start, end):
    """The numbered lines of one section, by the headings around it."""
    text = path.read_text(encoding="utf-8").splitlines()
    first = last = None
    for n, line in enumerate(text, start=1):
        if first is None and line.startswith(start):
            first = n
            continue
        if first is not None and line.startswith(end):
            last = n - 1
            break
    if first is None:
        raise SystemExit(f"{claims.named(path)} has no line opening {start!r}")
    if last is None:
        last = len(text)
    return first, last, list(enumerate(text[first - 1:last], start=first))


def bibliographic(sentence):
    """Whether `claims.audit` would skip this sentence as a citation.

    Applied here for the same reason it is applied there: a DOI registrant
    and a volume read as numbers and are not any. Leaving the filter out
    made a DOI the one figure this script could not place, which would have
    been reported as a missing source.
    """
    return (any(mark in sentence for mark in claims.BIBLIOGRAPHIC)
            or claims.VOLUME.search(sentence)
            or claims.DOI.search(sentence))


def wanted(text):
    """The numbers of one prose line that count as a claim, in reading order.

    `claims.numbers` returns a set, and a provenance table is read along the
    line it describes, so the order of first appearance is restored here.
    """
    counts = set()
    for sentence in claims.sentences(text):
        if not bibliographic(sentence):
            counts |= claims.numbers(sentence)
    seen, out = set(), []
    for match in claims.NUMBER.finditer(text):
        got = claims.value(match.group(1), match.group(2), match.group(3))
        if got in counts and got not in seen:
            seen.add(got)
            out.append((got, match.group(0)))
    return out


def common(found, wanted_numbers):
    """Output lines carrying every number of one prose line.

    This is the provenance a reader of a table row wants: not three lines
    that each hold one of the row's cells, but the row of the output the
    cells were read off. Only asked when the line states more than one
    figure, since a single figure is its own answer.
    """
    if len(wanted_numbers) < 2:
        return []
    sets = [set(found.get(number, ())) for number in wanted_numbers]
    if not all(sets):
        return []
    shared = set.intersection(*sets)
    return sorted(shared, key=lambda item: (0 if item[0].endswith(".txt")
                                            else 1, item[0], item[1]))


def report(sections, found, ledger, out_path):
    out, missing, placed, accounted = [], [], 0, 0
    scattered = []
    add = out.append
    add("Where each figure the prose states was read from")
    add("=" * 70)
    add("")
    add("One line per number, with the committed output lines that hold it.")
    add("Every location was found by reading the committed files when this")
    add("ran; none is copied by hand. A number with no location and no ledger")
    add("entry is a finding and is marked as one.")
    add("")
    add("The match is on value with trailing zeros dropped, which is the")
    add("comparison `claims.py` makes, and the sign is not part of it. So a")
    add("location is a line carrying the same number, not a proof of where")
    add("the prose took it from, and a figure quoted twice lists both lines.")
    add("For a gzipped table the number is the line of the uncompressed")
    add("stream.")
    add("")
    for label, rel, first, last, rows in sections:
        add(f"== {label} ==")
        add(f"   {rel}, lines {first} to {last}")
        add("")
        for n, text in rows:
            got = wanted(text)
            if not got:
                continue
            short = text.strip()
            add(f"  {rel}:{n}")
            add(f"    {short if len(short) <= 120 else short[:117] + '...'}")
            together = common(found, [number for number, _ in got])
            if together:
                where = ", ".join(f"{path}:{line}"
                                  for path, line in together[:2])
                add(f"      every figure of this line is on one output "
                    f"line: {where}")
            elif len(got) > 1:
                scattered.append((rel, n, short))
            for number, written in got:
                places = found.get(number, [])
                if places:
                    placed += 1
                    head = ", ".join(f"{p}:{line}"
                                     for p, line in places[:SHOWN])
                    rest = len(places) - SHOWN
                    add(f"      {written:<12} {head}"
                        + (f"  (+{rest} more)" if rest > 0 else ""))
                    continue
                why = ledger.get((rel, number))
                if why is not None:
                    accounted += 1
                    add(f"      {written:<12} no output line; ledger: {why}")
                    continue
                missing.append((rel, n, written))
                add(f"      {written:<12} NO OUTPUT LINE AND NO LEDGER ENTRY")
            add("")
    add("What the lookup found")
    add("-" * 70)
    add("")
    add(f"  figures with at least one output line       {placed}")
    add(f"  figures accounted for in the ledger         {accounted}")
    add(f"  figures with neither                        {len(missing)}")
    add(f"  lines not all on one output line            {len(scattered)}")
    add("")
    if missing:
        add("Each of the last kind, which is a finding:")
        add("")
        for rel, n, written in missing:
            add(f"  {rel}:{n}  {written}")
        add("")
    else:
        add("Every figure in these sections is carried by a committed output")
        add("line or named in the ledger with its reason.")
        add("")
    if scattered:
        add("Lines stating more than one figure whose figures are not all on")
        add("one output line. Each is placed above, figure by figure; what")
        add("this list says is that no single output row carries the whole")
        add("line. The ordinary reasons are a figure the prose rounds, as a")
        add("percentage quoted to fewer places than the table prints it, and")
        add("a sentence that draws on two tables at once. It is listed so")
        add("that a reader can see which lines those are instead of being")
        add("told there are some.")
        add("")
        for rel, n, short in scattered:
            add(f"  {rel}:{n}")
            add(f"    {short if len(short) <= 110 else short[:107] + '...'}")
        add("")
    Path(out_path).write_text("\n".join(line.rstrip() for line in out) + "\n")
    return missing


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", type=Path, default=claims.CITED)
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    outputs = [p for p in claims.tracked("analysis/**/*", "data/**/*")
               if p not in claims.OWN
               and (p.suffix in claims.OUTPUT_SUFFIXES
                    or (p.suffix == ".gz"
                        and p.suffixes[-2] in claims.OUTPUT_SUFFIXES))]
    sections = []
    for label, rel, start, end in SECTIONS:
        first, last, rows = slice_of(ROOT / rel, start, end)
        sections.append((label, rel, first, last, rows))
    missing = report(sections, index(outputs), claims.accounts(), args.out)
    print(f"{len(outputs)} outputs searched; "
          f"{len(missing)} figures with no source")
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
