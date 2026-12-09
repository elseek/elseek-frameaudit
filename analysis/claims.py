# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Every measured number in prose, checked against the runs that produced it.

The manuscript is written from the documents in `../docs`, so a stale number
in a document becomes a stale number in the manuscript. One was found by
hand: a docstring went on asserting a figure that had been retracted and
corrected everywhere else, because nothing connected the prose to the run.
This script makes that connection mechanical.

What it does is narrow and therefore trustworthy. Every script in this
directory writes its output beside itself as a text file, and those files
are the record of what was measured. This script collects every number that
appears in any of them, then collects every number asserted in prose, in the
docstrings and comments of the package and the analysis scripts and in the
documents, and reports the prose numbers that appear in no output.

An unmatched number is a candidate, not a verdict. Three kinds of number are
unmatched for good reasons: a number that is quoted from someone else's
paper, a number that is part of a method rather than a result, and a number
a document derives from two outputs by arithmetic. So the report is a list
to read, and the numbers it does not list are the ones that need no reading,
which is the point: it turns a document-wide reread into a short list.

What it cannot do is check a claim whose number is right and whose sentence
is wrong. For that there is no substitute for reading, and the retracted
docstring was of exactly that kind until it was quantified.
"""
import argparse
import ast
import collections
import gzip
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
#: Numbers below this are too common to be evidence of anything.
FLOOR = 100
#: A decimal with at least this many places is a measurement, whatever
#: its size, so the floor does not apply to it.
PLACES = 3
NUMBER = re.compile(r"(?<![\w.])(\d{1,3}(?:,\d{3})+|\d+)(\.\d+)?(?![\w])")
#: Years, and the small round numbers that turn up in every prose sentence.
IGNORE = {str(y) for y in range(1900, 2051)} | {
    "100", "1000", "10000", "100000", "1000000"}
#: A sentence holding one of these is a citation or an address, so its
#: numbers are a volume, a page range, an identifier or a postcode. None of
#: them is a measurement, and leaving them in would bury the ones that are.
BIBLIOGRAPHIC = ("doi:", "doi.org", "PMID", "PMC", "AAindex", "arXiv",
                 "bioRxiv", "Republic of Korea")
#: A bold number is a journal volume in this project's citation style, so
#: the numbers beside it are a page range.
VOLUME = re.compile(r"\*\*\d+\*\*")


def numbers(text):
    """Every number in a piece of text, as it is written and normalised."""
    out = set()
    for whole, frac in NUMBER.findall(text):
        plain = whole.replace(",", "")
        if frac:
            out.add(plain + frac)
            if len(frac) - 1 >= PLACES:
                continue
        elif len(plain) < len(str(FLOOR)) or plain in IGNORE:
            continue
        out.add(plain)
    return out


def prose_of_python(path):
    """The docstrings and comments of one module, with their line numbers."""
    text = path.read_text(encoding="utf-8")
    out = []
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return out
    for node in ast.walk(tree):
        if not isinstance(node, (ast.Module, ast.ClassDef,
                                 ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        doc = ast.get_docstring(node)
        if doc:
            line = getattr(node, "lineno", 1)
            out.append((line, " ".join(doc.split())))
    for n, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if stripped.startswith("#") and not stripped.startswith("#!"):
            out.append((n, stripped.lstrip("#").strip()))
    return out


def prose_of_markdown(path):
    """The prose of one document, tables and code blocks left out.

    A table cell and a fenced block are usually a figure copied from an
    output rather than a sentence asserting one, and they would swamp the
    report. A sentence is what this checks.
    """
    out, fenced = [], False
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if line.lstrip().startswith("```"):
            fenced = not fenced
            continue
        if fenced or line.lstrip().startswith("|"):
            continue
        if line.strip():
            out.append((n, line.strip()))
    return out


def sentences(line):
    """The line split where a sentence ends, abbreviations left alone."""
    return [s.strip() for s in re.split(r"(?<=[.!?])\s+(?=[A-Z(`*])", line)
            if s.strip()]


def measured(paths):
    """Every number any run wrote, which is the set a claim must be in.

    A gzipped table counts: it is an output like any other, and several
    documents quote figures that only a per-side table holds.
    """
    out = set()
    for path in paths:
        if path.suffix == ".gz":
            with gzip.open(path, "rt", encoding="utf-8",
                           errors="replace") as fh:
                out |= numbers(fh.read())
        else:
            out |= numbers(path.read_text(encoding="utf-8", errors="replace"))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outputs", type=Path, nargs="*",
                    default=[p for p in sorted(ROOT.glob("analysis/**/*"))
                             + sorted(ROOT.glob("data/**/*"))
                             if p.suffix in (".txt", ".tsv", ".json",
                                             ".jsonl")
                             or p.suffixes[-2:] in ([".tsv", ".gz"],
                                                    [".jsonl", ".gz"])])
    ap.add_argument("--prose", type=Path, nargs="*",
                    default=sorted(ROOT.glob("episieve/**/*.py"))
                    + sorted(ROOT.glob("analysis/**/*.py"))
                    + sorted(ROOT.glob("docs/*.md"))
                    + sorted(ROOT.glob("data/footprints/*.md"))
                    + [ROOT / "README.md"])
    ap.add_argument("--quiet", action="store_true",
                    help="counts only, without the list")
    args = ap.parse_args()

    known = measured(args.outputs)
    print(f"{len(args.outputs)} output files hold {len(known)} distinct "
          f"numbers")
    print(f"{len(args.prose)} files of prose checked against them")
    print(f"a number counts as a claim if it has {PLACES} or more decimal "
          f"places, or is at least {FLOOR}")
    print()

    unmatched = collections.defaultdict(list)
    claims = 0
    for path in args.prose:
        if not path.exists():
            continue
        chunks = (prose_of_python(path) if path.suffix == ".py"
                  else prose_of_markdown(path))
        for line, text in chunks:
            for sentence in sentences(text):
                if (any(mark in sentence for mark in BIBLIOGRAPHIC)
                        or VOLUME.search(sentence)):
                    continue
                got = numbers(sentence)
                if not got:
                    continue
                claims += 1
                missing = sorted(got - known)
                if missing:
                    unmatched[path].append((line, missing, sentence))

    total = sum(len(v) for v in unmatched.values())
    print(f"{claims} sentences assert a number; {total} of them assert one "
          f"no run wrote")
    if args.quiet:
        return 0
    print()
    for path in sorted(unmatched, key=lambda p: str(p)):
        full = path.resolve()
        rel = full.relative_to(ROOT) if full.is_relative_to(ROOT) else path
        print(f"== {rel} ({len(unmatched[path])}) ==")
        for line, missing, sentence in sorted(unmatched[path]):
            short = (sentence if len(sentence) <= 150
                     else sentence[:147] + "...")
            print(f"  {rel}:{line}  {' '.join(missing)}")
            print(f"    {short}")
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
