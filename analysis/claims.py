# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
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

An unmatched number is a candidate, not a verdict. Several kinds of number
are unmatched for good reasons: a page range in a citation, a parameter the
design chose rather than a run measured, a figure rounded for a column, a
figure a document derives from two outputs by arithmetic. So each one is
read once and written down in `claims_accounted.tsv`, with what it is, and
the report then holds what nobody has read yet. That file is also where a
result no committed output carries is admitted as such, under `awaiting:`,
naming the run that would carry it: those are listed apart and are work
still to do, not excuses.

This exits non-zero while any number is neither matched nor accounted for,
so `tests/test_claims.py` can make reading a condition of the build. The
comparison is by value and over committed outputs only. Both were learned:
comparing the spelling reported thirty-one correct figures as unaccounted
for, because a document writes 0.680 where the run wrote 0.68, and counting
uncommitted files let a scratch table of seven thousand residues stand in
as evidence a reviewer would never receive.

What it cannot do is check a claim whose number is right and whose sentence
is wrong. For that there is no substitute for reading, and the retracted
docstring was of exactly that kind until it was quantified.
"""
import argparse
import ast
import collections
import gzip
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
#: This script's own report. It holds every number it quoted from prose, so
#: counting it as an output would let the report silence its own findings.
REPORT = Path(__file__).resolve().with_suffix(".txt")
#: Numbers below this are too common to be evidence of anything.
FLOOR = 100
#: A decimal with at least this many places is a measurement, whatever
#: its size, so the floor does not apply to it.
PLACES = 3
#: A number, with the characters that mean it is part of a longer token
#: excluded -- and those spelled out in ASCII on purpose. `\w` is
#: Unicode-aware, so the guard it gave rejected every number a Korean
#: particle follows: in the Korean overview `481개` was invisible and
#: `0.25는` was read as the integer 0, because the match backtracked off
#: the decimal to find a position the guard allowed. One document was
#: therefore checked on a sixth fewer numbers than it states, and the
#: decimals it states were checked as zero. A guard against identifiers
#: only ever needed to name ASCII, since identifiers are ASCII.
#: The exponent is part of the number, which it was not at first. The `e`
#: of an exponent tripped the trailing guard, so every p-value this
#: project reports in scientific notation -- the sign tests in the headline
#: tables of `feature_survey.md` and `BENCHMARK.md`, which are the figures
#: a referee reads first -- was invisible to the check. A
#: hex colour and an accession survive the change on the guards they had
#: already: `#1f4e79` has a letter before its digits and `A0A0E3Y` has one
#: on both sides.
NUMBER = re.compile(
    r"(?<![0-9A-Za-z_.])(\d{1,3}(?:,\d{3})+|\d+)(\.\d+)?"
    r"([eE][-+]?\d+)?(?![0-9A-Za-z_])")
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
#: A bare DOI, which a table cell carries without the "doi:" the prose uses.
#: Its registrant and suffix read as numbers and are not any.
DOI = re.compile(r"\b10\.\d{4,9}/")
#: A digit run that belongs to an identifier rather than being a quantity:
#: after a letter and a hyphen (AF-0000000365760093, RFC-5988) or inside a
#: slashed name (HPIV-3 strain Wash/47885/57). Reading table cells brought
#: these in, and no accounting file should have to carry them one by one.
IDENTIFIER = re.compile(r"(?:[A-Za-z]-|/)$")
#: What a rate is a rate of, written out: "292 of them", "1,632 of the 1,682
#: reconstructions", "eight out of eighteen", "Of the 15,043 contacts", and
#: the Korean "481개 중". The capture is the denominator, which is the number
#: that has to be traceable.
DENOMINATOR = re.compile(
    r"\b(?:out\s+of|of)\s+(?:the\s+|those\s+|its\s+|all\s+)*"
    r"(\d{1,3}(?:,\d{3})+|\d+)(\.\d+)?(?![0-9A-Za-z_])"
    r"|(\d{1,3}(?:,\d{3})+|\d+)(\.\d+)?\s*(?:개|명|건|곳|쌍)?\s*중",
    re.IGNORECASE)
#: A number asserted as a rate rather than as a count: a percentage, or a
#: Korean multiple ("1.35배"). Its value is derived from two others, so
#: finding it in an output says nothing about it -- with six figures' worth
#: of distinct numbers in the outputs, a short rate matches one of them by
#: arithmetic accident almost always. The denominator carries the
#: provenance, so the denominator is what gets checked.
#:
#: A decimal place is required, and that is a deliberate limit rather than
#: an oversight. In this repository a round percentage is a parameter -- a
#: 0.70 identity floor written as 70 %, a 5 % step, a 90 % ellipsoid -- and
#: a measured rate is written to at least one place. Asking every round
#: percentage for a denominator reported twenty-five thresholds and
#: fourteen measurements, and the remedy for that would have been to admit
#: each threshold into the ledger by value, which would then have excused a
#: measured rate that happened to share the value. The cost of the limit is
#: that a measurement rounded to a round percentage is not checked here.
RATE = re.compile(
    r"(\d{1,3}(?:,\d{3})+|\d+)(\.\d+)\s*"
    r"(?:%|per\s?cent\b|percent\b|배(?![0-9A-Za-z_]))",
    re.IGNORECASE)
#: A block saying this is quoting a figure in order to withdraw it. The
#: quotation is not an assertion, and it cannot be asked for a denominator,
#: because the figure it corrects never had one -- that is usually why it
#: was wrong. The numbers in it are still claims and the main pass still
#: checks them; what this exempts is only the demand for a denominator.
RETRACTED = ("an earlier draft", "was wrong", "were wrong",
             "has been withdrawn",
             "stays withdrawn", "is withdrawn", "wrongly grouped",
             "does not survive", "uncorrected", "retracted")
#: The suffixes a run writes its record in.
OUTPUT_SUFFIXES = (".txt", ".tsv", ".json", ".jsonl")
#: One line per number a reader has already accounted for, so that the
#: report holds what has not been looked at rather than what has.
ACCOUNTS = Path(__file__).resolve().parent / "claims_accounted.tsv"
#: Neither of this script's own files is an output. Each quotes the numbers
#: it is about, so either one would answer every claim it names and the
#: check would pass by reading itself. The report was caught before it was
#: committed; the ledger was not, and passed for one commit because an
#: untracked file is not an output either. Hence a set and a test.
#: Where `cited.py` writes the provenance index. It is an output by every
#: test the glob applies - a `.txt` under `analysis/` - and it must not be
#: one, for the reason the two above must not: it quotes every figure it
#: locates, so committing it would let the audit answer each of those
#: figures out of a file whose whole content is a copy of the prose's own
#: numbers. The exclusion is the point of the file, not an oversight in it.
CITED = Path(__file__).resolve().parent / "cited.txt"
#: Where `corrections.py` writes the ledger of corrections. It is on this
#: list for the same reason, and it was put on it the moment it was first
#: committed: a correction has to quote the line it answers, so the file's
#: figures are a copy of the figures of the files it is about, and reading
#: it would let a claim be answered by the sentence that withdraws it. It
#: is checked against those files by its own run and by its own tests,
#: which is where its honesty comes from, not from this audit.
CORRECTIONS = Path(__file__).resolve().parent / "corrections.txt"
OWN = (REPORT, ACCOUNTS, CITED, CORRECTIONS)
#: An account opening with this word admits the number is a result that no
#: committed output carries. It is listed, not excused: the run that would
#: account for it needs a cache the repository does not hold.
AWAITING = "awaiting:"


def named(path):
    """How the ledger names a file: its path inside the repository.

    A path from outside keeps its own spelling rather than raising. Both
    passes accept paths from `--prose`, so a file anywhere has to be
    readable; it simply has no accounts, which is right.
    """
    full = path.resolve()
    return str(full.relative_to(ROOT) if full.is_relative_to(ROOT) else full)


def tracked(*globs):
    """The files git has, among those matching `globs`.

    Restricted to tracked files on purpose. A reviewer gets what the
    repository holds, so a number is traceable only if a committed output
    carries it. An uncommitted file would otherwise account for a claim
    nobody else can check: running the minimal example writes a feature
    table of seven thousand residues beside itself, and leaving it in the
    set let tens of thousands of values stand in as evidence.
    """
    want = set()
    for pattern in globs:
        want |= {p.resolve() for p in ROOT.glob(pattern)}
    try:
        listed = subprocess.run(
            ["git", "-C", str(ROOT), "ls-files", "-z"],
            capture_output=True, text=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return sorted(want)
    have = {(ROOT / name).resolve()
            for name in listed.split("\0") if name}
    return sorted(want & have)


def canonical(whole, frac, exponent=None):
    """One number written one way, so that two spellings of it agree.

    A decimal is compared by its value, not by its spelling. A document
    writes a third place to keep a column even -- 0.680 beside 0.776 --
    where the run that measured it wrote 0.68, and comparing the strings
    made every such figure look unaccounted for. Trailing zeros carry no
    value, so they are dropped from both sides.

    An exponent is normalised the same way and for the same reason: a run
    writes a leading zero in the exponent where a document does not, and
    the sign is written or left out. Only the spelling is normalised, not
    the mantissa, so a mantissa shifted by a power of ten stays a different
    string. Nothing here writes that form, and making the two agree would
    mean parsing to a float and comparing at some tolerance, which is a
    weaker check.
    """
    kept = frac.rstrip("0") if frac else ""
    out = whole if kept in ("", ".") else whole + kept
    return out if not exponent else f"{out}e{int(exponent[1:])}"


def every_number(text):
    """Every number in a piece of text, by value.

    What a run wrote is collected without a threshold. The thresholds
    below say which prose numbers are worth checking, not which measured
    ones may answer them: a claim of 0.430 is answered by an output's
    0.43, and filtering the output side by the same rule would have
    discarded the answer and left the claim looking unaccounted for.
    """
    return {canonical(whole.replace(",", ""), frac, exponent)
            for whole, frac, exponent in NUMBER.findall(text)}


def value(whole, frac, exponent=None):
    """One match of `NUMBER` as the single string the comparison uses."""
    return canonical(whole.replace(",", ""), frac, exponent)


def numbers(text):
    """The numbers in a piece of prose that count as a claim.

    Every decimal counts, whatever its size. An earlier rule asked a
    decimal below `FLOOR` for at least `PLACES` places, which was meant to
    keep design constants out of the report and instead kept measurements
    out of it: the surface gate's headline rate, one residue in twelve
    never labelled, is a one-place decimal below a hundred and was never
    checked once, although it was as untraceable as the integers beside it.
    A rule that cannot see a percentage is no use to a manuscript written
    in percentages. Design constants are kept out by naming them in
    `claims_accounted.tsv`, which is where an exception belongs.

    An integer still has to reach `FLOOR`, because small counts are
    everywhere in prose and carry no provenance.

    With an exponent the test applies to the mantissa, so a p-value is a
    claim and the E-value floor of the chain scan is not. That keeps one
    rule rather than two, and it keeps the thresholds out: everything here
    written with an integer mantissa is a threshold, a tolerance or a unit
    conversion.
    """
    out = set()
    for m in NUMBER.finditer(text):
        if IDENTIFIER.search(text[:m.start()][-2:]):
            continue
        whole, frac, exponent = m.group(1), m.group(2), m.group(3)
        plain = whole.replace(",", "")
        if frac:
            out.add(value(whole, frac, exponent))
            continue
        if len(plain) < len(str(FLOOR)) or plain in IGNORE:
            continue
        out.add(value(whole, frac, exponent))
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


#: A markdown table's alignment row, which carries no claim.
RULE = re.compile(r"^\|[\s:|-]*\|?$")


def blocks_of_markdown(path):
    """One document as blocks: a paragraph, or a whole table, at a time.

    A block is what a reader reads at once, and it is the unit the rate
    check needs. A table states its denominator in one row and its rate in
    another, so a check scoped to the cell or the sentence would report
    every well-documented table here as undocumented.
    """
    out, block, fenced = [], [], False
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if line.lstrip().startswith("```"):
            fenced = not fenced
            continue
        if fenced:
            continue
        if not line.strip():
            if block:
                out.append(block)
                block = []
            continue
        stripped = line.strip()
        if stripped.startswith("|"):
            if RULE.match(stripped):
                continue
            block += [(n, cell.strip())
                      for cell in stripped.strip("|").split("|")
                      if cell.strip()]
            continue
        block.append((n, stripped))
    if block:
        out.append(block)
    return out


def prose_of_markdown(path):
    """The prose of one document, and its table cells, code blocks left out.

    Table cells are read, one chunk each. They were skipped at first on the
    grounds that a cell is usually a figure copied from an output rather
    than a sentence asserting one -- true, and beside the point. A figure
    copied from an output matches that output and is never reported; what
    the skipping hid was the cells that match nothing. The surface gate's
    entire quantitative record -- its denominator, its event count, its
    rate by method and by stratum -- sat in one table in
    `data/footprints/limits.md`, and the check looked at none of it. A
    manuscript's numbers mostly live in tables, so a check that does not
    read tables does not check a manuscript.

    A fenced block is still skipped: it is a transcript of a run, quoted as
    a run, and not a sentence anyone asserts.
    """
    return [chunk for block in blocks_of_markdown(path) for chunk in block]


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
                out |= every_number(fh.read())
        else:
            out |= every_number(
                path.read_text(encoding="utf-8", errors="replace"))
    return out


def accounts(path=ACCOUNTS):
    """What each already-read number is, keyed by file and value.

    Keyed by value rather than by line so that editing a document around a
    figure does not invalidate the account of the figure.
    """
    out = {}
    if not path.exists():
        return out
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) != 3:
            raise SystemExit(f"{path.name}:{n}: expected three columns")
        where, number, why = (s.strip() for s in parts)
        if where == "file":
            continue
        out[(where, number)] = why
    return out


def audit(outputs, prose):
    """The claims checked, and the ones no committed run accounts for.

    Returned rather than printed so that `tests/test_claims.py` can hold the
    count to a baseline. A number here is a sentence to read, not a defect:
    what the test guards against is the count growing unnoticed.
    """
    known = measured(outputs)
    ledger = accounts()
    unmatched = collections.defaultdict(list)
    awaiting = collections.defaultdict(list)
    claims = 0
    used = set()
    for path in prose:
        if not path.exists():
            continue
        rel = named(path)
        chunks = (prose_of_python(path) if path.suffix == ".py"
                  else prose_of_markdown(path))
        for line, text in chunks:
            for sentence in sentences(text):
                if (any(mark in sentence for mark in BIBLIOGRAPHIC)
                        or VOLUME.search(sentence)
                        or DOI.search(sentence)):
                    continue
                got = numbers(sentence)
                if not got:
                    continue
                claims += 1
                held, fresh = [], []
                for number in sorted(got - known):
                    why = ledger.get((rel, number))
                    if why is None:
                        fresh.append(number)
                        continue
                    used.add((rel, number))
                    if why.startswith(AWAITING):
                        held.append(number)
                if fresh:
                    unmatched[path].append((line, fresh, sentence))
                if held:
                    awaiting[path].append((line, held, sentence))
    stale = sorted(set(ledger) - used)
    return known, claims, unmatched, awaiting, stale


def blocks(path):
    """One file as blocks, whichever kind of file it is.

    A docstring is one block already, since `prose_of_python` joins it into
    a single string. A run of comment lines is one block too: a comment
    that runs to eight lines is a paragraph, and the first draft of this
    gave each line a block of its own, which reported a rate on one line
    for want of the denominator two lines above it.
    """
    if path.suffix != ".py":
        return blocks_of_markdown(path)
    chunks = sorted(prose_of_python(path))
    out, run = [], []
    for chunk in chunks:
        if run and chunk[0] == run[-1][0] + 1:
            run.append(chunk)
            continue
        if run:
            out.append(run)
        run = [chunk]
    if run:
        out.append(run)
    return out


def rates(known, ledger, prose, outputs):
    """The rates whose denominator no committed output carries.

    A rate is checked by its denominator, never by its own value. The
    developability enrichment is why: its ratio matched a committed output
    to the digit, by arithmetic accident, while the catalogue count it was
    a ratio of appeared in no output at all, and only reading the sentence
    caught it. A check that passes a rate because the rate itself matches
    is checking the wrong number, and with six figures' worth of distinct
    numbers in the outputs it will pass almost any rate ever written.

    Three ways a block of prose fails. It states a denominator in words
    ("of the 1,682 reconstructions") that no output carries. Or it states a
    rate and no other number at all, so there is nothing to check. Or it
    states other numbers and none of them is traceable, which is the
    developability case exactly.

    A block that states a traceable denominator passes whatever its rates
    are, because a reader can divide. That is the point: the check asks for
    the two counts and leaves the arithmetic alone.

    Returns the findings and the accounts they consumed, so that an account
    written for a rate is not then reported as matching no claim.
    """
    out, used = collections.defaultdict(list), set()
    #: Naming the committed output a figure came from is the strongest form
    #: of traceability there is, and it is the convention these documents
    #: already follow ("Reproduced by ..."). A block that cites one is
    #: pointing at its own denominators, so it is not asked to restate them.
    #: The script beside an output counts as naming it: a document cites
    #: `full/trendtest.py` where the figures are in `full/trendtest.txt`.
    cited = {name for path in outputs
             for name in (path.name, path.stem + ".py")}
    for path in prose:
        if not path.exists():
            continue
        rel = named(path)

        def traceable(number):
            return number in known or (rel, number) in ledger

        for block in blocks(path):
            text = " ".join(chunk for _, chunk in block)
            if (any(mark in text for mark in BIBLIOGRAPHIC)
                    or VOLUME.search(text) or DOI.search(text)):
                continue
            lowered = text.lower()
            if any(mark in lowered for mark in RETRACTED):
                continue
            if any(name in text for name in cited):
                continue
            shown = {value(m.group(1), m.group(2))
                     for m in RATE.finditer(text)}
            if not shown:
                continue
            if all((rel, number) in ledger for number in shown):
                used |= {(rel, number) for number in shown}
                continue
            line = block[0][0]
            stated = {value(m.group(1) or m.group(3), m.group(2) or m.group(4))
                      for m in DENOMINATOR.finditer(text)}
            loose = {n for n in stated if n in numbers(text)
                     and not traceable(n)}
            if loose:
                out[path].append(
                    (line, "denominator " + " ".join(sorted(loose)), text))
                continue
            if stated & known:
                continue
            rest = numbers(text) - shown
            if not rest:
                out[path].append((line, "no denominator stated", text))
            elif not any(traceable(n) for n in rest):
                out[path].append((line, "no traceable denominator", text))
    return out, used


#: Everything one run of the check found. Named so that `main` and
#: `tests/test_claims.py` read the same result: the two drifted once, when
#: an account written for a rate was consumed by the rate pass and the test,
#: which only knew about the first pass, called it stale.
Findings = collections.namedtuple(
    "Findings", "known claims unmatched awaiting stale loose")


def findings(outputs, prose):
    """Both passes over one set of outputs, and the accounts each consumed."""
    known, claims, unmatched, awaiting, stale = audit(outputs, prose)
    loose, spent = rates(known, accounts(), prose, outputs)
    return Findings(known, claims, unmatched, awaiting,
                    [key for key in stale if key not in spent], loose)


def report(heading, found):
    """One block per file, with the sentence each number was asserted in."""
    if not found:
        return
    print(f"== {heading} ==")
    print()
    for path in sorted(found, key=lambda p: str(p)):
        full = path.resolve()
        rel = full.relative_to(ROOT) if full.is_relative_to(ROOT) else path
        print(f"-- {rel} ({len(found[path])}) --")
        for line, missing, sentence in sorted(found[path]):
            short = (sentence if len(sentence) <= 150
                     else sentence[:147] + "...")
            label = missing if isinstance(missing, str) else " ".join(missing)
            print(f"  {rel}:{line}  {label}")
            print(f"    {short}")
        print()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outputs", type=Path, nargs="*",
                    default=[p for p in tracked("analysis/**/*", "data/**/*")
                             if p not in OWN
                             and (p.suffix in OUTPUT_SUFFIXES
                                  or (p.suffix == ".gz"
                                      and p.suffixes[-2] in OUTPUT_SUFFIXES))])
    ap.add_argument("--prose", type=Path, nargs="*",
                    default=sorted(ROOT.glob("episieve/**/*.py"))
                    + sorted(ROOT.glob("analysis/**/*.py"))
                    + sorted(ROOT.glob("docs/*.md"))
                    + sorted(ROOT.glob("data/footprints/*.md"))
                    + [ROOT / "README.md"])
    ap.add_argument("--quiet", action="store_true",
                    help="counts only, without the list")
    args = ap.parse_args()

    known, claims, unmatched, awaiting, stale, loose = findings(
        args.outputs, args.prose)
    print(f"{len(args.outputs)} committed output files hold {len(known)} "
          f"distinct numbers")
    print(f"{len(args.prose)} files of prose checked against them")
    print(f"a number counts as a claim if it has a decimal point, or is "
          f"an integer of at least {FLOOR}")
    print()

    fresh = sum(len(v) for v in unmatched.values())
    held = sum(len(v) for v in awaiting.values())
    print(f"{claims} sentences assert a number")
    print(f"{fresh} assert one that no committed output carries and that "
          f"{ACCOUNTS.name} does not account for")
    print(f"{held} assert one that file records as awaiting a run")
    print(f"{sum(len(v) for v in loose.values())} blocks state a rate whose "
          f"denominator no committed output carries")
    if stale:
        print(f"{len(stale)} accounts no longer match any claim")
    if not args.quiet:
        report("no committed output carries these, and nothing accounts "
               "for them", unmatched)
        report("accounted for as awaiting a run", awaiting)
        report("a rate is checked by its denominator, and these have none "
               "a committed output carries", loose)
        if stale:
            print("== accounts that no longer match any claim ==")
            for where, number in stale:
                print(f"  {where}  {number}")
            print()
    return 1 if fresh or loose else 0


if __name__ == "__main__":
    sys.exit(main())
