# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Table 1: which of this work's eleven features each surveyed predictor takes.

`docs/predictor_features.md` is the working behind the column of
`docs/feature_survey.md` headed "Carried by which predictor". It covers ten
published methods and establishes, method by method, what each one takes as
input. This file turns that document into one table of the shape the feature
study needs - the ten methods against the eleven features this work scores -
so that the claim "no published predictor carries these" is readable as a
grid instead of as a sentence, and so that every cell of the grid names where
it came from.

Nothing here is a new finding. Every cell is either a verbatim statement of
that document or a `-` that rests on the document's own definition of `-`:

    `-` is a verified absence: the paper and, where it exists, the code name
    every input feature, and the quantity is not among them.

The script therefore holds the grid as data and checks the data against the
source: each cell carries an evidence key, each key carries the document it
was read from, the locator that document gives, and a quotation that has to
occur in that document word for word. If a quotation stops occurring - the
document is edited, a cell is reinterpreted - this file fails rather than
printing a table that no longer matches its source.

Four things the grid cannot say are said under it.

The first is that `확인 못 함` is not an absence. The document states that
rule and then, in its note and conclusion sections, writes two sentences that
treat it as one. The table follows the per-cell table, which is the stricter
reading, and the note records the difference rather than resolving it.

The second is that one column of this table, `hse_discotope2`, is a quantity
one of the ten methods defines. Its cell is not an absence and not an
independent finding: it is that method's own combination, taken from the
supplementary table `docs/feature_survey.md` cites, while
`docs/predictor_features.md` records the released model's surface term as the
upper half-sphere count alone. Both statements are printed.

The third is that a propensity scale this work scores can hide inside an
input list that names a propensity without naming its table. Three methods
have such a term. Their scale cells are `?`, not `-`.

The fourth is that two locators in the source document point at the same
snippet of the same file and disagree by three lines.

`rsa` is the control of the feature study and not one of the eleven, so it
has no column here; `docs/feature_survey.md` carries the three methods that
take an accessibility.

*Into* `analysis/feat/table_one.txt` and `analysis/feat/table_one.tsv`.
"""

from __future__ import annotations

import importlib.util
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]

#: The two documents a cell may be checked against.
DOCS = {"predictor_features": ROOT / "docs" / "predictor_features.md",
        "feature_survey": ROOT / "docs" / "feature_survey.md"}

#: The ten methods, in the order the source document tables them.
METHODS = ("BepiPred-2.0", "BepiPred-3.0", "DiscoTope-2.0", "DiscoTope-3.0",
           "SEPPA 3.0", "ElliPro", "EPSVR", "BEpro (PEPITO)", "SEMA 2.0",
           "epitope3D")

#: Column heads, short enough to print eleven of them side by side. The
#: legend carries the full name of each.
HEAD = (("ellipsoid_pi", "PI", "ellipsoid protrusion index"),
        ("cx", "CX", "CX protrusion index"),
        ("hse_up", "UHS", "upper half-sphere count"),
        ("hse_down", "DHS", "lower half-sphere count"),
        ("hse_discotope2", "D2", "DiscoTope 2.0's half-sphere combination"),
        ("bfactor_z", "Bz", "B-factor, standardised within the chain"),
        ("parker", "Pk", "Parker hydrophilicity"),
        ("emini", "Em", "Emini accessibility (window mean)"),
        ("flexibility", "Fx", "Vihinen flexibility"),
        ("kolaskar_tongaonkar", "KT", "Kolaskar-Tongaonkar antigenicity"),
        ("chou_fasman_turn", "CF", "Chou-Fasman beta-turn propensity"))

FEATURES = tuple(key for key, _, _ in HEAD)
QUANTITIES = FEATURES[:6]
SCALES = FEATURES[6:]

#: What a mark means. Five marks, and no sixth: a cell is carried, absent,
#: tested and dropped, read on one path only, or not established.
MARKS = (
    ("+", "an input of the released method"),
    ("-", "a verified absence, in the document's own sense: the paper and, "
          "where it exists, the code name every input feature and this "
          "quantity is not among them"),
    ("t", "trained and tested as a candidate, and not in the released method"),
    ("c", "read on one input path only, and what is read there is not this "
          "quantity"),
    ("?", "not established: the source was not reached, or the input list "
          "names a term without naming its table, so the cell is neither a "
          "presence nor an absence"),
)

#: Evidence. One entry per key: the document, the locator that document
#: gives for the statement, and a quotation that has to occur in it.
EVIDENCE = {
    "bp2_q": ("predictor_features",
              'doi:10.1093/nar/gkx346, "Training a random forest prediction '
              'model"',
              "| BepiPred-2.0 | - | - | - | doi:10.1093/nar/gkx346"),
    "bp2_in": ("predictor_features",
               'doi:10.1093/nar/gkx346, "Training a random forest prediction '
               'model"',
               "잔기 부피, hydrophobicity, polarity, 그리고 NetSurfP 가 "
               "**예측한** RSA 와 이차구조"),
    "bp2_scale": ("predictor_features",
                  'doi:10.1093/nar/gkx346, "Training a random forest '
                  'prediction model"',
                  "잔기 부피, hydrophobicity, polarity"),
    "bp3_q": ("predictor_features",
              'doi:10.1002/pro.4497, "Residue encodings" and "Feature '
              'engineering: adding sequence lengths improves performance"; '
              'code `bp3/bepipred3.py:34` and `:74`',
              "| BepiPred-3.0 | - | - | - | doi:10.1002/pro.4497"),
    "bp3_in": ("predictor_features",
               'doi:10.1002/pro.4497, "Residue encodings" 와 "Feature '
               'engineering"; code `bp3/bepipred3.py:34` (1281) 와 `:74` '
               '(1280)',
               "ESM-2 650M 잔기 임베딩(1280), 그리고 출시 모델에서는 항원 "
               "서열 길이 하나를 덧붙여 1281"),
    "d2_q": ("predictor_features",
             'doi:10.1371/journal.pcbi.1002829, "Predictions by surface '
             'measures" 와 "Using surface measures for epitope prediction"',
             "| DiscoTope-2.0 | - | **후보였으나 채택되지 않음**"),
    "d2_in": ("predictor_features",
              'doi:10.1371/journal.pcbi.1002829, "Using surface measures for '
              'epitope prediction" 와 "Combining log-odds and surface '
              'measure"',
              "9-mer 창의 epitope/non-epitope log-odds propensity 를 공간 "
              "이웃에서 합한 값"),
    "d2_uhs": ("predictor_features",
               'doi:10.1371/journal.pcbi.1002829, "Using surface measures '
               'for epitope prediction"',
               "the released method combines the log-odds score with UHS"),
    "d2_cand": ("predictor_features",
                'doi:10.1371/journal.pcbi.1002829, "Predictions by surface '
                'measures"',
                "half-sphere exposure as Hamelryck defined it, RSA, and a "
                "neighbour-count/RSA hybrid"),
    "d2_s2": ("feature_survey",
              "doi:10.1371/journal.pcbi.1002829, Table S2, as "
              "`docs/feature_survey.md` reads it",
              "the combination its Table S2 defines, which is the quantity "
              "`hse_discotope2` implements"),
    "d3_q": ("predictor_features",
             "doi:10.3389/fimmu.2024.1322712, Table 1 과 \"Feature "
             "calculation and data filtering\"; code "
             "`discotope3/make_dataset.py:738-741`",
             "| DiscoTope-3.0 | **예측 구조에 한해 읽는다."),
    "d3_in": ("predictor_features",
              "doi:10.3389/fimmu.2024.1322712, Table 1; code "
              "`discotope3/make_dataset.py:571-576` 와 `:755-762`",
              "ESM-IF1 inverse-folding 임베딩(512), 서열 one-hot(20), 항원 "
              "길이(1), pLDDT(1), 구조 종류 플래그(1), Shrake-Rupley RSA(1)"),
    "d3_b": ("predictor_features",
             "code `discotope3/make_dataset.py:735-741`, quoted in the "
             "document",
             "pdb_bfacs = np.full(len(IF1_tensor), 100)"),
    "sep_q": ("predictor_features",
              'doi:10.1093/nar/gkz413, "Algorithm of SEPPA 3.0" Step 2-4',
              "| SEPPA 3.0 | - | - | - | doi:10.1093/nar/gkz413"),
    "sep_aa": ("predictor_features",
               'doi:10.1093/nar/gkz413, "Algorithm of SEPPA 3.0"',
               "통합 AAindex 값, glycosylation 관련 AAindex"),
    "ell_pi": ("predictor_features",
               'doi:10.1186/1471-2105-9-514, "ElliPro Method"',
               "열 가지 중 돌출도를 쓰는 유일한 방법이고, CX 가 아니라 "
               "ellipsoid 쪽이다"),
    "ell_in": ("predictor_features",
               'doi:10.1186/1471-2105-9-514, "The tool input", "3D Structure '
               'Modeling", "ElliPro Method"',
               "세 알고리즘뿐"),
    "eps_q": ("predictor_features",
              'doi:10.1186/1471-2105-11-381, "Background" 와 "Support Vector '
              'Regression / Training procedure"',
              "| EPSVR | - | - | - | doi:10.1186/1471-2105-11-381"),
    "eps_in": ("predictor_features",
               'doi:10.1186/1471-2105-11-381, "Background", "Datasets / '
               'Training set", "Prediction procedure"',
               "여섯 속성: residue epitope propensity, conservation score, "
               "side chain energy score, 중심 잔기의 contact number, surface "
               "planarity score, 이차구조 조성"),
    "near": ("predictor_features",
             "the document's note on the two protrusion indices",
             "Those are density and compactness measures."),
    "bep_hse": ("predictor_features",
                "doi:10.1093/bioinformatics/btn199, title and summary; the "
                "full text was not read",
                "**예 — 여러 거리에서의 HSE 가 두 축 중 하나다**"),
    "bep_un": ("predictor_features",
               "doi:10.1093/bioinformatics/btn199, title and summary; the "
               "full text was not read",
               "그 두 축 외에 무엇이 더 있는지는 전문을 보지 못해 확인 못 함"),
    "bep_prop": ("predictor_features",
                 "doi:10.1093/bioinformatics/btn199, title and summary; the "
                 "full text was not read",
                 "아미노산 propensity 점수와 여러 거리 문턱에서의 half-sphere "
                 "exposure 의 조합"),
    "sem_q": ("predictor_features",
              'doi:10.1093/nar/gkae386, "SEMA-1D ensemble" 와 "SEMA-3D '
              'ensemble"',
              "| SEMA 2.0 | - | - | - | doi:10.1093/nar/gkae386"),
    "sem_in": ("predictor_features",
               'doi:10.1093/nar/gkae386, "SEMA-1D ensemble", "SEMA-3D '
               'ensemble", "Epitope prediction"',
               "SEMA-1D: ESM-2 3B 임베딩 앙상블."),
    "sem_bb": ("predictor_features",
               "the document's note on what SEMA-3D encodes",
               "There is no stage at which a per-atom column of the file is "
               "read"),
    "e3d_q": ("predictor_features",
              "doi:10.1093/bib/bbab423, 요약만. 전문 미열람",
              "| epitope3D | 확인 못 함 | 확인 못 함 | 확인 못 함 |"),
    "e3d_in": ("predictor_features",
               "doi:10.1093/bib/bbab423, 요약",
               "그 그래프가 무엇을 노드와 간선으로 세는지, 어떤 보조 속성이 "
               "붙는지는 읽지 못했다"),
}


def row(quantity_key, scale_key, **over):
    """One method's eleven cells: the default mark for each half, then the
    cells that differ, keyed by feature name."""
    cell = {f: ("-", quantity_key) for f in QUANTITIES}
    cell.update({f: ("-", scale_key) for f in SCALES})
    for feature, value in over.items():
        if feature not in cell:
            raise SystemExit("no such feature: " + feature)
        cell[feature] = value
    return cell


#: The grid. Ten entries, eleven cells each.
GRID = {
    "BepiPred-2.0": row("bp2_q", "bp2_in", parker=("?", "bp2_scale")),
    "BepiPred-3.0": row("bp3_q", "bp3_in"),
    "DiscoTope-2.0": row("d2_q", "d2_in",
                         hse_up=("+", "d2_uhs"),
                         hse_down=("t", "d2_cand"),
                         hse_discotope2=("+", "d2_s2")),
    "DiscoTope-3.0": row("d3_q", "d3_in", bfactor_z=("c", "d3_b")),
    "SEPPA 3.0": row("sep_q", "sep_aa",
                     ellipsoid_pi=("-", "near"), cx=("-", "near"),
                     parker=("?", "sep_aa"), emini=("?", "sep_aa"),
                     flexibility=("?", "sep_aa"),
                     kolaskar_tongaonkar=("?", "sep_aa"),
                     chou_fasman_turn=("?", "sep_aa")),
    "ElliPro": row("ell_in", "ell_in", ellipsoid_pi=("+", "ell_pi")),
    "EPSVR": row("eps_q", "eps_in",
                 ellipsoid_pi=("-", "near"), cx=("-", "near")),
    "BEpro (PEPITO)": row("bep_un", "bep_prop",
                          ellipsoid_pi=("?", "bep_un"), cx=("?", "bep_un"),
                          hse_up=("+", "bep_hse"), hse_down=("+", "bep_hse"),
                          hse_discotope2=("?", "bep_un"),
                          bfactor_z=("?", "bep_un"),
                          parker=("?", "bep_prop"), emini=("?", "bep_prop"),
                          flexibility=("?", "bep_prop"),
                          kolaskar_tongaonkar=("?", "bep_prop"),
                          chou_fasman_turn=("?", "bep_prop")),
    "SEMA 2.0": row("sem_q", "sem_in", bfactor_z=("-", "sem_bb")),
    "epitope3D": row("e3d_q", "e3d_in",
                     ellipsoid_pi=("?", "e3d_q"), cx=("?", "e3d_q"),
                     hse_up=("?", "e3d_q"), hse_down=("?", "e3d_q"),
                     hse_discotope2=("?", "e3d_q"),
                     bfactor_z=("?", "e3d_q"),
                     parker=("?", "e3d_in"), emini=("?", "e3d_in"),
                     flexibility=("?", "e3d_in"),
                     kolaskar_tongaonkar=("?", "e3d_in"),
                     chou_fasman_turn=("?", "e3d_in")),
}

#: What the grid cannot carry. Each is a statement about the source, not a
#: finding about a method, and each names what it rests on.
NOTES = (
    ("The document's rule on an unreached source, and two sentences that "
     "depart from it",
     "The document states that `확인 못 함` \"is not a finding that the "
     "method does not use the quantity\". Its note on the protrusion "
     "indices then says the CX index \"appears in none of the ten\", and "
     "its conclusion says \"not one carries the crystallographic B-factor "
     "or any normalisation of it\" - two statements that cover the ten "
     "including the two methods whose own cells in its table are "
     "`확인 못 함`. This table follows the per-method table, so those cells "
     "are `?` here and the wider sentences are not applied. Which reading "
     "is right is a question for the source document and is left open."),
    ("The D2 column is one method's own quantity",
     "`hse_discotope2` is the combination of the two half-sphere counts "
     "that DiscoTope 2.0's Table S2 defines, which is why that method's "
     "cell is `+` and not an absence. The source document does not cite "
     "that table; what it records is that the released model's surface term "
     "is the upper count alone. `docs/feature_survey.md` carries the "
     "combination, the radius this work used and the radius that table "
     "reports for it. Both statements stand as they are."),
    ("A propensity term whose table is not named leaves a scale cell open",
     "A propensity the document names as epitope-derived is none of the "
     "five scales this work carries, and those cells are `-`: that covers "
     "the log-odds propensity of one method and the residue epitope "
     "propensity of another. Three input lists instead name a "
     "physicochemical term without naming which published table supplies "
     "it, and every scale this work carries is such a table. One names a "
     "hydrophobicity and a polarity term, which leaves its hydrophilicity "
     "cell open and no other; one names two AAindex terms and one an amino "
     "acid propensity score, which leaves all five open. The absence of "
     "that gap from the document's own list of what was not established is "
     "recorded here and not filled in."),
    ("Two locators for one snippet",
     "The per-method table cites `discotope3/make_dataset.py:738-741` for "
     "the B column and the note quotes the same snippet as "
     "`discotope3/make_dataset.py:735-741`. The quoted lines are what the "
     "cell rests on; the three-line disagreement between the two locators "
     "is left as found."),
    ("What the five scale columns are not a statement about",
     "The source document puts the propensity-scale tools of the IEDB "
     "outside its scope, on the ground that a scale is not a predictor with "
     "an input list to enumerate. The five scale columns here are therefore "
     "about the ten methods tabled above and about nothing else: a `-` says "
     "that method's enumerated inputs do not include the scale, not that "
     "the scale is unavailable or unused elsewhere."),
)

WIDTH = 72


def normalised(text):
    """The document with every run of whitespace collapsed, so that a
    quotation can be written as a sentence and still be found across the
    line breaks the document wraps it at."""
    return re.sub(r"\s+", " ", text)


def module_from(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def tabled_methods(text):
    """The first column of the document's method tables, in order of first
    appearance. A method table is one whose first column is headed 방법; the
    document's other table lists what was not established and is skipped."""
    seen, inside = [], False
    for line in text.splitlines():
        if not line.startswith("| "):
            inside = False
            continue
        first = line.split("|")[1].strip()
        if first == "방법":
            inside = True
            continue
        if not inside or first == "---" or not first:
            continue
        if first not in seen:
            seen.append(first)
    return tuple(seen)


def check():
    """Every way this file can be wrong about its source, checked before a
    line of the table is written."""
    score = module_from("db5score", "analysis/db5/score.py")
    if tuple(score.TESTED) != FEATURES:
        raise SystemExit("the eleven columns are not the tested features: "
                         + repr(tuple(score.TESTED)))

    text = {name: path.read_text(encoding="utf-8")
            for name, path in DOCS.items()}
    flat = {name: normalised(body) for name, body in text.items()}

    named = tabled_methods(text["predictor_features"])
    if named != METHODS:
        raise SystemExit("the methods are not the document's: " + repr(named))

    for key, (document, locator, quote) in sorted(EVIDENCE.items()):
        if document not in flat:
            raise SystemExit(key + ": no such document")
        if normalised(quote) not in flat[document]:
            raise SystemExit(key + ": not in " + document + ": " + quote)
        if not locator.strip():
            raise SystemExit(key + ": no locator")

    marks = {mark for mark, _ in MARKS}
    used = set()
    for method in METHODS:
        cells = GRID[method]
        if set(cells) != set(FEATURES):
            raise SystemExit(method + ": the eleven cells are not filled")
        for feature in FEATURES:
            mark, key = cells[feature]
            if mark not in marks:
                raise SystemExit(method + " " + feature + ": " + mark)
            if key not in EVIDENCE:
                raise SystemExit(method + " " + feature + ": no evidence")
            used.add(key)
    unused = sorted(set(EVIDENCE) - used)
    if unused:
        raise SystemExit("evidence no cell uses: " + ", ".join(unused))
    return text


def letters():
    """One footnote letter per evidence key, in the order the table reads."""
    order = []
    for method in METHODS:
        for feature in FEATURES:
            key = GRID[method][feature][1]
            if key not in order:
                order.append(key)
    alphabet = ("abcdefghijklmnopqrstuvwxyz"
                "ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    if len(order) > len(alphabet):
        raise SystemExit("more evidence than letters: %d" % len(order))
    return {key: alphabet[i] for i, key in enumerate(order)}


def wrapped(text, indent, width=WIDTH):
    """Fill to `width`, every line indented by `indent` spaces."""
    lines, line = [], ""
    for word in text.split():
        if line and len(line) + 1 + len(word) > width - indent:
            lines.append(" " * indent + line)
            line = word
        else:
            line = (line + " " + word) if line else word
    if line:
        lines.append(" " * indent + line)
    return lines


def table(mark_of):
    """The three-rule grid: one rule above the head, one below it, one under
    the body. No other rule, no colour, no emphasis."""
    name = max(len(m) for m in METHODS) + 1
    heads = [short for _, short, _ in HEAD]
    cell = max(max(len(h) for h in heads), 3) + 1
    head = "method".ljust(name) + "".join(h.rjust(cell) for h in heads)
    rule = "=" * len(head)
    thin = "-" * len(head)
    out = [rule, head, thin]
    for method in METHODS:
        line = method.ljust(name)
        for feature in FEATURES:
            mark, key = GRID[method][feature]
            line += (mark + mark_of[key]).rjust(cell)
        out.append(line)
    out.append(rule)
    return out


def tally():
    """How many cells carry each mark, counted rather than asserted."""
    counts = {mark: 0 for mark, _ in MARKS}
    for method in METHODS:
        for feature in FEATURES:
            counts[GRID[method][feature][0]] += 1
    return counts


def report(mark_of):
    out = []
    out.append("Table 1. What the surveyed predictors take, against the "
               "features scored here")
    out.append("=" * WIDTH)
    out.append("")
    out.extend(wrapped(
        "Ten published B-cell epitope predictors against the eleven features "
        "this work scores. Every cell is a reading of "
        "`docs/predictor_features.md`, which is the working behind the "
        "column of `docs/feature_survey.md` headed \"Carried by which "
        "predictor\"; the letter in a cell is the footnote that gives the "
        "document, the locator and the words the cell rests on. The control "
        "column of the feature study, relative solvent accessibility, is "
        "not one of the eleven and has no column here.", 0))
    out.append("")
    out.extend(table(mark_of))
    out.append("")

    out.append("The columns")
    out.append("-" * WIDTH)
    for key, short, full in HEAD:
        out.append("  %-4s %-22s %s" % (short, key, full))
    out.append("")

    out.append("The marks")
    out.append("-" * WIDTH)
    counts = tally()
    for mark, meaning in MARKS:
        lines = wrapped("%s  %s" % (mark, meaning), 6)
        lines[0] = "  " + lines[0].lstrip()
        out.extend(lines)
        out.append("      cells: %d" % counts[mark])
    out.append("")
    out.append("  %d methods, %d features, %d cells."
               % (len(METHODS), len(FEATURES),
                  len(METHODS) * len(FEATURES)))
    out.append("")

    out.append("The evidence, cell by cell")
    out.append("-" * WIDTH)
    out.extend(wrapped(
        "One entry per letter. The locator is the document's own; the "
        "quotation is checked against the document word for word every time "
        "this table is rebuilt, so a cell cannot outlive the sentence it "
        "came from.", 2))
    out.append("")
    for key, letter in mark_of.items():
        document, locator, quote = EVIDENCE[key]
        where = {"predictor_features": "docs/predictor_features.md",
                 "feature_survey": "docs/feature_survey.md"}[document]
        cells = ["%s %s" % (method, feature)
                 for method in METHODS for feature in FEATURES
                 if GRID[method][feature][1] == key]
        out.append("  (%s) %s" % (letter, where))
        out.extend(wrapped("locator: " + locator, 7))
        out.extend(wrapped("quoted: " + quote, 7))
        out.extend(wrapped("cells (%d): %s" % (len(cells), "; ".join(cells)),
                           7))
        out.append("")

    out.append("What the grid cannot carry")
    out.append("-" * WIDTH)
    for title, body in NOTES:
        out.extend(wrapped(title, 2))
        out.extend(wrapped(body, 4))
        out.append("")
    return out


def rows(mark_of):
    yield ("method", "feature", "mark", "note", "document", "locator")
    for method in METHODS:
        for feature in FEATURES:
            mark, key = GRID[method][feature]
            document, locator, _ = EVIDENCE[key]
            where = {"predictor_features": "docs/predictor_features.md",
                     "feature_survey": "docs/feature_survey.md"}[document]
            yield (method, feature, mark, mark_of[key], where,
                   " ".join(locator.split()))


def main():
    check()
    mark_of = letters()
    out = ROOT / "analysis" / "feat" / "table_one.txt"
    out.write_text("\n".join(report(mark_of)).rstrip() + "\n",
                   encoding="utf-8")
    table_tsv = ROOT / "analysis" / "feat" / "table_one.tsv"
    table_tsv.write_text(
        "".join("\t".join(r) + "\n" for r in rows(mark_of)), encoding="utf-8")
    counts = tally()
    print("%d methods x %d features = %d cells"
          % (len(METHODS), len(FEATURES), len(METHODS) * len(FEATURES)))
    print("  " + ", ".join("%s %d" % (m, counts[m]) for m, _ in MARKS))
    print("%d evidence entries, every quotation found in its document"
          % len(EVIDENCE))
    print("wrote %s" % out.relative_to(ROOT))
    print("wrote %s" % table_tsv.relative_to(ROOT))


if __name__ == "__main__":
    main()
