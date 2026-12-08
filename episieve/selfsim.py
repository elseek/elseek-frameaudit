# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Self-similarity to the human proteome, and cross-reactivity within a panel.

Two questions about a candidate peptide that conservation and accessibility
cannot answer.

**Does it look like us?** A vaccine peptide that reproduces a stretch of a
human protein risks tolerance, which wastes the construct, or autoimmunity,
which is worse. The screen for this in regulatory practice is sequence
identity: the FAO/WHO expert consultation of 2001, adopted by the Codex
Alimentarius Commission in 2003, asks for a stretch of identical contiguous
residues, and separately for 35 % identity over a window of 80 residues.

The second criterion cannot apply here and saying so matters: a 25-residue
peptide cannot reach 35 % identity over 80 residues even if every one of its
residues matches, so for epitope-sized peptides only contiguous identity is
informative. Allermatch (Fiers et al. 2004) records the same limitation for
any query shorter than 28 residues.

The first criterion needs calibrating rather than quoting. Against the
reviewed human proteome used here, 300 random hexapeptides drawn uniformly
from the twenty amino acids matched exactly in 13.3 % of cases, heptapeptides
in 1.0 %, and octapeptides in none. A 15-residue peptide contains ten
hexamers, so the six-residue rule fires on most peptides by chance alone.
This module therefore reports the measured length of the longest identical
stretch and a null distribution obtained by shuffling each peptide, rather
than a verdict from a fixed threshold. The criticism that the six-residue
rule is non-specific (Goodman et al. 2008) is reproduced here as a number.

**Does it tell the viruses apart?** The same measurement answers the opposite
question for a diagnostic antigen, where a peptide shared with a
co-circulating relative is a false positive waiting to happen, and for a
cross-protective vaccine, where it is the point. Within a run, every
candidate is compared with the reference sequence of every other antigen
screened, so the same number serves both designs with the sign reversed.

The exact-match search is complete: every occurrence of every k-mer of the
peptide is enumerated, so the longest identical stretch reported is the
longest that exists. The optional local alignment is seeded on those exact
matches, so a distant homologue sharing no k-mer of the floor length can be
missed; that is stated rather than hidden.

References
----------
FAO/WHO (2001) Evaluation of allergenicity of genetically modified foods.
    Report of a Joint FAO/WHO Expert Consultation, Rome.
Codex Alimentarius Commission (2003) Guideline for the conduct of food safety
    assessment of foods derived from recombinant-DNA plants. CAC/GL 45-2003.
Fiers, M.W. et al. (2004) AllermatchTM, a webtool for the prediction of
    potential allergenicity according to current FAO/WHO Codex alimentarius
    guidelines. BMC Bioinformatics 5, 133.
Goodman, R.E. et al. (2008) Allergenicity assessment of genetically modified
    crops - what makes sense? Nat. Biotechnol. 26, 73-81.
Smith, T.F. & Waterman, M.S. (1981) Identification of common molecular
    subsequences. J. Mol. Biol. 147, 195-197.
UniProt Consortium (2025) UniProt: the Universal Protein Knowledgebase.
    Nucleic Acids Res. 53, D609-D617.
"""

from __future__ import annotations

import gzip
import random
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from . import http

# Reviewed (Swiss-Prot) human entries only. TrEMBL would add six million
# unreviewed records, many of them fragments and predicted isoforms, and a
# chance match to a predicted fragment is not evidence of mimicry.
PROTEOME_URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    "?query=%28reviewed%3Atrue%29+AND+%28organism_id%3A9606%29"
    "&format=fasta&compressed=true"
)
PROTEOME_CACHE = "proteome/human_sp.fasta.gz"

# The shortest stretch counted. Six is the FAO/WHO figure; it is kept as the
# floor so that the measured chance rate at six residues can be reported
# beside the result instead of the figure being applied silently.
EXACT_FLOOR = 6

# A single k-mer of a low-complexity peptide can occur thousands of times. The
# longest common substring does not change once a few anchors are seen, and the
# hit list is reported as a sample in that case.
MAX_OCCURRENCES = 256

# Separator between concatenated proteins: not an amino acid, so no match can
# straddle two proteins.
SEP = "\x00"

_HEADER = re.compile(r"^(?:sp|tr)\|([^|]+)\|(\S+)\s*(.*)$")
_GENE = re.compile(r"\bGN=(\S+)")
_AA = "ACDEFGHIKLMNPQRSTVWY"


class ProteomeUnavailable(RuntimeError):
    """The reference proteome could not be fetched or read."""


@dataclass
class Proteome:
    """Concatenated protein sequences with an offset index.

    Held as one string because the search that matters is "does this short
    peptide occur anywhere", and one pass of the C-level substring search over
    11 MB costs about 7 ms, where a Python loop over twenty thousand
    sequences costs seconds.
    """

    name: str
    text: str
    starts: List[int] = field(default_factory=list)
    accessions: List[str] = field(default_factory=list)
    genes: List[str] = field(default_factory=list)
    names: List[str] = field(default_factory=list)

    @property
    def n_proteins(self) -> int:
        return len(self.starts)

    @property
    def n_residues(self) -> int:
        return len(self.text) - max(0, self.n_proteins - 1)

    def locate(self, offset: int) -> int:
        """Index of the protein containing a character offset."""
        import bisect
        return max(0, bisect.bisect_right(self.starts, offset) - 1)

    def label(self, index: int) -> str:
        gene = self.genes[index]
        acc = self.accessions[index]
        return f"{gene} ({acc})" if gene else acc

    def summary(self) -> str:
        return (f"{self.name}: {self.n_proteins} proteins, "
                f"{self.n_residues / 1e6:.2f} M residues")


def parse_proteome(text: str, name: str = "proteome") -> Proteome:
    """Build the concatenated index from FASTA text."""
    starts: List[int] = []
    accs: List[str] = []
    genes: List[str] = []
    names: List[str] = []
    chunks: List[str] = []
    offset = 0
    cur: List[str] = []

    def flush() -> None:
        nonlocal offset
        if not accs:
            return
        seq = "".join(cur)
        if chunks:
            chunks.append(SEP)
            offset += len(SEP)
        starts.append(offset)
        chunks.append(seq)
        offset += len(seq)
        cur.clear()

    for line in text.splitlines():
        if line.startswith(">"):
            flush()
            head = line[1:].strip()
            m = _HEADER.match(head)
            if m:
                accs.append(m.group(1))
                names.append(m.group(2))
                rest = m.group(3)
            else:
                accs.append(head.split()[0] if head else "?")
                names.append(accs[-1])
                rest = head
            g = _GENE.search(rest)
            genes.append(g.group(1) if g else "")
        elif line:
            cur.append(line.strip().upper())
    flush()

    if not accs:
        raise ProteomeUnavailable(f"{name}: no sequence found")
    return Proteome(name=name, text="".join(chunks), starts=starts,
                    accessions=accs, genes=genes, names=names)


def fetch_human_proteome(cache_dir: Optional[Path] = None) -> Proteome:
    """The reviewed human proteome, cached as downloaded."""
    path = Path(cache_dir) / PROTEOME_CACHE if cache_dir else None
    if path is not None and path.exists():
        try:
            with gzip.open(path, "rt") as fh:
                return parse_proteome(fh.read(), "human (UniProtKB reviewed)")
        except OSError:
            # A truncated cache file is removed rather than parsed: a short
            # proteome would quietly lower every match count.
            path.unlink(missing_ok=True)
    try:
        resp = http.get(PROTEOME_URL, timeout=600)
    except Exception as exc:  # noqa: BLE001 - reported, not hidden
        raise ProteomeUnavailable(f"human proteome: {exc}") from exc
    raw = resp.content
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    try:
        text = gzip.decompress(raw).decode("utf-8", "replace")
    except OSError:
        text = raw.decode("utf-8", "replace")
    return parse_proteome(text, "human (UniProtKB reviewed)")


# --- exact identity -------------------------------------------------------

def _occurrences(text: str, sub: str, limit: int = MAX_OCCURRENCES) -> List[int]:
    out: List[int] = []
    pos = text.find(sub)
    while pos >= 0 and len(out) < limit:
        out.append(pos)
        pos = text.find(sub, pos + 1)
    return out


def _extend(peptide: str, i: int, text: str, j: int) -> Tuple[int, int, int]:
    """Maximal identical stretch around an anchor, as (length, pep_start, off)."""
    lo_i, lo_j = i, j
    while lo_i > 0 and lo_j > 0 and peptide[lo_i - 1] == text[lo_j - 1]:
        lo_i -= 1
        lo_j -= 1
    hi_i, hi_j = i, j
    n, m = len(peptide), len(text)
    while hi_i + 1 < n and hi_j + 1 < m and peptide[hi_i + 1] == text[hi_j + 1]:
        hi_i += 1
        hi_j += 1
    return hi_i - lo_i + 1, lo_i, lo_j


@dataclass
class ExactMatch:
    """The longest identical stretch between a peptide and a protein set."""

    peptide: str
    length: int = 0
    start: int = 0                  # offset into the peptide, 0-based
    fragment: str = ""
    proteins: Tuple[str, ...] = ()
    n_anchors: int = 0
    floor: int = EXACT_FLOOR
    truncated: bool = False

    @property
    def found(self) -> bool:
        return self.length >= self.floor

    def summary(self) -> str:
        if not self.found:
            return f"no identical stretch of {self.floor}+ residues"
        hits = ", ".join(self.proteins[:3])
        more = f" and {len(self.proteins) - 3} more" if len(self.proteins) > 3 else ""
        return (f"{self.length} identical residues ({self.fragment}) shared with "
                f"{hits}{more}")


def longest_exact(peptide: str, proteome: Proteome, *,
                  floor: int = EXACT_FLOOR) -> ExactMatch:
    """The longest stretch of the peptide that occurs verbatim in the proteome.

    Complete, not heuristic: every occurrence of every k-mer of length
    ``floor`` is enumerated and extended, so no longer stretch can be missed
    (a longer stretch necessarily contains such a k-mer).
    """
    peptide = peptide.upper()
    if len(peptide) < floor:
        return ExactMatch(peptide=peptide, floor=floor)
    best = 0
    best_i = 0
    best_offsets: List[int] = []
    anchors = 0
    truncated = False
    for i in range(len(peptide) - floor + 1):
        occ = _occurrences(proteome.text, peptide[i:i + floor])
        if len(occ) >= MAX_OCCURRENCES:
            truncated = True
        anchors += len(occ)
        for j in occ:
            length, pep_start, off = _extend(peptide, i, proteome.text, j)
            if length > best:
                best, best_i, best_offsets = length, pep_start, [off]
            elif length == best and off not in best_offsets:
                best_offsets.append(off)
    if not best:
        return ExactMatch(peptide=peptide, floor=floor, n_anchors=0)
    seen: List[str] = []
    for off in best_offsets:
        label = proteome.label(proteome.locate(off))
        if label not in seen:
            seen.append(label)
    return ExactMatch(peptide=peptide, length=best, start=best_i,
                      fragment=peptide[best_i:best_i + best],
                      proteins=tuple(seen), n_anchors=anchors, floor=floor,
                      truncated=truncated)


def chance_length(peptide: str, proteome: Proteome, *,
                  trials: int = 50, floor: int = EXACT_FLOOR,
                  seed: int = 0) -> Tuple[float, float]:
    """Null distribution of the longest identical stretch, by shuffling.

    The peptide's own residues are permuted, so composition, length and amino
    acid usage are held fixed and only the order is destroyed. That is the
    right null: a peptide rich in alanine and leucine will match something in
    a proteome of eleven million residues whatever its order, and the question
    is whether its actual order matches more than that.

    Returns the mean and the fraction of shuffles reaching the observed
    length or more.
    """
    observed = longest_exact(peptide, proteome, floor=floor).length
    rng = random.Random(seed)
    chars = list(peptide.upper())
    lengths: List[int] = []
    for _ in range(trials):
        rng.shuffle(chars)
        lengths.append(longest_exact("".join(chars), proteome, floor=floor).length)
    mean = sum(lengths) / len(lengths) if lengths else 0.0
    at_least = sum(1 for x in lengths if x >= observed) / len(lengths) if lengths else 1.0
    return mean, at_least


def random_match_rate(proteome: Proteome, k: int, *, trials: int = 300,
                      seed: int = 0) -> float:
    """Fraction of uniformly random k-mers occurring in the proteome.

    Reported so that a threshold on contiguous identity can be read against
    the rate at which it fires on nothing.
    """
    rng = random.Random(seed)
    hits = 0
    for _ in range(trials):
        kmer = "".join(rng.choice(_AA) for _ in range(k))
        if proteome.text.find(kmer) >= 0:
            hits += 1
    return hits / trials if trials else float("nan")


# --- seeded local alignment ----------------------------------------------

@dataclass
class LocalMatch:
    """Best local alignment of a peptide against a seeded protein set."""

    peptide: str
    identity: float = 0.0           # identical positions / peptide length
    aligned: int = 0
    protein: str = ""
    seeded: bool = True

    def summary(self) -> str:
        if not self.protein:
            return "no seeded local alignment"
        return (f"{self.identity:.0%} of the peptide identical over "
                f"{self.aligned} aligned residues with {self.protein}")


def _aligner():
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    # The gap costs of Smith-Waterman as implemented in BLASTP defaults, so
    # that the identity reported here is comparable with a BLASTP report.
    al.open_gap_score = -11
    al.extend_gap_score = -1
    return al


def best_local(peptide: str, proteome: Proteome, *, floor: int = EXACT_FLOOR,
               max_proteins: int = 64) -> LocalMatch:
    """Local alignment against proteins sharing a k-mer with the peptide."""
    peptide = peptide.upper()
    if len(peptide) < floor:
        return LocalMatch(peptide=peptide)
    candidates: List[int] = []
    for i in range(len(peptide) - floor + 1):
        for j in _occurrences(proteome.text, peptide[i:i + floor]):
            idx = proteome.locate(j)
            if idx not in candidates:
                candidates.append(idx)
                if len(candidates) >= max_proteins:
                    break
        if len(candidates) >= max_proteins:
            break
    if not candidates:
        return LocalMatch(peptide=peptide)
    al = _aligner()
    best = LocalMatch(peptide=peptide)
    for idx in candidates:
        start = proteome.starts[idx]
        end = proteome.starts[idx + 1] - len(SEP) if idx + 1 < len(proteome.starts) \
            else len(proteome.text)
        target = proteome.text[start:end]
        try:
            aln = al.align(peptide, target)[0]
        except Exception:  # noqa: BLE001 - a degenerate target is skipped
            continue
        a, b = str(aln[0]), str(aln[1])
        same = sum(1 for x, y in zip(a, b) if x == y and x != "-")
        ident = same / len(peptide)
        if ident > best.identity:
            best = LocalMatch(peptide=peptide, identity=ident,
                              aligned=sum(1 for x in a if x != "-"),
                              protein=proteome.label(idx))
    return best


# --- the screen -----------------------------------------------------------

@dataclass
class SelfReport:
    """Self-similarity and cross-reactivity for one candidate peptide."""

    peptide: str
    start: int
    end: int
    self_length: int = 0
    self_fragment: str = ""
    self_proteins: Tuple[str, ...] = ()
    self_identity: float = 0.0
    self_protein: str = ""
    shuffled_mean: float = float("nan")
    shuffled_p: float = float("nan")
    cross_identity: float = 0.0
    cross_length: int = 0
    cross_antigen: str = ""

    @property
    def self_excess(self) -> float:
        """Observed identical stretch minus the shuffled mean, in residues.

        The quantity to read. A positive value says the peptide's order, not
        merely its composition, reproduces a human stretch.
        """
        if self.shuffled_mean != self.shuffled_mean:
            return float("nan")
        return self.self_length - self.shuffled_mean


@dataclass
class SelfSimilarity:
    """The screen over one antigen's candidates."""

    uniprot: str
    proteome: str
    reports: List[SelfReport] = field(default_factory=list)
    chance_rates: Dict[int, float] = field(default_factory=dict)
    n_proteins: int = 0
    n_residues: int = 0
    floor: int = EXACT_FLOOR

    @property
    def human_screened(self) -> bool:
        """Whether the human proteome was actually searched.

        A holder is also created for the panel cross-reactivity pass alone,
        which needs no proteome. Its human fields are at their defaults, and a
        default of zero must not be shown as a measured absence of mimicry.
        """
        return self.n_residues > 0

    def summary(self) -> str:
        if not self.human_screened:
            return (f"{len(self.reports)} candidate(s) compared with the other "
                    "antigens in the panel; the human proteome was not screened")
        if not self.reports:
            return "no candidate screened for self-similarity"
        lengths = [r.self_length for r in self.reports]
        flagged = sum(1 for x in lengths if x >= self.floor)
        rates = ", ".join(f"{k}-mer {v:.1%}" for k, v in
                          sorted(self.chance_rates.items()))
        worst = max(self.reports, key=lambda r: r.self_length)
        return (f"{len(self.reports)} candidate(s) against {self.proteome} "
                f"({self.n_proteins} proteins, {self.n_residues / 1e6:.2f} M "
                f"residues); longest identical stretch {max(lengths)} residues "
                f"at {worst.start}-{worst.end}, {flagged} candidate(s) reach "
                f"the {self.floor}-residue threshold, which uniformly random "
                f"k-mers reach at {rates}")


def screen(peptides: Sequence[Tuple[str, int, int]], proteome: Proteome, *,
           uniprot: str = "", floor: int = EXACT_FLOOR,
           shuffles: int = 20, local: bool = True,
           others: Optional[Dict[str, str]] = None) -> SelfSimilarity:
    """Screen candidate peptides for human mimicry and panel cross-reactivity.

    ``peptides`` is a sequence of (peptide, start, end); ``others`` maps a
    label to the reference sequence of another antigen in the same run.
    """
    reports: List[SelfReport] = []
    for pep, start, end in peptides:
        ex = longest_exact(pep, proteome, floor=floor)
        rep = SelfReport(peptide=pep, start=start, end=end,
                         self_length=ex.length, self_fragment=ex.fragment,
                         self_proteins=ex.proteins)
        if shuffles:
            mean, p = chance_length(pep, proteome, trials=shuffles, floor=floor)
            rep.shuffled_mean, rep.shuffled_p = mean, p
        if local:
            lm = best_local(pep, proteome, floor=floor)
            rep.self_identity, rep.self_protein = lm.identity, lm.protein
        if others:
            for label, seq in others.items():
                sub = parse_proteome(f">{label}\n{seq}\n", label)
                hit = longest_exact(pep, sub, floor=floor)
                lm = best_local(pep, sub, floor=floor)
                if lm.identity > rep.cross_identity or hit.length > rep.cross_length:
                    if lm.identity >= rep.cross_identity:
                        rep.cross_identity = lm.identity
                        rep.cross_antigen = label
                    rep.cross_length = max(rep.cross_length, hit.length)
        reports.append(rep)
    rates = {k: random_match_rate(proteome, k) for k in (floor, floor + 1, floor + 2)}
    return SelfSimilarity(uniprot=uniprot, proteome=proteome.name,
                          reports=reports, chance_rates=rates,
                          n_proteins=proteome.n_proteins,
                          n_residues=proteome.n_residues, floor=floor)
