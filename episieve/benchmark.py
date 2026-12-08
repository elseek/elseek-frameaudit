# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Quantitative evaluation against experimentally determined epitopes.

Published propensity scales for linear B-cell epitopes were benchmarked by
Blythe & Flower (2005) and found to perform close to chance, so any claim that
a screen improves on them has to be measured rather than asserted. This module
scores the pipeline against curated assay outcomes from the IEDB and reports
ROC-AUC and average precision, which makes the contribution of each kind of
evidence visible.

Labels come from assay results, not from absence of evidence. A residue is
positive when it is covered by a peptide with a positive B-cell assay outcome,
and negative when it is covered only by peptides whose outcome was negative.
Residues covered by neither are left out of the evaluation entirely. Treating
untested residues as negatives, which is the usual shortcut, inflates every
figure, because the tested fraction of a glycoprotein is small and strongly
biased towards regions already suspected of being antigenic.

What the numbers do and do not support
--------------------------------------
The label set is itself biased, and no weighting here removes that. Peptide
based assays detect linear epitopes, so a method that finds conformational
epitopes is penalised for doing so. A negative outcome may reflect the assay
rather than the antigen: the peptide may have been presented out of context,
at the wrong length, or in a host that does not make that response. Published
negatives are also far scarcer than positives. The comparison is therefore
most meaningful between two methods on the same labels, which is how it is
used here, and least meaningful as an absolute accuracy for either.

References
----------
Blythe, M.J. & Flower, D.R. (2005) Benchmarking B cell epitope prediction:
    underperformance of existing methods. Protein Sci. 14, 246-248.
Vita, R. et al. (2019) The Immune Epitope Database (IEDB): 2018 update.
    Nucleic Acids Res. 47, D339-D343.
Hanley, J.A. & McNeil, B.J. (1982) The meaning and use of the area under a
    receiver operating characteristic (ROC) curve. Radiology 143, 29-36.
Saito, T. & Rehmsmeier, M. (2015) The precision-recall plot is more
    informative than the ROC plot when evaluating binary classifiers on
    imbalanced datasets. PLoS ONE 10, e0118432.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import http, iedb

IEDB_QUERY = iedb.QUERY

# Assay outcomes IEDB records. Anything beginning "Positive" counts as a
# detected response, at whatever strength.
_POSITIVE_PREFIX = "Positive"
_NEGATIVE = "Negative"


class BenchmarkUnavailable(RuntimeError):
    """No usable label set could be built for an antigen."""


@dataclass
class LabelledPeptide:
    sequence: str
    positive: bool
    hosts: Tuple[str, ...] = ()


@dataclass
class EpitopeLabels:
    """Per-residue positive and negative labels in reference coordinates."""

    uniprot: str
    length: int
    positive: np.ndarray
    negative: np.ndarray
    n_positive_peptides: int = 0
    n_negative_peptides: int = 0
    n_unmapped_peptides: int = 0

    @property
    def n_positive(self) -> int:
        return int(self.positive.sum())

    @property
    def n_negative(self) -> int:
        return int(self.negative.sum())

    @property
    def evaluable(self) -> np.ndarray:
        return self.positive | self.negative

    def summary(self) -> str:
        return (f"{self.n_positive_peptides} positive and "
                f"{self.n_negative_peptides} negative peptide(s) from IEDB "
                f"({self.n_unmapped_peptides} not found in the reference); "
                f"{self.n_positive} positive and {self.n_negative} negative "
                f"residues, {100.0 * self.evaluable.mean():.0f}% of the chain "
                f"evaluable")


def fetch_bcell_epitopes(uniprot: str, *, limit: int = 8000,
                         page: int = 1000,
                         host_contains: Optional[str] = None,
                         cache_dir: Optional[Path] = None,
                         timeout: int = 180) -> List[LabelledPeptide]:
    """Linear B-cell epitopes recorded for a UniProt antigen.

    ``host_contains`` restricts to responses raised in a given host, for
    example ``"Homo sapiens"``. Left unset, every host is kept: mouse and
    rabbit immunisations are a large part of the record and exclude far more
    data than they remove bias.

    Results are ordered by ``structure_id``, which the API requires whenever an
    offset is given, so that paging does not repeat or skip rows.
    """
    cache: Optional[Path] = None
    if cache_dir is not None:
        cache_dir = Path(cache_dir)
        cache_dir.mkdir(parents=True, exist_ok=True)
        cache = cache_dir / f"iedb-bcell-{uniprot}-n{limit}.json"
        if cache.exists():
            rows = json.loads(cache.read_text())
            return [LabelledPeptide(r["sequence"], r["positive"],
                                    tuple(r.get("hosts", ())))
                    for r in rows
                    if not host_contains
                    or any(host_contains.lower() in h.lower()
                           for h in r.get("hosts", ()))]

    out: List[LabelledPeptide] = []
    offset = 0
    while offset < limit:
        take = min(page, limit - offset)
        query = (
            f"{IEDB_QUERY}?parent_source_antigen_iris=cs.{{UNIPROT:{uniprot}}}"
            f"&structure_type=eq.Linear peptide"
            f"&bcell_ids=not.is.null"
            f"&select=structure_id,linear_sequence,qualitative_measures,host_organism_names"
            f"&order=structure_id.asc"
            f"&offset={offset}&limit={take}"
        )
        rows = http.get(query, timeout=timeout).json()
        if not isinstance(rows, list) or not rows:
            break
        for row in rows:
            seq = (row.get("linear_sequence") or "").strip().upper()
            measures = row.get("qualitative_measures") or []
            if not seq or not measures:
                continue
            hosts = tuple(row.get("host_organism_names") or ())
            if host_contains and not any(host_contains.lower() in h.lower()
                                         for h in hosts):
                continue
            positive = any(m.startswith(_POSITIVE_PREFIX) for m in measures)
            negative_only = bool(measures) and all(m == _NEGATIVE for m in measures)
            if positive:
                out.append(LabelledPeptide(seq, True, hosts))
            elif negative_only:
                out.append(LabelledPeptide(seq, False, hosts))
        if len(rows) < take:
            break
        offset += take
    if not out:
        raise BenchmarkUnavailable(
            f"IEDB returned no linear B-cell epitope for {uniprot}")
    if cache is not None and host_contains is None:
        cache.write_text(json.dumps(
            [{"sequence": p.sequence, "positive": p.positive,
              "hosts": list(p.hosts)} for p in out]))
    return out


def label_reference(sequence: str, peptides: Sequence[LabelledPeptide],
                    uniprot: str = "", *, min_length: int = 6) -> EpitopeLabels:
    """Project peptide outcomes onto the reference sequence.

    Peptides are located by exact substring match, and every occurrence is
    marked when a short peptide appears more than once. Peptides shorter than
    ``min_length`` are skipped: a four-residue match lands at many positions by
    chance and would label residues it never tested.

    A residue covered by both a positive and a negative peptide is called
    positive. The positive result is the one that demonstrates a response;
    the negative may reflect a different peptide boundary or assay context.
    """
    n = len(sequence)
    pos = np.zeros(n, dtype=bool)
    neg = np.zeros(n, dtype=bool)
    n_pos = n_neg = n_unmapped = 0

    for pep in peptides:
        s = pep.sequence
        if len(s) < min_length:
            continue
        hits = []
        start = sequence.find(s)
        while start != -1:
            hits.append(start)
            start = sequence.find(s, start + 1)
        if not hits:
            n_unmapped += 1
            continue
        if pep.positive:
            n_pos += 1
        else:
            n_neg += 1
        for h in hits:
            if pep.positive:
                pos[h:h + len(s)] = True
            else:
                neg[h:h + len(s)] = True

    neg &= ~pos
    return EpitopeLabels(uniprot=uniprot, length=n, positive=pos, negative=neg,
                         n_positive_peptides=n_pos, n_negative_peptides=n_neg,
                         n_unmapped_peptides=n_unmapped)


@dataclass
class PeptideSet:
    """Assayed peptides located in reference coordinates.

    The peptide, not the residue, is the unit the assay was performed on, and
    it is the unit used here. Residue-level evaluation needs a rule for
    residues covered by both a positive and a negative peptide, and on a
    thoroughly scanned antigen that rule decides the result: every one of the
    1273 residues of SARS-CoV-2 spike falls under some positive peptide, so no
    negative residue survives and the comparison cannot be made at all. At
    peptide level the two classes stay separate however dense the scanning.
    """

    uniprot: str
    length: int
    starts: np.ndarray
    ends: np.ndarray
    positive: np.ndarray
    n_unmapped: int = 0
    n_ambiguous: int = 0
    n_short: int = 0

    def __len__(self) -> int:
        return len(self.starts)

    @property
    def n_positive(self) -> int:
        return int(self.positive.sum())

    @property
    def n_negative(self) -> int:
        return int((~self.positive).sum())

    @property
    def peptide_lengths(self) -> np.ndarray:
        return (self.ends - self.starts).astype(float)

    def coverage(self) -> float:
        covered = np.zeros(self.length, dtype=bool)
        for s, e in zip(self.starts, self.ends):
            covered[s:e] = True
        return float(covered.mean())

    def summary(self) -> str:
        return (f"{len(self)} assayed peptide(s) mapped "
                f"({self.n_positive} positive, {self.n_negative} negative); "
                f"{self.n_unmapped} not found in the reference, "
                f"{self.n_short} below the length floor, "
                f"{self.n_ambiguous} at more than one position; "
                f"{100.0 * self.coverage():.0f}% of the chain covered")


def map_peptides(sequence: str, peptides: Sequence[LabelledPeptide],
                 uniprot: str = "", *, min_length: int = 7) -> PeptideSet:
    """Locate assayed peptides in the reference sequence by exact match.

    Identical sequences are collapsed, so a peptide tested in ten laboratories
    counts once rather than ten times. A sequence recorded with both a positive
    and a negative outcome is dropped: it carries no usable label, and guessing
    one would be the experimenter's call, not the pipeline's. A peptide found at
    more than one position is also dropped, since the assay cannot say which
    copy responded.
    """
    outcomes: Dict[str, set] = {}
    for pep in peptides:
        outcomes.setdefault(pep.sequence, set()).add(pep.positive)

    starts: List[int] = []
    ends: List[int] = []
    labels: List[bool] = []
    n_unmapped = n_ambiguous = n_short = 0

    for seq, obs in outcomes.items():
        if len(obs) != 1:
            n_ambiguous += 1
            continue
        if len(seq) < min_length:
            n_short += 1
            continue
        hits = []
        at = sequence.find(seq)
        while at != -1:
            hits.append(at)
            at = sequence.find(seq, at + 1)
        if not hits:
            n_unmapped += 1
            continue
        if len(hits) > 1:
            n_ambiguous += 1
            continue
        starts.append(hits[0])
        ends.append(hits[0] + len(seq))
        labels.append(next(iter(obs)))

    if not starts:
        raise BenchmarkUnavailable(
            f"no assayed peptide for {uniprot} could be located in the reference")

    return PeptideSet(
        uniprot=uniprot, length=len(sequence),
        starts=np.array(starts, dtype=int), ends=np.array(ends, dtype=int),
        positive=np.array(labels, dtype=bool),
        n_unmapped=n_unmapped, n_ambiguous=n_ambiguous, n_short=n_short,
    )


def score_peptides(track: np.ndarray, pset: PeptideSet) -> np.ndarray:
    """Mean of a per-residue track over each peptide, ignoring NaN."""
    t = np.asarray(track, dtype=float)
    out = np.full(len(pset), np.nan, dtype=float)
    for k, (s, e) in enumerate(zip(pset.starts, pset.ends)):
        if e > len(t):
            continue
        seg = t[s:e]
        seg = seg[np.isfinite(seg)]
        if len(seg):
            out[k] = float(seg.mean())
    return out


def residue_controls(length: int) -> Dict[str, np.ndarray]:
    """Confounders for a residue-level evaluation.

    Antibody footprints are not spread evenly along a glycoprotein: on spike
    they concentrate in the receptor-binding domain and the N-terminal domain.
    Any track that happens to be high there scores well without saying anything
    about antibody accessibility, so position in the chain is reported beside
    the real tracks.
    """
    return {"control: position in chain":
            np.arange(1, length + 1, dtype=float) / max(length, 1)}


def control_tracks(pset: PeptideSet) -> Dict[str, np.ndarray]:
    """Confounders that must not separate the classes.

    Peptide length and position in the chain are properties of how the antigen
    was studied, not of its antigenicity. If either reaches an appreciable
    ROC-AUC then the label set is structured, and a method that happens to
    correlate with it would score well for the wrong reason. Reporting them
    beside the real tracks makes that visible instead of leaving it assumed.
    """
    mid = 0.5 * (pset.starts + pset.ends) / max(pset.length, 1)
    return {
        "control: peptide length": pset.peptide_lengths,
        "control: position in chain": mid.astype(float),
    }


# ---------------------------------------------------------------------------
# Antibody-contact ground truth from solved complexes
# ---------------------------------------------------------------------------
# Peptide assays can only test what a linear peptide presents, so they cannot
# tell whether a site is reachable on the folded, glycosylated, oligomeric
# protein. The residues an antibody actually touches in a solved complex can.
# IEDB curates these as discontinuous epitopes with the contact residues
# listed, which gives a label set that the structural and glycan terms can be
# held against.

_RESIDUE_TOKEN = iedb.RESIDUE_TOKEN

# Contact lists are numbered on the sequence that was crystallised. For a
# variant spike carrying a deletion that is not the reference numbering, and
# the shift is a few residues: enough, in the receptor-binding motif, to move a
# label from one loop to the next. Each record is therefore checked against the
# reference and shifted by the offset that explains it, if one does.
CONTACT_OFFSET_SEARCH = 40
CONTACT_MIN_AGREEMENT = 0.8

# IEDB files two different kinds of record as discontinuous epitopes, and only
# one of them is an antibody footprint. A record that cites a PDB entry carries
# the contacts read off a solved complex: for SARS-CoV-2 spike those 867
# records have a median of 17 residues and only 2 % fall below eight. A record
# that cites none is a point annotation, usually an escape position: the other
# 671 spike records have a median of 3 residues and 74 % fall below eight, and
# for influenza HA 545 of 681 records are of this kind with a median of 2.
# Pooling them scatters single-residue positives across the surface and makes
# the label set measure escape mapping as much as antibody reach, so a cited
# structure is required by default.
CONTACT_REQUIRE_PDB = True


@dataclass
class ContactEpitope:
    """One antibody footprint, in reference coordinates."""

    residues: Tuple[int, ...]
    positive: bool
    antibody: str = ""
    pdb_ids: Tuple[str, ...] = ()
    offset: int = 0
    agreement: float = 1.0


@dataclass
class ContactLabels:
    """Residues antibodies have been seen to touch, and residues they have not."""

    uniprot: str
    length: int
    contact_count: np.ndarray
    positive: np.ndarray
    negative: np.ndarray
    n_epitopes: int = 0
    n_shifted: int = 0
    n_discarded: int = 0
    n_without_structure: int = 0
    n_antibodies: int = 0
    n_structures: int = 0
    median_footprint: float = float("nan")
    # The individual footprints, kept so that a site-level method can be
    # scored against each one rather than against their union. Pooling the
    # residues of 772 footprints covers most of the surface and so cannot
    # distinguish a method that finds one epitope from one that finds all.
    epitopes: Tuple[ContactEpitope, ...] = ()

    @property
    def evaluable(self) -> np.ndarray:
        return self.positive | self.negative

    def summary(self) -> str:
        return (f"{self.n_epitopes} antibody footprint(s) of median "
                f"{self.median_footprint:.0f} residues, from "
                f"{self.n_structures} structure(s) and {self.n_antibodies} "
                f"antibody/antibodies ({self.n_shifted} renumbered onto the "
                f"reference, {self.n_discarded} discarded as unmappable, "
                f"{self.n_without_structure} skipped as point annotations with "
                f"no cited structure); {int(self.positive.sum())} contacted and "
                f"{int(self.negative.sum())} never-contacted residue(s)")


def fetch_contact_epitopes(uniprot: str, *, limit: int = 8000,
                           page: int = 1000,
                           cache_dir: Optional[Path] = None,
                           timeout: int = 180) -> List[Dict[str, object]]:
    """Raw discontinuous B-cell epitope records for a UniProt antigen.

    Thin wrapper over :func:`episieve.iedb.fetch_discontinuous`, which the
    escape filter shares, translating its error into the benchmark's own so a
    missing antigen reads the same as any other unavailable label set.
    """
    try:
        return iedb.fetch_discontinuous(uniprot, limit=limit, page=page,
                                        cache_dir=cache_dir, timeout=timeout)
    except iedb.IEDBUnavailable as exc:
        raise BenchmarkUnavailable(str(exc)) from exc


def _contact_tokens(row: Dict[str, object]) -> List[Tuple[str, int]]:
    return iedb.residue_tokens(row)


def contact_labels(sequence: str, rows: Sequence[Dict[str, object]],
                   uniprot: str = "", *,
                   require_pdb: bool = CONTACT_REQUIRE_PDB) -> ContactLabels:
    """Project antibody footprints onto the reference and label residues.

    Every record is checked residue by residue against the reference sequence.
    A record whose residue identities do not agree is shifted by the single
    offset that best explains it, and kept only if agreement then reaches
    ``CONTACT_MIN_AGREEMENT``; a record needing more than one shift, as a
    sequence with several deletions does, is discarded rather than guessed at.
    The counts of shifted and discarded records are reported so the mapping can
    be audited instead of trusted.

    Negatives are residues no antibody in the set was seen to touch. That is
    absence of evidence, not evidence of absence, and the number of distinct
    antibodies behind it is reported for that reason: with a few hundred
    footprints the unsampled surface is small, with a handful it is most of the
    protein.

    With ``require_pdb`` only records citing a solved structure are used, for
    the reason given at :data:`CONTACT_REQUIRE_PDB`. Pass ``False`` to pool the
    point annotations back in, and expect the label set to measure escape
    mapping alongside antibody reach.
    """
    n = len(sequence)
    count = np.zeros(n, dtype=int)
    touched = np.zeros(n, dtype=bool)
    kept: List[ContactEpitope] = []
    n_shifted = n_discarded = n_no_structure = 0
    antibodies: set = set()
    structures: set = set()

    for row in rows:
        tokens = _contact_tokens(row)
        if not tokens:
            continue
        if require_pdb and not (row.get("pdb_ids") or []):
            n_no_structure += 1
            continue

        # Offsets are searched outward from zero and a tie keeps the smaller
        # shift, because the null hypothesis is that a record is already in
        # reference numbering. Breaking ties by whichever offset the loop
        # reached first would place a record at an arbitrary distant position
        # that happens to carry the same residues.
        deltas = [0]
        for step in range(1, CONTACT_OFFSET_SEARCH + 1):
            deltas.extend((-step, step))
        best_offset, best_ok = 0, -1
        for delta in deltas:
            ok = sum(1 for aa, pos in tokens
                     if 1 <= pos + delta <= n and sequence[pos + delta - 1] == aa)
            if ok > best_ok:
                best_ok, best_offset = ok, delta
        agreement = best_ok / len(tokens)
        if agreement < CONTACT_MIN_AGREEMENT:
            n_discarded += 1
            continue
        if best_offset != 0:
            n_shifted += 1

        measures = row.get("qualitative_measures") or []
        positive = any(str(m).startswith(_POSITIVE_PREFIX) for m in measures)
        residues = tuple(sorted(
            pos + best_offset for aa, pos in tokens
            if 1 <= pos + best_offset <= n
            and sequence[pos + best_offset - 1] == aa))
        if not residues:
            n_discarded += 1
            continue

        names = row.get("receptor_names") or []
        pdbs = tuple(str(x) for x in (row.get("pdb_ids") or []))
        kept.append(ContactEpitope(
            residues=residues, positive=positive,
            antibody=str(names[0]) if names else "",
            pdb_ids=pdbs, offset=best_offset, agreement=agreement))
        antibodies.update(str(x) for x in names)
        structures.update(pdbs)

        idx = np.array(residues, dtype=int) - 1
        touched[idx] = True
        if positive:
            count[idx] += 1

    if not kept:
        raise BenchmarkUnavailable(
            f"no antibody footprint for {uniprot} could be mapped onto the reference")

    positive_mask = count > 0
    return ContactLabels(
        uniprot=uniprot, length=n, contact_count=count,
        positive=positive_mask, negative=~touched,
        n_epitopes=len(kept), n_shifted=n_shifted, n_discarded=n_discarded,
        n_without_structure=n_no_structure,
        n_antibodies=len(antibodies), n_structures=len(structures),
        median_footprint=float(np.median([len(e.residues) for e in kept])),
        epitopes=tuple(kept),
    )


def evaluate_contacts(tracks: Dict[str, np.ndarray], labels: ContactLabels,
                      *, restrict: Optional[np.ndarray] = None,
                      unit: str = "surface residue") -> Evaluation:
    """Score per-residue tracks against antibody contact.

    ``restrict`` narrows the evaluation to a subset of residues, which is how
    one term is tested with another held roughly constant: restricted to
    residues the structure shows to be exposed, the question becomes whether
    glycan shielding predicts which exposed residues antibodies avoid, rather
    than the near-tautology that antibodies bind the outside of a protein.
    """
    mask = labels.evaluable
    if restrict is not None:
        mask = mask & np.asarray(restrict, dtype=bool)[:labels.length]
    if not mask.any():
        raise BenchmarkUnavailable("no residue carries a contact label")
    y = labels.positive[mask]
    ev = Evaluation(unit=unit, n_positive=int(y.sum()), n_negative=int((~y).sum()),
                    note=labels.summary(), baseline_ap=random_baseline_ap(y))
    if ev.n_positive == 0 or ev.n_negative == 0:
        raise BenchmarkUnavailable(
            f"{labels.uniprot}: {ev.n_positive} contacted and {ev.n_negative} "
            f"never-contacted residue(s) in this subset; both classes are needed")
    strata = (np.arange(labels.length) // STRATUM_WIDTH)[mask]
    for name, track in {**tracks, **residue_controls(labels.length)}.items():
        t = np.asarray(track, dtype=float)
        if len(t) != labels.length:
            continue
        r = _score_pair(t[mask], y, strata)
        if r is not None:
            ev.results[name] = r
    if not ev.results:
        raise BenchmarkUnavailable("no track could be scored against these contacts")
    return ev


def roc_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    """Area under the ROC curve, by the rank form of the Mann-Whitney statistic.

    Ties receive average ranks, so a constant score gives exactly 0.5 rather
    than an artefact of ordering.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=bool)
    n_pos = int(labels.sum())
    n_neg = int((~labels).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores), dtype=float)
    sorted_scores = scores[order]
    i = 0
    while i < len(sorted_scores):
        j = i
        while j + 1 < len(sorted_scores) and sorted_scores[j + 1] == sorted_scores[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    rank_sum = float(ranks[labels].sum())
    return (rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


AP_TIE_PERMUTATIONS = 64
AP_TIE_SEED = 0


def average_precision(scores: np.ndarray, labels: np.ndarray, *,
                      permutations: int = AP_TIE_PERMUTATIONS,
                      seed: int = AP_TIE_SEED) -> float:
    """Average precision, averaged over random orderings within tied scores.

    Average precision is a function of the ranking, so a score with many equal
    values does not determine it. Sorting stably leaves ties in sequence order,
    which silently rewards a track whose tied residues happen to sit early in
    the chain: a conservation track that is 1.0 at most positions can then
    report an average precision above what its ROC-AUC allows. Tied blocks are
    therefore shuffled and the result averaged, with a fixed seed so a run is
    reproducible. ROC-AUC needs no such treatment, since average ranks handle
    ties exactly.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=bool)
    n_pos = int(labels.sum())
    if n_pos == 0:
        return float("nan")

    def _ap(order: np.ndarray) -> float:
        hit = labels[order]
        tp = np.cumsum(hit)
        precision = tp / np.arange(1, len(hit) + 1)
        return float((precision * hit).sum() / n_pos)

    order = np.argsort(-scores, kind="mergesort")
    if len(np.unique(scores)) == len(scores):
        return _ap(order)

    rng = np.random.default_rng(seed)
    # Tie blocks are contiguous in the sorted order; permute within each.
    sorted_scores = scores[order]
    bounds = np.flatnonzero(np.diff(sorted_scores) != 0) + 1
    blocks = np.split(np.arange(len(order)), bounds)
    total = 0.0
    for _ in range(max(1, permutations)):
        shuffled = order.copy()
        for block in blocks:
            if len(block) > 1:
                shuffled[block] = order[rng.permutation(block)]
        total += _ap(shuffled)
    return total / max(1, permutations)


@dataclass
class Evaluation:
    """Scores of one or more tracks against one label set."""

    unit: str
    n_positive: int
    n_negative: int
    note: str = ""
    baseline_ap: float = float("nan")
    results: Dict[str, Dict[str, float]] = field(default_factory=dict)

    @property
    def prevalence(self) -> float:
        total = self.n_positive + self.n_negative
        return (self.n_positive / total) if total else float("nan")

    def get(self, name: str) -> Optional[Dict[str, float]]:
        return self.results.get(name)

    @property
    def stratified(self) -> bool:
        return any("roc_auc_stratified" in r for r in self.results.values())

    def table(self) -> str:
        strat = self.stratified
        key = "roc_auc_stratified" if strat else "roc_auc"
        head = f"  {'track':30s} {'ROC-AUC':>8s}"
        if strat:
            head += f" {'strat.':>7s}"
        head += f" {'AP':>7s} {'dAP':>7s}"
        lines = [f"  unit: {self.unit}; {self.n_positive} positive, "
                 f"{self.n_negative} negative; prevalence {self.prevalence:.3f}, "
                 f"random-ranking AP {self.baseline_ap:.3f}"]
        if strat:
            n = max(int(r.get("n_strata", 0)) for r in self.results.values())
            lines.append(f"  ranked on the stratified figure; {n} stratum/strata "
                         f"of {STRATUM_WIDTH} residues contributed")
        lines.append(head)
        for name, r in sorted(self.results.items(),
                              key=lambda kv: -kv[1].get(key, kv[1]["roc_auc"])):
            row = f"  {name:30s} {r['roc_auc']:8.3f}"
            if strat:
                row += f" {r.get('roc_auc_stratified', float('nan')):7.3f}"
            row += f" {r['ap']:7.3f} {r['ap'] - self.baseline_ap:+7.3f}"
            lines.append(row)
        return "\n".join(lines)


STRATUM_WIDTH = 50


def stratified_roc_auc(scores: np.ndarray, labels: np.ndarray,
                       strata: np.ndarray) -> Tuple[float, int]:
    """ROC-AUC computed within strata and pooled, with the stratum count.

    Antibody footprints are not spread evenly along a glycoprotein. On
    SARS-CoV-2 spike they crowd into the N-terminal and receptor-binding
    domains, so position in the chain alone separates contacted from
    non-contacted residues more strongly than any method here does. An
    unstratified figure therefore rewards whatever happens to be high in those
    domains. Pooling the Mann-Whitney statistic over local windows asks the
    question that matters instead: among residues of the same part of the
    protein, does the score rank the contacted ones higher?

    Strata with only one class present contribute nothing and are skipped,
    which is why the number that contributed is returned alongside.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=bool)
    strata = np.asarray(strata)
    num = den = 0.0
    used = 0
    for s in np.unique(strata):
        sel = strata == s
        y, x = labels[sel], scores[sel]
        n_pos, n_neg = int(y.sum()), int((~y).sum())
        if n_pos == 0 or n_neg == 0:
            continue
        auc = roc_auc(x, y)
        if not np.isfinite(auc):
            continue
        num += auc * n_pos * n_neg
        den += n_pos * n_neg
        used += 1
    if den <= 0:
        return float("nan"), 0
    return num / den, used


def random_baseline_ap(labels: np.ndarray) -> float:
    """Average precision a ranking with no information achieves on these labels.

    Not the positive rate. A random ranking does better than that, because the
    precision at the first positive found has an expectation above the
    prevalence, and average precision weights the early ranks. For thirty
    positives among a hundred the prevalence is 0.30 while the expectation is
    0.34, so reporting a gain against the prevalence would credit a useless
    track with four points of it. The null is computed from the same tie
    averaging the statistic itself uses.
    """
    return average_precision(np.zeros(len(labels)), labels)


def _score_pair(x: np.ndarray, y: np.ndarray,
                strata: Optional[np.ndarray] = None) -> Optional[Dict[str, float]]:
    finite = np.isfinite(x)
    if finite.sum() < 20:
        return None
    xs, ys = x[finite], y[finite]
    if ys.all() or not ys.any():
        return None
    out = {
        "roc_auc": roc_auc(xs, ys),
        "ap": average_precision(xs, ys),
        "n_pos": float(ys.sum()),
        "n_neg": float((~ys).sum()),
    }
    if strata is not None:
        auc_s, n_strata = stratified_roc_auc(xs, ys, np.asarray(strata)[finite])
        out["roc_auc_stratified"] = auc_s
        out["n_strata"] = float(n_strata)
    return out


def evaluate_peptides(tracks: Dict[str, np.ndarray], pset: PeptideSet,
                      *, controls: bool = True) -> Evaluation:
    """Score per-residue tracks at the level of the assayed peptide."""
    y = pset.positive
    ev = Evaluation(unit="assayed peptide", n_positive=pset.n_positive,
                    n_negative=pset.n_negative, note=pset.summary(),
                    baseline_ap=random_baseline_ap(y))
    for name, track in tracks.items():
        r = _score_pair(score_peptides(track, pset), y)
        if r is not None:
            ev.results[name] = r
    if controls:
        for name, values in control_tracks(pset).items():
            r = _score_pair(np.asarray(values, dtype=float), y)
            if r is not None:
                ev.results[name] = r
    if not ev.results:
        raise BenchmarkUnavailable("no track could be scored against these peptides")
    return ev


def evaluate_residues(tracks: Dict[str, np.ndarray],
                      labels: EpitopeLabels) -> Evaluation:
    """Score per-residue tracks on the residues that carry a label.

    Only usable where some residue is covered by negative outcomes and by no
    positive one. On a densely scanned antigen that set is empty, which is why
    :func:`evaluate_peptides` is the primary route.
    """
    mask = labels.evaluable
    if not mask.any():
        raise BenchmarkUnavailable("no residue carries a label")
    y = labels.positive[mask]
    ev = Evaluation(unit="labelled residue", n_positive=int(y.sum()),
                    n_negative=int((~y).sum()), note=labels.summary(),
                    baseline_ap=random_baseline_ap(y))
    if ev.n_positive == 0 or ev.n_negative == 0:
        raise BenchmarkUnavailable(
            f"{labels.uniprot}: {ev.n_positive} positive and {ev.n_negative} "
            f"negative residue(s); both classes are needed")
    strata = (np.arange(labels.length) // STRATUM_WIDTH)[mask]
    for name, track in {**tracks, **residue_controls(labels.length)}.items():
        t = np.asarray(track, dtype=float)
        if len(t) != labels.length:
            continue
        r = _score_pair(t[mask], y, strata)
        if r is not None:
            ev.results[name] = r
    if not ev.results:
        raise BenchmarkUnavailable("no track could be scored against these residues")
    return ev



def propensity_track(run) -> np.ndarray:
    """Version 0.1: the combined propensity score alone.

    This is the quantity a classical linear B-cell screen ranks on, and the
    quantity Blythe & Flower (2005) found uninformative. It is the baseline
    every added term has to beat.
    """
    from .score import _logistic
    combined = run.profiles.combined
    return np.array([_logistic(float(z)) for z in combined], dtype=float)


def composite_track(run, *, weights: Optional[Dict[str, float]] = None,
                    use_structure: bool = True,
                    use_glycan: Optional[bool] = None,
                    use_drift: bool = True,
                    use_topology: bool = True,
                    use_conservation: bool = True,
                    use_antigenicity: bool = True) -> np.ndarray:
    """Version 0.2: the full composite, evaluated residue by residue.

    The flags switch individual kinds of evidence off, which turns the
    benchmark into an ablation: the difference between two tracks that differ
    in one flag is that term's contribution on this label set.
    """
    from .score import (APPLY_GLYCAN_PENALTY, DEFAULT_WEIGHTS, _drift_penalty,
                        _glycan_penalty, _hydropathy_penalty, _logistic,
                        _robust_z, _weighted_geometric_mean)

    if use_glycan is None:
        # Follow the shipped default, so that the track the benchmark calls the
        # pipeline's cannot drift away from what the pipeline produces.
        use_glycan = APPLY_GLYCAN_PENALTY
    wt = {**DEFAULT_WEIGHTS, **(weights or {})}
    n = len(run.profiles.sequence)
    cons = run.conservation.conservation[:n]
    combined = run.profiles.combined[:n]
    hydro = run.profiles.hydropathy[:n]

    structure = run.structure if use_structure else None
    rsa_z = prot_z = None
    if structure is not None and structure.modelled.any():
        rsa_z = _robust_z(structure.rsa)
        prot_z = _robust_z(structure.protrusion)

    emini_z = run.profiles.z_profiles["emini"][:n]
    shield = run.shield if use_glycan else None
    drift_arr = run.drift if (use_drift and run.drift is not None) else None
    accessible = run.topology.accessible_mask() if use_topology else None

    out = np.zeros(n, dtype=float)
    for i in range(n):
        if rsa_z is not None and structure is not None and i < len(structure.modelled) \
                and structure.modelled[i]:
            acc = _weighted_geometric_mean(
                {"rsa": _logistic(float(rsa_z[i])),
                 "protrusion": _logistic(float(prot_z[i]))},
                {"rsa": 0.65, "protrusion": 0.35})
        else:
            acc = _logistic(float(emini_z[i]))

        components = {"accessibility": acc}
        if use_conservation:
            components["conservation"] = float(np.clip(cons[i], 0.0, 1.0))
        if use_antigenicity:
            components["antigenicity"] = _logistic(float(combined[i]))
        value = _weighted_geometric_mean(components, wt)
        value *= _hydropathy_penalty(float(hydro[i]))
        if shield is not None and i < len(shield.shielding):
            value *= _glycan_penalty(float(shield.shielding[i]))
        if drift_arr is not None and i < len(drift_arr):
            value *= _drift_penalty(float(drift_arr[i]))
        if accessible is not None and i < len(accessible) and not accessible[i]:
            # The pipeline excludes these residues rather than down-weighting
            # them, so the track states that, and the tie-aware rank statistic
            # handles the block of equal values correctly.
            value = 0.0
        out[i] = value
    return out


def tracks_for(run) -> Dict[str, np.ndarray]:
    """Every track worth scoring for one antigen, including the ablations."""
    n = len(run.profiles.sequence)
    out: Dict[str, np.ndarray] = {
        "propensity only (pre-structure design)": propensity_track(run),
        "composite (default)": composite_track(run),
        "composite minus structure": composite_track(run, use_structure=False),
        "composite minus topology": composite_track(run, use_topology=False),
        "composite minus conservation": composite_track(run, use_conservation=False),
        "composite plus glycan penalty": composite_track(run, use_glycan=True),
        "composite accessibility only": composite_track(
            run, use_conservation=False, use_antigenicity=False,
            use_glycan=False, use_drift=False, use_topology=False),
    }
    if run.shield is not None:
        # Stated as a score, so that a higher value means a better candidate
        # and the figure is comparable with the rest of the table.
        out["glycan: unshielded fraction"] = 1.0 - np.asarray(
            run.shield.shielding[:n], dtype=float)
    out["conservation alone"] = run.conservation.conservation[:n].astype(float)
    for name, prof in run.profiles.profiles.items():
        out[f"scale: {name}"] = np.log(prof[:n]) if name == "emini" else prof[:n].astype(float)
    if run.structure is not None and run.structure.modelled.any():
        rsa = run.structure.rsa[:n].astype(float).copy()
        prot = run.structure.protrusion[:n].astype(float).copy()
        rsa[~run.structure.modelled[:n]] = np.nan
        prot[~run.structure.modelled[:n]] = np.nan
        out["structure: RSA alone"] = rsa
        out["structure: protrusion alone"] = prot
    return out


def benchmark_run(run, *, host_contains: Optional[str] = None,
                  limit: int = 8000, unit: str = "peptide",
                  cache_dir: Optional[Path] = None) -> Evaluation:
    """Fetch assay outcomes for an :class:`~episieve.pipeline.AntigenRun` and
    score every track against them.

    ``unit`` selects ``"peptide"`` (the default, and the unit the assay used)
    or ``"residue"``, which is only possible where the antigen has not been
    scanned densely enough for positive coverage to be total.
    """
    from .catalog import uniprot_for
    uniprot = uniprot_for(run.virus, run.antigen)
    if not uniprot:
        raise BenchmarkUnavailable(
            f"{run.virus.key}/{run.antigen.gene} has no UniProt accession "
            f"to query IEDB with")
    peptides = fetch_bcell_epitopes(uniprot, host_contains=host_contains,
                                    limit=limit, cache_dir=cache_dir)
    tracks = tracks_for(run)
    if unit == "residue":
        return evaluate_residues(
            tracks, label_reference(run.profiles.sequence, peptides, uniprot))
    return evaluate_peptides(
        tracks, map_peptides(run.profiles.sequence, peptides, uniprot))


# A patch is called a hit on a footprint when the two share enough residues to
# be the same site. The threshold cannot be set by taste: the best-matching
# patch for each of the 772 spike footprints has a Jaccard index of 0.38 at the
# median (IQR 0.31-0.46), which is what two 17-residue sets centred a few
# angstrom apart attain, so a criterion far above that would declare the
# geometry a failure by definition and one far below it would call neighbouring
# surface a match. Three values spanning the measured range are reported rather
# than one, so the conclusion can be read off its own sensitivity.
PATCH_OVERLAP_TAUS = (0.2, 0.3, 0.4)


def _jaccard(a: Sequence[int], b: Sequence[int]) -> float:
    sa, sb = set(a), set(b)
    union = sa | sb
    return len(sa & sb) / len(union) if union else 0.0


def patch_overlap(patches: Sequence, labels: ContactLabels) -> np.ndarray:
    """For each patch, its best Jaccard index against any positive footprint.

    Scored against the individual footprints rather than against their union.
    The 772 spike footprints together cover most of the surface, so a patch
    measured against the pooled mask would be a hit almost wherever it sat;
    measured against one footprint at a time, it has to reproduce a single
    antibody's contact set.
    """
    foots = [e.residues for e in labels.epitopes if e.positive]
    if not foots:
        raise BenchmarkUnavailable(
            "no positive antibody footprint to compare patches against")
    return np.array([max(_jaccard(p.residues, f) for f in foots)
                     for p in patches], dtype=float)


def patch_tracks(patches: Sequence, labels: ContactLabels
                 ) -> Dict[str, np.ndarray]:
    """Per-patch tracks, including a control derived from the labels.

    The control is the mean number of antibodies recorded as contacting a
    member of the patch. It is not a prediction: it is read from the same
    records the labels come from, and it is included because it is the only
    track that must score highly if the patch geometry and the footprint
    mapping agree with each other. A low value there would mean the
    measurement was broken rather than the method weak.
    """
    out = {
        "patch score (default)": np.array([p.composite for p in patches]),
        "conservation alone": np.array([p.conservation for p in patches]),
        "accessibility alone": np.array([p.accessibility for p in patches]),
        "mean RSA alone": np.array([p.rsa for p in patches]),
        "protrusion alone": np.array([p.protrusion for p in patches]),
        "unshielded fraction": np.array([1.0 - p.shielding for p in patches]),
    }
    count = labels.contact_count
    out["control: observed contacts"] = np.array(
        [float(count[np.array(p.residues, dtype=int) - 1].mean())
         for p in patches], dtype=float)
    return out


def evaluate_patches(patches: Sequence, labels: ContactLabels, *,
                     tau: float) -> Evaluation:
    """Rank patches by each track and ask which overlap a real footprint."""
    overlap = patch_overlap(patches, labels)
    y = overlap >= tau
    n_pos, n_neg = int(y.sum()), int((~y).sum())
    if n_pos < 5 or n_neg < 5:
        raise BenchmarkUnavailable(
            f"only {n_pos} of {len(y)} patches overlap a footprint at "
            f"Jaccard >= {tau:.2f}; too few either way to rank")
    strata = np.array([p.seed // STRATUM_WIDTH for p in patches], dtype=int)
    results: Dict[str, Dict[str, float]] = {}
    for name, track in patch_tracks(patches, labels).items():
        auc = roc_auc(track, y)
        sauc, used = stratified_roc_auc(track, y, strata)
        results[name] = {"roc_auc": auc, "roc_auc_stratified": sauc,
                         "n_strata": float(used),
                         "ap": average_precision(track, y)}
    best = float(np.median(overlap[y])) if n_pos else float("nan")
    return Evaluation(
        unit=f"patch (hit at Jaccard >= {tau:.2f})",
        n_positive=n_pos, n_negative=n_neg,
        note=(f"{len(patches)} patch(es) against {labels.n_epitopes} "
              f"footprint(s); {n_pos} overlap one at Jaccard >= {tau:.2f} "
              f"(median {best:.2f} among those). "
              f"{labels.summary()}"),
        baseline_ap=random_baseline_ap(y), results=results)


def benchmark_patches(run, *, limit: int = 8000,
                      cache_dir: Optional[Path] = None,
                      tau: float = PATCH_OVERLAP_TAUS[1]) -> Evaluation:
    """Score conformational patches against individual antibody footprints."""
    from .catalog import uniprot_for
    uniprot = uniprot_for(run.virus, run.antigen)
    if not uniprot:
        raise BenchmarkUnavailable(
            f"{run.virus.key}/{run.antigen.gene} has no UniProt accession "
            f"to query IEDB with")
    if not run.patches:
        raise BenchmarkUnavailable(
            "no conformational patch was built for this antigen; patches need "
            "solved coordinates and are off unless asked for")
    rows = fetch_contact_epitopes(uniprot, limit=limit, cache_dir=cache_dir)
    labels = contact_labels(run.profiles.sequence, rows, uniprot)
    return evaluate_patches(run.patches, labels, tau=tau)


def benchmark_contacts(run, *, limit: int = 8000,
                       cache_dir: Optional[Path] = None,
                       exposed_only: bool = False,
                       labels: Optional[ContactLabels] = None) -> Evaluation:
    """Score every track against antibody footprints from solved complexes.

    With ``exposed_only`` the evaluation is restricted to residues the chosen
    structure models as solvent exposed, which is the form that tests the
    glycan term: it asks which of the reachable residues antibodies avoid,
    rather than rediscovering that antibodies bind the outside of a protein.

    ``labels`` replaces the IEDB-derived label set with one supplied by the
    caller -- `episieve.complexes` reads footprints straight out of complex
    coordinates -- so that the same evaluation can be run against either, on
    the same tracks, and the two answers compared rather than argued about.
    """
    from .catalog import uniprot_for
    from .structure import RSA_EXPOSED
    uniprot = uniprot_for(run.virus, run.antigen)
    if not uniprot:
        raise BenchmarkUnavailable(
            f"{run.virus.key}/{run.antigen.gene} has no UniProt accession "
            f"to query IEDB with")
    if labels is None:
        rows = fetch_contact_epitopes(uniprot, limit=limit, cache_dir=cache_dir)
        labels = contact_labels(run.profiles.sequence, rows, uniprot)
    elif labels.length != len(run.profiles.sequence):
        raise BenchmarkUnavailable(
            f"the supplied label set is {labels.length} residues long and "
            f"this antigen's reference is {len(run.profiles.sequence)}")

    restrict = None
    unit = "surface residue"
    if exposed_only:
        if run.structure is None or not run.structure.modelled.any():
            raise BenchmarkUnavailable(
                "no structure is available, so exposed residues cannot be identified")
        restrict = run.structure.modelled & (run.structure.rsa >= RSA_EXPOSED)
        unit = f"exposed residue (RSA >= {RSA_EXPOSED})"
    return evaluate_contacts(tracks_for(run), labels, restrict=restrict, unit=unit)


# --- escape positions: the label set the conservation term needs -----------
#
# The contact benchmark above deliberately discards every IEDB discontinuous
# record that cites no structure, because those are point annotations and not
# footprints. They are not noise, though: they come from mutagenesis and
# antibody-escape mapping, and each names a position at which sequence change
# was found to alter antibody binding. For SARS-CoV-2 spike there are 671 such
# records covering 466 distinct positions, and for influenza A haemagglutinin
# 545 records covering 333.
#
# That is the only independent label set in this project that bears on the
# conservation term, which carries the largest single weight in the composite
# and which the footprint benchmark cannot test: a footprint says where an
# antibody reached, not whether the virus can afford to change there. The claim
# the tool rests on is that a conserved epitope will not be escaped. Here it is
# a measurable proposition: if it holds, conservation separates escape-annotated
# positions from the rest, with the escape positions on the variable side.
#
# The label set has the biases of its origin and they are not small. Escape
# mapping concentrates on the domains people study -- for spike, the
# receptor-binding and N-terminal domains -- so positives are clustered along
# the sequence and the stratified figure, not the pooled one, is the one to
# read. A position with no annotation has usually not been tested rather than
# been tested and found irrelevant.

ESCAPE_UNIT = "escape-annotated position"


@dataclass
class EscapeLabels:
    """Positions at which sequence change was reported to alter binding."""

    uniprot: str
    length: int
    positive: np.ndarray
    n_records: int = 0
    n_shifted: int = 0
    n_discarded: int = 0
    n_with_structure: int = 0
    median_record: float = float("nan")

    @property
    def evaluable(self) -> np.ndarray:
        """Every position of the reference.

        Unlike the footprint set there is no third class here. A footprint set
        can say that an antibody was solved on this protein and did not touch a
        residue; an escape map cannot say that a position was tested and found
        not to matter, so the negatives are simply the unannotated positions
        and the summary says so.
        """
        return np.ones(self.length, dtype=bool)

    def summary(self) -> str:
        return (f"{self.n_records} escape/mutagenesis record(s) of median "
                f"{self.median_record:.0f} residues ({self.n_shifted} "
                f"renumbered onto the reference, {self.n_discarded} discarded "
                f"as unmappable, {self.n_with_structure} skipped as footprints "
                f"with a cited structure); {int(self.positive.sum())} annotated "
                f"position(s) against {int((~self.positive).sum())} unannotated, "
                "where unannotated usually means untested")


def escape_labels(sequence: str, rows: Sequence[Dict[str, object]],
                  uniprot: str = "") -> EscapeLabels:
    """Label positions named by escape and mutagenesis records.

    The complement of :func:`contact_labels`: only records that cite no
    structure are used. Records reported as positive are taken, because in this
    part of the IEDB collection a positive measure means the antibody bound a
    construct in which those residues were the ones varied or probed, which is
    what marks the position as antigenically consequential. Records reported
    negative are a different statement -- that a variant abolished binding --
    and are too few to carry a class of their own here (178 of 671 for spike,
    45 of 545 for haemagglutinin), so they are not pooled in.
    """
    n = len(sequence)
    hit = np.zeros(n, dtype=bool)
    sizes: List[int] = []
    n_records = n_shifted = n_discarded = n_with_structure = 0

    for row in rows:
        tokens = _contact_tokens(row)
        if not tokens:
            continue
        if row.get("pdb_ids") or []:
            n_with_structure += 1
            continue
        measures = [str(m) for m in (row.get("qualitative_measures") or [])]
        if not any(m.startswith(_POSITIVE_PREFIX) for m in measures):
            continue

        deltas = [0]
        for step in range(1, CONTACT_OFFSET_SEARCH + 1):
            deltas.extend((-step, step))
        best_offset, best_ok = 0, -1
        for delta in deltas:
            ok = sum(1 for aa, pos in tokens
                     if 1 <= pos + delta <= n and sequence[pos + delta - 1] == aa)
            if ok > best_ok:
                best_ok, best_offset = ok, delta
        if best_ok / len(tokens) < CONTACT_MIN_AGREEMENT:
            n_discarded += 1
            continue
        if best_offset != 0:
            n_shifted += 1
        residues = [pos + best_offset for aa, pos in tokens
                    if 1 <= pos + best_offset <= n
                    and sequence[pos + best_offset - 1] == aa]
        if not residues:
            n_discarded += 1
            continue
        hit[np.array(residues, dtype=int) - 1] = True
        sizes.append(len(residues))
        n_records += 1

    if not n_records:
        raise BenchmarkUnavailable(
            f"no escape or mutagenesis record for {uniprot} could be mapped "
            "onto the reference")
    return EscapeLabels(
        uniprot=uniprot, length=n, positive=hit, n_records=n_records,
        n_shifted=n_shifted, n_discarded=n_discarded,
        n_with_structure=n_with_structure,
        median_record=float(np.median(sizes)))


def evaluate_escape(tracks: Dict[str, np.ndarray],
                    labels: EscapeLabels) -> Evaluation:
    """Score per-residue tracks against escape-annotated positions.

    Each track is scored as given and the table is read in the usual
    direction, so a conservation track that scores below 0.5 is saying that
    escape-annotated positions are the more variable ones -- which is the
    result the tool's premise predicts, and the reason the complementary track
    ``variability`` is added here rather than leaving the reader to invert a
    number in their head.
    """
    y = labels.positive
    ev = Evaluation(unit=ESCAPE_UNIT, n_positive=int(y.sum()),
                    n_negative=int((~y).sum()), note=labels.summary(),
                    baseline_ap=random_baseline_ap(y))
    if ev.n_positive == 0 or ev.n_negative == 0:
        raise BenchmarkUnavailable(
            f"{labels.uniprot}: {ev.n_positive} annotated and {ev.n_negative} "
            "unannotated position(s); both classes are needed")
    strata = np.arange(labels.length) // STRATUM_WIDTH
    for name, track in {**tracks, **residue_controls(labels.length)}.items():
        t = np.asarray(track, dtype=float)
        if len(t) != labels.length:
            continue
        r = _score_pair(t, y, strata)
        if r is not None:
            ev.results[name] = r
    if not ev.results:
        raise BenchmarkUnavailable("no track could be scored against these positions")
    return ev


def escape_tracks(run) -> Dict[str, np.ndarray]:
    """Tracks relevant to escape, with the complements stated explicitly."""
    n = len(run.profiles.sequence)
    cons = run.conservation.conservation[:n].astype(float)
    out: Dict[str, np.ndarray] = {
        "conservation": cons,
        "variability (1 - conservation)": 1.0 - cons,
        "Wu-Kabat variability": run.conservation.variability[:n].astype(float),
        "composite (default)": composite_track(run),
        "propensity only": propensity_track(run),
    }
    if run.drift is not None:
        drift = np.asarray(run.drift[:n], dtype=float)
        out["recent-cohort conservation loss"] = drift
    if run.structure is not None and run.structure.modelled.any():
        rsa = run.structure.rsa[:n].astype(float).copy()
        rsa[~run.structure.modelled[:n]] = np.nan
        out["structure: RSA"] = rsa
    return out


def benchmark_escape(run, *, limit: int = 8000,
                     cache_dir: Optional[Path] = None) -> Evaluation:
    """Score the conservation terms against escape-annotated positions."""
    from .catalog import uniprot_for
    uniprot = uniprot_for(run.virus, run.antigen)
    if not uniprot:
        raise BenchmarkUnavailable(
            f"{run.virus.key}/{run.antigen.gene} has no UniProt accession "
            f"to query IEDB with")
    rows = fetch_contact_epitopes(uniprot, limit=limit, cache_dir=cache_dir)
    labels = escape_labels(run.profiles.sequence, rows, uniprot)
    return evaluate_escape(escape_tracks(run), labels)


# --- escape avoidance at the level the tool actually reports ---------------
#
# The residue-level table above answers a question about tracks. The question
# a user has is narrower: of the peptides this tool hands back, how many sit on
# positions that antibody-escape mapping has already flagged? A track can lean
# the right way and still lose the argument, because the composite mixes it
# with exposure and propensity, and because the shortlist is cut by a
# conservation threshold that the track-level figure never sees.
#
# Two nulls are needed, not one. Windows drawn uniformly along the chain answer
# "better than picking anywhere", which is a low bar: escape mapping and this
# tool both concentrate on the exposed head of a glycoprotein, so a selection
# that merely prefers exposed surface will look enriched for escape positions
# whatever its conservation term does. The second null therefore draws windows
# from the same decile of mean relative accessibility as the epitope it stands
# in for, which holds exposure fixed and leaves conservation as the only thing
# that still differs. Where no structure is available the exposure-matched null
# is simply absent and the summary says so.

ESCAPE_DECILES = 10
ESCAPE_DRAWS = 4000


@dataclass
class EscapeAvoidance:
    """Escape-annotated density in reported epitopes against matched nulls."""

    n_epitopes: int
    n_residues: int
    observed: float
    uniform: float
    uniform_p: float
    uniform_p_enriched: float = float("nan")
    matched: Optional[float] = None
    matched_p: Optional[float] = None
    matched_p_enriched: Optional[float] = None
    n_draws: int = ESCAPE_DRAWS
    # Annotated residues per draw, summed over this antigen's epitopes, and
    # the residue count each draw covers. Kept because pooling antigens needs
    # the draws themselves: a mean cannot be recombined into a joint null, and
    # a shortlist of a dozen peptides on one protein cannot resolve the size
    # of effect at issue while four proteins together can.
    uniform_draws: Optional[np.ndarray] = None
    matched_draws: Optional[np.ndarray] = None
    draw_weight: int = 0

    @property
    def uniform_ratio(self) -> float:
        return self.observed / self.uniform if self.uniform > 0 else float("nan")

    @property
    def matched_ratio(self) -> Optional[float]:
        if self.matched is None or self.matched <= 0:
            return None
        return self.observed / self.matched

    def table(self) -> str:
        # Both tails are printed because the interesting answer has turned out
        # to be the one nobody designs a test for: the shortlist is enriched in
        # escape-annotated positions, not depleted, and a table carrying only
        # the depletion p-value would report that as a reassuring 0.89.
        lines = [
            f"  {self.n_epitopes} reported epitope(s), {self.n_residues} residue(s)",
            f"  escape-annotated density, observed        {self.observed:.3f}",
            f"  same-length windows drawn anywhere       {self.uniform:.3f}"
            f"   ratio {self.uniform_ratio:.2f}"
            f"   p(depleted) {self.uniform_p:.3f}"
            f"   p(enriched) {self.uniform_p_enriched:.3f}",
        ]
        if self.matched is None:
            lines.append("  accessibility-matched windows            "
                         "unavailable (no structure)")
        else:
            lines.append(
                f"  accessibility-matched windows            {self.matched:.3f}"
                f"   ratio {self.matched_ratio:.2f}"
                f"   p(depleted) {self.matched_p:.3f}"
                f"   p(enriched) {self.matched_p_enriched:.3f}")
        lines.append(f"  {self.n_draws} draws per epitope; p-values are the two "
                     "one-sided permutation tails")
        return "\n".join(lines)


def escape_avoidance(epitopes: Sequence, labels: EscapeLabels, *,
                     rsa: Optional[np.ndarray] = None,
                     modelled: Optional[np.ndarray] = None,
                     n_draws: int = ESCAPE_DRAWS,
                     seed: int = 0) -> EscapeAvoidance:
    """Compare reported epitopes with length- and exposure-matched windows."""
    spans = [(int(e.start), int(e.end)) for e in epitopes
             if 1 <= int(e.start) <= int(e.end) <= labels.length]
    if not spans:
        raise BenchmarkUnavailable("no reported epitope lies on the reference")
    hit = labels.positive
    n = labels.length
    taken = np.concatenate([np.arange(s - 1, e) for s, e in spans])
    observed = float(hit[taken].mean())

    rng = np.random.default_rng(seed)
    # A window's density under the uniform null, evaluated exactly rather than
    # sampled: for a given length every start is equally likely, so the mean of
    # the window means is a convolution of the label vector.
    uniform_means: Dict[int, np.ndarray] = {}
    for s, e in spans:
        w = e - s + 1
        if w not in uniform_means:
            csum = np.concatenate([[0.0], np.cumsum(hit.astype(float))])
            starts = np.arange(0, n - w + 1)
            uniform_means[w] = (csum[starts + w] - csum[starts]) / w
    # Weighted by window width, so that this expectation is comparable with
    # ``observed``, which is a density over all the residues the epitopes
    # cover. An unweighted mean over spans would under-weight a 25-residue
    # candidate against an 8-residue one and leave the analytic expectation
    # disagreeing with the mean of the drawn null by more than Monte Carlo
    # error accounts for.
    widths = np.array([e - s + 1 for s, e in spans], dtype=float)
    uniform = float(
        np.sum([uniform_means[e - s + 1].mean() * (e - s + 1)
                for s, e in spans]) / widths.sum())

    def _draw(pool_for: Callable[[int, int], np.ndarray]
              ) -> Tuple[float, float, float, np.ndarray, int]:
        totals = np.zeros(n_draws, dtype=float)
        weights = 0
        for s, e in spans:
            w = e - s + 1
            pool = pool_for(s, w)
            if pool.size == 0:
                continue
            picks = rng.choice(pool, size=n_draws, replace=True)
            means = uniform_means[w][picks]
            totals += means * w
            weights += w
        if weights == 0:
            raise BenchmarkUnavailable("no comparable window could be drawn")
        null = totals / weights
        lo = float((np.sum(null <= observed) + 1) / (n_draws + 1))
        hi = float((np.sum(null >= observed) + 1) / (n_draws + 1))
        return float(null.mean()), lo, hi, totals, weights

    (_, uniform_p, uniform_hi, uniform_draws,
     draw_weight) = _draw(lambda s, w: np.arange(0, n - w + 1))

    matched_draws = None
    matched = matched_p = matched_hi = None
    if rsa is not None:
        acc = np.asarray(rsa, dtype=float)[:n].copy()
        if modelled is not None:
            acc[~np.asarray(modelled, dtype=bool)[:n]] = np.nan
        if np.isfinite(acc).sum() >= 50:
            win_mean: Dict[int, np.ndarray] = {}
            for s, e in spans:
                w = e - s + 1
                if w in win_mean:
                    continue
                starts = np.arange(0, n - w + 1)
                win_mean[w] = np.array(
                    [float(np.mean(acc[i:i + w][np.isfinite(acc[i:i + w])]))
                     if np.isfinite(acc[i:i + w]).any() else np.nan
                     for i in starts])
            edges = np.nanquantile(acc, np.linspace(0, 1, ESCAPE_DECILES + 1))

            def pool_for(s: int, w: int) -> np.ndarray:
                # An epitope wholly outside the modelled region has no
                # accessibility to match on, so it falls back to the uniform
                # pool rather than being dropped.
                own_slice = acc[s - 1:s - 1 + w]
                finite = own_slice[np.isfinite(own_slice)]
                own = float(finite.mean()) if finite.size else float("nan")
                if not np.isfinite(own):
                    return np.arange(0, n - w + 1)
                band = int(np.clip(np.searchsorted(edges, own, side="right") - 1,
                                   0, ESCAPE_DECILES - 1))
                lo, hi = edges[band], edges[band + 1]
                m = win_mean[w]
                pool = np.flatnonzero((m >= lo) & (m <= hi))
                return pool if pool.size >= 5 else np.flatnonzero(np.isfinite(m))

            (matched, matched_p, matched_hi,
             matched_draws, _) = _draw(pool_for)

    return EscapeAvoidance(
        n_epitopes=len(spans), n_residues=int(taken.size), observed=observed,
        uniform=uniform, uniform_p=uniform_p, uniform_p_enriched=uniform_hi,
        matched=matched, matched_p=matched_p, matched_p_enriched=matched_hi,
        n_draws=n_draws, uniform_draws=uniform_draws,
        matched_draws=matched_draws, draw_weight=int(draw_weight))


# --- pooling the avoidance test across antigens ----------------------------
#
# One antigen's shortlist is a dozen peptides on a few hundred residues, which
# cannot resolve the size of shift at issue: a 30 % change in annotated
# density sits inside the permutation spread. Summing the observed hits and
# the per-draw hit totals over several antigens gives a joint one-sided test
# with no distributional assumption added, because each antigen's draws are
# independent of every other's.
#
# The accessibility-matched null exists only for antigens with coordinates, so
# it is pooled over that subset and reported with its own observed density and
# its own antigen count. Comparing an observed density taken over every
# antigen against a null taken over some of them would be the kind of silent
# mismatch this file exists to avoid.


@dataclass
class PooledEscape:
    """The avoidance test summed over antigens."""

    n_antigens: int
    n_epitopes: int
    n_residues: int
    observed: float
    uniform: float
    uniform_p: float
    uniform_p_enriched: float
    n_draws: int
    m_antigens: int = 0
    m_epitopes: int = 0
    m_residues: int = 0
    m_observed: Optional[float] = None
    matched: Optional[float] = None
    matched_p: Optional[float] = None
    matched_p_enriched: Optional[float] = None

    @property
    def uniform_ratio(self) -> float:
        return self.observed / self.uniform if self.uniform > 0 else float("nan")

    @property
    def matched_ratio(self) -> Optional[float]:
        if self.matched is None or self.matched <= 0 or self.m_observed is None:
            return None
        return self.m_observed / self.matched

    def table(self) -> str:
        lines = [
            f"  pooled over {self.n_antigens} antigen(s), {self.n_epitopes} "
            f"epitope(s), {self.n_residues} residue(s)",
            f"  escape-annotated density, observed        {self.observed:.3f}",
            f"  same-length windows drawn anywhere       {self.uniform:.3f}"
            f"   ratio {self.uniform_ratio:.2f}"
            f"   p(depleted) {self.uniform_p:.3f}"
            f"   p(enriched) {self.uniform_p_enriched:.3f}",
        ]
        if self.matched is None:
            lines.append("  accessibility-matched windows            "
                         "unavailable (no antigen had a structure)")
        else:
            lines.append(
                f"  accessibility-matched windows            {self.matched:.3f}"
                f"   ratio {self.matched_ratio:.2f}"
                f"   p(depleted) {self.matched_p:.3f}"
                f"   p(enriched) {self.matched_p_enriched:.3f}")
            lines.append(
                f"    matched null over {self.m_antigens} antigen(s) with "
                f"coordinates, {self.m_epitopes} epitope(s), "
                f"{self.m_residues} residue(s), observed "
                f"{self.m_observed:.3f}")
        lines.append(f"  {self.n_draws} draws per epitope; p-values are the two "
                     "one-sided permutation tails")
        return "\n".join(lines)


def pool_escape_avoidance(results: Sequence[EscapeAvoidance]) -> PooledEscape:
    """Combine per-antigen avoidance tests into one permutation test."""
    usable = [r for r in results
              if r.uniform_draws is not None and r.draw_weight > 0]
    if not usable:
        raise BenchmarkUnavailable("no antigen produced a null to pool")
    draws = {r.n_draws for r in usable}
    if len(draws) > 1:
        raise BenchmarkUnavailable(
            f"antigens were drawn {sorted(draws)} times; a joint null needs "
            "the same number of draws from each")
    n_draws = usable[0].n_draws

    weight = sum(r.draw_weight for r in usable)
    hits = sum(r.observed * r.draw_weight for r in usable)
    observed = hits / weight
    null = sum(r.uniform_draws for r in usable) / weight
    exp = sum(r.uniform * r.draw_weight for r in usable) / weight
    lo = float((np.sum(null <= observed) + 1) / (n_draws + 1))
    hi = float((np.sum(null >= observed) + 1) / (n_draws + 1))

    out = PooledEscape(
        n_antigens=len(usable), n_epitopes=sum(r.n_epitopes for r in usable),
        n_residues=sum(r.n_residues for r in usable), observed=observed,
        uniform=exp, uniform_p=lo, uniform_p_enriched=hi, n_draws=n_draws)

    withm = [r for r in usable if r.matched_draws is not None]
    if withm:
        mw = sum(r.draw_weight for r in withm)
        m_obs = sum(r.observed * r.draw_weight for r in withm) / mw
        m_null = sum(r.matched_draws for r in withm) / mw
        m_exp = sum(r.matched * r.draw_weight for r in withm) / mw
        out.m_antigens = len(withm)
        out.m_epitopes = sum(r.n_epitopes for r in withm)
        out.m_residues = sum(r.n_residues for r in withm)
        out.m_observed = m_obs
        out.matched = m_exp
        out.matched_p = float((np.sum(m_null <= m_obs) + 1) / (n_draws + 1))
        out.matched_p_enriched = float(
            (np.sum(m_null >= m_obs) + 1) / (n_draws + 1))
    return out


def benchmark_escape_avoidance(run, *, limit: int = 8000,
                               cache_dir: Optional[Path] = None,
                               n_draws: int = ESCAPE_DRAWS,
                               seed: int = 0) -> EscapeAvoidance:
    """Test whether the reported shortlist avoids escape-annotated positions."""
    from .catalog import uniprot_for
    uniprot = uniprot_for(run.virus, run.antigen)
    if not uniprot:
        raise BenchmarkUnavailable(
            f"{run.virus.key}/{run.antigen.gene} has no UniProt accession")
    rows = fetch_contact_epitopes(uniprot, limit=limit, cache_dir=cache_dir)
    labels = escape_labels(run.profiles.sequence, rows, uniprot)
    rsa = modelled = None
    if run.structure is not None and run.structure.modelled.any():
        rsa, modelled = run.structure.rsa, run.structure.modelled
    return escape_avoidance(run.epitopes, labels, rsa=rsa, modelled=modelled,
                            n_draws=n_draws, seed=seed)
