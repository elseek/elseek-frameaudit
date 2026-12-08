# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Multiple sequence alignment, with fallbacks.

Conservation scoring needs the homologue set in a common coordinate frame.
Three methods are tried in order:

1. a local aligner on ``PATH`` (MAFFT, MUSCLE or Clustal Omega);
2. MAFFT at the EBI Job Dispatcher REST service;
3. reference-anchored pairwise alignment (Needleman-Wunsch with affine gaps and
   BLOSUM62), projecting every homologue onto the reference coordinates.

The method used is recorded on the :class:`Alignment` and carried into the
report.

References
----------
Katoh, K. & Standley, D.M. (2013) MAFFT multiple sequence alignment software
    version 7. Mol. Biol. Evol. 30, 772-780.
Henikoff, S. & Henikoff, J.G. (1992) Amino acid substitution matrices from
    protein blocks. PNAS 89, 10915-10919.
Madeira, F. et al. (2024) The EMBL-EBI Job Dispatcher sequence analysis tools
    framework. Nucleic Acids Res. 52, W521-W525.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import http
from .seqio import SeqRecord, fasta_string, parse_fasta, write_fasta

EBI_BASE = "https://www.ebi.ac.uk/Tools/services/rest"

_AA_ORDER = "ARNDCQEGHILKMFPSTWYV"

# BLOSUM62 (Henikoff & Henikoff, 1992), rows/columns in _AA_ORDER.
_BLOSUM62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""


def _blosum62() -> Tuple[Dict[str, int], np.ndarray]:
    rows = [r.split() for r in _BLOSUM62_ROWS.strip().splitlines()]
    mat = np.array([[int(v) for v in r] for r in rows], dtype=np.int16)
    index = {aa: i for i, aa in enumerate(_AA_ORDER)}
    return index, mat


_BL_INDEX, _BL_MATRIX = _blosum62()


@dataclass
class Alignment:
    """A gapped alignment. All ``records`` have equal length."""

    records: List[SeqRecord]
    method: str
    reference_id: str

    @property
    def width(self) -> int:
        return len(self.records[0].seq) if self.records else 0

    @property
    def depth(self) -> int:
        return len(self.records)

    def reference(self) -> SeqRecord:
        for rec in self.records:
            if rec.id == self.reference_id:
                return rec
        raise ValueError(
            f"reference {self.reference_id!r} is not in this alignment; "
            "its frame, and so every position derived from it, is undefined"
        )

    def columns_on_reference(self) -> List[str]:
        """For each ungapped reference position, the column of residues from
        every record (gaps included), as a string of length ``depth``."""
        ref = self.reference().seq
        seqs = [r.seq for r in self.records]
        out: List[str] = []
        for col in range(len(ref)):
            if ref[col] == "-":
                continue
            out.append("".join(s[col] for s in seqs))
        return out


# --- local aligners -------------------------------------------------------

_LOCAL_ALIGNERS = (
    ("mafft", lambda inp, out: ["mafft", "--auto", "--quiet", "--anysymbol", str(inp)]),
    ("muscle", lambda inp, out: ["muscle", "-align", str(inp), "-output", str(out)]),
    ("clustalo", lambda inp, out: ["clustalo", "-i", str(inp), "-o", str(out), "--force"]),
)


def _find_local_aligner() -> Optional[str]:
    for name, _ in _LOCAL_ALIGNERS:
        if shutil.which(name):
            return name
    return None


def _run_local(records: Sequence[SeqRecord], tool: str) -> List[SeqRecord]:
    with tempfile.TemporaryDirectory() as tmp:
        inp = Path(tmp) / "in.fasta"
        out = Path(tmp) / "out.fasta"
        write_fasta(records, inp)
        cmd = dict(_LOCAL_ALIGNERS)[tool](inp, out)
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        if proc.returncode != 0:
            raise RuntimeError(f"{tool} failed: {proc.stderr[:400]}")
        text = out.read_text() if out.exists() else proc.stdout
    return parse_fasta(text)


# --- EBI Job Dispatcher ---------------------------------------------------

def _run_ebi_mafft(records: Sequence[SeqRecord], email: str, poll: float = 5.0,
                   timeout: float = 1800.0) -> List[SeqRecord]:
    submit = http.post(
        f"{EBI_BASE}/mafft/run",
        data={"email": email, "sequence": fasta_string(records), "format": "fasta"},
        headers={"Accept": "text/plain"},
    )
    job_id = submit.text.strip()
    deadline = time.time() + timeout
    while time.time() < deadline:
        status = http.get(f"{EBI_BASE}/mafft/status/{job_id}",
                          headers={"Accept": "text/plain"}).text.strip()
        if status == "FINISHED":
            result = http.get(f"{EBI_BASE}/mafft/result/{job_id}/aln-fasta",
                              headers={"Accept": "text/plain"})
            return parse_fasta(result.text)
        if status in {"ERROR", "FAILURE", "NOT_FOUND"}:
            raise RuntimeError(f"EBI MAFFT job {job_id} ended with status {status}")
        time.sleep(poll)
    raise RuntimeError(f"EBI MAFFT job {job_id} did not finish within {timeout:.0f}s")


# --- pairwise fallback ----------------------------------------------------

# Scoring table extended with an "unknown residue" row/column at index 20, so
# that X/B/Z and other non-standard codes score uniformly without branching.
_UNKNOWN_SCORE = -4
_SCORE_TABLE = np.full((21, 21), _UNKNOWN_SCORE, dtype=np.int32)
_SCORE_TABLE[:20, :20] = _BL_MATRIX


def _encode(seq: str) -> np.ndarray:
    return np.array([_BL_INDEX.get(c, 20) for c in seq], dtype=np.int64)


def needleman_wunsch(a: str, b: str, gap_open: int = -11, gap_extend: int = -1
                     ) -> Tuple[str, str]:
    """Global alignment with affine gap penalties (Gotoh). Returns the two
    gapped strings. Scoring uses BLOSUM62; residues outside the standard 20
    score as a uniform mismatch.

    The dynamic programme is vectorised one row at a time. The match state and
    the "gap in b" state depend only on the previous row, so they are plain
    array expressions. The "gap in a" state has a within-row dependency, which
    is resolved in closed form: writing ``A[k] = M[i,k] + gap_open -
    k*gap_extend``, the recurrence becomes
    ``Y[i,j] = max(A[0..j-1]) + (j-1)*gap_extend``, i.e. a cumulative maximum.
    """
    n, m = len(a), len(b)
    enc_a, enc_b = _encode(a), _encode(b)

    NEG = np.int32(-10**6)
    # M: match, X: gap in b (consume a), Y: gap in a (consume b)
    M = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    X = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    Y = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    # Traceback: 0=M, 1=X, 2=Y
    TM = np.zeros((n + 1, m + 1), dtype=np.int8)
    TX = np.zeros((n + 1, m + 1), dtype=np.int8)
    TY = np.zeros((n + 1, m + 1), dtype=np.int8)

    M[0, 0] = 0
    if n:
        rows = np.arange(1, n + 1, dtype=np.int32)
        X[1:, 0] = gap_open + (rows - 1) * gap_extend
        TX[1:, 0] = 1
    if m:
        cols = np.arange(1, m + 1, dtype=np.int32)
        Y[0, 1:] = gap_open + (cols - 1) * gap_extend
        TY[0, 1:] = 2

    k_idx = np.arange(m, dtype=np.int32)        # k = 0 .. m-1
    for i in range(1, n + 1):
        sub = _SCORE_TABLE[enc_a[i - 1], enc_b]        # length m

        prev = np.stack((M[i - 1, :m], X[i - 1, :m], Y[i - 1, :m]))
        TM[i, 1:] = np.argmax(prev, axis=0).astype(np.int8)
        M[i, 1:] = prev.max(axis=0) + sub

        openx = M[i - 1, 1:] + gap_open
        extx = X[i - 1, 1:] + gap_extend
        X[i, 1:] = np.maximum(openx, extx)
        TX[i, 1:] = np.where(openx >= extx, 0, 1).astype(np.int8)

        A = M[i, :m] + gap_open - k_idx * gap_extend
        runmax = np.maximum.accumulate(A)
        Y[i, 1:] = runmax + k_idx * gap_extend
        # Column k is a fresh gap opening exactly where it sets a new maximum.
        TY[i, 1:] = np.where(A >= runmax, 0, 2).astype(np.int8)

    scores = (M[n, m], X[n, m], Y[n, m])
    state = int(np.argmax(scores))
    i, j = n, m
    outa: List[str] = []
    outb: List[str] = []
    while i > 0 or j > 0:
        if state == 0:
            outa.append(a[i - 1]); outb.append(b[j - 1])
            state = int(TM[i, j]); i -= 1; j -= 1
        elif state == 1:
            outa.append(a[i - 1]); outb.append("-")
            state = int(TX[i, j]); i -= 1
        else:
            outa.append("-"); outb.append(b[j - 1])
            state = int(TY[i, j]); j -= 1
    return "".join(reversed(outa)), "".join(reversed(outb))


def _project_onto_reference(reference: SeqRecord,
                            homologues: Sequence[SeqRecord]) -> List[SeqRecord]:
    """Align each homologue to the reference and emit reference-length strings:
    position *i* holds the homologue residue aligned to reference residue *i*,
    or ``-`` where the homologue has a deletion. Insertions relative to the
    reference are dropped, which is exactly what reference-frame conservation
    scoring requires."""
    ref_seq = reference.seq
    out = [SeqRecord(reference.id, ref_seq, reference.description, dict(reference.meta))]
    for hom in homologues:
        if hom.id == reference.id and hom.seq == ref_seq:
            continue
        if hom.seq == ref_seq:
            out.append(SeqRecord(hom.id, ref_seq, hom.description, dict(hom.meta)))
            continue
        ga, gb = needleman_wunsch(ref_seq, hom.seq)
        proj: List[str] = []
        for ca, cb in zip(ga, gb):
            if ca == "-":
                continue  # insertion relative to the reference
            proj.append(cb)
        out.append(SeqRecord(hom.id, "".join(proj), hom.description, dict(hom.meta)))
    return out


# --- public entry point ---------------------------------------------------

def align(
    records: Sequence[SeqRecord],
    reference_id: str,
    *,
    method: str = "auto",
    ebi_email: Optional[str] = None,
    max_remote: int = 300,
) -> Alignment:
    """Align ``records`` and return an :class:`Alignment` in a common frame.

    ``method`` is one of ``auto``, ``local``, ``ebi`` or ``pairwise``.
    """
    records = list(records)
    reference = next((r for r in records if r.id == reference_id), None)
    if reference is None:
        raise ValueError(
            f"reference {reference_id!r} is not among the {len(records)} "
            "record(s) to align. Substituting another record would put the "
            "whole alignment in that record's frame, and every position "
            "reported afterwards would be numbered against it."
        )
    if len(records) == 1:
        return Alignment(records, "single-sequence", reference_id)

    others = [r for r in records if r is not reference]

    attempts: List[str] = []
    if method in {"auto", "local"}:
        tool = _find_local_aligner()
        if tool:
            try:
                aligned = _run_local(records, tool)
                return Alignment(aligned, f"local {tool}", reference.id)
            except Exception as exc:  # pragma: no cover - environment dependent
                attempts.append(f"local {tool}: {exc}")
        else:
            attempts.append("local: no aligner on PATH")
        if method == "local":
            raise RuntimeError("; ".join(attempts))

    if method in {"auto", "ebi"}:
        if ebi_email:
            subset = records[:max_remote]
            try:
                aligned = _run_ebi_mafft(subset, ebi_email)
                note = "" if len(subset) == len(records) else f" (first {len(subset)} seqs)"
                return Alignment(aligned, f"EBI MAFFT{note}", reference.id)
            except Exception as exc:
                attempts.append(f"EBI MAFFT: {exc}")
        else:
            attempts.append("EBI MAFFT: no --ebi-email supplied")
        if method == "ebi":
            raise RuntimeError("; ".join(attempts))

    # With no aligner reachable, equal-length input can be taken as already
    # being in a common frame, the usual case for one protein of one viral
    # subtype. Compensating indels would break this assumption, so it is named
    # explicitly in the recorded method.
    if method == "auto" and len({len(r) for r in records}) == 1:
        return Alignment(records, "assumed pre-aligned (equal length, no aligner)",
                         reference.id)

    projected = _project_onto_reference(reference, others)
    note = "reference-anchored pairwise (BLOSUM62, affine gaps)"
    if attempts and method == "auto":
        note += " [fallback]"
    return Alignment(projected, note, reference.id)


@dataclass
class CoordinateMap:
    """A residue-by-residue correspondence between two related sequences.

    ``to_reference[i]`` is the 1-based reference position aligned to 1-based
    position ``i + 1`` of the other sequence, or 0 where that residue is an
    insertion with no reference counterpart. ``from_reference`` is the inverse.
    ``identity`` is computed over aligned, non-gapped column pairs.

    This exists because equal length is not evidence of being the same protein.
    Influenza H1 and H3 haemagglutinins are both about 565 residues and only
    44 % identical, so coordinates must be transferred through an alignment and
    the identity checked, not assumed from a length match.
    """

    identity: float
    to_reference: np.ndarray
    from_reference: np.ndarray
    aligned_positions: int

    def map_interval(self, start: int, end: int) -> Optional[Tuple[int, int]]:
        """Transfer a 1-based inclusive interval onto reference coordinates."""
        hits = [int(self.to_reference[i - 1])
                for i in range(start, end + 1)
                if 1 <= i <= len(self.to_reference) and self.to_reference[i - 1] > 0]
        return (min(hits), max(hits)) if hits else None


def coordinate_map(reference_seq: str, other_seq: str) -> CoordinateMap:
    """Align two sequences and return their positional correspondence."""
    if reference_seq == other_seq:
        n = len(reference_seq)
        idx = np.arange(1, n + 1, dtype=int)
        return CoordinateMap(1.0, idx.copy(), idx.copy(), n)

    ga, gb = needleman_wunsch(reference_seq, other_seq)
    to_ref = np.zeros(len(other_seq), dtype=int)
    from_ref = np.zeros(len(reference_seq), dtype=int)
    ri = oi = 0
    same = aligned = 0
    for ca, cb in zip(ga, gb):
        if ca != "-":
            ri += 1
        if cb != "-":
            oi += 1
        if ca != "-" and cb != "-":
            to_ref[oi - 1] = ri
            from_ref[ri - 1] = oi
            aligned += 1
            if ca == cb:
                same += 1
    identity = (same / aligned) if aligned else 0.0
    return CoordinateMap(identity, to_ref, from_ref, aligned)
