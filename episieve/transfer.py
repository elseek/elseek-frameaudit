# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Surface exposure read from a relative's structure when the antigen has none.

Twenty-one of the thirty-seven antigens in the catalogue have a deposited
structure filed under their own UniProt accession. The rest do not, and for
them the single best-performing component of the score -- measured solvent
accessibility -- would be unavailable, leaving only propensity scales that
benchmark at chance. Almost all of those antigens nevertheless have a close
relative whose structure is solved: the same protein from another strain or
another serotype of the same species.

This module finds that relative, aligns it to the antigen, and carries its
numbering across, so that accessibility, protrusion, glycan shielding and
conformational patches are all computed on real coordinates in the antigen's
own frame. The transfer is recorded in the structure's provenance and shown in
the report, because exposure read from a relative is not the same evidence as
exposure read from the antigen itself.

What the transfer costs was measured rather than assumed, and the measurement
changed the design. Eighteen pairs of homologues in which both members have
their own structure were transferred onto each other and compared with the
directly measured track: median Spearman 0.738 on relative accessibility,
0.787 agreement on the exposed/buried call, and **no dependence on sequence
identity** between 0.31 and 0.98 (r = +0.15). A control over 55 pairs of
independent entries of the *same* accession shows why: two entries of one
protein in one conformational state agree at 0.940, in different states at
0.684. The error is dominated by conformational state and oligomeric assembly,
not by sequence divergence, so the template's entry is selected under the same
state preference as a direct structure. ``docs/BENCHMARK.md`` has the tables.

The relatives in :data:`TEMPLATES` were found by walking the UniRef cluster of
each antigen without a structure, asking PDBe about each member, and taking the
highest-identity member whose best entry models at least
:data:`MIN_ENTRY_COVERAGE` residues. Each entry carries the identity measured
when it was added; :func:`align` recomputes it on every run, so a template
whose record changes upstream is caught rather than trusted.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from . import http
from .structure import Homology, StructureUnavailable

UNIPROT = "https://rest.uniprot.org"

# The floor is conservative with respect to the calibration rather than read
# off it. Over the eighteen pairs measured in docs/BENCHMARK.md there is no
# knee: agreement is flat from 0.98 identity down to about 0.35, which is as
# far as the data reach. Sixty per cent is kept because nothing below 0.35 was
# measured, because only one pair falls between 0.35 and 0.45, and because
# accessibility conservation within protein families is documented to weaken
# around there (Rost & Sander 1994). Lowering it is not contradicted by the
# measurement, only unsupported by it.
MIN_IDENTITY = 0.60

# Minimum fraction of the antigen that the aligned template must cover. A
# relative that aligns over a single domain would otherwise be accepted and
# leave most of the antigen unmodelled without saying so.
MIN_ALIGNED_FRACTION = 0.50


@dataclass(frozen=True)
class Template:
    """A relative whose structure stands in for an antigen that has none."""

    target: str          # catalogue key, "virus/gene"
    accession: str       # UniProt accession of the relative
    identity: float      # identity to the antigen measured when added
    # The UniRef cluster the search found the template in, for the record.
    # UniRef90 for a close relative; UniRef50 where the nearest relative with
    # usable coordinates is further away than 90 % identity, as it is for
    # influenza A neuraminidase.
    cluster: str
    note: str = ""


# Found by the cluster search in :func:`discover`; identity is the global
# BLOSUM62 identity to the catalogued reference sequence, measured when the
# entry was added. Where two relatives sit within a point or two of identity
# the reviewed Swiss-Prot entry is taken, because at 95 % identity the
# difference is far below the entry-to-entry scatter the calibration measured
# (median Spearman 0.95 between entries of one accession in the same
# conformational state) and curated strain provenance then decides rather than
# a difference the data cannot resolve.
TEMPLATES: Dict[str, Template] = {
    t.target: t for t in (
        Template("sars2/E", "P59637", 0.960, "UniRef90_P0DTC4",
                 "SARS-CoV envelope protein; 5X29 is the pentameric NMR bundle."),
        Template("flub/NP", "C4LQ26", 0.955, "UniRef90_P04665",
                 "Influenza B nucleoprotein of another strain."),
        Template("piv1/HN", "P16071", 0.983, "UniRef90_P16071",
                 "HPIV-1 strain Washington/1957 HN, the same species as the "
                 "antigen; its sequence is identical to the catalogued TrEMBL "
                 "entry F1SWG5 and 98.3% identical to the RefSeq reference."),
        Template("piv3/F", "P06828", 0.963, "UniRef90_P06828",
                 "HPIV-3 strain Wash/47885/57 F, the same species as the "
                 "antigen; 8DG8 is prefusion. A0A023PFZ0 aligns 0.4 points "
                 "higher over two residues more, which the reviewed entry's "
                 "provenance outweighs."),
        Template("piv3/HN", "P08492", 0.948, "UniRef90_P08492",
                 "HPIV-3 strain Wash/47885/57 HN, the same species as the "
                 "antigen. Nothing is deposited for the catalogued reference "
                 "O89237 at all. Its entries model residues 125-572, the "
                 "dimeric sialidase head, and leave the stalk and membrane "
                 "anchor unmodelled; 4MZA at 1.65 A is the best resolved of "
                 "them, which is what the tie-break takes it for over Q81080 "
                 "at 96.0% identity and 3.29 A."),
        Template("flua/NA", "Q9IGQ6", 0.916, "UniRef50_P03470",
                 "N1 neuraminidase of A/Brevig Mission/1/1918 (H1N1), the same "
                 "subtype as the A/Puerto Rico/8/1934 reference. The reference "
                 "accession P03468 has two deposited entries and both are "
                 "eleven-residue peptides in complex, so nothing can be read "
                 "from its own coordinates; 6LXI models residues 1-469, the "
                 "full ectodomain including the stalk, and its bound Fab is "
                 "detached before the surface is computed. The relationship is "
                 "distant enough that only the UniRef50 cluster contains it."),
    )
}


def _parse_single_fasta(body: str, accession: str) -> str:
    """The one sequence in a FASTA body, or an error naming what arrived.

    A truncated download is the failure that matters here. It would be parsed
    as a complete but shorter sequence, the alignment would report a low
    identity, and the transfer would be refused with a message blaming the
    template rather than the transfer. So the record count is checked and the
    body must look like FASTA at all.
    """
    headers = [ln for ln in body.splitlines() if ln.startswith(">")]
    if len(headers) != 1:
        raise StructureUnavailable(
            f"UniProt returned {len(headers)} FASTA records for {accession}, "
            "expected one")
    seq = "".join(ln.strip() for ln in body.splitlines()
                  if ln and not ln.startswith(">"))
    if not seq:
        raise StructureUnavailable(f"UniProt returned no sequence for {accession}")
    return seq


def fetch_sequence(accession: str, cache_dir: Optional[Path] = None, *,
                   timeout: int = 60) -> str:
    """The canonical sequence of a UniProt entry, cached on disk.

    The cache is written through a temporary file and renamed, so an
    interrupted download cannot leave a short FASTA behind to be read as
    complete on every later run.
    """
    from .acquire.uniprot import entry_fasta
    if cache_dir is None:
        return _parse_single_fasta(entry_fasta(accession, timeout=timeout), accession)

    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f"uniprot_{accession}.fasta"
    if path.exists() and path.stat().st_size > 32:
        try:
            return _parse_single_fasta(path.read_text(), accession)
        except StructureUnavailable:
            path.unlink()          # a bad cache entry is replaced, not reused
    body = entry_fasta(accession, timeout=timeout)
    seq = _parse_single_fasta(body, accession)
    tmp = path.with_suffix(".fasta.part")
    tmp.write_text(body)
    tmp.replace(path)
    return seq


def is_reviewed(accession: str, cache_dir: Optional[Path] = None, *,
                timeout: int = 60) -> bool:
    """Whether an accession is a reviewed (Swiss-Prot) entry.

    Read from the FASTA header that :func:`fetch_sequence` has already
    downloaded and cached -- UniProt writes ``>sp|`` for a reviewed entry and
    ``>tr|`` for an unreviewed one -- so this costs nothing once the sequence
    is in hand.
    """
    url = f"{UNIPROT}/uniprotkb/{accession}.fasta"
    body = None
    if cache_dir is not None:
        path = Path(cache_dir) / f"uniprot_{accession}.fasta"
        if path.exists() and path.stat().st_size > 32:
            body = path.read_text()
    if body is None:
        fetch_sequence(accession, cache_dir, timeout=timeout)
        if cache_dir is not None:
            body = (Path(cache_dir) / f"uniprot_{accession}.fasta").read_text()
        else:
            body = http.get(url, timeout=timeout).text
    for line in body.splitlines():
        if line.startswith(">"):
            return line[1:].startswith("sp|")
    return False


def _aligner():
    """Global aligner used for every transfer.

    BLOSUM62 with the gap costs of the BLAST default (-11 to open, -1 to
    extend). A global alignment is wanted, not a local one: the template has to
    account for the whole antigen, and a local alignment would silently report
    a high identity over one well-conserved domain.
    """
    from Bio.Align import PairwiseAligner, substitution_matrices

    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11.0
    aligner.extend_gap_score = -1.0
    aligner.mode = "global"
    # Terminal gaps are free, so a template that is a fragment of the antigen,
    # or carries an extra signal peptide, is not penalised for the overhang.
    aligner.end_gap_score = 0.0
    return aligner


def align(reference: str, template_sequence: str, template: str) -> Homology:
    """Align a template's sequence to the antigen's reference.

    ``offsets`` maps template residue number to reference position, both
    1-based, for every aligned pair regardless of whether the residues are
    identical: a conservative substitution still occupies the same place on the
    surface. Identity is counted over aligned pairs only.
    """
    aln = _aligner().align(template_sequence, reference)[0]
    offsets: Dict[int, int] = {}
    identical = 0
    for (t0, t1), (r0, r1) in zip(*aln.aligned):
        for k in range(t1 - t0):
            tpos = int(t0) + k + 1
            rpos = int(r0) + k + 1
            offsets[tpos] = rpos
            if template_sequence[t0 + k] == reference[r0 + k]:
                identical += 1
    aligned = len(offsets)
    if not aligned:
        raise StructureUnavailable(
            f"{template} does not align to the reference at all")
    return Homology(template=template, identity=identical / aligned,
                    aligned=aligned, offsets=offsets)


def homology_for(reference: str, template: str,
                 cache_dir: Optional[Path] = None, *,
                 min_identity: float = MIN_IDENTITY,
                 min_aligned_fraction: float = MIN_ALIGNED_FRACTION) -> Homology:
    """Alignment of a named template onto a reference, with the floors applied.

    Raises :class:`StructureUnavailable` rather than returning a weak
    alignment, so the caller falls back to sequence propensity and the report
    says why.
    """
    hom = align(reference, fetch_sequence(template, cache_dir), template)
    if hom.identity < min_identity:
        raise StructureUnavailable(
            f"{template} is only {100.0 * hom.identity:.0f}% identical to the "
            f"reference, below the {100.0 * min_identity:.0f}% floor for "
            f"transferring exposure")
    covered = hom.aligned / len(reference)
    if covered < min_aligned_fraction:
        raise StructureUnavailable(
            f"{template} aligns over only {100.0 * covered:.0f}% of the "
            f"reference, below the {100.0 * min_aligned_fraction:.0f}% floor")
    return hom


def own_numbering(reference: str, accession: str,
                  cache_dir: Optional[Path] = None) -> Optional[Homology]:
    """Map the antigen's own UniProt entry onto its RefSeq reference.

    A structural track is read in the numbering of the UniProt accession the
    entry is deposited under, and placed at reference positions. That is only
    correct where the two sequences are the same one. They often are not: of
    the thirty-seven catalogued antigens, twelve have a UniProt entry that
    differs from the RefSeq reference, and for influenza A haemagglutinin the
    entry P03452 is 565 residues against a 566-residue reference with the
    deletion at reference position 145, so every position after it would be
    placed one residue out across the whole HA1 head.

    Returns ``None`` when the two sequences are identical, which is the common
    case and needs no composition. Otherwise returns the alignment, so that the
    SIFTS map is composed with it exactly as a relative's would be. Raises
    :class:`StructureUnavailable` if the entry cannot be read or does not align,
    because an unchecked frame is what this exists to prevent.
    """
    up_seq = fetch_sequence(accession, cache_dir)
    if up_seq == reference:
        return None
    hom = align(reference, up_seq, accession)
    if hom.identity < MIN_IDENTITY:
        raise StructureUnavailable(
            f"{accession} is only {100.0 * hom.identity:.0f}% identical to the "
            f"reference; it is catalogued for this antigen but does not "
            f"describe it")
    return replace(hom, own_accession=True)


def template_for(key: str) -> Optional[Template]:
    """Curated relative for a catalogue key, if one was found for it."""
    return TEMPLATES.get(key)


def uniref_cluster(accession: str, *, identity: float = 0.9,
                   timeout: int = 60) -> Optional[str]:
    """UniRef cluster an accession belongs to, or ``None``.

    The cluster is looked up rather than constructed, because a cluster is
    named after its representative and most accessions are not the
    representative of their own cluster: influenza A N2 neuraminidase P03468
    sits in UniRef90_P03470, and guessing ``UniRef90_P03468`` finds nothing
    while looking like a negative result.

    Used by the discovery routine that populates :data:`TEMPLATES`; kept here
    so the table can be refreshed with the same code that built it.
    """
    url = (f"{UNIPROT}/uniref/search?query=uniprot_id:{accession}"
           f"+AND+identity:{identity}&fields=id,count,name&format=tsv&size=1")
    rows = http.get(url, timeout=timeout).text.splitlines()
    if len(rows) < 2:
        return None
    return rows[1].split("\t")[0]


def cluster_members(cluster: str, *, timeout: int = 60) -> List[str]:
    """Accessions in a UniRef cluster, representative first."""
    url = f"{UNIPROT}/uniref/{cluster}/members?format=list&size=500"
    text = http.get(url, timeout=timeout).text
    out: List[str] = []
    for line in text.splitlines():
        acc = line.strip().split("_")[-1] if line.startswith("UniRef") else line.strip()
        if acc and acc not in out:
            out.append(acc)
    return out


def members_with_pdb(cluster: str, *, timeout: int = 60) -> List[str]:
    """Cluster members that carry a PDB cross-reference.

    A cheap server-side filter that puts the handful of members worth asking
    PDBe about at the front of the queue. On its own it is not sufficient --
    UniProt's cross-references lag PDBe, which is why the full membership is
    walked as well -- but without it a capped walk of a large cluster misses
    the best template by accident rather than on the evidence: influenza A
    neuraminidase sits in UniRef50_P03470, whose membership runs to thousands,
    and the one relative with a full-length entry is not near the front.
    """
    level = cluster.split("_", 1)[0].replace("UniRef", "")
    url = (f"{UNIPROT}/uniprotkb/search?query=uniref_cluster_{level}:{cluster}"
           f"+AND+database:pdb&fields=accession&format=list&size=500")
    return [a for a in http.get(url, timeout=timeout).text.split() if a]


# A candidate entry must model at least this many UniProt residues to be worth
# transferring from, matching the floor structure.select_structure applies, so a
# template accepted by discovery cannot be refused at run time.
MIN_ENTRY_COVERAGE = 50

# Two relatives whose identities differ by no more than this are treated as
# equally good matches, because the calibration in docs/BENCHMARK.md puts the
# scatter between two entries of one accession in the same conformational state
# at a median Spearman of 0.95 -- larger than anything a point or two of
# sequence identity contributes. Within the band the choice is made on evidence
# that does separate the candidates: a reviewed entry's curated strain
# provenance first, then resolution.
IDENTITY_TIE = 0.02


def discover(reference: str, accession: str, *,
             limit: int = 40,
             identity: float = 0.9,
             min_identity: float = MIN_IDENTITY
             ) -> Optional[Tuple[str, Homology]]:
    """Search an antigen's UniRef cluster for a relative with a structure.

    Candidates must align above ``min_identity`` and their best entry must
    model at least :data:`MIN_ENTRY_COVERAGE` residues. The coverage floor is
    what makes the search useful rather than the identity ranking: influenza B
    nucleoprotein's closest relative with any deposited entry, P04666 at
    95.7 %, is covered over ten residues, while C4LQ26 at 95.5 % is covered
    over five hundred and sixty. Among the survivors the best identity sets a
    ceiling and everything within :data:`IDENTITY_TIE` of it is taken as
    equally good, with the reviewed entry preferred and resolution breaking
    what remains; HPIV-3 HN has four relatives inside that band, and the rule
    takes P08492 at 1.65 A over Q81080 at 3.29 A rather than the 1.2 points of
    identity that separate them.

    Members that carry a PDB cross-reference are asked about first, then the
    rest of the membership in cluster order, because neither source is
    sufficient alone. The cross-references lag PDBe by months -- HPIV-1 HN
    P16071 has entry 9PUR mapped in SIFTS and no PDB cross-reference in its
    UniProt record, so a cross-reference-only search reports no relative for it
    at all -- while a walk of the membership alone misses a good template in a
    large cluster as soon as ``limit`` bites, which is what happens to
    influenza A neuraminidase. Each candidate costs one request to PDBe, which
    is why ``limit`` exists at all.

    This is the routine that produced :data:`TEMPLATES`; it is not called
    during a screen, because walking a cluster costs dozens of requests and the
    answer does not change between runs.
    """
    from .structure import list_structures

    cluster = uniref_cluster(accession, identity=identity)
    if cluster is None:
        return None
    try:
        queue = members_with_pdb(cluster)
    except Exception:
        queue = []
    seen = set(queue)
    try:
        for member in cluster_members(cluster):
            if member not in seen:
                queue.append(member)
                seen.add(member)
    except Exception:
        pass
    found: List[Tuple[str, Homology, float]] = []
    for member in queue[:limit]:
        if member == accession:
            continue
        try:
            entries = list_structures(member)
        except Exception:
            continue
        if not entries or int(entries[0]["coverage"]) < MIN_ENTRY_COVERAGE:
            continue
        try:
            hom = align(reference, fetch_sequence(member), member)
        except Exception:
            continue
        if hom.identity < min_identity:
            continue
        best_res = min((float(e["resolution"]) for e in entries
                        if e.get("resolution")), default=99.0)
        found.append((member, hom, best_res))
        if hom.identity >= 0.999:
            break
    if not found:
        return None

    ceiling = max(h.identity for _, h, _ in found)
    band = [c for c in found if c[1].identity >= ceiling - IDENTITY_TIE]
    try:
        reviewed = {m for m, _, _ in band if is_reviewed(m)}
    except Exception:
        reviewed = set()
    band.sort(key=lambda c: (c[0] in reviewed, c[1].identity, -c[2]),
              reverse=True)
    member, hom, _ = band[0]
    return member, hom
