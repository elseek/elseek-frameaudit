# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Antibody footprints read from the coordinates of solved complexes.

The contact benchmark was built on IEDB's curated discontinuous epitopes, and
it rests on one antigen: SARS-CoV-2 spike contributes 772 footprints and no
other catalogued antigen reaches sixty. A conclusion drawn from one antigen is
a conclusion about one antigen, which is why nothing in `docs/BENCHMARK.md` is
fitted and why the component weights are left where they are.

The limit is in the curation, not in the evidence. Every antibody-antigen
complex in the PDB already carries its footprint in the coordinates: the
antigen residues within contact distance of the antibody are the epitope, and
they need no curation to be read. Reading them directly multiplies the label
set and removes a second problem at the same time -- the curated route has to
search for the offset between a publication's numbering and the reference,
keeping a record only if 80 % of its residues then agree, while coordinates
arrive with SIFTS and so need no offset at all.

What has to be decided rather than read is which chain is the antibody. A
receptor footprint is not an epitope, so the test matters: labelling the ACE2
interface of a spike-ACE2 complex as antibody-contacted would poison the
benchmark with the one surface patch that is guaranteed to be exposed. Three
candidates were compared before one was chosen.

Pfam annotation through PDBe does not work: it maps the antigen chain of a Fab
complex and leaves the heavy and light chains unannotated, so the signal is
absent exactly where it is needed. Matching the molecule name works on today's
entries -- 'Heavy chain of B38', 'REGN10933 antibody Fab fragment' -- and
would fail silently on an entry named differently, which is the failure mode
that has already cost this project four stale figures. What is used instead is
the published one: an immunoglobulin variable domain is recognised by the
germline HMM library that ANARCI numbers antibodies with (Dunbar & Deane 2016,
Bioinformatics 32:298), scanned with HMMER. On a panel where the answer is
known the separation is absolute -- an antibody heavy chain scores 211 bits, a
light chain 195, a camelid nanobody 218, while the spike receptor-binding
domain and a 600-residue fragment of ACE2 produce no hit at all at E <= 1e-5.
The nanobody matters: a detector that required a heavy-light pair would miss
it.

A SIFTS mapping onto the antigen's own accession identifies the antigen
chains, so a chain is a binding partner if SIFTS does not place it on the
antigen, and an antibody if it also carries a variable domain. Partners that
are not antibodies are counted and reported rather than dropped quietly,
because how much of an entry was ignored is part of what a reader needs in
order to judge the label set.

Two further decisions are the module's own rather than the literature's, and
both exist to stop one antibody being counted as several.

Immunoglobulin chains are assembled into antibodies by contact, strongest pair
first, and a merge is refused when it would place two chains of the same locus
together. Contact alone is not enough: in a spike trimer with three Fabs
bound, Fabs on neighbouring protomers can touch, and single-linkage on contact
would then fuse two distinct epitopes into one footprint. A heavy chain pairs
with a light chain and buries far more surface with it than any incidental
lattice contact, so taking pairs in order of contact and refusing
heavy-with-heavy reconstructs the antibodies; a nanobody, having no partner to
take, is left standing alone.

Antibodies are then keyed on their chain sequences rather than on the entry
they came from. The three Fabs of a trimer are one antibody solved three
times, and an antibody re-solved in four entries is one antibody, so all of
them collapse to a single footprint carrying every entry it was seen in --
which is what `ContactEpitope.pdb_ids` is for. Without that collapse the label
count would look several times larger than the evidence behind it, and any
weighted summary would quietly weight the most-studied antibodies most.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np

from .benchmark import BenchmarkUnavailable, ContactEpitope, ContactLabels

# Heavy-atom distance at which an antigen residue counts as contacted. 4.5 A is
# the convention in the structural epitope literature; it stays a parameter
# because the benchmark should be able to show how much depends on it rather
# than assert that nothing does.
CONTACT_CUTOFF = 4.5

# Two immunoglobulin chains are candidates for the same antibody if they touch
# at this distance. See the module docstring for why contact is necessary and
# not sufficient.
CHAIN_LINK_CUTOFF = 5.0

# A variable domain scores 195-218 bits against the germline library on the
# panel in the docstring, and a non-immunoglobulin protein scores nothing at
# all at E <= 1e-5, so the floor sits far below the lowest true hit and far
# above the noise.
IG_MAX_EVALUE = 1e-5
IG_MIN_BITSCORE = 80.0

# A chain too short to hold a variable domain cannot be scored as one, and
# scanning a bound peptide spends a process to learn nothing.
MIN_CHAIN_LENGTH = 50

# Where the germline HMM library is. ANARCI ships it; this allows the library
# to be supplied without installing the package, and lets the benchmark record
# which file produced its labels.
IG_HMM_ENV = "EPISIEVE_IG_HMM"
ANARCI_HMM_RELATIVE = Path("anarci") / "dat" / "HMMs" / "ALL.hmm"

_WHITESPACE = re.compile(r"\s+")

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Selenomethionine is methionine as far as a fold or a contact goes, and
    # SIFTS maps it, so dropping it would lose real contacts.
    "MSE": "M",
}

NON_HEAVY_ELEMENTS = frozenset(("H", "D"))

# The germline library also carries the four T-cell receptor loci, which share
# the variable-domain fold and so score against it. A T-cell receptor footprint
# is not a B-cell epitope -- the receptor reads a peptide presented by MHC, not
# the folded antigen -- so the loci are separated here and counted rather than
# labelled.
ANTIBODY_LOCI = frozenset("HKL")


class ComplexesUnavailable(RuntimeError):
    """The footprints could not be read, with the reason in the message."""


def locus_of(germline: str) -> str:
    """The locus letter of a germline model name: ``human_H`` -> ``H``.

    H is a heavy chain, K and L the two light-chain loci, and the remaining
    letters are the T-cell receptor chains the library also carries. Two
    chains of one locus do not pair into one antibody.
    """
    tail = germline.rsplit("_", 1)[-1].upper()
    return tail[:1] if tail else "?"


@dataclass(frozen=True)
class IgChain:
    """One immunoglobulin chain of one entry, as the scan identified it."""

    chain: str
    germline: str
    bitscore: float
    sequence: str

    @property
    def locus(self) -> str:
        return locus_of(self.germline)


@dataclass
class Antibody:
    """One antibody, and the antigen residues it touches."""

    pdb_id: str
    chains: Tuple[str, ...]
    residues: Tuple[int, ...]
    germlines: Tuple[str, ...] = ()
    sequences: Tuple[str, ...] = ()
    # The accession the coordinates were mapped through, and how much of this
    # footprint's own sequence that accession shares with the reference. Both
    # are the antigen's own and 1.0 unless the entry belongs to a relative.
    source: str = ""
    agreement: float = 1.0
    # The subset of `residues` where the source carries the same residue as
    # the antigen. Equal to `residues` for an entry of the antigen's own, and
    # the primary label set's whole content for a transferred footprint.
    identical: Tuple[int, ...] = ()

    @property
    def label(self) -> str:
        return f"{'/'.join(self.chains)}@{self.pdb_id}"

    @property
    def transferred(self) -> bool:
        return self.agreement < 1.0 or bool(self.source)

    @property
    def key(self) -> Tuple[str, ...]:
        """Identity of the antibody itself, independent of where it was seen."""
        return tuple(sorted(self.sequences))


@dataclass
class EntryReport:
    """What one entry gave, including what was ignored and why."""

    pdb_id: str
    antigen_chains: Tuple[str, ...] = ()
    antibodies: Tuple[Antibody, ...] = ()
    other_partners: Tuple[str, ...] = ()
    receptor_partners: Tuple[str, ...] = ()
    #: True when an assembly of this entry is generated by a symmetry
    #: operator, so the coordinates hold only part of it. A footprint read
    #: from such an entry is a lower bound, and the absence of one is not
    #: evidence that the antigen has no antibody complex.
    needs_symmetry: bool = False
    #: Antigen chains that touched an antibody across an assembly boundary,
    #: with the antibody chains and the number of antigen residues involved.
    crossings: Tuple[Tuple[str, Tuple[str, ...], int], ...] = ()
    skipped: str = ""

    @property
    def usable(self) -> bool:
        return bool(self.antibodies)

    @property
    def inconclusive(self) -> bool:
        """True when this entry cannot support a negative conclusion.

        Either the coordinates hold only part of an assembly, or a contact was
        refused for being between copies. In both cases "no footprint here"
        may be a fact about the deposited file rather than about the antigen.
        """
        return bool(self.needs_symmetry or self.crossings)


def hmm_library(path: Optional[Path] = None) -> Path:
    """Locate the germline HMM library, or say what is missing.

    Searched in the order: the argument, ``EPISIEVE_IG_HMM``, then an installed
    ANARCI. The error names both the file and the program, because they are
    separate installs and a message naming one sends the reader round twice.
    """
    candidates: List[Path] = []
    if path is not None:
        candidates.append(Path(path))
    env = os.environ.get(IG_HMM_ENV)
    if env:
        candidates.append(Path(env))
    try:
        import anarci  # noqa: F401  (located, never called)

        for parent in anarci.__path__:
            candidates.append(Path(parent) / "dat" / "HMMs" / "ALL.hmm")
            candidates.append(Path(parent).parent / ANARCI_HMM_RELATIVE)
    except Exception:
        pass
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    raise ComplexesUnavailable(
        "no immunoglobulin HMM library found: install ANARCI (pip install "
        f"anarci) or set {IG_HMM_ENV} to a copy of its ALL.hmm, and install "
        "HMMER so that hmmscan is on PATH")


def scan_chains(sequences: Dict[str, str], library: Path, *,
                max_evalue: float = IG_MAX_EVALUE,
                min_bitscore: float = IG_MIN_BITSCORE,
                cpu: int = 2) -> Dict[str, IgChain]:
    """Scan chain sequences against the germline library.

    Returns the best-scoring germline per chain that clears both thresholds. A
    chain absent from the result is not an immunoglobulin, which is an answer
    and not a failure.
    """
    program = shutil.which("hmmscan")
    if program is None:
        raise ComplexesUnavailable(
            "hmmscan is not on PATH: install HMMER (apt-get install hmmer, or "
            "conda install -c bioconda hmmer)")
    scored = {name: seq for name, seq in sequences.items()
              if len(seq) >= MIN_CHAIN_LENGTH}
    if not scored:
        return {}
    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / "chains.fasta"
        table = Path(tmp) / "hits.tbl"
        fasta.write_text("".join(f">{name}\n{seq}\n"
                                 for name, seq in sorted(scored.items())))
        done = subprocess.run(
            [program, "--noali", "--cpu", str(cpu), "-E", str(max_evalue),
             "--tblout", str(table), str(library), str(fasta)],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if done.returncode != 0:
            raise ComplexesUnavailable(
                f"hmmscan failed: {done.stderr.strip()[:200]}")
        best: Dict[str, IgChain] = {}
        for line in table.read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            parts = _WHITESPACE.split(line.strip())
            if len(parts) < 6:
                continue
            germline, chain = parts[0], parts[2]
            try:
                bitscore = float(parts[5])
            except ValueError:
                continue
            if bitscore < min_bitscore or chain not in scored:
                continue
            if chain not in best or bitscore > best[chain].bitscore:
                best[chain] = IgChain(chain=chain, germline=germline,
                                      bitscore=bitscore,
                                      sequence=scored[chain])
    return best


def entity_sequences(cif_text: str) -> Dict[str, str]:
    """Per-chain sequence of the construct that was crystallised.

    The entity sequence rather than the modelled one, because the modelled
    sequence is what survived the disorder and so differs between copies of
    one chain. Keying an antibody on a sequence that changes with how well its
    termini resolved splits one antibody into several: two copies of the same
    nanobody in `7kn5` were counted twice until this replaced the modelled
    sequence, while two copies of another in the same entry collapsed. The
    entity is the same molecule in every copy by construction, and is the same
    across entries whenever the construct is.
    """
    import io

    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    try:
        auth = d["_atom_site.auth_asym_id"]
        entity = d["_atom_site.label_entity_id"]
    except KeyError:
        return {}
    of_chain: Dict[str, str] = {}
    for chain, eid in zip(auth, entity):
        of_chain.setdefault(chain, eid)
    ids = d.get("_entity_poly.entity_id")
    seqs = (d.get("_entity_poly.pdbx_seq_one_letter_code_can")
            or d.get("_entity_poly.pdbx_seq_one_letter_code"))
    if not ids or not seqs:
        return {}
    if isinstance(ids, str):
        ids, seqs = [ids], [seqs]
    table = {i: _WHITESPACE.sub("", str(s)).upper()
             for i, s in zip(ids, seqs)}
    return {chain: table[eid] for chain, eid in of_chain.items()
            if eid in table and table[eid] not in ("", "?", ".")}


def chain_sequences(cif_text: str) -> Tuple[Dict[str, str], Dict[str, object]]:
    """Per-chain one-letter sequence of modelled residues, and the chains.

    Used to decide which chains hold protein at all. What identifies an
    antibody is `entity_sequences`, for the reason given there.
    """
    import io
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser

        structure = MMCIFParser(QUIET=True).get_structure(
            "entry", io.StringIO(cif_text))
        model = next(iter(structure))
        sequences: Dict[str, str] = {}
        chains: Dict[str, object] = {}
        for chain in model:
            letters = [THREE_TO_ONE[r.get_resname()] for r in chain
                       if r.get_resname() in THREE_TO_ONE]
            if letters:
                sequences[chain.id] = "".join(letters)
                chains[chain.id] = chain
    return sequences, chains


def heavy_atoms(chain) -> List:
    """Heavy atoms of the standard residues of one chain.

    Hydrogens are excluded so that a neutron structure is not measured at a
    different distance from an X-ray one, and non-standard residues because
    glycans and ligands are not the protein.
    """
    return [a for r in chain if r.get_resname() in THREE_TO_ONE
            for a in r if a.element not in NON_HEAVY_ELEMENTS]


def _contact_count(atoms_a: Sequence, atoms_b: Sequence, cutoff: float) -> int:
    """How many atoms of ``b`` have a neighbour in ``a`` within ``cutoff``."""
    from Bio.PDB.NeighborSearch import NeighborSearch

    if not atoms_a or not atoms_b:
        return 0
    search = NeighborSearch(list(atoms_a))
    return sum(1 for atom in atoms_b
               if search.search(atom.coord, cutoff, level="A"))


def pair_chains(chains: Dict[str, object], found: Dict[str, IgChain], *,
                cutoff: float = CHAIN_LINK_CUTOFF) -> List[List[str]]:
    """Group immunoglobulin chains into antibodies, strongest contact first.

    A merge is refused when it would put two chains of the same locus in one
    antibody, which keeps the Fabs of a symmetric complex apart and leaves a
    nanobody standing on its own.
    """
    ids = sorted(found)
    parent = {c: c for c in ids}
    loci: Dict[str, Set[str]] = {c: {found[c].locus} for c in ids}

    def find(c: str) -> str:
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    atoms = {c: heavy_atoms(chains[c]) for c in ids}
    pairs: List[Tuple[int, str, str]] = []
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            if found[a].locus == found[b].locus:
                continue
            n = _contact_count(atoms[a], atoms[b], cutoff)
            if n:
                pairs.append((n, a, b))
    pairs.sort(key=lambda p: (-p[0], p[1], p[2]))
    for _, a, b in pairs:
        ra, rb = find(a), find(b)
        if ra == rb or loci[ra] & loci[rb]:
            continue
        parent[rb] = ra
        loci[ra] = loci[ra] | loci[rb]
    groups: Dict[str, List[str]] = {}
    for c in ids:
        groups.setdefault(find(c), []).append(c)
    return sorted((sorted(v) for v in groups.values()), key=lambda g: g[0])


def read_entry(pdb_id: str, uniprot: str, reference: str, *,
               cache_dir: Optional[Path] = None,
               cutoff: float = CONTACT_CUTOFF,
               library: Optional[Path] = None,
               hmm_cpu: int = 2,
               homology=None) -> EntryReport:
    """Read every antibody footprint in one entry, in reference numbering.

    With ``homology`` the entry belongs to a relative rather than the antigen,
    and the relative's SIFTS map is composed with the relative-to-reference
    alignment, so the footprint comes back in the antigen's own numbering.
    Nothing downstream needs to know where the coordinates came from, and
    every footprint records it anyway.
    """
    from Bio.PDB.NeighborSearch import NeighborSearch

    from . import structure as structure_mod

    cif = structure_mod.fetch_cif(pdb_id, cache_dir)
    mapping = structure_mod.residue_map(cif, uniprot, homology=homology)
    mapped_chains = sorted({chain for chain, _ in mapping})
    if not mapped_chains:
        return EntryReport(pdb_id=pdb_id,
                           skipped=f"SIFTS places no chain on {uniprot}")
    sequences, chains = chain_sequences(cif)
    antigen_ids = [c for c in mapped_chains if c in chains]
    if not antigen_ids:
        return EntryReport(pdb_id=pdb_id,
                           skipped="mapped chain carries no modelled residue")
    partners = [c for c in sorted(sequences) if c not in antigen_ids]
    if not partners:
        return EntryReport(pdb_id=pdb_id,
                           antigen_chains=tuple(antigen_ids),
                           skipped="no partner chain")
    entities = entity_sequences(cif)
    scanned = scan_chains({c: entities.get(c) or sequences[c]
                           for c in partners},
                          library if library is not None else hmm_library(),
                          cpu=hmm_cpu)
    found = {c: v for c, v in scanned.items() if v.locus in ANTIBODY_LOCI}
    receptor = tuple(c for c in partners
                     if c in scanned and c not in found)
    other = tuple(c for c in partners if c not in scanned)
    if not found:
        return EntryReport(pdb_id=pdb_id,
                           antigen_chains=tuple(antigen_ids),
                           other_partners=other,
                           receptor_partners=receptor,
                           skipped="no antibody chain")

    # A deposited asymmetric unit can hold several copies of one complex.
    # Two copies touch in the crystal without forming an interface, so a
    # contact is counted only where one declared assembly holds both chains.
    # The same rule is applied in ``benchset.read_entry``; the two readers
    # must not disagree about what an interface is.
    assemblies, expanded = structure_mod.assembly_chains(cif)
    members = [frozenset(s) for s in assemblies]

    def together(group) -> bool:
        if not members:
            return True
        want = frozenset(group)
        return any(want <= s for s in members)

    antigen_atoms: List = []
    for chain_id in antigen_ids:
        antigen_atoms.extend(heavy_atoms(chains[chain_id]))
    if not antigen_atoms:
        return EntryReport(pdb_id=pdb_id,
                           antigen_chains=tuple(antigen_ids),
                           other_partners=other,
                           receptor_partners=receptor,
                           skipped="antigen chain has no heavy atom")
    search = NeighborSearch(antigen_atoms)

    if members:
        groups: List[List[str]] = []
        seen: Set[Tuple[str, ...]] = set()
        for one in members:
            inside = {c: v for c, v in found.items() if c in one}
            if not inside:
                continue
            for group in pair_chains(chains, inside, cutoff=CHAIN_LINK_CUTOFF):
                key = tuple(group)
                if key not in seen:
                    seen.add(key)
                    groups.append(list(group))
    else:
        groups = [list(g) for g in
                  pair_chains(chains, found, cutoff=CHAIN_LINK_CUTOFF)]

    antibodies: List[Antibody] = []
    crossings: List[Tuple[str, Tuple[str, ...], int]] = []
    for group in groups:
        touched: Set[int] = set()
        refused: Dict[str, Set[int]] = {}
        for chain_id in group:
            for atom in heavy_atoms(chains[chain_id]):
                for near in search.search(atom.coord, cutoff, level="A"):
                    residue = near.get_parent()
                    on = residue.get_parent().id
                    ref = mapping.get((on, str(residue.id[1])))
                    if ref is None or not 1 <= ref <= len(reference):
                        continue
                    if not together([*group, on]):
                        refused.setdefault(on, set()).add(ref)
                        continue
                    touched.add(ref)
        for on, residues in sorted(refused.items()):
            crossings.append((on, tuple(group), len(residues)))
        if touched:
            antibodies.append(Antibody(
                pdb_id=pdb_id, chains=tuple(group),
                residues=tuple(sorted(touched)),
                germlines=tuple(found[c].germline for c in group),
                sequences=tuple(found[c].sequence for c in group),
                source="" if homology is None else homology.template))
    if not antibodies:
        return EntryReport(pdb_id=pdb_id,
                           antigen_chains=tuple(antigen_ids),
                           other_partners=other,
                           receptor_partners=receptor,
                           needs_symmetry=expanded,
                           crossings=tuple(crossings),
                           skipped="antibody touches no mapped residue")
    return EntryReport(pdb_id=pdb_id, antigen_chains=tuple(antigen_ids),
                       antibodies=tuple(antibodies), other_partners=other,
                       receptor_partners=receptor,
                       needs_symmetry=expanded,
                       crossings=tuple(crossings))


@dataclass
class Harvest:
    """Every footprint found for one antigen, and every entry that gave none."""

    uniprot: str
    reports: Tuple[EntryReport, ...] = ()

    @property
    def copies(self) -> List[Antibody]:
        """Every footprint as read: one per antibody per entry."""
        return [ab for r in self.reports for ab in r.antibodies]

    @property
    def entries_used(self) -> int:
        return sum(1 for r in self.reports if r.usable)

    @property
    def other_partners(self) -> int:
        return sum(len(r.other_partners) + len(r.receptor_partners)
                   for r in self.reports)

    @property
    def inconclusive(self) -> Tuple[str, ...]:
        """Entries that gave no footprint but cannot be read as negative.

        An entry whose assembly needs a symmetry operator holds only part of
        that assembly, and an entry where a contact was refused for crossing
        an assembly boundary had a touch that was not an interface. In neither
        case does the absence of a footprint say anything about the antigen,
        so a verdict of "no antibody complex for this antigen" must not be
        drawn from them. Reported, never silently folded into the negatives.
        """
        return tuple(r.pdb_id for r in self.reports
                     if not r.usable and r.inconclusive)

    @property
    def conclusive_negatives(self) -> Tuple[str, ...]:
        """Entries that gave no footprint and can be read as negative."""
        return tuple(r.pdb_id for r in self.reports
                     if not r.usable and not r.inconclusive)

    def distinct(self) -> List[Antibody]:
        """One footprint per antibody, over every entry it was seen in.

        Copies of one antibody -- the Fabs of a symmetric complex, or the same
        antibody re-solved -- share a sequence key and collapse to the union of
        the residues they touch. The union rather than the intersection,
        because a residue within 4.5 A in a well-ordered copy is in contact
        whether or not its neighbour was modelled in the others.
        """
        merged: Dict[Tuple[str, ...], Antibody] = {}
        for ab in self.copies:
            held = merged.get(ab.key)
            if held is None:
                merged[ab.key] = Antibody(
                    pdb_id=ab.pdb_id, chains=ab.chains, residues=ab.residues,
                    germlines=ab.germlines, sequences=ab.sequences,
                    source=ab.source, agreement=ab.agreement,
                    identical=ab.identical)
            else:
                held.residues = tuple(sorted(set(held.residues)
                                             | set(ab.residues)))
                held.identical = tuple(sorted(set(held.identical)
                                              | set(ab.identical)))
                # The weakest copy sets the record's agreement: a footprint
                # merged from the antigen itself and from a relative is only
                # as well placed as its worst-aligned part.
                if ab.agreement < held.agreement:
                    held.agreement = ab.agreement
                    held.source = ab.source
        return [merged[k] for k in sorted(merged)]

    def entries_of(self, antibody: Antibody) -> Tuple[str, ...]:
        """Every entry one antibody was seen in, in the order encountered."""
        found: List[str] = []
        for ab in self.copies:
            if ab.key == antibody.key and ab.pdb_id not in found:
                found.append(ab.pdb_id)
        return tuple(found)

    def summary(self) -> str:
        unique = self.distinct()
        reasons: Dict[str, int] = {}
        for report in self.reports:
            if not report.usable and report.skipped:
                reasons[report.skipped] = reasons.get(report.skipped, 0) + 1
        tail = "; ".join(f"{n} {why}" for why, n in sorted(reasons.items()))
        sizes = [len(ab.residues) for ab in unique]
        median = float(np.median(sizes)) if sizes else float("nan")
        moved = [ab for ab in unique if ab.source]
        note = ""
        if moved:
            note = (f", {len(moved)} transferred from "
                    f"{len({ab.source for ab in moved})} relative(s) at "
                    f"median agreement "
                    f"{np.median([ab.agreement for ab in moved]):.2f}")
        return (f"{self.uniprot}: {len(unique)} antibod(ies) from "
                f"{len(self.copies)} footprint cop(ies), median "
                f"{median:.0f} residues, {self.entries_used} of "
                f"{len(self.reports)} entr(ies) used, "
                f"{self.other_partners} non-antibody partner(s) skipped"
                + note + (f" ({tail})" if tail else ""))


# A relative's complex is only worth reading if its sequence is close enough
# that the footprint lands on the same surface. The floor is the one the
# exposure transfer tier already uses, and unlike exposure a footprint
# transfers residue by residue, so every footprint also carries the identity
# over its own positions rather than the whole-chain figure.
#
# 0.70 is not chosen here. It is the 70 % sequence identity at which the
# critical review of conformational B-cell epitope prediction methods
# (Cia, Pucci and Rooman, Briefings in Bioinformatics 24(1):bbac567, 2023,
# doi:10.1093/bib/bbac567, Methods 2.3) clusters its antigens with CD-hit,
# giving 268 antigen clusters. Whether it clustered antigen chains or whole
# complexes is not stated in the paper.
#
# The same number, used in a different place. There it removes redundancy and
# picks one representative structure per cluster, the representative being the
# one CD-hit designates; here it decides which relative's complexes may be
# read for an antigen's footprints. Both uses rest on the same premise, that
# two antigens 70 % identical are close enough that an epitope of one is an
# epitope of the other, so a label set built at this floor and a benchmark
# deduplicated at it agree about which antigens are the same antigen. Held
# fixed for that reason rather than tuned.
#
# Their per-residue rule is in `labels`: an epitope residue is mapped onto the
# representative only where the aligned residues are identical, and the paper
# imposes no further condition on the transfer.
MIN_RELATIVE_IDENTITY = 0.70

# A relative must also align over this much of the antigen. Identity in
# `episieve.transfer.align` is counted over aligned pairs, so a relative that
# matches one domain closely and nothing else scores highly on a tenth of the
# chain. Unaligned stretches contribute no labels and so do no direct harm,
# but a short alignment is as likely to be spurious as real, and a spurious
# one puts a footprint in the wrong place. The floor is the one the exposure
# tier already applies.
MIN_RELATIVE_ALIGNED = 0.50

# Walking a UniRef cluster costs one PDBe request per member, so the walk is
# bounded and opt-in.
RELATIVE_SEARCH_LIMIT = 40


def _identity_at(homology, template_sequence: str,
                 reference: str) -> Dict[int, bool]:
    """Per reference position, whether the relative carries the same residue."""
    same: Dict[int, bool] = {}
    for tpos, rpos in homology.offsets.items():
        if 1 <= tpos <= len(template_sequence) and 1 <= rpos <= len(reference):
            same[rpos] = template_sequence[tpos - 1] == reference[rpos - 1]
    return same


def relatives_with_complexes(accession: str, reference: str, *,
                             cache_dir: Optional[Path] = None,
                             min_identity: float = MIN_RELATIVE_IDENTITY,
                             min_aligned: float = MIN_RELATIVE_ALIGNED,
                             identity: float = 0.9,
                             fallback_identity: Optional[float] = 0.5,
                             limit: int = RELATIVE_SEARCH_LIMIT
                             ) -> List[Tuple[str, float, int]]:
    """Relatives of an antigen that have deposited entries of their own.

    The entry list a footprint harvest sees is the SIFTS mapping of one
    accession, and SIFTS assigns each entry to the accession of the isolate it
    was solved from. For a virus with many sequenced strains that splits the
    evidence: of the four entries SIFTS maps to the catalogued influenza B
    haemagglutinin, none is an antibody complex, while the complexes IEDB
    cites for the same protein are mapped to a different isolate's accession
    and so are invisible. This finds those accessions, and `harvest` reads
    their complexes into the antigen's own numbering.

    Returns ``(accession, identity, entries)`` sorted by identity, best first.
    Unlike `episieve.transfer.discover`, which picks the single best template
    for an exposure track, every relative above the floor is kept: footprints
    add up, and a second relative's complexes are more evidence rather than a
    competing answer.

    The UniRef90 cluster is searched first and UniRef50 only if it yields
    nothing, which is the same two-level search the exposure tier needed.
    Influenza A neuraminidase is the case that forces it: the catalogued
    accession has two deposited entries and neither is a complex, while IEDB
    cites eleven antibodies for the protein, and every one of the entries
    behind them belongs to a subtype whose accession falls outside UniRef90.
    """
    from . import transfer as transfer_mod
    from .structure import list_structures

    levels = [identity]
    if fallback_identity is not None and fallback_identity < identity:
        levels.append(fallback_identity)
    for level in levels:
        cluster = transfer_mod.uniref_cluster(accession, identity=level)
        if cluster is None:
            continue
        queue: List[str] = []
        seen = set()
        for source in (transfer_mod.members_with_pdb,
                       transfer_mod.cluster_members):
            try:
                for member in source(cluster):
                    if member not in seen:
                        queue.append(member)
                        seen.add(member)
            except Exception:
                continue
        found: List[Tuple[str, float, int]] = []
        for member in queue[:limit]:
            if member == accession:
                continue
            try:
                entries = list_structures(member)
            except Exception:
                continue
            if not entries:
                continue
            try:
                hom = transfer_mod.align(
                    reference,
                    transfer_mod.fetch_sequence(member, cache_dir), member)
            except Exception:
                continue
            if hom.identity < min_identity:
                continue
            if hom.aligned < min_aligned * len(reference):
                continue
            found.append((member, hom.identity, len(entries)))
        if found:
            return sorted(found, key=lambda r: -r[1])
    return []


#: How many candidate entries to examine for one protein before giving up on
#: finding an antibody-free reference. Measured, not chosen: over 50 randomly
#: drawn accessions, walking the candidates in coverage order and stopping at
#: the first usable one, the rank of that first reference had a median of 2 and
#: a maximum of 31, and 9 of the 35 references that exist, 25.7%, lay beyond
#: rank 5. Yield by cap, per antigen, was 52.0% at 5, 66.0% at 20 and 70.0% at
#: 50, for 2.7, 5.5 and 7.0 downloads per antigen; the antigen is the unit the
#: scores are averaged over, so the antigen curve is the one this follows, and
#: it is still rising at 50. Raising it further would not help: 13 of the 15
#: antigens that found nothing had every candidate they have examined, so no
#: unbound structure of those proteins is deposited at all, and only 2 reached
#: the ceiling with candidates left.
CANDIDATE_CEILING = 50


def unbound_candidates(accession: str, *,
                       exclude: Iterable[str] = (),
                       timeout: int = 90) -> List[Dict[str, object]]:
    """Entries for this accession that are not already known to hold antibody.

    Every structural quantity read from an antibody-antigen complex is a
    measurement of the bound state. Deleting the antibody chains does not undo
    that: the antigen's own side chains are already rearranged, so solvent
    accessibility, protrusion and half-sphere exposure all carry the same
    circularity as the B-factor does, differing only in degree. Carroll et al.
    (doi:10.3390/biom14080983) evaluated on 29 unbound antigen structures for
    this reason; how much each feature is inflated by the bound state has not
    been measured.

    ``exclude`` is the set of entries already known to hold an antibody, which
    is cheap to supply from a curated list and avoids fetching coordinates
    merely to rule an entry out. It is a filter, not a verdict: an entry that
    survives it has still only been shown to be absent from that list, so
    :func:`partner_state` is what decides.

    Entries are returned in :func:`structure.list_structures` order, which puts
    the widest coverage of the accession first.
    """
    from . import structure as structure_mod

    skip = {str(e).lower() for e in exclude}
    return [e for e in structure_mod.list_structures(accession,
                                                     timeout=timeout)
            if str(e["pdb_id"]).lower() not in skip]


#: States of one chain, from most usable as a free-antigen reference to least.
#: Order matters: an entry is judged by its most usable chain, because a
#: deposited file can hold a bound copy and a free copy in separate assemblies
#: and the free one is still a sound reference.
STATE_ORDER = ("apo", "homo_oligomer", "hetero", "antibody")

#: The states of :func:`partner_state` that can stand in for the free antigen.
#: Reported separately, never summed into one number.
ANTIBODY_FREE_STATES = ("apo", "homo_oligomer")


@dataclass(frozen=True)
class PartnerState:
    """What one entry offers as a reference for one protein.

    ``chain`` is the chain the verdict belongs to and ``partners`` are the
    chains in contact with it. A per-entry verdict alone would not say which
    chain to measure, and measuring the wrong copy is how a bound surface gets
    reported as a free one.
    """

    state: str
    chain: str = ""
    partners: Tuple[str, ...] = ()
    #: Which cross-reference placed the accession on the chain: ``depositor``
    #: for the entry's own ``_struct_ref_seq``, ``sifts`` for PDBe's mapping
    #: where the entry carries no usable record of its own, ``""`` when
    #: nothing placed it. Recorded because the two can disagree, and a
    #: reference admitted on the strength of the secondary mapping should be
    #: identifiable afterwards rather than indistinguishable.
    source: str = ""

    @property
    def usable(self) -> bool:
        return self.state in ANTIBODY_FREE_STATES


def partner_state(pdb_id: str, accession: str = "", *,
                  subject: Optional[Iterable[str]] = None,
                  cache_dir: Optional[Path] = None,
                  cutoff: float = CONTACT_CUTOFF,
                  library: Optional[Path] = None,
                  hmm_cpu: int = 2) -> PartnerState:
    """What, if anything, this entry has bound to the subject's chains.

    The subject is named either by ``accession``, which selects every chain
    the entry places that UniProt entry on, or by ``subject``, a list of
    author chain identifiers. With ``accession`` each chain is classified on
    its own, because the unit that gets measured is one chain, and the entry
    is reported by its most usable chain. With ``subject`` the named chains
    are one object and only chains outside the list can be partners, which is
    what a component of more than one chain requires: an antibody Fab or a
    hetero-dimeric receptor classified chain by chain would report its own
    second chain as a bound partner, the opposite of the truth. One of four
    states:

    ``antibody``       an immunoglobulin chain is in contact, so this chain is
                       part of another antibody complex and no reference at all.
    ``hetero``         a protein partner of a different sequence is in
                       contact. A receptor or a heterologous subunit restrains
                       the surface much as an antibody does, so this is a
                       confound to be declared, not a free state.
    ``homo_oligomer``  the only partners in contact are chains of the same
                       sequence, within one declared assembly. This is the
                       native state, not a confound: a respiratory
                       glycoprotein such as RSV F, influenza haemagglutinin or
                       neuraminidase, or the SARS-CoV-2 spike, has no monomeric
                       form, and measuring its surface on an isolated chain
                       would expose the subunit interface as though it faced
                       solvent.
    ``apo``            no protein chain is in contact.
    ``unmapped``       the entry does not place this accession on a modelled
                       chain, so it says nothing either way.

    ``homo_oligomer`` and ``apo`` are both usable as antibody-free references
    and are reported separately, because which was used is part of the method
    and not an implementation detail.

    A contact that no declared assembly holds together is a contact between
    crystallographic copies, and it classifies nothing: counting it would
    disqualify a sound reference for a packing artefact. The same assembly
    records are read here as in :func:`read_entry`.

    Sequence identity is judged on the entity sequence rather than the entity
    identifier, so two entities deposited with the same sequence are treated
    as the same protein, which is what an oligomer of identical subunits is.

    A chain named in ``subject`` that the entry does not model, or models
    without heavy atoms, makes the verdict ``unmapped``: a component read from
    part of itself would be classified on a surface that is not the one the
    caller asked about.
    """
    from . import structure as structure_mod

    cif = structure_mod.fetch_cif(pdb_id, cache_dir, require_sifts=False)
    sequences, chains = chain_sequences(cif)

    # The depositor's own record is read first because it costs no join to the
    # coordinates. It is not always there: entries deposited before
    # _struct_ref_seq was required carry none at all, and a few name a
    # different UniProt entry for the same protein than PDBe's mapping does.
    # Falling back to SIFTS only when the first reading places the accession
    # nowhere keeps the fast path fast and stops an entry being discarded for
    # the age of its metadata rather than for its contents.
    def placed(table: Dict[str, Tuple[str, ...]]) -> List[str]:
        return [c for c in sorted(chains)
                if accession in (table.get(c) or ())
                and heavy_atoms(chains[c])]

    if subject is not None:
        named = tuple(dict.fromkeys(subject))
        present = tuple(c for c in named
                        if c in chains and heavy_atoms(chains[c]))
        if not named or len(present) != len(named):
            return PartnerState("unmapped", "".join(named), source="declared")
        groups = [tuple(sorted(present))]
        source = "declared"
    else:
        source = "depositor"
        mine = placed(structure_mod.uniprot_only(
            structure_mod.declared_accessions(cif)))
        if not mine:
            source = "sifts"
            mine = placed(structure_mod.uniprot_only(
                structure_mod.sifts_accessions(cif)))
        if not mine:
            return PartnerState("unmapped")
        groups = [(c,) for c in mine]

    entities = entity_sequences(cif)

    def sequence_of(chain: str) -> str:
        return entities.get(chain) or sequences.get(chain) or ""

    assemblies, _ = structure_mod.assembly_chains(cif)
    members = [frozenset(s) for s in assemblies]

    def together(a: str, b: str) -> bool:
        if not members:
            return True
        return any({a, b} <= s for s in members)

    verdicts: List[PartnerState] = []
    for group in groups:
        name = "".join(group)
        own_atoms = [a for c in group for a in heavy_atoms(chains[c])]
        own_sequences = {sequence_of(c) for c in group} - {""}
        # Every chain outside the subject is a partner, including another copy
        # of the same protein: a sibling subunit of a trimer is exactly what
        # has to be recognised, and treating it as part of the subject would
        # report a trimer as a free monomer.
        touching = tuple(
            other for other in sorted(chains)
            if other not in group
            and any(together(c, other) for c in group)
            and _contact_count(own_atoms, heavy_atoms(chains[other]), cutoff))
        if not touching:
            verdicts.append(PartnerState("apo", name, source=source))
            continue

        same = tuple(c for c in touching if sequence_of(c) in own_sequences)
        different = tuple(c for c in touching if c not in same)
        if not different:
            verdicts.append(PartnerState("homo_oligomer", name, same,
                                     source=source))
            continue

        scanned = scan_chains({c: sequence_of(c) or sequences.get(c, "")
                               for c in different},
                              library if library is not None
                              else hmm_library(), cpu=hmm_cpu)
        ig = tuple(c for c in different
                   if c in scanned and scanned[c].locus in ANTIBODY_LOCI)
        verdicts.append(PartnerState("antibody", name, ig, source)
                        if ig else
                        PartnerState("hetero", name, different, source))

    return min(verdicts, key=lambda v: STATE_ORDER.index(v.state))


def harvest(uniprot: str, reference: str, *,
            cache_dir: Optional[Path] = None,
            cutoff: float = CONTACT_CUTOFF,
            limit: Optional[int] = None,
            library: Optional[Path] = None,
            pdb_ids: Optional[Iterable[str]] = None,
            hmm_cpu: int = 2,
            relatives: Optional[Sequence[str]] = None,
            min_identity: float = MIN_RELATIVE_IDENTITY,
            on_entry=None) -> Harvest:
    """Read antibody footprints from the deposited entries of one antigen.

    The entry list is the one the structural tier already selects from, so an
    antigen with coordinates has candidate complexes without a second source
    being consulted. An entry that cannot be read is recorded with its reason
    rather than aborting the antigen, because a label set that stops at the
    first unreadable entry is a label set nobody can reproduce.

    ``relatives`` names accessions of close relatives whose complexes should
    be read too, each through its own alignment onto the reference, which is
    how an antigen whose own accession has no complex can still contribute
    footprints. `relatives_with_complexes` finds them.
    """
    from . import structure as structure_mod
    from . import transfer as transfer_mod

    resolved = library if library is not None else hmm_library()
    reports: List[EntryReport] = []

    def read_all(accession, entries, homology, same):
        for pdb_id in entries:
            try:
                report = read_entry(pdb_id, accession, reference,
                                    cache_dir=cache_dir, cutoff=cutoff,
                                    library=resolved, hmm_cpu=hmm_cpu,
                                    homology=homology)
            except ComplexesUnavailable:
                raise
            except Exception as exc:
                report = EntryReport(
                    pdb_id=pdb_id,
                    skipped=f"{type(exc).__name__}: {str(exc)[:60]}")
            for ab in report.antibodies:
                if same is None:
                    ab.identical = ab.residues
                    continue
                ab.identical = tuple(r for r in ab.residues
                                     if same.get(r, False))
                ab.agreement = (len(ab.identical) / len(ab.residues)
                                if ab.residues else 0.0)
            reports.append(report)
            if on_entry is not None:
                on_entry(report)

    if pdb_ids is None:
        own = [str(e["pdb_id"]).lower()
               for e in structure_mod.list_structures(uniprot)]
    else:
        own = [str(p).lower() for p in pdb_ids]
    read_all(uniprot, own if limit is None else own[:limit], None, None)

    for accession in relatives or ():
        try:
            sequence = transfer_mod.fetch_sequence(accession, cache_dir)
            hom = transfer_mod.align(reference, sequence, accession)
            if hom.identity < min_identity:
                continue
            entries = [str(e["pdb_id"]).lower()
                       for e in structure_mod.list_structures(accession)]
        except ComplexesUnavailable:
            raise
        except Exception as exc:
            reports.append(EntryReport(
                pdb_id=f"({accession})",
                skipped=f"{type(exc).__name__}: {str(exc)[:60]}"))
            continue
        entries = [p for p in entries if p not in set(own)]
        read_all(accession, entries if limit is None else entries[:limit],
                 hom, _identity_at(hom, sequence, reference))

    return Harvest(uniprot=uniprot, reports=tuple(reports))


def labels(found: Harvest, reference: str, *,
           min_agreement: float = 0.0,
           identical_only: bool = False) -> ContactLabels:
    """Turn footprints into the label set the contact benchmark consumes.

    Every record carries offset 0: a contact read from coordinates mapped
    through SIFTS needed no shift to be placed, which is the second thing this
    route buys over the curated one, where a record is kept only if some shift
    makes 80 % of its residues agree.

    Agreement is 1 for a footprint read from the antigen's own entry. For one
    transferred from a relative it is the fraction of that footprint's own
    residues the relative shares with the reference, which is a sharper figure
    than the whole-chain identity: a conserved epitope transfers at 1.0 from a
    90 %-identical relative, and a variable loop does not.

    ``identical_only`` selects between the two label sets this module defines.

    With it, a transferred footprint contributes only the positions where the
    relative carries the same residue as the antigen, and a footprint left
    with none is dropped. This is the primary set, and the rule is the one
    Cia, Pucci and Rooman apply in Methods 2.3 of doi:10.1093/bib/bbac567:
    the epitope residues of every antigen in a cluster are mapped onto the
    cluster's representative structure by sequence alignment, and mapped only
    where the aligned residues are identical. They impose no further condition
    on the transfer, and neither does this.

    The rule is per residue rather than per footprint, which is the difference
    that matters: a footprint half of whose positions are conserved
    contributes that half instead of being kept or discarded whole, so no
    threshold on a footprint average has to be chosen. Positions read from the
    antigen's own entries are unaffected, every one of them being identical to
    itself.

    Without it every residue of every footprint is kept, which is the
    sensitivity set. Keeping them is defensible on its own terms: the
    alignment places a transferred footprint on the right positions whatever
    the side chains there have done, so a residue that differs is still a true
    statement about where an antibody bound, and it is the right label for a
    benchmark of exposure or protrusion. It is the wrong label for a question
    about escape, where whether that residue changed is the whole point. Two
    sets measured side by side say how much of any conclusion rests on the
    choice.

    ``min_agreement`` drops whole footprints whose transferred fraction falls
    below a floor. It is left at zero for both sets, the per-residue rule
    doing the same work without a number that would have to be justified.
    """
    n = len(reference)
    count = np.zeros(n, dtype=int)
    touched = np.zeros(n, dtype=bool)
    kept: List[ContactEpitope] = []
    dropped = 0
    for ab in found.distinct():
        if ab.agreement < min_agreement:
            dropped += 1
            continue
        residues = ab.identical if identical_only else ab.residues
        if not residues:
            dropped += 1
            continue
        kept.append(ContactEpitope(
            residues=residues, positive=True, antibody=ab.label,
            pdb_ids=found.entries_of(ab), offset=0,
            agreement=ab.agreement))
        idx = np.array(residues, dtype=int) - 1
        touched[idx] = True
        count[idx] += 1
    if not kept:
        raise BenchmarkUnavailable(
            f"no antibody complex of {found.uniprot} could be read")
    return ContactLabels(
        uniprot=found.uniprot, length=n, contact_count=count,
        positive=count > 0, negative=~touched,
        n_epitopes=len(kept), n_shifted=0, n_discarded=dropped,
        n_without_structure=0, n_antibodies=len(kept),
        n_structures=found.entries_used,
        median_footprint=float(np.median([len(e.residues) for e in kept])),
        epitopes=tuple(kept),
    )
