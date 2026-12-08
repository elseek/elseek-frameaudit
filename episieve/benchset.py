# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Rebuild a published benchmark set from coordinates rather than curation.

The set described in doi:10.1093/bib/bbac567 Methods 2.3 carries no data
availability statement, so it is reconstructed from its specification: the
complete antibody-antigen complexes, four experimental filters, a 70% identity
clustering of the antigens, and an epitope defined by the accessibility a
residue loses when the antibody binds.

What this module does not do is take anybody else's antibody-antigen pairing.
The database that supplies the entry list and its experimental metadata also
publishes a curated pairing, and that pairing is read here only so that ours
can be measured against it. The reason is the criticism in
doi:10.1093/database/bay040, which reports that curated resources mark
antibodies as complexed with an antigen when they are not; a reconstruction
that accepts such a pairing inherits the error it is trying to avoid. The
pairing used is the one this package already makes from coordinates: a
germline V-domain HMM scan to say which chains are immunoglobulin, and a
heavy-atom distance to say what touches what.

Two epitope definitions are computed for every antigen chain, because they are
not the same thing and the difference is worth measuring. The published one is
a loss of relative solvent accessibility on binding; this package's own is a
heavy-atom distance. Both are returned, in the same numbering, so that one can
be subtracted from the other.

Positions are indices into the entity sequence of the chain, one-based, taken
from the ``label_seq_id`` of the coordinates. That is the sequence which gets
clustered and aligned, so a label expressed in it needs no further mapping.
"""
from __future__ import annotations

import io
import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from .complexes import (CHAIN_LINK_CUTOFF, CONTACT_CUTOFF, THREE_TO_ONE,
                        IgChain, _contact_count, entity_sequences,
                        heavy_atoms, hmm_library, pair_chains, scan_chains)
from .structure import MAX_ASA

#: Source of every threshold in this module.
PUBLISHED = "10.1093/bib/bbac567"

#: Entries worse than this resolution, in angstroms, are excluded.
MAX_RESOLUTION = 3.0
#: Entries whose crystallographic R-factor exceeds this are excluded.
MAX_R_FACTOR = 0.30
#: Chains with a smaller fraction of their construct modelled are excluded.
MIN_MODELLED = 0.80
#: Antigen chains shorter than this many residues are excluded.
MIN_ANTIGEN_LENGTH = 50
#: A residue is on the surface when this much of it is accessible unbound.
SURFACE_RSA = 0.10
#: A surface residue is an epitope residue when binding costs it this much.
MIN_BURIAL = 0.05
#: Sequence identity at which the antigens are clustered.
CLUSTER_IDENTITY = 0.70

#: Kept equal to the values this package already uses elsewhere, so that a
#: number measured here is comparable with one measured by `structure`.
PROBE_RADIUS = 1.40
SASA_POINTS = 100

_EXTENDED = re.compile(r"^pdb_0000([0-9][a-z0-9]{3})$", re.I)


class BenchsetError(RuntimeError):
    """Raised when an entry cannot be read at all."""


def pdb_code(identifier: str) -> str:
    """The four-character code of an entry, from either identifier form.

    The database issues the extended identifier ``pdb_00001a2y``; the file
    service wants ``1a2y``. An entry minted after the four-character space ran
    out has no short form, and asking for one is an error rather than a guess.
    """
    identifier = identifier.strip().lower()
    if len(identifier) == 4:
        return identifier
    m = _EXTENDED.match(identifier)
    if not m:
        raise BenchsetError(f"{identifier}: not a four-character PDB entry")
    return m.group(1)


@dataclass(frozen=True)
class Experimental:
    """The metadata the four published filters are applied to."""

    pdb: str
    released: str
    resolution: Optional[float]
    r_factor: Optional[float]
    method: str

    def passes(self, *, require_r_factor: bool = False) -> bool:
        """Whether the entry survives the two entry-level filters.

        ``require_r_factor`` is the difference between reading the published
        filter literally, which only excludes an entry whose R-factor exceeds
        the limit, and reading it as a demand that the entry have one at all.
        The two readings part company over cryo-EM, which reports no R-factor,
        and the gap is large enough to report rather than to settle silently.
        """
        if self.resolution is None or self.resolution > MAX_RESOLUTION:
            return False
        if self.r_factor is None:
            return not require_r_factor
        return self.r_factor <= MAX_R_FACTOR


@dataclass
class AntigenChain:
    """One antigen chain of one entry, with both epitope definitions on it."""

    pdb_id: str
    chain: str
    sequence: str
    #: Entity-sequence positions, one-based, that have coordinates.
    modelled: Tuple[int, ...] = ()
    #: The immunoglobulin chains of the antibody this chain was paired with.
    antibody: Tuple[str, ...] = ()
    germlines: Tuple[str, ...] = ()
    #: Positions within the published definition: a surface residue that loses
    #: at least MIN_BURIAL of its relative accessibility when the antibody
    #: binds.
    buried: Tuple[int, ...] = ()
    #: Positions within this package's definition: a heavy atom within
    #: CONTACT_CUTOFF of a heavy atom of the antibody.
    contact: Tuple[int, ...] = ()
    #: Positions accessible enough to be called surface at all, unbound.
    surface: Tuple[int, ...] = ()

    @property
    def entity_length(self) -> int:
        return len(self.sequence)

    @property
    def modelled_fraction(self) -> float:
        if not self.sequence:
            return 0.0
        return len(self.modelled) / len(self.sequence)

    @property
    def label(self) -> str:
        return f"{self.pdb_id}_{self.chain}"

    def passes(self) -> bool:
        """Whether the chain survives the two chain-level published filters."""
        return (self.entity_length >= MIN_ANTIGEN_LENGTH
                and self.modelled_fraction >= MIN_MODELLED)


@dataclass
class BenchEntry:
    """What one entry gave: our pairing, and the curated one beside it."""

    pdb_id: str
    antigens: Tuple[AntigenChain, ...] = ()
    #: Immunoglobulin chains, grouped into antibodies by contact.
    antibodies: Tuple[Tuple[str, ...], ...] = ()
    #: Chains the scan called immunoglobulin, with the germline that hit.
    ig_chains: Dict[str, str] = field(default_factory=dict)
    #: Protein chains that are neither immunoglobulin nor touched by one.
    bystanders: Tuple[str, ...] = ()
    #: The author chains of each assembly the entry declares.
    assemblies: Tuple[Tuple[str, ...], ...] = ()
    #: True when an assembly needs a symmetry operator, so the coordinates
    #: hold only part of it and a contact inside it may be absent here.
    needs_symmetry: bool = False
    #: Contacts refused because the two chains belong to different copies.
    crossings: Tuple[Tuple[str, Tuple[str, ...]], ...] = ()
    skipped: str = ""

    @property
    def usable(self) -> bool:
        return bool(self.antigens)

    @property
    def our_antigen_chains(self) -> Set[str]:
        return {a.chain for a in self.antigens}


def entity_positions(cif_text: str) -> Dict[str, Dict[Tuple[int, str], int]]:
    """Map each chain\'s coordinate residues onto its entity sequence.

    ``label_seq_id`` is the residue\'s own index in the entity polymer, so it
    is the one numbering that survives disorder without an alignment: a gap in
    the model leaves a gap in the indices rather than shifting everything after
    it. The key is the author numbering, because that is what the coordinate
    parser hands back.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    try:
        auth_chain = d["_atom_site.auth_asym_id"]
        auth_seq = d["_atom_site.auth_seq_id"]
        label_seq = d["_atom_site.label_seq_id"]
    except KeyError as exc:
        raise BenchsetError(f"coordinates without {exc}") from exc
    ins = d.get("_atom_site.pdbx_PDB_ins_code") or ["?"] * len(auth_chain)
    out: Dict[str, Dict[Tuple[int, str], int]] = {}
    for chain, seq, lab, code in zip(auth_chain, auth_seq, label_seq, ins):
        if lab in (".", "?", ""):
            continue
        try:
            key = (int(seq), " " if code in (".", "?", "") else code)
        except ValueError:
            continue
        out.setdefault(chain, {})[key] = int(lab)
    return out


def assembly_chains(cif_text: str) -> Tuple[Tuple[Tuple[str, ...], ...], bool]:
    """The author chains of each assembly the entry declares, and a warning.

    A deposited asymmetric unit is not a biological object. It can hold several
    copies of one complex, and a contact between two of those copies is a
    crystal contact rather than an interface. The entry says which chains
    belong together: ``_pdbx_struct_assembly_gen`` lists them, by label
    identifier, which is translated here to the author identifier the
    coordinate parser uses.

    The boolean is true when some assembly is generated by an operator other
    than the identity, which means the asymmetric unit holds only part of it
    and contacts inside that assembly may be missing from this file.

    Reading the assemblies out of the file the entry already supplies is
    preferred to downloading an assembly file: the file holds every copy, and
    an assembly download would return one of them and discard the rest.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    auth = d.get("_atom_site.auth_asym_id")
    label = d.get("_atom_site.label_asym_id")
    if not auth or not label:
        return (), False
    to_auth: Dict[str, str] = {}
    for a, l in zip(auth, label):
        to_auth.setdefault(l, a)

    ids = d.get("_pdbx_struct_assembly_gen.assembly_id")
    lists = d.get("_pdbx_struct_assembly_gen.asym_id_list")
    opers = d.get("_pdbx_struct_assembly_gen.oper_expression")
    if ids is None or lists is None:
        return (), False
    if isinstance(ids, str):
        ids, lists = [ids], [lists]
        opers = [opers] if opers is not None else ["1"]
    # One assembly may be declared over several rows, each applying its own
    # operator to its own chains, so the assembly's membership is the union of
    # its rows rather than one row on its own.
    grouped: Dict[str, Set[str]] = {}
    for key, entry in zip(ids, lists):
        grouped.setdefault(str(key), set()).update(
            to_auth[x.strip()] for x in str(entry).split(",")
            if x.strip() in to_auth)
    sets = [tuple(sorted(v)) for _, v in sorted(grouped.items()) if v]
    expanded = any(str(o).strip() not in ("1", "?", ".", "")
                   for o in (opers or []))
    return tuple(sets), expanded


def _residue_sasa(chains: Sequence, *, probe_radius: float = PROBE_RADIUS,
                  n_points: int = SASA_POINTS) -> Dict[Tuple[str, Tuple], float]:
    """Per-residue accessible area of a set of chains considered together.

    The chains are copied into a model of their own, so the area returned is
    the one they would have in isolation from the rest of the entry. Only the
    standard residues are kept: a glycan or a buffer molecule left in would
    make the free and the bound calculation differ by whatever happened to be
    modelled near the interface rather than by the antibody.
    """
    from Bio.PDB.Model import Model
    from Bio.PDB.SASA import ShrakeRupley

    model = Model(0)
    for chain in chains:
        copy = chain.copy()
        for res in [r for r in copy if r.get_resname() not in THREE_TO_ONE]:
            copy.detach_child(res.id)
        for res in copy:
            for atom in [a for a in res if a.element in ("H", "D")]:
                res.detach_child(atom.id)
        model.add(copy)
    ShrakeRupley(probe_radius=probe_radius, n_points=n_points).compute(
        model, level="R")
    return {(chain.id, res.id): float(res.sasa)
            for chain in model for res in chain}


def read_entry(pdb_id: str, cif_text: str, *,
               library: Optional[Path] = None,
               cutoff: float = CONTACT_CUTOFF,
               link_cutoff: float = CHAIN_LINK_CUTOFF,
               hmm_cpu: int = 2) -> BenchEntry:
    """Read one entry into antibodies and the antigen chains they touch."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser

        structure = MMCIFParser(QUIET=True).get_structure(
            pdb_id, io.StringIO(cif_text))
        model = next(iter(structure))
        chains = {c.id: c for c in model}

    modelled: Dict[str, str] = {}
    for cid, chain in chains.items():
        letters = [THREE_TO_ONE[r.get_resname()] for r in chain
                   if r.get_resname() in THREE_TO_ONE]
        if letters:
            modelled[cid] = "".join(letters)
    if not modelled:
        return BenchEntry(pdb_id=pdb_id, skipped="no protein chain")

    entities = entity_sequences(cif_text)
    positions = entity_positions(cif_text)
    found = scan_chains(modelled, hmm_library(library), cpu=hmm_cpu)
    if not found:
        return BenchEntry(pdb_id=pdb_id, skipped="no immunoglobulin chain")

    sets, expanded = assembly_chains(cif_text)
    members = [frozenset(s) for s in sets]

    def together(group: Iterable[str]) -> bool:
        """True when one declared assembly holds all of these chains."""
        if not members:
            return True
        want = frozenset(group)
        return any(want <= s for s in members)

    # An antibody is paired within one assembly at a time. Two immunoglobulin
    # chains that belong to different copies of the same complex sit close to
    # each other in the crystal without being one molecule, and joining them
    # would invent a Fab that the entry does not contain.
    if members:
        groups: List[List[str]] = []
        seen: Set[Tuple[str, ...]] = set()
        for s in members:
            inside = {c: found[c] for c in found if c in s}
            if not inside:
                continue
            for group in pair_chains({c: chains[c] for c in inside}, inside,
                                     cutoff=link_cutoff):
                key = tuple(group)
                if key not in seen:
                    seen.add(key)
                    groups.append(list(group))
    else:
        groups = [list(g) for g in pair_chains(
            {c: chains[c] for c in found}, found, cutoff=link_cutoff)]

    atoms = {cid: heavy_atoms(chains[cid]) for cid in modelled}

    antigens: List[AntigenChain] = []
    touched: Set[str] = set()
    crossings: List[Tuple[str, Tuple[str, ...]]] = []
    # The unbound accessibility of an antigen chain does not depend on which
    # antibody is being measured against it, so it is computed once even when
    # several antibodies in one entry touch the same chain.
    free_cache: Dict[str, Dict[Tuple[str, Tuple], float]] = {}
    for group in groups:
        ig_atoms = [a for cid in group for a in atoms[cid]]
        for cid in modelled:
            if cid in found:
                continue
            if not _contact_count(atoms[cid], ig_atoms, cutoff):
                continue
            if not together([*group, cid]):
                # The two are in contact, but no assembly holds both, so this
                # is a contact between copies rather than an interface.
                crossings.append((cid, tuple(group)))
                continue
            touched.add(cid)
            antigens.append(_describe(
                pdb_id, chains, atoms, entities, positions, modelled,
                antigen=cid, antibody=tuple(group),
                germlines=tuple(found[c].germline for c in group),
                cutoff=cutoff, free_cache=free_cache))

    return BenchEntry(
        pdb_id=pdb_id,
        antigens=tuple(antigens),
        antibodies=tuple(tuple(g) for g in groups),
        ig_chains={c: found[c].germline for c in sorted(found)},
        bystanders=tuple(sorted(c for c in modelled
                                if c not in found and c not in touched)),
        assemblies=tuple(sets),
        needs_symmetry=expanded,
        crossings=tuple(crossings),
    )


def _describe(pdb_id: str, chains, atoms, entities, positions, modelled, *,
              antigen: str, antibody: Tuple[str, ...],
              germlines: Tuple[str, ...], cutoff: float,
              free_cache: Optional[Dict[str, Dict[Tuple[str, Tuple], float]]] = None,
              ) -> AntigenChain:
    """Measure one antigen chain against one antibody, both definitions."""
    sequence = entities.get(antigen) or modelled[antigen]
    index = positions.get(antigen, {})
    chain = chains[antigen]

    if free_cache is None:
        free_cache = {}
    if antigen not in free_cache:
        free_cache[antigen] = _residue_sasa([chain])
    free = free_cache[antigen]
    bound = _residue_sasa([chain] + [chains[c] for c in antibody])

    surface: List[int] = []
    buried: List[int] = []
    present: List[int] = []
    for res in chain:
        one = THREE_TO_ONE.get(res.get_resname())
        if one is None:
            continue
        pos = index.get((res.id[1], res.id[2]))
        if pos is None or not 1 <= pos <= len(sequence):
            continue
        present.append(pos)
        a_free = free.get((antigen, res.id))
        a_bound = bound.get((antigen, res.id))
        if a_free is None or a_bound is None:
            continue
        rsa_free = a_free / MAX_ASA[one]
        if rsa_free < SURFACE_RSA:
            continue
        surface.append(pos)
        if rsa_free - a_bound / MAX_ASA[one] >= MIN_BURIAL:
            buried.append(pos)

    # One search tree over the antibody, queried once per antigen atom. Built
    # per residue instead, as the first draft did, it dominated the run: the
    # tree is over the antibody and does not change as the antigen is walked.
    from Bio.PDB.NeighborSearch import NeighborSearch

    ig_atoms = [a for c in antibody for a in atoms[c]]
    contact: List[int] = []
    if ig_atoms:
        search = NeighborSearch(list(ig_atoms))
        for res in chain:
            if res.get_resname() not in THREE_TO_ONE:
                continue
            pos = index.get((res.id[1], res.id[2]))
            if pos is None or not 1 <= pos <= len(sequence):
                continue
            for atom in res:
                if atom.element in ("H", "D"):
                    continue
                if search.search(atom.coord, cutoff, level="A"):
                    contact.append(pos)
                    break

    return AntigenChain(
        pdb_id=pdb_id, chain=antigen, sequence=sequence,
        modelled=tuple(sorted(set(present))),
        antibody=antibody, germlines=germlines,
        buried=tuple(sorted(set(buried))),
        contact=tuple(sorted(set(contact))),
        surface=tuple(sorted(set(surface))),
    )
