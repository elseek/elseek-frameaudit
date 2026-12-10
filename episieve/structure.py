# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Experimentally measured surface exposure from deposited structures.

Sequence propensity scales were benchmarked by Blythe & Flower (2005) and found
to perform close to random for B-cell epitope prediction. Where a structure of
the antigen exists, exposure can be measured instead of inferred, which is what
this module does:

* UniProt accessions are mapped to PDB entries through SIFTS (PDBe).
* A representative entry is selected on target-chain count, coverage,
  resolution and, for class I fusion glycoproteins, conformational state.
* Solvent-accessible surface area is computed with the Shrake-Rupley algorithm
  over the retained assembly and divided by the residue-type maximum of Tien
  et al. (2013) to give relative solvent accessibility (RSA).
* Protrusion is computed as the CX index of Pintar et al. (2002).

Two details decide whether the numbers mean anything.

Residue numbering. A single offset between PDB and UniProt numbering is not
safe: engineered constructs, deletions and insertions break it. PDBe's
``_updated.cif`` files carry a residue-level SIFTS cross-reference
(``_pdbx_sifts_xref_db``) giving the UniProt number of every modelled residue,
and that mapping is used here.

Conformational state. For RSV F, hMPV F, parainfluenza F and coronavirus S the
prefusion and postfusion conformations present different surfaces. Measured on
prefusion RSV F (8DG9) antigenic site 0 reaches RSA 0.45 against a structural
mean of 0.21, while on postfusion F (3RRT) residues 196-212 of that site fall
to 0.14 and the fusion peptide rises from 0.18 to 0.42. Selecting the wrong
state therefore inverts the answer. State is read from the curated PDBe entry
title and publication title rather than guessed from geometry, because
geometric measures of elongation do not separate the two states cleanly once
the number of chains in the asymmetric unit varies.

References
----------
Blythe, M.J. & Flower, D.R. (2005) Benchmarking B cell epitope prediction:
    underperformance of existing methods. Protein Sci. 14, 246-248.
Shrake, A. & Rupley, J.A. (1973) Environment and exposure to solvent of protein
    atoms. Lysozyme and insulin. J. Mol. Biol. 79, 351-371.
Tien, M.Z., Meyer, A.G., Sydykova, D.K., Spielman, S.J. & Wilke, C.O. (2013)
    Maximum allowed solvent accessibilities of residues in proteins. PLoS ONE
    8, e80635.
Pintar, A., Carugo, O. & Pongor, S. (2002) CX, an algorithm that identifies
    protruding atoms in proteins. Bioinformatics 18, 980-984.
Velankar, S. et al. (2013) SIFTS: Structure Integration with Function,
    Taxonomy and Sequences resource. Nucleic Acids Res. 41, D483-D489.
McLellan, J.S. et al. (2013) Structure of RSV fusion glycoprotein trimer bound
    to a prefusion-specific neutralizing antibody. Science 340, 1113-1117.
"""

from __future__ import annotations

import io
import math
import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

from . import http

PDBE = "https://www.ebi.ac.uk/pdbe"

# Tien et al. (2013), theoretical maximum solvent accessibility (A^2).
MAX_ASA: Dict[str, float] = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

THREE_TO_ONE: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# Pintar et al. (2002): sphere radius and mean volume occupied per protein atom.
CX_RADIUS = 10.0
CX_ATOM_VOLUME = 20.1

# Heavy atoms within this radius define the local surface normal at a point.
NORMAL_NEIGHBOURHOOD = 12.0

# RSA above this is treated as solvent exposed; Rost & Sander (1994) use 0.25
# for the buried/exposed boundary and 0.16 for a stricter cut.
RSA_EXPOSED = 0.25
RSA_BURIED = 0.05

_PREFUSION_PATTERNS = (
    r"\bpre-?fusion\b", r"\bds-?cav1\b", r"\bclosed conformation\b",
    r"\bclosed state\b", r"\brbds?[- ]down\b", r"\ball rbds? down\b",
    r"\b(one|two|three|1|2|3)[- ]rbds?[- ]up\b", r"\blocked conformation\b",
)
_POSTFUSION_PATTERNS = (
    r"\bpost-?fusion\b", r"\bsix-?helix bundle\b", r"\bhr1-hr2\b",
    r"\bsix helix bundle\b",
)


class StructureUnavailable(RuntimeError):
    """No usable structure could be obtained for an antigen."""


@dataclass
class StructureRecord:
    """Provenance of the structure used for one antigen."""

    pdb_id: str
    uniprot: str
    title: str
    method: str
    resolution: Optional[float]
    conformation: str
    target_chains: List[str] = field(default_factory=list)
    other_chains: List[str] = field(default_factory=list)
    n_modelled: int = 0
    coverage: Tuple[int, int] = (0, 0)
    # Conformational states seen among the candidate entries for this protein.
    # Empty, or holding only "unknown", means PDBe records no prefusion or
    # postfusion distinction for it, so a state preference is not a meaningful
    # thing to report as unmet. Without this, every nucleoprotein and every
    # capsid protein in a run is warned about for not being prefusion.
    states_available: Tuple[str, ...] = ()
    # Copies of the chain in the biological assembly, where the antigen's
    # UniProt SUBUNIT annotation states one number. Recorded so the provenance
    # line can say whether the entry holds the whole assembly: an entry short
    # of it leaves interfaces exposed that are buried on the virion, and one
    # holding a multiple of it may bury a surface against a neighbouring copy
    # that is a crystal contact rather than biology.
    expected_chains: Optional[int] = None
    # Set when the coordinates belong to a relative rather than to the antigen
    # itself, so that the report never presents transferred exposure as direct
    # measurement.
    homology: Optional["Homology"] = None
    # Set when the coordinates are a predicted model rather than an
    # experiment, for the same reason: a reader must never have to infer which
    # of the two they are looking at. Holds the model's own description.
    predicted: Optional[str] = None
    # The floor applied, the mean confidence over the residues that cleared
    # it, and the mean over the whole model. The last two are different
    # numbers and a report that gives only one of them is misleading: a model
    # can be mostly low-confidence and still have a confident core.
    min_plddt: Optional[float] = None
    mean_plddt: Optional[float] = None
    model_plddt: Optional[float] = None

    @property
    def tier(self) -> str:
        """Which kind of evidence this is: direct, homologue or predicted.

        A record carrying a homology for its own accession is a re-numbering,
        not a transfer: the coordinates are the antigen's, only the residue
        numbers came through an alignment. Calling that a homologue would
        tell a reader of the table that a different protein was measured.
        """
        if self.predicted is not None:
            return "predicted"
        if self.homology is None or self.homology.own_accession:
            return "direct"
        return "homologue"

    def describe(self) -> str:
        res = f"{self.resolution:.1f} A" if self.resolution else "n/a"
        chains = f"{len(self.target_chains)} target chain(s)"
        if self.expected_chains:
            chains += f" of a stated {self.expected_chains}"
        if self.predicted is not None:
            # No resolution and no conformational state to report: a predicted
            # model has neither. What it does have is a confidence, and the
            # number of residues that cleared the floor, which is the only
            # part of it that was used.
            text = (f"{self.predicted}, PREDICTED MODEL, not an experiment; "
                    f"{chains}, {self.n_modelled} residues "
                    f"{self.coverage[0]}-{self.coverage[1]} at pLDDT >= "
                    f"{self.min_plddt:.0f}")
            if self.mean_plddt is not None:
                text += f", mean {self.mean_plddt:.1f} over those"
            if self.model_plddt is not None:
                text += f", {self.model_plddt:.1f} over the whole model"
            return text
        text = (f"{self.pdb_id.upper()} ({self.method}, {res}, {self.conformation}; "
                f"{chains}, "
                f"{self.n_modelled} residues {self.coverage[0]}-{self.coverage[1]})")
        if self.homology is not None:
            text += f", {self.homology.describe()}"
        return text


@dataclass
class StructureTrack:
    """Per-reference-position structural arrays. NaN where not modelled."""

    record: StructureRecord
    rsa: np.ndarray
    protrusion: np.ndarray
    bfactor: np.ndarray
    modelled: np.ndarray

    def __len__(self) -> int:
        return len(self.rsa)

    @property
    def fraction_modelled(self) -> float:
        return float(self.modelled.mean()) if len(self.modelled) else 0.0

    def exposed_mask(self, cutoff: float = RSA_EXPOSED) -> np.ndarray:
        """Positions measured as solvent exposed. Unmodelled positions are
        left eligible, since absence of coordinates is not evidence of burial."""
        out = np.ones(len(self.rsa), dtype=bool)
        seen = self.modelled
        out[seen] = self.rsa[seen] >= cutoff
        return out


def classify_conformation(*texts: Optional[str]) -> str:
    """Read prefusion/postfusion state from curated entry text.

    Returns ``prefusion``, ``postfusion`` or ``unknown``. Geometry is not used:
    elongation and radius of gyration overlap between the two states once the
    asymmetric unit contents vary, so a geometric call would be a guess.
    """
    blob = " ".join(t for t in texts if t).lower()
    if not blob:
        return "unknown"
    post = any(re.search(p, blob) for p in _POSTFUSION_PATTERNS)
    pre = any(re.search(p, blob) for p in _PREFUSION_PATTERNS)
    if post and not pre:
        return "postfusion"
    if pre and not post:
        return "prefusion"
    return "unknown"


def _entry_metadata(pdb_id: str) -> Dict[str, object]:
    pdb_id = pdb_id.lower()
    out: Dict[str, object] = {"title": "", "publication": "", "assembly": None}
    try:
        js = http.get(f"{PDBE}/api/pdb/entry/summary/{pdb_id}", timeout=60).json()
        entry = js[pdb_id][0]
        out["title"] = entry.get("title") or ""
    except Exception:
        pass
    try:
        js = http.get(f"{PDBE}/api/pdb/entry/publications/{pdb_id}", timeout=60).json()
        pubs = js.get(pdb_id) or []
        if pubs:
            out["publication"] = pubs[0].get("title") or ""
    except Exception:
        pass
    return out


def list_structures(uniprot: str, *, timeout: int = 90) -> List[Dict[str, object]]:
    """Aggregate SIFTS chain-level hits for a UniProt accession into entries.

    PDBe answers 404, not an empty list, for an accession that no entry maps
    to. That is a statement about the accession and not a transport failure, so
    it is raised as :class:`StructureUnavailable`: ten of the catalogued
    antigens reach this path, and a caller that means to try a homologue
    instead should not have to distinguish a missing mapping from a server
    fault by reading an HTTP status. Any other HTTP error is left to propagate,
    because it is transient and retrying is the right response.
    """
    import requests

    url = f"{PDBE}/api/mappings/best_structures/{uniprot}"
    try:
        js = http.get(url, timeout=timeout).json()
    except requests.HTTPError as exc:
        status = getattr(exc.response, "status_code", None)
        if status == 404:
            raise StructureUnavailable(
                f"no PDB entry maps to {uniprot}") from exc
        raise
    hits = js.get(uniprot) or []
    entries: Dict[str, Dict[str, object]] = {}
    for h in hits:
        pid = h["pdb_id"].lower()
        e = entries.setdefault(pid, {
            "pdb_id": pid, "chains": [], "resolution": h.get("resolution"),
            "method": h.get("experimental_method") or "unknown",
            "unp_start": h["unp_start"], "unp_end": h["unp_end"],
        })
        e["chains"].append(h["chain_id"])
        e["unp_start"] = min(e["unp_start"], h["unp_start"])
        e["unp_end"] = max(e["unp_end"], h["unp_end"])
    for e in entries.values():
        e["n_chains"] = len(set(e["chains"]))
        e["coverage"] = int(e["unp_end"]) - int(e["unp_start"]) + 1
    return sorted(entries.values(),
                  key=lambda e: (-int(e["coverage"]), -int(e["n_chains"]),
                                 float(e["resolution"] or 99.0)))


def _require_sifts(pdb_id: str, text: str, required: bool) -> None:
    if required and "_pdbx_sifts_xref_db." not in text:
        raise StructureUnavailable(
            f"{pdb_id}: PDBe returned a file without residue-level SIFTS")


def fetch_cif(pdb_id: str, cache_dir: Optional[Path] = None, *,
              timeout: int = 180, require_sifts: bool = True) -> str:
    """Download the PDBe ``_updated.cif`` for an entry, caching it on disk.

    The updated file is required rather than the deposited one: only it carries
    the residue-level SIFTS cross-reference used for UniProt numbering.

    ``require_sifts`` may be turned off by a caller that numbers residues some
    other way. The benchmark reconstruction is one: it indexes residues by
    their position in the entity sequence, which the coordinates carry
    themselves, so a missing cross-reference costs it nothing. Leaving the
    check on for every caller discarded one entry in eight of a sample of the
    antibody-antigen entries, for a reason that did not apply to them.
    """
    pdb_id = pdb_id.lower()
    if cache_dir is not None:
        cache_dir = Path(cache_dir)
        cache_dir.mkdir(parents=True, exist_ok=True)
        path = cache_dir / f"{pdb_id}_updated.cif"
        if path.exists() and path.stat().st_size > 1024:
            cached = path.read_text()
            # The cache is shared between callers that need the cross-reference
            # and callers that do not, so a hit is checked like a download. A
            # file put there by a caller that did not need SIFTS must not reach
            # one that does, silently and under the same name.
            _require_sifts(pdb_id, cached, require_sifts)
            return cached
    text = http.get(f"{PDBE}/entry-files/download/{pdb_id}_updated.cif",
                    timeout=timeout).text
    _require_sifts(pdb_id, text, require_sifts)
    if cache_dir is not None:
        (cache_dir / f"{pdb_id}_updated.cif").write_text(text)
    return text


@dataclass(frozen=True)
class Homology:
    """An alignment that carries a template entry's numbering onto a reference.

    ``offsets`` maps a residue number in the template accession's own UniProt
    frame to a position in the reference sequence (1-based). It is built by
    :func:`episieve.transfer.align` and is the only thing the structure code
    needs in order to read a relative's coordinates in the target's frame.
    """

    template: str
    identity: float
    aligned: int
    offsets: Dict[int, int]
    # True when ``template`` is the antigen's own accession and the alignment
    # exists only because the entry annotates a different isolate from the
    # RefSeq reference. Nothing is being substituted in that case, so it is
    # reported differently and is not counted as a transfer.
    own_accession: bool = False

    def describe(self) -> str:
        pct = 100.0 * self.identity
        # A template at 99.5 % must not be shown as 100 %: the whole point of
        # the line is to say how far the coordinates are from the antigen.
        shown = f"{pct:.0f}" if pct < 99.0 or pct == 100.0 else f"{pct:.1f}"
        if self.own_accession:
            return (f"re-numbered through {self.template} "
                    f"({shown}% identity over {self.aligned} residues)")
        return (f"transferred from {self.template} "
                f"({shown}% identity over {self.aligned} residues)")


def residue_map(cif_text: str, uniprot: str, *,
                homology: Optional[Homology] = None) -> Dict[Tuple[str, str], int]:
    """Residue map from an entry's chains onto reference numbering.

    Without ``homology`` this is the entry's own SIFTS map for ``uniprot``.
    With it, the entry carries a relative's accession, and the SIFTS map of
    that relative is composed with the relative-to-reference alignment, so
    every downstream calculation keeps working in reference numbering and
    nothing has to know that the coordinates came from a homologue.
    """
    if homology is None:
        return sifts_residue_map(cif_text, uniprot)
    raw = sifts_residue_map(cif_text, homology.template)
    out: Dict[Tuple[str, str], int] = {}
    for key, num in raw.items():
        ref = homology.offsets.get(num)
        if ref is not None:
            out[key] = ref
    if not out:
        raise StructureUnavailable(
            f"no residue of {homology.template} in this entry aligns to {uniprot}")
    return out


def sifts_residue_map(cif_text: str, uniprot: str) -> Dict[Tuple[str, str], int]:
    """Map ``(auth_chain, auth_seq_id)`` to UniProt residue number.

    Built from ``_pdbx_sifts_xref_db`` joined to ``_atom_site`` on the label
    (asym_id, seq_id) pair, so engineered constructs with internal deletions or
    insertions are handled; a constant offset would not be.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    return sifts_map_of(MMCIF2Dict(io.StringIO(cif_text)), uniprot)


def sifts_map_of(d, uniprot: str) -> Dict[Tuple[str, str], int]:
    """The same map, from an entry already parsed.

    Separate from the text form because a caller that also reads the atom
    records would otherwise parse the same file twice, and an entry of a few
    hundred thousand atoms takes long enough for that to matter.
    """
    try:
        label_asym = d["_atom_site.label_asym_id"]
        label_seq = d["_atom_site.label_seq_id"]
        auth_asym = d["_atom_site.auth_asym_id"]
        auth_seq = d["_atom_site.auth_seq_id"]
    except KeyError as exc:
        raise StructureUnavailable(f"mmCIF lacks {exc}") from exc

    lab_to_auth: Dict[Tuple[str, str], Tuple[str, str]] = {}
    for i in range(len(label_asym)):
        if label_seq[i] not in (".", "?"):
            lab_to_auth.setdefault((label_asym[i], label_seq[i]),
                                   (auth_asym[i], auth_seq[i]))

    k = "_pdbx_sifts_xref_db."
    try:
        asym = d[k + "asym_id"]
        seq = d[k + "seq_id"]
        unp_num = d[k + "unp_num"]
        unp_acc = d[k + "unp_acc"]
    except KeyError as exc:
        raise StructureUnavailable(f"mmCIF lacks {exc}") from exc

    mapping: Dict[Tuple[str, str], int] = {}
    for a, s, num, acc in zip(asym, seq, unp_num, unp_acc):
        if acc != uniprot or num in (".", "?"):
            continue
        target = lab_to_auth.get((a, s))
        if target is None:
            continue
        try:
            mapping[target] = int(num)
        except ValueError:
            continue
    if not mapping:
        raise StructureUnavailable(f"no residue of {uniprot} is mapped in this entry")
    return mapping


def sifts_entity_map(cif_text: str) -> Dict[str, Dict[Tuple[str, int], int]]:
    """Map ``accession -> (auth_chain, entity position) -> UniProt residue``.

    The footprint labels and the feature tables are indexed by ``label_seq_id``,
    the residue's own position in the entity polymer, which is stable against
    disorder but local to one construct. Merging footprints over the entries of
    one antigen needs a frame common to all of them, and the depositor's own
    cross-reference is that frame: it survives the internal deletions and the
    stabilising substitutions that make two constructs of the same protein two
    different sequences. Every accession in the entry is returned at once,
    because an entry costs one parse and may carry several.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    try:
        label_asym = d["_atom_site.label_asym_id"]
        label_seq = d["_atom_site.label_seq_id"]
        auth_asym = d["_atom_site.auth_asym_id"]
    except KeyError as exc:
        raise StructureUnavailable(f"mmCIF lacks {exc}") from exc

    chain_of: Dict[str, str] = {}
    for i in range(len(label_asym)):
        if label_seq[i] not in (".", "?"):
            chain_of.setdefault(label_asym[i], auth_asym[i])

    k = "_pdbx_sifts_xref_db."
    if k + "asym_id" not in d:
        return {}
    asym = d[k + "asym_id"]
    seq = d[k + "seq_id"]
    unp_num = d[k + "unp_num"]
    unp_acc = d[k + "unp_acc"]

    out: Dict[str, Dict[Tuple[str, int], int]] = {}
    for a, s, num, acc in zip(asym, seq, unp_num, unp_acc):
        if num in (".", "?") or acc in (".", "?", ""):
            continue
        chain = chain_of.get(a)
        if chain is None:
            continue
        try:
            out.setdefault(acc, {})[(chain, int(s))] = int(num)
        except ValueError:
            continue
    return out


def resolved_accessions(cif_text: str, *,
                        frame: Optional[Dict[str, Dict[Tuple[str, int], int]]]
                        = None,
                        ) -> Tuple[Dict[str, Tuple[str, ...]],
                                   Dict[str, Tuple[str, ...]]]:
    """Author chain to the UniProt accessions, SIFTS preferred, and what moved.

    Two cross-references name the protein on a chain and they do not always
    agree. The depositor's ``_struct_ref_seq`` is whatever was supplied at
    deposition, which for many entries is a TrEMBL accession that UniProt has
    since superseded; PDBe's SIFTS mapping is curated and re-run, and is also
    the only one that carries a residue-level frame. Where they disagree the
    SIFTS accession is taken, because the identity and the frame then agree:
    keying an antigen on one accession while numbering its residues through
    another would merge footprints across two numbering schemes.

    The second return value records the disagreements, chain to the accessions
    the depositor declared that SIFTS does not, so a substitution is auditable
    instead of silent. Chains SIFTS maps to nothing fall back to the declared
    accessions, which is better than dropping a protein for the age of its
    metadata; they appear in neither record as a disagreement.

    A caller that already holds ``sifts_entity_map``'s result for this entry
    passes it as ``frame``. Parsing the coordinate table is the whole cost of
    this function, and a caller merging footprints needs the frame anyway, so
    over a set of thousands of entries the saving is the run.
    """
    declared = uniprot_only(declared_accessions(cif_text))
    if frame is None:
        frame = sifts_entity_map(cif_text)
    by_chain: Dict[str, Set[str]] = {}
    for accession, table in frame.items():
        if not UNIPROT_ACCESSION.match(accession):
            continue
        for chain, _ in table:
            by_chain.setdefault(chain, set()).add(accession)

    out: Dict[str, Tuple[str, ...]] = {}
    moved: Dict[str, Tuple[str, ...]] = {}
    for chain in sorted(set(declared) | set(by_chain)):
        sifts = by_chain.get(chain)
        if sifts:
            out[chain] = tuple(sorted(sifts))
            dropped = tuple(sorted(set(declared.get(chain, ())) - sifts))
            if dropped:
                moved[chain] = dropped
        elif declared.get(chain):
            out[chain] = declared[chain]
    return out, moved


def _neighbour_counts(coords: np.ndarray, radius: float) -> np.ndarray:
    """Number of atoms within ``radius`` of each atom, itself included.

    Biopython's KDTree is a C extension and is already a dependency of the
    structure path, so it is tried first. The pure-numpy fallback is blocked to
    a fixed memory budget rather than broadcasting the whole pairwise matrix,
    which for a glycoprotein trimer would run to gigabytes.
    """
    n = len(coords)
    try:
        from Bio.PDB.kdtrees import KDTree

        kdt = KDTree(np.asarray(coords, dtype="d"), 10)
        return np.array([len(kdt.search(c, radius)) for c in coords], dtype=float)
    except Exception:
        counts = np.empty(n, dtype=float)
        r2 = radius * radius
        block = max(1, int(8_000_000 / max(n, 1)))
        for i in range(0, n, block):
            chunk = coords[i:i + block]
            d2 = ((chunk[:, None, :] - coords[None, :, :]) ** 2).sum(-1)
            counts[i:i + block] = (d2 <= r2).sum(1)
        return counts


def _cx_index(coords: np.ndarray, groups: Sequence[np.ndarray],
              radius: float = CX_RADIUS) -> np.ndarray:
    """CX protrusion index per residue (Pintar et al. 2002).

    For each atom, the volume of a sphere of ``radius`` not occupied by protein
    atoms is divided by the occupied volume; a protruding atom sits in mostly
    empty space and scores high. The residue value is the mean over its atoms.
    """
    v_sphere = 4.0 / 3.0 * math.pi * radius ** 3
    counts = _neighbour_counts(coords, radius)
    v_int = np.maximum(counts, 1.0) * CX_ATOM_VOLUME
    cx_atom = np.maximum(v_sphere - v_int, 0.0) / v_int
    return np.array([float(cx_atom[g].mean()) if len(g) else np.nan for g in groups])


#: Categories of the depositor's own sequence-database reference.
_REF_SEQ = "_struct_ref_seq."

#: UniProt's own accession pattern, as its documentation gives it. Needed
#: because ``_struct_ref_seq`` also carries GenBank accessions and, for a chain
#: with no database reference at all, the entry's own identifier as a
#: placeholder, which would otherwise be read as the name of a protein.
#: A UniProt accession, with the optional isoform suffix UniProt appends when
#: a cross-reference names one sequence of an entry rather than the entry. The
#: suffix is kept rather than trimmed: ``Q9NYG8-2`` is a different sequence
#: from ``Q9NYG8``, and merging them would average two proteins as one.
UNIPROT_ACCESSION = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]"
    r"|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[0-9]+)?$")


def uniprot_only(accessions: Dict[str, Tuple[str, ...]]
                 ) -> Dict[str, Tuple[str, ...]]:
    """Keep only the UniProt accessions, dropping chains left with none."""
    out = {}
    for chain, accs in accessions.items():
        keep = tuple(a for a in accs if UNIPROT_ACCESSION.match(a))
        if keep:
            out[chain] = keep
    return out


def declared_accessions(cif_text: str) -> Dict[str, Tuple[str, ...]]:
    """Author chain to the database accessions the depositor declared.

    Read from ``_struct_ref_seq``, which names the author chain directly in
    ``pdbx_strand_id`` and so needs no join to ``_atom_site``. That makes it
    cheap enough to run over every entry of a large set, where
    ``sifts_accessions`` would mean parsing the coordinate table again.

    The two do not always agree, and neither supersedes the other: this is
    what the depositor said the chain is, SIFTS is what a later curation makes
    of the coordinates. Where a chain is scored rather than counted, check it
    against ``sifts_accessions``.

    Accessions are returned as given, including non-UniProt ones, so a caller
    that wants UniProt has to say so; silently dropping the rest would make an
    entry referenced to GenBank look like an entry with no reference at all.
    """
    match = re.search(
        r"loop_\n((?:" + re.escape(_REF_SEQ) + r"[A-Za-z_]+\n)+)"
        r"((?:(?!#)(?!loop_)(?!_).*\n)+)", cif_text)
    if match is None:
        return {}
    columns = [c.strip() for c in match.group(1).strip().split("\n")]
    try:
        i_chain = columns.index(_REF_SEQ + "pdbx_strand_id")
        i_acc = columns.index(_REF_SEQ + "pdbx_db_accession")
    except ValueError:
        return {}

    found: Dict[str, Set[str]] = {}
    for line in match.group(2).strip().split("\n"):
        fields = line.split()
        if len(fields) <= max(i_chain, i_acc):
            continue
        chain, acc = fields[i_chain], fields[i_acc]
        if acc in (".", "?", "") or chain in (".", "?", ""):
            continue
        found.setdefault(chain, set()).add(acc)
    return {c: tuple(sorted(v)) for c, v in found.items()}


def sifts_accessions(cif_text: str) -> Dict[str, Tuple[str, ...]]:
    """Author chain to the UniProt accessions SIFTS places on it.

    Read from ``_pdbx_sifts_xref_db``, which carries one accession per modelled
    residue, so a chimeric or tagged chain comes back with every accession it
    covers rather than one. The join to the author chain goes through
    ``_atom_site``, because SIFTS names chains by label identifier.

    Returns an empty mapping when the file carries no SIFTS rather than
    raising, so a caller can ask of any entry and treat silence as "unknown".
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    d = MMCIF2Dict(io.StringIO(cif_text))
    label = d.get("_atom_site.label_asym_id")
    auth = d.get("_atom_site.auth_asym_id")
    if not label or not auth:
        return {}
    to_auth: Dict[str, str] = {}
    for l, a in zip(label, auth):
        to_auth.setdefault(l, a)

    asym = d.get("_pdbx_sifts_xref_db.asym_id")
    acc = d.get("_pdbx_sifts_xref_db.unp_acc")
    if asym is None or acc is None:
        return {}
    if isinstance(asym, str):
        asym, acc = [asym], [acc]

    found: Dict[str, Set[str]] = {}
    for a, u in zip(asym, acc):
        if u in (".", "?", ""):
            continue
        chain = to_auth.get(a)
        if chain is not None:
            found.setdefault(chain, set()).add(u)
    return {c: tuple(sorted(v)) for c, v in found.items()}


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

# --- ElliPro's ellipsoid protrusion index ---------------------------------
#
# ElliPro (doi:10.1186/1471-2105-9-514) scores a residue by how far out it sits
# on an ellipsoid fitted to the whole chain. Its Methods state the definition:
# "a protrusion index (PI) was defined as percentage of the protein atoms
# enclosed in the ellipsoid at which the residue first becomes lying outside
# the ellipsoid; for example, all residues that are outside the 90% ellipsoid
# will have PI = 9 (or 0.9 in ElliPro)", and "ElliPro differs from Thornton's
# method by considering each residue's center of mass rather than its C-alpha
# atom". The ellipsoid is the one of Taylor, Thornton and Turnell
# (doi:10.1016/0263-7855(83)80001-0); Thornton's original antigenicity
# application is doi:10.1002/j.1460-2075.1986.tb04226.x.
#
# This is a different quantity from the CX protrusion index above, which shares
# its name. CX is local and density-derived; this one is global and
# shape-derived. Both are computed so that the two can be told apart.
ELLIPSOID_STEPS = 10


def ellipsoid_protrusion(coords: np.ndarray,
                         groups: Sequence[np.ndarray],
                         steps: int = ELLIPSOID_STEPS) -> np.ndarray:
    """ElliPro's protrusion index per residue, in units of 1/``steps``.

    ``coords`` are the chain's heavy-atom coordinates and ``groups`` index the
    atoms of each residue, as elsewhere in this module.

    The ellipsoid family is defined by the principal axes of the atom cloud,
    with the three semi-axes in the ratio of the square roots of the covariance
    eigenvalues, which is the inertial shape. Only the ratio matters: the family
    is generated by scaling, and the percentile that encloses a given fraction
    of atoms is read off the normalised radius rather than assumed.

    A residue lies outside the p-percent ellipsoid exactly when the fraction of
    atoms nearer the centre than it, measured in that normalised radius, is at
    least p/100. The index is therefore the floor of that fraction in steps of
    1/``steps``, capped one step below 1.0 so that the outermost residues take
    the 0.9 of ElliPro's own example rather than 1.0.
    """
    if not len(coords):
        return np.array([np.nan] * len(groups))
    centred = coords - coords.mean(axis=0)
    # Principal axes; eigh is used because the covariance matrix is symmetric.
    values, vectors = np.linalg.eigh(np.cov(centred, rowvar=False))
    semi = np.sqrt(np.maximum(values, 1e-9))
    projected = centred @ vectors
    radius = np.sqrt(((projected / semi) ** 2).sum(axis=1))
    order = np.sort(radius)

    out = np.empty(len(groups))
    for i, g in enumerate(groups):
        if not len(g):
            out[i] = np.nan
            continue
        # The residue's centre of mass, not its C-alpha: ElliPro's modification
        # of Thornton's method.
        centre = coords[g].mean(axis=0) - coords.mean(axis=0)
        r = float(np.sqrt((((centre @ vectors) / semi) ** 2).sum()))
        enclosed = float(np.searchsorted(order, r, side="left")) / len(order)
        out[i] = min(math.floor(enclosed * steps) / steps,
                     (steps - 1) / steps)
    return out


# --- half-sphere exposure -------------------------------------------------
#
# Hamelryck (doi:10.1002/prot.20379) splits the sphere around a residue into the
# half the side chain points into and the half it points away from, and counts
# neighbouring C-alpha atoms in each. BEpro/PEPITO
# (doi:10.1093/bioinformatics/btn199) brought the measure into epitope
# prediction and DiscoTope 2.0 (doi:10.1371/journal.pcbi.1002829) adopted it as
# a surface measure, combining the two counts in its Table S2 as
# HSE = -0.5*UHS - 0.25*DHS. 13 A is the midpoint of the per-fold optimum
# their Table S3 reports for the upper half-sphere count alone, k = 12 to 14 A;
# for the combination above the same table reports k = 16 to 18 A, so this
# radius is at the lower end of what they used and is stated rather than
# tuned.
HSE_RADIUS = 13.0


def _side_chain_direction(residue) -> Optional[np.ndarray]:
    """Unit vector from C-alpha towards the side chain.

    Taken as the direction to the side-chain centre of mass. Glycine has no
    side chain, so the vector is built from the backbone in its place, in the
    tetrahedral direction a C-beta would occupy; Hamelryck does the same, and
    dropping glycine instead would remove a residue type that is common on
    loops and therefore on epitopes.
    """
    try:
        ca = residue["CA"].coord
    except KeyError:
        return None
    side = np.array([a.coord for a in residue
                     if a.get_id() not in ("N", "CA", "C", "O", "OXT")
                     and a.element != "H"], dtype=float)
    if len(side):
        axis = side.mean(axis=0) - ca
    else:
        try:
            n, c = residue["N"].coord, residue["C"].coord
        except KeyError:
            return None
        # Bisect the N-CA-C angle and step away from it, which is where the
        # C-beta sits in a tetrahedral centre.
        bisector = (n - ca) / np.linalg.norm(n - ca) \
            + (c - ca) / np.linalg.norm(c - ca)
        axis = -bisector
    norm = float(np.linalg.norm(axis))
    if norm < 1e-6:
        return None
    return axis / norm


def half_sphere_exposure(residues: Sequence, *, radius: float = HSE_RADIUS
                         ) -> Tuple[np.ndarray, np.ndarray]:
    """Upper and down half-sphere C-alpha neighbour counts per residue.

    The upper half-sphere is the one the side chain points into. Residues
    without a C-alpha, and those whose side-chain direction cannot be
    established, are returned as nan rather than zero, because no neighbours
    and an undefined direction are different facts.
    """
    ca = []
    for res in residues:
        try:
            ca.append(res["CA"].coord)
        except KeyError:
            ca.append(None)
    present = np.array([c is not None for c in ca])
    coords = np.array([c if c is not None else (np.nan,) * 3 for c in ca],
                      dtype=float)

    up = np.full(len(residues), np.nan)
    down = np.full(len(residues), np.nan)
    for i, res in enumerate(residues):
        if not present[i]:
            continue
        axis = _side_chain_direction(res)
        if axis is None:
            continue
        delta = coords - coords[i]
        dist = np.sqrt((delta ** 2).sum(axis=1))
        near = present & (dist <= radius)
        near[i] = False
        if not near.any():
            up[i] = down[i] = 0.0
            continue
        side = delta[near] @ axis
        up[i] = float((side > 0).sum())
        down[i] = float((side <= 0).sum())
    return up, down


def discotope2_hse(up: np.ndarray, down: np.ndarray) -> np.ndarray:
    """DiscoTope 2.0's surface measure, Table S2: -0.5*UHS - 0.25*DHS."""
    return -0.5 * up - 0.25 * down


def outward_normal(anchor: np.ndarray,
                    cloud: Optional[np.ndarray],
                    radius: float = NORMAL_NEIGHBOURHOOD) -> Optional[np.ndarray]:
    """Unit vector pointing away from the protein at an attachment point.

    Taken as the direction from the centre of mass of nearby heavy atoms to the
    attachment point itself. On a convex surface this is the outward normal; in
    a cleft it is ill-defined, and the function returns None so that shielding
    falls back to being isotropic there.
    """
    if cloud is None or not len(cloud):
        return None
    d = np.linalg.norm(cloud - anchor, axis=1)
    near = cloud[d <= radius]
    if len(near) < 8:
        return None
    axis = anchor - near.mean(axis=0)
    norm = float(np.linalg.norm(axis))
    if norm < 1e-6:
        return None
    return axis / norm


# Two cysteine sulfurs of a disulfide sit 2.05 A apart; the cut-off allows for
# coordinate error and for the longer S-S distances seen in low-resolution
# models, while staying well below the 3.6 A at which two free thiols can pack
# against each other without being bonded.
SS_DISTANCE = 2.5


def disulfides(sequence: str, cif_text: str, uniprot: str):
    """Reference positions joined by a disulfide bond in the model.

    Measured from the coordinates rather than read from an annotation, so it
    reflects the model actually used for accessibility. Returns a set of
    frozensets of paired positions. A cysteine that appears in none of them is
    either genuinely free in the fold or not modelled; the two are
    distinguished by the ``modelled`` mask.

    This matters for a synthesised peptide. A cysteine that is half of a native
    disulfide loses its partner once the peptide is cut out of the protein, and
    the free thiol then dimerises the peptide or scrambles with its neighbours.
    A cysteine that is free in the native fold carries that risk already.
    """
    import io
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser

        mapping = sifts_residue_map(cif_text, uniprot)
        structure = MMCIFParser(QUIET=True).get_structure(
            "x", io.StringIO(cif_text))
        model = next(iter(structure))
        target = {c for c, _ in mapping}
        sulfurs = []
        for chain in model:
            if chain.id not in target:
                continue
            for res in chain:
                if res.get_resname() != "CYS" or "SG" not in res:
                    continue
                unp = mapping.get((chain.id, str(res.id[1])))
                if unp is None or not 1 <= unp <= len(sequence):
                    continue
                sulfurs.append((unp, res["SG"].coord))

    pairs = set()
    for i in range(len(sulfurs)):
        for j in range(i + 1, len(sulfurs)):
            a, b = sulfurs[i], sulfurs[j]
            if a[0] == b[0]:
                continue
            d = float(np.linalg.norm(np.asarray(a[1]) - np.asarray(b[1])))
            if d <= SS_DISTANCE:
                pairs.add(frozenset((a[0], b[0])))
    return pairs


def residue_geometry(sequence: str, cif_text: str, uniprot: str, *,
                     homology: Optional[Homology] = None):
    """Side-chain centroids per reference position, Asn tips, and the atom cloud.

    Only chains that SIFTS maps to the antigen are kept, so a bound Fab or
    receptor in the same entry contributes neither coordinates nor occlusion.
    Returns a centroid list per reference position (one per copy in the
    oligomer), the amide-tip centroid of every modelled Asn, and every heavy
    atom of those chains.
    """
    import io
    import warnings


    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser
        from Bio.PDB.Polypeptide import is_aa

        mapping = residue_map(cif_text, uniprot, homology=homology)
        structure = MMCIFParser(QUIET=True).get_structure("x", io.StringIO(cif_text))
        model = next(iter(structure))
        target = {c for c, _ in mapping}
        for chain_id in [c.id for c in model]:
            if chain_id not in target:
                model.detach_child(chain_id)

        positions: Dict[int, List[np.ndarray]] = {}
        asn_side: Dict[int, List[np.ndarray]] = {}
        all_atoms: List[np.ndarray] = []
        for chain in model:
            for res in chain:
                if not is_aa(res, standard=True):
                    continue
                unp = mapping.get((chain.id, str(res.id[1])))
                if unp is None or not 1 <= unp <= len(sequence):
                    continue
                heavy = np.array([a.coord for a in res if a.element != "H"])
                if not len(heavy):
                    continue
                all_atoms.extend(heavy)
                positions.setdefault(unp, []).append(heavy.mean(axis=0))
                if res.get_resname() == "ASN":
                    tip = [a.coord for a in res if a.get_id() in ("CG", "OD1", "ND2")]
                    asn_side.setdefault(unp, []).append(
                        np.array(tip).mean(axis=0) if tip else heavy.mean(axis=0))

    return positions, asn_side, all_atoms


def compute_tracks(cif_text: str, uniprot: str, length: int, *,
                   record: StructureRecord,
                   homology: Optional[Homology] = None,
                   mapping: Optional[Dict[Tuple[str, str], int]] = None,
                   probe_radius: float = 1.40,
                   n_points: int = 100) -> StructureTrack:
    """Compute RSA, protrusion and B-factor tracks in reference numbering.

    Only chains carrying the target UniProt entry are retained before the
    surface calculation. Antibody fragments, receptors and other partners are
    dropped, so exposure is what an antibody would meet on the free
    glycoprotein rather than what is left after a complex has formed. Chains of
    the target protein are all kept, because burial at an oligomer interface is
    real.

    ``mapping`` supplies the chain-and-residue to reference-position map
    directly, for coordinates that carry no SIFTS cross-reference. A predicted
    model is the case that needs it: it is the UniProt sequence itself, so
    there is no deposited entry to cross-reference and the map is derived from
    the sequence instead. Everything after the map is the same calculation, so
    a predicted model is measured exactly as a deposited one is rather than by
    a parallel code path that could drift from it.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser
        from Bio.PDB.SASA import ShrakeRupley
        from Bio.PDB.Polypeptide import is_aa

        if mapping is None:
            mapping = residue_map(cif_text, uniprot, homology=homology)
        target_chains = sorted({c for c, _ in mapping})

        structure = MMCIFParser(QUIET=True).get_structure(record.pdb_id,
                                                          io.StringIO(cif_text))
        model = next(iter(structure))
        present = [c.id for c in model]
        for chain_id in present:
            if chain_id not in target_chains:
                model.detach_child(chain_id)
        record.target_chains = [c.id for c in model]
        record.other_chains = [c for c in present if c not in target_chains]
        if not record.target_chains:
            raise StructureUnavailable(
                f"{record.pdb_id}: no chain of {uniprot} present in the model")

        ShrakeRupley(probe_radius=probe_radius, n_points=n_points).compute(
            model, level="R")

        coords: List[np.ndarray] = []
        groups: List[np.ndarray] = []
        res_keys: List[int] = []
        rsa_values: List[float] = []
        bfactors: List[float] = []
        cursor = 0
        for chain in model:
            for res in chain:
                if not is_aa(res, standard=True):
                    continue
                one = THREE_TO_ONE.get(res.get_resname())
                unp = mapping.get((chain.id, str(res.id[1])))
                if one is None or unp is None or not 1 <= unp <= length:
                    continue
                atoms = [a for a in res if a.element != "H"]
                if not atoms:
                    continue
                for a in atoms:
                    coords.append(a.coord)
                groups.append(np.arange(cursor, cursor + len(atoms)))
                cursor += len(atoms)
                res_keys.append(unp)
                # MAX_ASA is keyed on the residue actually present in the
                # coordinates, which under a homology transfer is the
                # template's residue, not the antigen's. That is the right
                # denominator: the area measured is the template residue's, and
                # dividing it by the antigen residue's theoretical maximum
                # would mix two different side chains.
                rsa_values.append(float(res.sasa) / MAX_ASA[one])
                bfactors.append(float(np.mean([a.get_bfactor() for a in atoms])))

    if not res_keys:
        raise StructureUnavailable(f"{record.pdb_id}: nothing mapped onto the reference")

    cx = _cx_index(np.asarray(coords, dtype=float), groups)

    rsa = np.full(length, np.nan)
    prot = np.full(length, np.nan)
    bfac = np.full(length, np.nan)
    acc: Dict[int, List[Tuple[float, float, float]]] = {}
    for unp, r, p, b in zip(res_keys, rsa_values, cx, bfactors):
        acc.setdefault(unp, []).append((r, p, b))
    for unp, vals in acc.items():
        arr = np.asarray(vals, dtype=float)
        rsa[unp - 1] = float(np.nanmean(arr[:, 0]))
        prot[unp - 1] = float(np.nanmean(arr[:, 1]))
        bfac[unp - 1] = float(np.nanmean(arr[:, 2]))

    modelled = ~np.isnan(rsa)
    record.n_modelled = int(modelled.sum())
    idx = np.flatnonzero(modelled)
    record.coverage = (int(idx[0]) + 1, int(idx[-1]) + 1) if len(idx) else (0, 0)
    return StructureTrack(record=record, rsa=rsa, protrusion=prot,
                          bfactor=bfac, modelled=modelled)


def select_structure(uniprot: str, *,
                     prefer_conformation: Optional[str] = None,
                     min_coverage: int = 50,
                     max_candidates: int = 12,
                     expected_chains: Optional[int] = None) -> StructureRecord:
    """Choose a representative entry for an antigen.

    Candidates are ranked on four things in this order: whether the entry is in
    the requested conformational state, how much of the antigen it models,
    whether its asymmetric unit holds the biological assembly, and resolution.

    Coverage comes before assembly because an entry that models less of the
    antigen leaves more of it unmeasured, which no accuracy on the rest makes
    up for; but it is compared to within 5 % of the best coverage on offer, not
    residue by residue. Deposited entries of one glycoprotein usually model
    nearly the same construct, so an exact comparison lets three residues of
    extra ordered loop outvote a difference that the transfer calibration found
    to dominate the error in an exposure track: whether the entry holds the
    oligomer the protein forms on the virion. Within a band, ``expected_chains``
    therefore decides, and burial at an interface that is real on the virion is
    measured rather than lost to a crystal form that happens to hold one chain.

    The metadata of the leading candidates is read so that
    ``prefer_conformation`` can be honoured; if no candidate matches the
    requested state the best scoring entry is returned with its own state
    recorded, rather than a silently wrong one.
    """
    entries = list_structures(uniprot)
    entries = [e for e in entries if int(e["coverage"]) >= min_coverage]
    if not entries:
        raise StructureUnavailable(f"no PDB entry covers {uniprot}")

    best_coverage = max(int(e["coverage"]) for e in entries[:max_candidates])
    scored: List[Tuple[Tuple[float, ...], StructureRecord]] = []
    for e in entries[:max_candidates]:
        pid = str(e["pdb_id"])
        meta = _entry_metadata(pid)
        state = classify_conformation(str(meta["title"]), str(meta["publication"]))
        rec = StructureRecord(
            pdb_id=pid, uniprot=uniprot, title=str(meta["title"]),
            method=str(e["method"]), resolution=e["resolution"],
            conformation=state, expected_chains=expected_chains,
        )
        chain_fit = 0.0
        if expected_chains:
            chain_fit = -abs(int(e["n_chains"]) - expected_chains)
        state_fit = 0.0
        if prefer_conformation:
            state_fit = 1.0 if state == prefer_conformation else (
                -1.0 if state != "unknown" else 0.0)
        # How far short of the best coverage on offer this entry falls, in
        # whole 5 % steps. Every entry within 5 % of the best scores 0, so
        # entries modelling essentially the same construct compete on assembly
        # and resolution rather than on a handful of ordered residues, while a
        # genuinely smaller entry still loses. Measured as a deficit from the
        # best rather than as an absolute band, so that two entries three
        # residues apart cannot land either side of a bucket edge.
        deficit = int(20.0 * (best_coverage - int(e["coverage"])) / best_coverage)
        key = (state_fit, float(-deficit), chain_fit, float(e["coverage"]),
               float(e["n_chains"]), -float(e["resolution"] or 99.0))
        scored.append((key, rec))

    scored.sort(key=lambda kv: kv[0], reverse=True)
    states = tuple(sorted({rec.conformation for _, rec in scored}))
    for _, rec in scored:
        rec.states_available = states
    return scored[0][1]


def resolve(uniprot: Optional[str], length: int, *,
            pdb_id: Optional[str] = None,
            prefer_conformation: Optional[str] = None,
            expected_chains: Optional[int] = None,
            cache_dir: Optional[Path] = None,
            homology: Optional[Homology] = None) -> StructureTrack:
    """Obtain a :class:`StructureTrack` for an antigen.

    ``pdb_id`` pins a specific entry, which is how a curated default or a
    user's own choice is honoured. Otherwise an entry is selected automatically.
    ``homology`` names a relative whose coordinates stand in for the antigen's
    own: the entry is then chosen for the relative's accession and read in the
    antigen's numbering, and the record says so. Raises
    :class:`StructureUnavailable` so that callers can fall back to sequence
    propensity and say so in the report.
    """
    if not uniprot:
        raise StructureUnavailable("no UniProt accession for this antigen")

    if homology is not None and not pdb_id:
        # The entry is selected for the relative, and the conformational
        # preference is honoured there: the calibration in docs/BENCHMARK.md
        # shows a prefusion-for-postfusion substitution costs more agreement
        # than ten percent of sequence identity does.
        record = select_structure(homology.template,
                                  prefer_conformation=prefer_conformation,
                                  expected_chains=expected_chains)
        record.uniprot = uniprot
        record.homology = homology
        cif = fetch_cif(record.pdb_id, cache_dir)
        return compute_tracks(cif, uniprot, length, record=record,
                              homology=homology)

    if pdb_id:
        meta = _entry_metadata(pdb_id)
        record = StructureRecord(
            pdb_id=pdb_id.lower(), uniprot=uniprot, title=str(meta["title"]),
            method="as deposited", resolution=None,
            conformation=classify_conformation(str(meta["title"]),
                                               str(meta["publication"])),
            expected_chains=expected_chains,
        )
        try:
            summary = http.get(f"{PDBE}/api/pdb/entry/summary/{pdb_id.lower()}",
                               timeout=60).json()[pdb_id.lower()][0]
            record.method = (summary.get("experimental_method") or ["unknown"])[0] \
                if isinstance(summary.get("experimental_method"), list) \
                else str(summary.get("experimental_method") or "unknown")
        except Exception:
            pass
    else:
        record = select_structure(uniprot,
                                  prefer_conformation=prefer_conformation,
                                  expected_chains=expected_chains)

    record.homology = homology
    cif = fetch_cif(record.pdb_id, cache_dir)
    return compute_tracks(cif, uniprot, length, record=record,
                          homology=homology)


def summary(track: Optional[StructureTrack]) -> str:
    """One line describing the structural evidence used, for the report."""
    if track is None:
        return "no structure used (sequence propensity only)"
    rec = track.record
    return (f"{rec.describe()}; RSA on {100.0 * track.fraction_modelled:.0f}% "
            f"of the reference")
