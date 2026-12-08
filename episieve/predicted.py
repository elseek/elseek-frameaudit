# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Exposure from a predicted model, for antigens with no coordinates at all.

Eight of the thirty-seven catalogued antigens have nothing deposited under
their own accession and no relative close enough to transfer from, so their
exposure falls back to sequence propensity. That fallback is the weakest thing
in the pipeline: against antibody footprints the propensity scales benchmark at
0.530 position-stratified ROC-AUC while measured accessibility reaches 0.689,
so those antigens are scored on the one component the benchmark cannot
distinguish from chance.

A predicted model is coordinates, and coordinates can be measured. Two things
about it are different from a deposited entry, and both are handled here
rather than hidden:

**It is a monomer.** The AlphaFold database serves one chain per entry. The
transfer calibration in ``docs/BENCHMARK.md`` found that oligomeric assembly
and conformational state dominate the error in a measured exposure track --
two entries of one protein agree at a Spearman of 0.940 in the same state and
0.684 in different ones -- and a monomer of a homotrimeric glycoprotein never
holds the stated assembly. Every interface that is buried on the virion reads
as exposed. The record therefore always carries ``expected_chains`` from the
antigen's own SUBUNIT annotation against a single modelled chain, so the
provenance line says so in the same words it uses for a deposited entry that
is short of its assembly.

**It carries its own confidence.** pLDDT is written in the B-factor column,
per residue. A residue below the floor is marked unmodelled rather than
measured, which sends it to the propensity fallback: that is worse than a
structure but better than a number with no support behind it. Loops and
disordered tails are exactly where pLDDT is low and exactly where linear
B-cell propensity nominates candidates, so the gate is not cosmetic.

**Its reach is small, and the smallness is a result.** Of the eight antigens
with no coordinates, four have a model in the database at all -- RSV G, HPIV-1
F and HPIV-2 F and HN have none -- and two of those four clear the mean-pLDDT
floor: influenza B M1 at 84.1 and HCoV-229E N at 71.1. The two that are
refused are the two that should be. Influenza A M2's model is 60 % low
confidence, because the protein is mostly a transmembrane helix and the M2e
ectodomain a vaccine targets is 23 residues. hMPV G's is 65 % very low,
because it is a mucin-like glycoprotein with little ordered structure. A
predicted surface for either would be a guess wearing a measurement's
clothes, and the floor says so without anyone having to look.

This tier is off by default. It is enabled with ``--predicted-structure``, it
is tried only after the direct and homologue tiers have both failed, and the
report calls it predicted everywhere it appears.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from . import http
from . import structure as st

API = "https://alphafold.ebi.ac.uk/api/prediction"

# pLDDT below which a residue's coordinates are not used. 70 is the boundary
# the AlphaFold authors draw between confident backbone and low confidence
# (Jumper et al. 2021; Tunyasuvunakool et al. 2021), and it is the value the
# database's own colouring uses. Side-chain placement, which is what relative
# accessibility depends on, is less reliable than backbone even above it, so
# this is a floor and not a certificate.
MIN_PLDDT = 70.0

# The whole model is refused below this mean, because a model that is mostly
# low-confidence has no well-defined surface to measure and reporting a
# per-residue RSA from it would dress a guess as a measurement.
MIN_GLOBAL_PLDDT = 70.0

# The model is served under the antigen's own accession, but that entry can
# annotate a different isolate from the RefSeq reference. Below this identity
# the two are not the same protein and the coordinates do not belong to the
# antigen, which is the floor the homologue tier applies to a template.
MIN_IDENTITY = 0.60

# A model has to place at least this many residues on the reference, the floor
# both the direct and the homologue tiers apply to a deposited entry. The
# database holds fragment models: the human rhinovirus A polyprotein's entry
# is 21 residues of a 2164-residue reference, which is not a surface.
MIN_MODELLED = 50


class PredictionUnavailable(st.StructureUnavailable):
    """No usable predicted model for this accession."""


@dataclass
class Prediction:
    """What the database says about one predicted model."""

    accession: str
    entry_id: str
    tool: str
    global_plddt: float
    sequence: str
    cif_url: str
    chain_id: str = "A"
    # Where the model sits in the entry, from ``uniprotStart``. Reported, not
    # used to number anything: the mmCIF numbers a model's residues from 1
    # whatever this says, so the numbering is read from the coordinates.
    start: int = 1
    version: int = 1
    fractions: Dict[str, float] = field(default_factory=dict)

    def describe(self) -> str:
        """The model's identity: its entry and the program that built it.

        The confidence is deliberately not folded in here. It belongs to the
        residues that were used, which is not known until the gate has run,
        and a single string carrying both reads as one number when it is two.
        """
        return f"{self.entry_id} ({self.tool})"


def _cache_path(cache_dir: Optional[Path], name: str) -> Optional[Path]:
    return None if cache_dir is None else Path(cache_dir) / name


def metadata(accession: str, *, cache_dir: Optional[Path] = None,
             timeout: int = 90,
             allow_network: bool = True) -> Prediction:
    """Look up the predicted model for an accession.

    Cached on disk under the accession, because the lookup is one request per
    antigen per run and the database is versioned: a cached answer is the
    model a previous run used, which is what reproducing that run needs.
    """
    path = _cache_path(cache_dir, f"alphafold_{accession}.json")
    payload = None
    if path is not None and path.exists() and path.stat().st_size > 32:
        try:
            payload = json.loads(path.read_text())
        except ValueError:
            payload = None                       # a truncated write: re-fetch
    if payload is None:
        if not allow_network:
            raise PredictionUnavailable(
                f"no cached predicted model for {accession} in {cache_dir} "
                "and the network is refused")
        try:
            payload = http.get(f"{API}/{accession}", timeout=timeout).json()
        except Exception as exc:                 # noqa: BLE001 - reported
            raise PredictionUnavailable(
                f"no predicted model for {accession} ({exc})") from exc
        if path is not None:
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".json.tmp")
            tmp.write_text(json.dumps(payload))
            tmp.replace(path)
    if not payload:
        raise PredictionUnavailable(f"no predicted model for {accession}")
    entry = payload[0]
    sequence = entry.get("uniprotSequence") or entry.get("sequence") or ""
    if not sequence:
        raise PredictionUnavailable(
            f"the predicted model for {accession} carries no sequence")
    try:
        global_plddt = float(entry.get("globalMetricValue"))
    except (TypeError, ValueError):
        global_plddt = float("nan")
    url = entry.get("cifUrl")
    if not url:
        raise PredictionUnavailable(
            f"the predicted model for {accession} offers no mmCIF")
    return Prediction(
        accession=accession,
        entry_id=str(entry.get("entryId") or entry.get("modelEntityId") or "?"),
        tool=str(entry.get("toolUsed") or "AlphaFold"),
        global_plddt=global_plddt,
        sequence=sequence,
        cif_url=str(url),
        chain_id=str(entry.get("chainId") or "A"),
        start=int(entry.get("uniprotStart") or 1),
        version=int(entry.get("latestVersion") or 1),
        fractions={
            k: float(entry.get(k) or 0.0) for k in
            ("fractionPlddtVeryLow", "fractionPlddtLow",
             "fractionPlddtConfident", "fractionPlddtVeryHigh")
        },
    )


def fetch_cif(pred: Prediction, *, cache_dir: Optional[Path] = None,
              timeout: int = 180, allow_network: bool = True) -> str:
    """The model's mmCIF text, cached under its versioned entry id."""
    path = _cache_path(cache_dir, f"{pred.entry_id}_v{pred.version}.cif")
    if path is not None and path.exists() and path.stat().st_size > 1000:
        return path.read_text()
    if not allow_network:
        raise PredictionUnavailable(
            f"{pred.entry_id} is not cached in {cache_dir} and the network "
            "is refused")
    text = http.get(pred.cif_url, timeout=timeout).text
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".cif.tmp")
        tmp.write_text(text)
        tmp.replace(path)
    return text


def _model_chain(cif_text: str,
                 chain_id: str) -> Tuple[str, List[str], str]:
    """The modelled chain's residue numbers, in order, with its sequence.

    The numbering is read from the coordinates and not computed from the
    metadata, because the two do not agree for a fragment. The database
    numbers a model's residues from 1 whatever its ``uniprotStart`` says: the
    human rhinovirus A entry starts at UniProt residue 1501 and its mmCIF
    numbers the same residues 1 to 21. Deriving the map from
    ``uniprotStart`` placed every one of them at a position that does not
    exist in the file, and the model was silently discarded as unmappable.
    """
    import io
    import warnings as _warnings

    with _warnings.catch_warnings():
        _warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser
        from Bio.PDB.Polypeptide import is_aa

        structure = MMCIFParser(QUIET=True).get_structure(
            "predicted", io.StringIO(cif_text))
        model = next(iter(structure))
        chain = next((c for c in model if c.id == chain_id), None)
        if chain is None:
            chain = next(iter(model), None)
        if chain is None:
            raise PredictionUnavailable("the predicted model holds no chain")
        numbers, codes = [], []
        for res in chain:
            if not is_aa(res, standard=True):
                continue
            numbers.append(str(res.id[1]))
            codes.append(st.THREE_TO_ONE.get(res.get_resname(), "X"))
    return chain.id, numbers, "".join(codes)


def _mapping(pred: Prediction, reference: str,
             cif_text: str) -> Dict[Tuple[str, str], int]:
    """Model residue numbers to reference positions.

    A predicted model carries no SIFTS cross-reference, so the map comes from
    the sequence. It is the sequence of the coordinates that is aligned, read
    back out of the file, rather than the sequence the metadata reports: those
    two can differ, and the one that has to be placed correctly is the one
    that was built.

    Where the entry annotates a different isolate from the RefSeq reference --
    twelve of the thirty-seven catalogued antigens do -- the same pairwise
    alignment the other structural tiers use carries it into the reference
    frame, so a predicted track is never placed at positions it does not
    belong to.
    """
    chain_id, numbers, model_seq = _model_chain(cif_text, pred.chain_id)
    if not numbers:
        raise PredictionUnavailable(
            f"the predicted model for {pred.accession} holds no amino acid "
            "residue")
    if model_seq == reference:
        pairs = {i: i for i in range(1, len(model_seq) + 1)}
    else:
        from .align import coordinate_map
        # coordinate_map's first argument is the reference, and
        # to_reference[i - 1] is the reference position aligned to position i
        # of the second sequence, or 0 for an insertion with no counterpart.
        cmap = coordinate_map(reference, model_seq)
        pairs = {i: int(ref) for i, ref
                 in enumerate(cmap.to_reference, start=1) if ref > 0}
        if not pairs:
            raise PredictionUnavailable(
                f"no residue of the predicted model for {pred.accession} "
                "aligns to the reference")
        if cmap.identity < MIN_IDENTITY:
            # The accession is the antigen's own, so a low identity here means
            # the entry annotates a different isolate far enough from the
            # reference that its coordinates are not the antigen's. The
            # homologue tier refuses a template on the same grounds.
            raise PredictionUnavailable(
                f"the predicted model for {pred.accession} is "
                f"{cmap.identity:.1%} identical to the reference over "
                f"{cmap.aligned_positions} aligned positions, below the floor "
                f"of {MIN_IDENTITY:.0%}")
    if len(pairs) < MIN_MODELLED:
        raise PredictionUnavailable(
            f"the predicted model for {pred.accession} places only "
            f"{len(pairs)} residue(s) on a reference of {len(reference)}, "
            f"below the floor of {MIN_MODELLED} that a deposited entry has "
            "to clear")
    return {(chain_id, numbers[i - 1]): ref for i, ref in pairs.items()}


def track(accession: str, reference: str, *,
          expected_chains: Optional[int] = None,
          min_plddt: float = MIN_PLDDT,
          min_global_plddt: float = MIN_GLOBAL_PLDDT,
          cache_dir: Optional[Path] = None,
          allow_network: bool = True) -> st.StructureTrack:
    """Exposure from the predicted model, in the reference's numbering.

    Residues below ``min_plddt`` are marked unmodelled, so they fall back to
    propensity rather than contributing a value the model does not support.
    The surface calculation itself is the same code a deposited entry goes
    through, so the two cannot drift apart.
    """
    pred = metadata(accession, cache_dir=cache_dir, allow_network=allow_network)
    if not (pred.global_plddt >= min_global_plddt):
        raise PredictionUnavailable(
            f"the predicted model for {accession} has a mean pLDDT of "
            f"{pred.global_plddt:.1f}, below the floor of "
            f"{min_global_plddt:.0f}; it has no well-defined surface to "
            "measure")
    cif = fetch_cif(pred, cache_dir=cache_dir, allow_network=allow_network)
    record = st.StructureRecord(
        pdb_id=pred.entry_id, uniprot=accession, title=pred.describe(),
        method="predicted model", resolution=None, conformation="unknown",
        expected_chains=expected_chains, predicted=pred.describe(),
        model_plddt=pred.global_plddt,
    )
    result = st.compute_tracks(cif, accession, len(reference), record=record,
                               mapping=_mapping(pred, reference, cif))
    # pLDDT rides in the B-factor column. Gate on it after the surface has
    # been computed, not before, because a low-confidence neighbour still
    # occludes its surroundings in the model that was built: dropping those
    # atoms first would report the remaining residues as more exposed than
    # the model says they are.
    plddt = result.bfactor
    weak = result.modelled & ~(plddt >= min_plddt)
    if weak.any():
        result.rsa[weak] = np.nan
        result.protrusion[weak] = np.nan
        result.modelled[weak] = False
    if not result.modelled.any():
        raise PredictionUnavailable(
            f"no residue of the predicted model for {accession} reaches "
            f"pLDDT {min_plddt:.0f}")
    record.n_modelled = int(result.modelled.sum())
    idx = np.flatnonzero(result.modelled)
    record.coverage = (int(idx[0]) + 1, int(idx[-1]) + 1)
    record.min_plddt = float(min_plddt)
    record.mean_plddt = float(np.nanmean(plddt[result.modelled]))
    return result
