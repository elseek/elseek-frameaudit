# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Does a substituted exposure track agree with the one it replaces?

Two of the three structural tiers put coordinates in place of coordinates the
antigen does not have: a close relative's entry, or a model a program built.
Neither may ship on the strength of being available. The question each has to
answer first is quantitative -- how far does the exposure read off the
substitute depart from the exposure read off the antigen's own structure --
and it is answerable, because every antigen that has a deposited structure can
also be given a substituted one and the two tracks compared residue by
residue.

This module runs that comparison from the shipped code paths rather than from
a copy of them, and the CLI exposes it as ``episieve calibrate``, so the
figures quoted in ``docs/BENCHMARK.md`` can be reproduced and challenged
rather than taken on trust.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

# Reference bands from the transfer calibration, for reading a figure against.
BAND_SAME_STATE = 0.940
BAND_TRANSFER = 0.738
BAND_OTHER_STATE = 0.684

# The burial split: a contact radius, and the sequence separation that divides
# a partner near in sequence from one far from it.
CONTACT_RADIUS = 10.0
SEQUENCE_GAP = 30

MIN_SHARED = 30


def rankdata(values: Sequence[float]) -> np.ndarray:
    """Ranks with ties averaged.

    ``argsort(argsort(x))`` is not this function. It hands every element a
    distinct rank and settles ties by position in the array, which turns an
    arbitrary input order into signal. Burial counts are small integers and
    chain counts smaller still, so most of their comparisons are ties: ranking
    them that way reports a correlation that depends on the order the antigens
    were listed in. The averaged rank is the definition Spearman's coefficient
    is stated for.
    """
    arr = np.asarray(values, dtype=float)
    order = np.argsort(arr, kind="mergesort")
    ranks = np.empty(len(arr), dtype=float)
    i = 0
    while i < len(arr):
        j = i
        while j + 1 < len(arr) and arr[order[j + 1]] == arr[order[i]]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return ranks


def pearson(a: Sequence[float], b: Sequence[float]) -> float:
    """Pearson's product-moment correlation, NaN where either has no spread."""
    x = np.asarray(a, dtype=float) - np.mean(a)
    y = np.asarray(b, dtype=float) - np.mean(b)
    den = float(np.sqrt((x * x).sum() * (y * y).sum()))
    return float((x * y).sum() / den) if den else float("nan")


def spearman(a: Sequence[float], b: Sequence[float]) -> float:
    """Spearman's rank correlation, ties averaged.

    Returns NaN where either input has no spread, because a constant has no
    ranking to correlate and a zero denominator would otherwise be reported
    as a number.
    """
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


@dataclass
class Agreement:
    """One antigen's comparison of a substituted track against its own."""

    antigen: str
    accession: str
    pdb_id: str
    chains: int
    expected_chains: Optional[int]
    conformation: str
    shared: int
    rho: float
    shared_gated: int
    rho_gated: float
    mean_plddt: float
    model_plddt: float

    @property
    def kept(self) -> float:
        """Fraction of the shared residues the confidence floor keeps."""
        return self.shared_gated / self.shared if self.shared else 0.0


@dataclass
class Burial:
    """Burial agreement split by how far a partner lies in sequence.

    A confidence score written per residue reports how well that residue sits
    among its sequence neighbours. It does not report how two domains sit
    against each other, and a surface depends on that. Splitting the contacts
    that bury a residue by sequence separation measures the two separately:
    a model with the local fold right and the packing wrong agrees on the near
    partners and not on the far ones.
    """

    antigen: str
    shared: int
    rho_rsa: float
    rho_near: float
    rho_far: float

    @property
    def gap(self) -> float:
        """How far the distant partners fall behind the near ones."""
        return self.rho_near - self.rho_far


def _positions(cif_text: str, mapping: Dict[Tuple[str, str], int],
               length: int) -> Dict[int, List[np.ndarray]]:
    """Side-chain centroids per reference position, from an explicit mapping.

    :func:`episieve.structure.residue_geometry` reads its mapping through
    SIFTS, which a predicted model has no entry in, so the caller supplies the
    mapping the predicted tier built for itself.
    """
    import io
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.PDB.MMCIFParser import MMCIFParser
        from Bio.PDB.Polypeptide import is_aa

        structure = MMCIFParser(QUIET=True).get_structure("x",
                                                          io.StringIO(cif_text))
        out: Dict[int, List[np.ndarray]] = {}
        for chain in next(iter(structure)):
            for res in chain:
                if not is_aa(res, standard=True):
                    continue
                ref = mapping.get((chain.id, str(res.id[1])))
                if ref is None or not 1 <= ref <= length:
                    continue
                heavy = np.array([a.coord for a in res if a.element != "H"])
                if len(heavy):
                    out.setdefault(ref, []).append(heavy.mean(axis=0))
    return out


def split_burial(positions: Dict[int, List[np.ndarray]], length: int,
                 *, radius: float = CONTACT_RADIUS,
                 gap: int = SEQUENCE_GAP):
    """Count each residue's contacts, split by sequence separation.

    One copy per position is used, the first, so that the count describes the
    chain and not the number of copies the file happens to hold.
    """
    present = sorted(k for k, v in positions.items() if v)
    near = np.zeros(length)
    far = np.zeros(length)
    have = np.zeros(length, dtype=bool)
    if not present:
        return near, far, have
    xyz = np.array([positions[k][0] for k in present])
    pos = np.array(present)
    dist = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    close = (dist < radius) & (dist > 0)
    sep = np.abs(pos[:, None] - pos[None, :])
    for row, p in enumerate(pos):
        near[p - 1] = float((close[row] & (sep[row] <= gap)).sum())
        far[p - 1] = float((close[row] & (sep[row] > gap)).sum())
        have[p - 1] = True
    return near, far, have


def chain_correlation(rows: Iterable[Agreement]) -> Tuple[float, float, int]:
    """Does a chain's agreement fall as its entry holds more copies of it?

    The monomer artefact of a predicted model has a direction: the antigens
    whose measured surface is most shaped by assembly should agree least. The
    number of copies in the deposited entry is a proxy for that, and a proxy
    that fails where the deposited coordinates are not the biological unit, so
    the coefficient is reported and not relied upon alone.
    """
    rows = [r for r in rows if r.shared]
    if len(rows) < 3:
        return float("nan"), float("nan"), len(rows)
    copies = [r.chains for r in rows]
    gated = [r.rho_gated for r in rows]
    ok = [i for i, v in enumerate(gated) if not np.isnan(v)]
    rho_g = (spearman([copies[i] for i in ok], [gated[i] for i in ok])
             if len(ok) >= 3 else float("nan"))
    return spearman(copies, [r.rho for r in rows]), rho_g, len(rows)


def run_for(virus, antigen, *, cache_dir: Optional[Path] = None,
            retmax: int = 400):
    """The antigen's own pipeline run, with the terms the comparison ignores off.

    Exposed because a run is the expensive part: both comparisons below take
    one, and a caller measuring both should pay for it once.
    """
    from . import pipeline as pipeline_mod

    return pipeline_mod.run_antigen(virus, antigen, pipeline_mod.RunConfig(
        cache_dir=cache_dir, retmax=retmax, use_selfsim=False,
        use_developability=False))


def agreement(virus, antigen, *, cache_dir: Optional[Path] = None,
              retmax: int = 400, min_plddt: float = 70.0,
              run=None) -> Agreement:
    """Compare a predicted exposure track against the antigen's own.

    Raises :class:`ValueError` with the reason when the comparison cannot be
    made: no deposited structure to referee it, no usable model, or too few
    residues in common to rank.
    """
    from . import catalog as catalog_mod
    from . import predicted as predicted_mod

    name = f"{virus.key}/{antigen.gene}"
    accession = catalog_mod.uniprot_for(virus, antigen)
    if not accession:
        raise ValueError(f"{name}: no UniProt accession")
    if run is None:
        run = run_for(virus, antigen, cache_dir=cache_dir,
                      retmax=retmax)
    own = run.structure
    if own is None or own.record.tier != "direct":
        # Only an antigen with its own deposited coordinates can referee. A
        # record re-numbered through the antigen's own entry is such a case:
        # the coordinates are the antigen's, and only the residue numbers came
        # through an alignment.
        raise ValueError(f"{name}: no deposited structure of its own")
    reference = run.profiles.sequence
    raw = predicted_mod.track(accession, reference, cache_dir=cache_dir,
                              min_plddt=0.0, min_global_plddt=0.0)
    gated = predicted_mod.track(accession, reference, cache_dir=cache_dir,
                                min_plddt=min_plddt, min_global_plddt=0.0)
    shared = own.modelled & raw.modelled
    if int(shared.sum()) < MIN_SHARED:
        raise ValueError(f"{name}: only {int(shared.sum())} shared residues")
    conf = own.modelled & gated.modelled
    return Agreement(
        antigen=name, accession=accession, pdb_id=own.record.pdb_id,
        chains=len(own.record.target_chains),
        expected_chains=own.record.expected_chains,
        conformation=own.record.conformation,
        shared=int(shared.sum()),
        rho=spearman(own.rsa[shared], raw.rsa[shared]),
        shared_gated=int(conf.sum()),
        rho_gated=(spearman(own.rsa[conf], gated.rsa[conf])
                   if int(conf.sum()) >= MIN_SHARED else float("nan")),
        mean_plddt=gated.record.mean_plddt or float("nan"),
        model_plddt=raw.record.mean_plddt or float("nan"))


def burial(virus, antigen, *, cache_dir: Optional[Path] = None,
           retmax: int = 400, run=None) -> Burial:
    """Split the agreement by how far a burying partner lies in sequence."""
    from . import catalog as catalog_mod
    from . import predicted as predicted_mod
    from . import structure as structure_mod

    name = f"{virus.key}/{antigen.gene}"
    accession = catalog_mod.uniprot_for(virus, antigen)
    if not accession:
        raise ValueError(f"{name}: no UniProt accession")
    if run is None:
        run = run_for(virus, antigen, cache_dir=cache_dir,
                      retmax=retmax)
    own = run.structure
    if own is None or own.record.tier != "direct":
        raise ValueError(f"{name}: no deposited structure of its own")
    reference = run.profiles.sequence
    cif = structure_mod.fetch_cif(own.record.pdb_id, cache_dir)
    own_pos = _positions(
        cif,
        structure_mod.residue_map(cif, own.record.uniprot,
                                  homology=own.record.homology),
        len(reference))
    pred = predicted_mod.metadata(accession, cache_dir=cache_dir)
    model_cif = predicted_mod.fetch_cif(pred, cache_dir=cache_dir)
    # Both mappings key on (chain id, residue number as written in the file).
    model_pos = _positions(
        model_cif, predicted_mod._mapping(pred, reference, model_cif),
        len(reference))
    near_e, far_e, have_e = split_burial(own_pos, len(reference))
    near_m, far_m, have_m = split_burial(model_pos, len(reference))
    both = have_e & have_m
    if int(both.sum()) < MIN_SHARED:
        raise ValueError(f"{name}: only {int(both.sum())} shared residues")
    raw = predicted_mod.track(accession, reference, cache_dir=cache_dir,
                              min_plddt=0.0, min_global_plddt=0.0)
    rsa_both = own.modelled & raw.modelled
    return Burial(
        antigen=name, shared=int(both.sum()),
        rho_rsa=spearman(own.rsa[rsa_both], raw.rsa[rsa_both]),
        rho_near=spearman(near_e[both], near_m[both]),
        rho_far=spearman(far_e[both], far_m[both]))


# The curated relative pairs the transfer tier is calibrated on: an accession
# whose structure is read, the accession it is read into, and the kind of
# relationship. Both members have their own deposited entry, so the transferred
# track can be scored against a measured one. Three bands are represented
# deliberately -- near-identical isolates, subgroup or serotype relatives, and
# genus-level relatives -- because the question is whether agreement tracks
# identity, and a list drawn from one band could not answer it.
TRANSFER_PAIRS: Tuple[Tuple[str, str, str], ...] = (
    ("P03452", "P18875", "influenza A H3 HA"),
    ("P03452", "A4U7A6", "influenza A H3 HA"),
    ("P03420", "P11209", "RSV A F"),
    ("P03420", "P12568", "RSV A F"),
    ("Q6WB98", "Q6W8S4", "hMPV F"),
    ("Q6WB98", "C6F474", "hMPV F"),
    ("P03474", "R4KV67", "influenza B NA"),
    ("P03474", "P27907", "influenza B NA"),
    ("P03420", "P13843", "RSV F, subgroup A vs B"),
    ("P0DTC2", "P59594", "SARS-CoV-2 vs SARS-CoV S"),
    ("P33469", "Q5MQC6", "betacoronavirus N"),
    ("P36334", "Q5MQD0", "betacoronavirus S"),
    ("P15423", "Q6Q1S2", "alphacoronavirus S"),
    ("P03452", "P03435", "influenza A HA, H3 vs H1"),
    ("P03418", "Q6WBA1", "pneumovirus N"),
    ("P0DTC9", "P33469", "betacoronavirus N"),
    ("P03420", "Q6WB98", "pneumovirus F"),
    ("P0DTC2", "P36334", "betacoronavirus S"),
    ("P03474", "P03468", "influenza NA, B vs A"),
    ("P03452", "P03460", "influenza HA, A vs B"),
)

# The same-accession control: two deposited entries of one protein, which puts
# a ceiling on what any substitution could reach and separates conformational
# state from sequence divergence as a source of disagreement.
CONTROL_ACCESSIONS: Tuple[str, ...] = (
    "P0DTC2", "P03452", "P03420", "Q6WB98", "P03460", "P03474",
    "P0DTC9", "P36334", "Q5MQD0", "P15423",
)
CONTROL_ENTRIES_PER_ACCESSION = 4
CONTROL_MIN_COVERAGE = 150


@dataclass
class PairAgreement:
    """Two exposure tracks of one protein frame, compared.

    Used for both halves of the transfer calibration: a relative's structure
    read into the antigen's numbering against the antigen's own, and two
    entries of one accession against each other.
    """

    label: str
    source: str
    target: str
    source_pdb: str
    target_pdb: str
    identity: float
    compared: int
    same_state: bool
    same_assembly: bool
    rho: float
    exposed_agreement: float
    mae: float
    rho_protrusion: float = float("nan")


def _native(accession: str, cache_dir: Optional[Path], cache: Dict):
    """A directly measured track for an accession, in its own numbering."""
    from . import structure as structure_mod
    from . import transfer as transfer_mod

    if accession not in cache:
        seq = transfer_mod.fetch_sequence(accession, cache_dir)
        record = structure_mod.select_structure(accession)
        cif = structure_mod.fetch_cif(record.pdb_id, cache_dir)
        track = structure_mod.compute_tracks(cif, accession, len(seq),
                                             record=record)
        cache[accession] = (seq, cif, record, track)
    return cache[accession]


def _compare_tracks(label, source, target, rec_a, track_a, rec_b, track_b,
                    identity: float) -> PairAgreement:
    from . import structure as structure_mod

    both = track_a.modelled & track_b.modelled
    if int(both.sum()) < MIN_SHARED:
        raise ValueError(f"{label}: only {int(both.sum())} residues in common")
    a, b = track_a.rsa[both], track_b.rsa[both]
    cut = structure_mod.RSA_EXPOSED
    pa, pb = track_a.protrusion[both], track_b.protrusion[both]
    finite = np.isfinite(pa) & np.isfinite(pb)
    return PairAgreement(
        label=label, source=source, target=target,
        source_pdb=rec_a.pdb_id, target_pdb=rec_b.pdb_id,
        identity=identity, compared=int(both.sum()),
        same_state=rec_a.conformation == rec_b.conformation,
        same_assembly=len(rec_a.target_chains) == len(rec_b.target_chains),
        rho=spearman(a, b),
        exposed_agreement=float(((a >= cut) == (b >= cut)).mean()),
        mae=float(np.abs(a - b).mean()),
        rho_protrusion=(spearman(pa[finite], pb[finite])
                        if int(finite.sum()) > MIN_SHARED else float("nan")))


def transfer_agreement(source: str, target: str, label: str, *,
                       cache_dir: Optional[Path] = None,
                       cache: Optional[Dict] = None) -> PairAgreement:
    """Score a relative's structure, read into the target's numbering.

    The transfer runs through :func:`episieve.transfer.align` and
    :func:`episieve.structure.compute_tracks`, the code the tier itself uses,
    so the figure describes what ships.
    """
    from . import structure as structure_mod
    from . import transfer as transfer_mod

    cache = {} if cache is None else cache
    seq_s, cif_s, rec_s, _ = _native(source, cache_dir, cache)
    seq_t, _, rec_t, track_t = _native(target, cache_dir, cache)
    homology = transfer_mod.align(seq_t, seq_s, source)
    substituted_record = structure_mod.StructureRecord(
        pdb_id=rec_s.pdb_id, uniprot=target, title=rec_s.title,
        method=rec_s.method, resolution=rec_s.resolution,
        conformation=rec_s.conformation, homology=homology)
    substituted = structure_mod.compute_tracks(
        cif_s, target, len(seq_t), record=substituted_record,
        homology=homology)
    return _compare_tracks(label, source, target, substituted_record,
                           substituted, rec_t, track_t, homology.identity)


def control_pairs(accession: str, *, cache_dir: Optional[Path] = None,
                  entries: int = CONTROL_ENTRIES_PER_ACCESSION,
                  min_coverage: int = CONTROL_MIN_COVERAGE
                  ) -> List[PairAgreement]:
    """Every pair of deposited entries of one accession, compared.

    This is the ceiling: if two experiments of the same protein disagree, no
    substitution can do better, and splitting the pairs by conformational
    state says how much of the disagreement is state rather than method.
    """
    from . import structure as structure_mod
    from . import transfer as transfer_mod

    seq = transfer_mod.fetch_sequence(accession, cache_dir)
    found = [e for e in structure_mod.list_structures(accession)
             if int(e["coverage"]) >= min_coverage][:entries]
    tracks = []
    for entry in found:
        pdb_id = str(entry["pdb_id"])
        try:
            cif = structure_mod.fetch_cif(pdb_id, cache_dir)
            meta = structure_mod._entry_metadata(pdb_id)
            record = structure_mod.StructureRecord(
                pdb_id=pdb_id, uniprot=accession, title=str(meta["title"]),
                method="deposited", resolution=None,
                conformation=structure_mod.classify_conformation(
                    str(meta["title"]), str(meta["publication"])))
            tracks.append((record, structure_mod.compute_tracks(
                cif, accession, len(seq), record=record)))
        except Exception:
            # One unreadable entry must not cost the accession its other
            # pairs; the count of pairs compared is reported with the median.
            continue
    out: List[PairAgreement] = []
    for i in range(len(tracks)):
        for j in range(i + 1, len(tracks)):
            (rec_a, track_a), (rec_b, track_b) = tracks[i], tracks[j]
            try:
                out.append(_compare_tracks(
                    f"{accession} {rec_a.pdb_id}/{rec_b.pdb_id}",
                    accession, accession, rec_a, track_a, rec_b, track_b, 1.0))
            except ValueError:
                continue
    return out
