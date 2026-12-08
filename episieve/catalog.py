# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Curated catalogue of respiratory viruses and their antigenic proteins.

Maps each virus to the proteins worth screening, anchors every protein to a
RefSeq reference accession (the coordinate frame for conservation mapping and
reporting), and supplies the Entrez search terms used to harvest homologues.

All reference accessions were taken from the corresponding NCBI RefSeq
reference genome and verified against NCBI protein records. ``role`` marks the
immunological relevance of each protein:

``surface``   : surface-exposed glycoprotein, the primary neutralising-antibody
                and vaccine target (e.g. influenza HA, SARS-CoV-2 S, RSV F).
``internal``  : abundant internal protein, a common target for T-cell responses
                and serodiagnosis (e.g. nucleoprotein).
``accessory`` : other structural protein of secondary interest.

Taxon identifiers are given at the level most useful for sequence harvesting.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Dict, List, Optional, Tuple


@dataclass(frozen=True)
class Antigen:
    gene: str
    name: str
    reference: str
    role: str
    search_terms: List[str] = field(default_factory=list)
    note: str = ""
    # Number of copies of this chain in the biological assembly, taken from
    # the first clause of the antigen's UniProt SUBUNIT annotation and entered
    # only where that clause names a definite homo-oligomer. Used to choose
    # between deposited entries of equal coverage: the transfer calibration
    # found that oligomeric assembly and conformational state dominate the
    # error in a measured exposure track, so an entry whose asymmetric unit
    # already holds the biological oligomer needs no symmetry expansion and
    # buries the interfaces that are buried on the virion. Left None wherever
    # UniProt states a homomultimer, a homooligomer or a range of
    # stoichiometries rather than one number -- the nucleoproteins, matrix
    # proteins and the attachment protein G among them -- because guessing one
    # there would make the selector confident about something unmeasured.
    oligomer: Optional[int] = None
    # The 1-based inclusive span of the reference that is displayed on the
    # virion, where the curated UniProt topology answers a different question.
    # A "Topological domain: Cytoplasmic" feature places a residue in the
    # cytosol of the infected cell, which for an enveloped virus's spike is
    # also the inside of the particle -- but for a picornavirus structural
    # polyprotein it is not: the whole precursor is cytosolic during
    # replication, while the mature capsid proteins cleaved out of it form the
    # exterior of the virion. Taken literally the annotation leaves such a
    # precursor with no accessible residue at all. Where this is set it is
    # passed as the ectodomain and the feature table is not consulted, so
    # positions stay in the reference's own frame and only the accessibility
    # mask changes.
    surface_span: Optional[Tuple[int, int]] = None


@dataclass(frozen=True)
class Virus:
    key: str
    name: str
    organism: str
    taxid: int
    family: str
    antigens: List[Antigen]

    def antigen(self, gene: str) -> Optional[Antigen]:
        for a in self.antigens:
            if a.gene.lower() == gene.lower():
                return a
        return None

    def surface_antigens(self) -> List[Antigen]:
        return [a for a in self.antigens if a.role == "surface"]


def _flu_ha(name: str) -> List[str]:
    return ["hemagglutinin", "haemagglutinin", "HA"]


VIRUSES: Dict[str, Virus] = {
    "sars2": Virus(
        key="sars2", name="SARS-CoV-2", family="Coronaviridae",
        organism="Severe acute respiratory syndrome coronavirus 2", taxid=2697049,
        antigens=[
            Antigen("S", "Spike glycoprotein", "YP_009724390.1", "surface",
                    ["surface glycoprotein", "spike glycoprotein", "spike protein", "S protein"],
                    "Primary neutralising target; RBD + NTD carry most neutralising epitopes."),
            Antigen("N", "Nucleocapsid phosphoprotein", "YP_009724397.2", "internal",
                    ["nucleocapsid phosphoprotein", "nucleocapsid protein", "N protein"],
                    "Abundant; dominant serodiagnostic and T-cell antigen."),
            Antigen("M", "Membrane glycoprotein", "YP_009724393.1", "accessory",
                    ["membrane glycoprotein", "membrane protein", "M protein"]),
            Antigen("E", "Envelope protein", "YP_009724392.1", "accessory",
                    ["envelope protein", "E protein"]),
        ],
    ),
    "flua": Virus(
        key="flua", name="Influenza A virus", family="Orthomyxoviridae",
        organism="Influenza A virus", taxid=11320,
        antigens=[
            Antigen("HA", "Hemagglutinin", "NP_040980.1", "surface", _flu_ha("A"),
                    "Immunodominant; antigenic drift concentrates in the HA1 head."),
            Antigen("NA", "Neuraminidase", "NP_040981.1", "surface",
                    ["neuraminidase", "NA"],
                    "Second surface antigen; basis of NA-inhibition immunity."),
            Antigen("NP", "Nucleoprotein", "NP_040982.1", "internal",
                    ["nucleoprotein", "NP"],
                    "Conserved internal antigen; major CD8 T-cell target."),
            Antigen("M1", "Matrix protein 1", "NP_040978.1", "internal",
                    ["matrix protein 1", "matrix protein M1", "M1"]),
            Antigen("M2", "Matrix protein 2 (ion channel)", "NP_040979.2", "surface",
                    ["matrix protein 2", "M2"],
                    "M2e ectodomain is a conserved, broadly protective epitope."),
        ],
    ),
    "flub": Virus(
        key="flub", name="Influenza B virus", family="Orthomyxoviridae",
        organism="Influenza B virus", taxid=11520,
        antigens=[
            Antigen("HA", "Hemagglutinin", "NP_056660.1", "surface", _flu_ha("B")),
            Antigen("NA", "Neuraminidase", "NP_056663.1", "surface", ["neuraminidase", "NA"]),
            Antigen("NP", "Nucleoprotein", "NP_056661.1", "internal", ["nucleoprotein", "NP"]),
            Antigen("M1", "Matrix protein 1", "NP_056664.1", "internal",
                    ["matrix protein 1", "matrix protein M1", "M1"]),
        ],
    ),
    "rsv": Virus(
        key="rsv", name="Respiratory syncytial virus (subgroup A)", family="Pneumoviridae",
        organism="Human respiratory syncytial virus A", taxid=208893,
        antigens=[
            Antigen("F", "Fusion glycoprotein", "YP_009518857.1", "surface",
                    ["fusion glycoprotein", "fusion protein", "F protein"],
                    "Prefusion F is the target of the licensed RSV vaccines."),
            Antigen("G", "Attachment glycoprotein", "YP_009518856.1", "surface",
                    ["attachment glycoprotein", "glycoprotein G", "G protein"],
                    "Central conserved domain is a cross-protective epitope."),
            Antigen("N", "Nucleoprotein", "YP_009518852.1", "internal",
                    ["nucleoprotein", "N protein"]),
        ],
    ),
    "hmpv": Virus(
        key="hmpv", name="Human metapneumovirus", family="Pneumoviridae",
        organism="human metapneumovirus", taxid=162145,
        antigens=[
            Antigen("F", "Fusion protein", "YP_009513268.1", "surface",
                    ["fusion protein", "fusion glycoprotein", "F protein"],
                    "Principal neutralising antigen; cross-reacts across hMPV lineages."),
            Antigen("G", "Attachment glycoprotein", "YP_009513272.1", "surface",
                    ["attachment glycoprotein", "glycoprotein G", "G protein"]),
            Antigen("N", "Nucleoprotein", "YP_009513265.1", "internal",
                    ["nucleoprotein", "N protein"]),
        ],
    ),
    "piv1": Virus(
        key="piv1", name="Human parainfluenza virus 1", family="Paramyxoviridae",
        organism="Human respirovirus 1", taxid=12730,
        antigens=[
            Antigen("F", "Fusion glycoprotein", "NP_604440.1", "surface",
                    ["fusion glycoprotein", "F glycoprotein", "fusion protein"]),
            Antigen("HN", "Hemagglutinin-neuraminidase", "NP_604441.1", "surface",
                    ["hemagglutinin-neuraminidase", "HN glycoprotein", "HN"]),
        ],
    ),
    "piv2": Virus(
        key="piv2", name="Human parainfluenza virus 2", family="Paramyxoviridae",
        organism="Human rubulavirus 2", taxid=11212,
        antigens=[
            Antigen("F", "Fusion protein", "NP_598404.1", "surface",
                    ["fusion protein", "fusion glycoprotein"]),
            Antigen("HN", "Hemagglutinin-neuraminidase", "NP_598405.1", "surface",
                    ["hemagglutinin-neuraminidase", "HN"]),
        ],
    ),
    "piv3": Virus(
        key="piv3", name="Human parainfluenza virus 3", family="Paramyxoviridae",
        organism="Human respirovirus 3", taxid=11216,
        antigens=[
            Antigen("F", "Fusion protein", "NP_067151.1", "surface",
                    ["fusion protein", "fusion glycoprotein"]),
            Antigen("HN", "Hemagglutinin-neuraminidase", "NP_067152.1", "surface",
                    ["hemagglutinin-neuraminidase", "HN"]),
        ],
    ),
    "hcov_229e": Virus(
        key="hcov_229e", name="Human coronavirus 229E", family="Coronaviridae",
        organism="Human coronavirus 229E", taxid=11137,
        antigens=[
            Antigen("S", "Spike glycoprotein", "NP_073551.1", "surface",
                    ["surface glycoprotein", "spike protein", "spike glycoprotein"]),
            Antigen("N", "Nucleocapsid protein", "NP_073556.1", "internal",
                    ["nucleocapsid protein", "N protein"]),
        ],
    ),
    "hcov_oc43": Virus(
        key="hcov_oc43", name="Human coronavirus OC43", family="Coronaviridae",
        organism="Human coronavirus OC43", taxid=31631,
        antigens=[
            Antigen("S", "Spike glycoprotein", "YP_009555241.1", "surface",
                    ["spike surface glycoprotein", "spike glycoprotein", "spike protein"]),
            Antigen("N", "Nucleocapsid protein", "YP_009555245.1", "internal",
                    ["nucleocapsid protein", "N protein"]),
        ],
    ),
    "hcov_nl63": Virus(
        key="hcov_nl63", name="Human coronavirus NL63", family="Coronaviridae",
        organism="Human coronavirus NL63", taxid=277944,
        antigens=[
            Antigen("S", "Spike glycoprotein", "YP_003767.1", "surface",
                    ["spike protein", "spike glycoprotein", "surface glycoprotein"]),
            Antigen("N", "Nucleocapsid protein", "YP_003771.1", "internal",
                    ["nucleocapsid protein", "N protein"]),
        ],
    ),
    "hcov_hku1": Virus(
        key="hcov_hku1", name="Human coronavirus HKU1", family="Coronaviridae",
        organism="Human coronavirus HKU1", taxid=290028,
        antigens=[
            Antigen("S", "Spike glycoprotein", "YP_173238.1", "surface",
                    ["spike glycoprotein", "spike protein", "surface glycoprotein"]),
            Antigen("N", "Nucleocapsid phosphoprotein", "YP_173242.1", "internal",
                    ["nucleocapsid phosphoprotein", "nucleocapsid protein", "N protein"]),
        ],
    ),
    "hadv_c": Virus(
        key="hadv_c", name="Human adenovirus C", family="Adenoviridae",
        organism="Human mastadenovirus C", taxid=129951,
        antigens=[
            Antigen("hexon", "Hexon (major capsid)", "NP_040525.1", "surface",
                    ["hexon"],
                    "Hypervariable loops HVR1-7 define serotype-specific epitopes."),
            Antigen("penton", "Penton base", "NP_040521.1", "surface", ["penton base", "penton"]),
            Antigen("fiber", "Fiber", "NP_040533.1", "surface", ["fiber protein", "fiber"],
                    "Knob domain mediates receptor binding and carries neutralising epitopes."),
        ],
    ),
    "rva": Virus(
        key="rva", name="Rhinovirus A", family="Picornaviridae",
        organism="rhinovirus A", taxid=147711,
        antigens=[
            Antigen("polyprotein", "Genome polyprotein (VP1-VP4 capsid)", "NP_042288.1", "surface",
                    ["genome polyprotein", "polyprotein"],
                    "Capsid VP1 (within the polyprotein) carries the dominant neutralising epitopes.",
                    # VP2 70-336, VP3 337-568 and VP1 569-866 of P07210 build
                    # the icosahedral shell and are the only part of the
                    # precursor an antibody can reach; VP4 (2-69) lines the
                    # inner surface and 867-2164 are the non-structural
                    # proteins, which never appear on a particle.
                    surface_span=(70, 866)),
        ],
    ),
}


# UniProtKB accessions for the catalogue antigens, used to read curated
# membrane-topology features (signal peptide, transmembrane helix,
# extracellular/cytoplasmic domains) instead of guessing them from hydropathy.
# Each was resolved by searching UniProt for the organism and protein name and
# retained only when the entry describes the same protein of the same virus;
# entries absent here fall back to the hydropathy heuristic.
#
# An entry is not required to be identical to the RefSeq reference, and twelve
# of these are not: UniProt and RefSeq often annotate different isolates, with
# identities here between 0.961 and 0.999. What is required is that the
# difference be handled rather than assumed away. Both tiers that read these
# entries align the entry to the reference and transfer coordinates through
# that alignment -- topology for its feature table, structure for its SIFTS
# map -- because eleven of the twelve coincide in numbering while influenza A
# haemagglutinin's P03452 is one residue shorter than its reference, with the
# deletion at reference position 145, and so displaces 421 of 566 positions.
UNIPROT_ACCESSIONS: Dict[str, str] = {
    "sars2/S": "P0DTC2", "sars2/N": "P0DTC9", "sars2/M": "P0DTC5", "sars2/E": "P0DTC4",
    "flua/HA": "P03452", "flua/NA": "P03468", "flua/NP": "P03466",
    "flua/M1": "P05777", "flua/M2": "P06821",
    "flub/HA": "P03460", "flub/NA": "P03474", "flub/NP": "P04665", "flub/M1": "P03489",
    "rsv/F": "P03420", "rsv/G": "P03423", "rsv/N": "P03418",
    "hmpv/F": "Q6WB98", "hmpv/N": "Q6WBA1", "hmpv/G": "Q8QN55",
    "piv1/F": "F1SWG6", "piv1/HN": "F1SWG5",
    "piv2/F": "Q4R4G5", "piv2/HN": "Q4R4G4",
    "piv3/F": "A0A220QKJ4", "piv3/HN": "O89237",
    "hcov_229e/S": "P15423", "hcov_229e/N": "P15130",
    "hcov_oc43/S": "P36334", "hcov_oc43/N": "P33469",
    "hcov_nl63/S": "Q6Q1S2", "hcov_nl63/N": "Q6Q1R8",
    "hcov_hku1/S": "Q5MQD0", "hcov_hku1/N": "Q5MQC6",
    "hadv_c/hexon": "P03277", "hadv_c/penton": "P03276",
    "hadv_c/fiber": "P03275",
    "rva/polyprotein": "P07210",
}


def uniprot_for(virus: Virus, antigen: Antigen) -> Optional[str]:
    """Curated UniProt accession for an antigen, if one is known."""
    return UNIPROT_ACCESSIONS.get(f"{virus.key}/{antigen.gene}")


# Copies of each chain in the biological assembly, read off the first clause of
# the antigen's UniProt SUBUNIT annotation. Only a clause naming one definite
# homo-oligomer is entered. The seventeen antigens absent from this table are
# absent for a reason, and the reason is in their annotation: the coronavirus
# and pneumovirus nucleoproteins, the influenza nucleoproteins and SARS-CoV-2 M
# are stated as a homomultimer or homooligomer with no number, SARS-CoV-2 N as
# "homodimer, homotetramer, homooligomer with RNA", the influenza matrix
# proteins as "homodimer and homomultimer", RSV G as a homooligomer, and the
# rotavirus polyprotein assembles through heterotrimeric protomers rather than
# a homo-oligomer. hMPV G and HPIV-2 HN carry no SUBUNIT annotation at all;
# their relatives in the same families are a homooligomer and a homotetramer
# respectively, which is an inference and not what the record states, so they
# are left out. Adenovirus penton base is a pentamer in every solved capsid,
# but its own annotation describes only its interactions, so it is left out on
# the same rule. An absent value costs nothing: the selector simply ranks on
# coverage, chain count and resolution as it did before.
OLIGOMER: Dict[str, int] = {
    "sars2/S": 3,            # "Homotrimer; each monomer consists of a S1 and a S2 subunit"
    "sars2/E": 5,            # "Homopentamer"
    "flua/HA": 3,            # "Homotrimer of disulfide-linked HA1-HA2"
    "flua/NA": 4,            # "Homotetramer"
    "flua/M2": 4,            # "Homotetramer; composed of two disulfide-linked dimers"
    "flub/HA": 3,            # "Homotrimer of disulfide-linked HA1-HA2"
    "flub/NA": 4,            # "Homotetramer"
    "rsv/F": 3,              # "Homotrimer"
    "hmpv/F": 3,             # "Homotrimer"
    "piv1/F": 3,             # "Homotrimer of disulfide-linked F1-F2"
    "piv1/HN": 4,            # "Homotetramer; composed of disulfide-linked homodimers"
    "piv2/F": 3,             # "Homotrimer of disulfide-linked F1-F2"
    "piv3/F": 3,             # "Homotrimer of disulfide-linked F1-F2"
    "piv3/HN": 4,            # "Homotetramer; composed of disulfide-linked homodimers"
    "hcov_229e/S": 3,        # "Homotrimer"
    "hcov_oc43/S": 3,        # "Homotrimer; each monomer consists of a S1 and a S2 subunit"
    "hcov_nl63/S": 3,        # "Homotrimer"
    "hcov_hku1/S": 3,        # "Homotrimer; each monomer consists of a S1 and a S2 subunit"
    "hadv_c/hexon": 3,       # "Homotrimer"
    "hadv_c/fiber": 3,       # "Homotrimer; arranged in a triple beta-spiral"
}


def oligomer_for(virus: Virus, antigen: Antigen) -> Optional[int]:
    """Stated homo-oligomer of an antigen's biological assembly, if known."""
    if antigen.oligomer is not None:
        return antigen.oligomer
    return OLIGOMER.get(f"{virus.key}/{antigen.gene}")


for _virus in VIRUSES.values():
    for _i, _antigen in enumerate(_virus.antigens):
        _n = OLIGOMER.get(f"{_virus.key}/{_antigen.gene}")
        if _n is not None and _antigen.oligomer is None:
            _virus.antigens[_i] = replace(_antigen, oligomer=_n)
del _virus, _i, _antigen, _n


# Convenience groupings exposed on the command line.
PANELS: Dict[str, List[str]] = {
    "core": ["flua", "flub", "sars2", "rsv", "hmpv"],
    "coronaviruses": ["sars2", "hcov_229e", "hcov_oc43", "hcov_nl63", "hcov_hku1"],
    "paramyxo": ["piv1", "piv2", "piv3", "rsv", "hmpv"],
    "influenza": ["flua", "flub"],
    "broad": list(VIRUSES.keys()),
}


def resolve_viruses(tokens: List[str]) -> List[Virus]:
    """Resolve a mix of virus keys and panel names into a de-duplicated,
    order-preserving list of :class:`Virus`."""
    keys: List[str] = []
    for tok in tokens:
        t = tok.strip().lower()
        if t in PANELS:
            keys.extend(PANELS[t])
        elif t in VIRUSES:
            keys.append(t)
        else:
            raise KeyError(
                f"unknown virus or panel '{tok}'. "
                f"Viruses: {', '.join(VIRUSES)}. Panels: {', '.join(PANELS)}."
            )
    seen = set()
    out: List[Virus] = []
    for k in keys:
        if k not in seen:
            seen.add(k)
            out.append(VIRUSES[k])
    return out


def entrez_term(virus: Virus, antigen: Antigen, refseq_only: bool,
                *, min_len: int = 0, max_len: int = 0) -> str:
    """Build an Entrez protein query that retrieves homologues of ``antigen``
    for conservation analysis.

    ``min_len`` and ``max_len`` are imposed in the query itself, with ``SLEN``,
    and not only on the records that come back. For several antigens the
    database is dominated by the short fragment that genotyping studies
    submit: a search for human metapneumovirus fusion protein returns records
    whose median length is 175 of the reference's 539, so a harvest capped at
    400 records filled its quota with fragments and 2 of them survived the
    length gate, leaving conservation to be computed from a single sequence.
    Constraining the search instead returned 120 of 120 sampled records inside
    the gate. The gate on the fetched records is kept as well, because a
    provider that does not support the constraint is still gated.
    """
    synonyms = " OR ".join(f'"{s}"[Protein Name]' for s in antigen.search_terms)
    term = f'("{virus.organism}"[Organism]) AND ({synonyms})'
    if min_len and max_len:
        term += f" AND {min_len}:{max_len}[SLEN]"
    if refseq_only:
        term += " AND refseq[filter]"
    return term
