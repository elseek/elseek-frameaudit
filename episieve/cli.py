# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Command-line interface.

    episieve list
    episieve screen --viruses core --roles surface --out results/
    episieve screen --viruses sars2 --genes S --with-tcell --out results/
    episieve screen --fasta my_antigen.fasta --out results/
    episieve benchmark --viruses sars2 --genes S
    episieve calibrate --burial
    episieve footprints --viruses rsv --genes F --find-relatives
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional, Sequence

from . import __version__
from .catalog import PANELS, VIRUSES, resolve_viruses
from . import pipeline as pipe_mod
from .pipeline import AntigenRun, RunConfig, run
from . import report as report_mod
from . import tcell as tcell_mod


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="episieve",
        description="Automated epitope-centric antigen screening for respiratory viruses.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--version", action="version", version=f"EpiSieve {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("list", help="list the catalogued viruses, antigens and panels")

    b = sub.add_parser(
        "benchmark",
        help="score the pipeline against experimentally determined epitopes")
    b.add_argument("--viruses", nargs="+", metavar="KEY", required=True,
                   help=f"virus keys or panels ({', '.join(PANELS)})")
    b.add_argument("--genes", nargs="+", metavar="GENE",
                   help="restrict to these genes, e.g. S HA F")
    b.add_argument("--unit",
                   choices=["peptide", "contact", "exposed", "residue",
                            "patch", "escape"],
                   nargs="+", default=["peptide", "contact", "exposed"],
                   help="which label set(s) to score against: linear peptide "
                        "assays (peptide), antibody footprints from solved "
                        "complexes over the whole chain (contact) or over "
                        "exposed residues only (exposed), peptide assays "
                        "projected onto residues (residue), conformational "
                        "patches against individual footprints (patch), or "
                        "positions reported by mutagenesis and escape mapping "
                        "(escape), which is the only unit that tests the "
                        "conservation term")
    b.add_argument("--host", default=None, metavar="NAME",
                   help="keep only responses raised in this host, "
                        "e.g. 'Homo sapiens'")
    b.add_argument("--retmax", type=int, default=400)
    b.add_argument("--cache", type=Path, default=Path(".episieve-cache"))
    b.add_argument("--no-cache", action="store_true")
    b.add_argument("--ncbi-api-key", default=None)
    b.add_argument("--align", dest="align_method", default="auto",
                   choices=["auto", "local", "ebi", "pairwise"])
    b.add_argument("--ebi-email", default=None)
    b.add_argument("--no-structure", action="store_true")
    b.add_argument("--no-transfer", action="store_true",
                   help="do not substitute a close relative's structure")
    b.add_argument("--predicted-structure", action="store_true",
                   help="last resort: read exposure from an AlphaFold model "
                        "when neither tier has an experimental structure")
    b.add_argument("--min-plddt", type=float, default=70.0, metavar="X",
                   help="pLDDT floor for a predicted residue (default 70)")
    b.add_argument("--pdb", nargs="+", metavar="VIRUS/GENE=PDBID", default=None)
    b.add_argument("--conformation", choices=["prefusion", "postfusion", "any"],
                   default="prefusion")
    b.add_argument("--glycan-penalty", action="store_true")
    b.add_argument("--contact-source", choices=["iedb", "structure"],
                   default="iedb",
                   help="where the footprints for the contact and exposed "
                        "units come from: IEDB's curated discontinuous "
                        "records (iedb, the default), or read directly out of "
                        "the coordinates of every deposited antibody complex "
                        "of the antigen (structure), which needs the ANARCI "
                        "germline HMM library and hmmscan")
    b.add_argument("--contact-entries", type=int, default=None, metavar="N",
                   help="with --contact-source structure, read only the first "
                        "N deposited entries of each antigen")
    b.add_argument("--contact-cutoff", type=float, default=None, metavar="A",
                   help="with --contact-source structure, the heavy-atom "
                        "contact distance in angstrom (default 4.5)")
    b.add_argument("--contact-relatives", action="store_true",
                   help="with --contact-source structure, also read the "
                        "complexes of close relatives found in the antigen's "
                        "UniRef cluster, each through its own alignment")
    b.add_argument("--contact-min-agreement", type=float, default=0.0,
                   metavar="X",
                   help="with --contact-relatives, the agreement floor for a "
                        "transferred footprint (default 0, keep every one)")
    b.add_argument("--hmm", type=Path, default=None, metavar="ALL.hmm",
                   help="path to the ANARCI germline HMM library; also read "
                        "from EPISIEVE_IG_HMM")

    c = sub.add_parser(
        "calibrate",
        help="measure a substituted exposure track against the antigen's own")
    c.add_argument("--tier", choices=["predicted", "transfer", "control"],
                   default="predicted",
                   help="which substitution to measure: a predicted model "
                        "against the antigen's own structure (predicted, the "
                        "default), a curated relative's structure read into "
                        "the antigen's numbering (transfer), or two deposited "
                        "entries of one protein against each other (control, "
                        "the ceiling any substitution is read against)")
    c.add_argument("--viruses", nargs="+", metavar="KEY", default=["broad"],
                   help=f"virus keys or panels ({', '.join(PANELS)}); "
                        "the default, broad, is every catalogued virus")
    c.add_argument("--genes", nargs="+", metavar="GENE",
                   help="restrict to these genes, e.g. S HA F")
    c.add_argument("--burial", action="store_true",
                   help="also split each antigen's agreement by how far a "
                        "burying partner lies in sequence, which separates a "
                        "wrong local fold from a wrong domain arrangement")
    c.add_argument("--min-plddt", type=float, default=70.0, metavar="X",
                   help="pLDDT floor for the gated figure (default 70)")
    c.add_argument("--retmax", type=int, default=400)
    c.add_argument("--cache", type=Path, default=Path(".episieve-cache"))
    c.add_argument("--no-cache", action="store_true")

    f = sub.add_parser(
        "footprints",
        help="build an antibody footprint label set from solved complexes")
    f.add_argument("--viruses", nargs="+", metavar="KEY", default=["broad"],
                   help=f"virus keys or panels ({', '.join(PANELS)}); "
                        "the default, broad, is every catalogued virus")
    f.add_argument("--genes", nargs="+", metavar="GENE",
                   help="restrict to these genes, e.g. S HA F")
    f.add_argument("--limit", type=int, default=None, metavar="N",
                   help="read only the first N deposited entries of each "
                        "antigen; the default reads every one, which for "
                        "SARS-CoV-2 spike is some thousands")
    f.add_argument("--cutoff", type=float, default=None, metavar="A",
                   help="heavy-atom contact distance in angstrom; the "
                        "default is episieve.complexes.CONTACT_CUTOFF, 4.5")
    f.add_argument("--hmm", type=Path, default=None, metavar="ALL.hmm",
                   help="path to the ANARCI germline HMM library; also read "
                        "from EPISIEVE_IG_HMM")
    f.add_argument("--relatives", nargs="+", metavar="ACC", default=None,
                   help="also read the complexes of these relatives, each "
                        "through its own alignment onto the antigen")
    f.add_argument("--find-relatives", action="store_true",
                   help="search the antigen's UniRef cluster for relatives "
                        "with deposited entries and read their complexes too; "
                        "SIFTS assigns an entry to the accession of the "
                        "isolate it was solved from, so a protein sequenced "
                        "in many strains has its complexes split across "
                        "accessions and most are invisible to one of them")
    f.add_argument("--relative-identity", type=float, default=None,
                   metavar="X",
                   help="identity floor for a relative; the default is "
                        "episieve.complexes.MIN_RELATIVE_IDENTITY, 0.70")
    f.add_argument("--min-agreement", type=float, default=0.0, metavar="X",
                   help="drop a transferred footprint whose own residues the "
                        "relative shares with the antigen at less than this "
                        "fraction; the default, 0, keeps every one, because "
                        "the alignment places the footprint correctly "
                        "whatever the side chains there have done")
    f.add_argument("--label-set", choices=("primary", "sensitivity"),
                   default="sensitivity",
                   help="which residues a transferred footprint contributes. "
                        "primary keeps only the positions where the relative "
                        "carries the same residue as the antigen, the "
                        "redundancy convention of doi:10.1093/bib/bbac567 "
                        "applied residue by residue; sensitivity, the "
                        "default, keeps every position the antibody touched. "
                        "Both are written with --out, the column reporting "
                        "each; this chooses which the printed summary counts")
    f.add_argument("--antibodies", action="store_true",
                   help="list every footprint, not only the per-antigen count")
    f.add_argument("--out", type=Path, default=None, metavar="PATH",
                   help="write the label set as TSV, one row per footprint")
    f.add_argument("--cache", type=Path, default=Path(".episieve-cache"))
    f.add_argument("--no-cache", action="store_true")

    s = sub.add_parser("screen", help="run the screening pipeline")

    tgt = s.add_argument_group("targets")
    tgt.add_argument("--viruses", nargs="+", metavar="KEY",
                     help=f"virus keys or panels ({', '.join(PANELS)})")
    tgt.add_argument("--genes", nargs="+", metavar="GENE",
                     help="restrict to these genes, e.g. S HA F")
    tgt.add_argument("--roles", nargs="+", metavar="ROLE",
                     choices=["surface", "internal", "accessory"],
                     help="restrict to antigens with these roles")
    tgt.add_argument("--fasta", type=Path, metavar="FILE",
                     help="screen sequences from a FASTA file instead of the catalogue "
                          "(first record is the reference, the rest the conservation set)")

    acq = s.add_argument_group("acquisition")
    acq.add_argument("--provider", choices=["ncbi", "uniprot"], default="ncbi")
    acq.add_argument("--retmax", type=int, default=400,
                     help="maximum homologues to harvest per antigen (default 400)")
    acq.add_argument("--cache", type=Path, default=Path(".episieve-cache"),
                     help="directory for cached FASTA downloads")
    acq.add_argument("--no-cache", action="store_true")
    acq.add_argument("--ncbi-api-key", default=None,
                     help="NCBI API key (or set NCBI_API_KEY)")

    aln = s.add_argument_group("alignment")
    aln.add_argument("--align", dest="align_method", default="auto",
                     choices=["auto", "local", "ebi", "pairwise"])
    aln.add_argument("--ebi-email", default=None,
                     help="contact address required by the EBI Job Dispatcher")

    cal = s.add_argument_group("epitope calling")
    cal.add_argument("--percentile", type=float, default=75.0,
                     help="call residues above this percentile of the combined "
                          "profile (default 75; use --threshold for an absolute cut)")
    cal.add_argument("--threshold", type=float, default=0.5,
                     help="absolute combined-z cut-off, used when --percentile none")
    cal.add_argument("--min-length", type=int, default=8)
    cal.add_argument("--max-length", type=int, default=25)
    cal.add_argument("--merge-gap", type=int, default=2)
    cal.add_argument("--min-conservation", type=float, default=None,
                     metavar="FRAC",
                     help="discard candidates whose mean conservation is below "
                          "FRAC (e.g. 0.98). Off by default: conservation is "
                          "already weighted in the composite, but as a weight "
                          "it does not keep candidates off variable surface "
                          "(docs/BENCHMARK.md), and the right floor depends on "
                          "how wide a strain population must be covered")
    cal.add_argument("--avoid-escape", action="store_true",
                     help="drop candidates sitting on positions that antibody "
                          "escape mapping and mutagenesis have already flagged, "
                          "read from IEDB. Applies only to antigens someone has "
                          "mapped, and on a heavily mapped one it removes most "
                          "of the shortlist")
    cal.add_argument("--max-escape-fraction", type=float, default=None,
                     metavar="FRAC",
                     help="with --avoid-escape, the share of a candidate's "
                          "residues that may carry an escape annotation "
                          "(default 0.167, one in six)")

    top = s.add_argument_group("topology")
    top.add_argument("--no-topology-filter", action="store_true",
                     help="report regions in all zones instead of restricting to "
                          "surface-accessible ones")
    top.add_argument("--offline-topology", action="store_true",
                     help="never query UniProt; use the hydropathy heuristic")
    top.add_argument("--min-accessible", type=float, default=0.6,
                     help="minimum accessible fraction of a region (default 0.6)")

    strc = s.add_argument_group("structure and glycan")
    strc.add_argument("--no-structure", action="store_true",
                      help="skip PDBe and infer accessibility from propensity alone")
    strc.add_argument("--pdb", nargs="+", metavar="VIRUS/GENE=PDBID", default=None,
                      help="pin a structure, e.g. rsv/F=8dg9 sars2/S=7upw")
    strc.add_argument("--conformation", choices=("prefusion", "postfusion", "any"),
                      default="prefusion",
                      help="preferred state of class I fusion glycoproteins "
                           "(default prefusion; the two present different surfaces)")
    strc.add_argument("--no-transfer", action="store_true",
                      help="do not read exposure from a curated close relative "
                           "when the antigen's own accession has no deposited "
                           "structure; fall back to propensity instead")
    strc.add_argument("--predicted-structure", action="store_true",
                      help="last resort, off by default: when neither the "
                           "antigen's own accession nor a curated relative "
                           "has a deposited structure, read exposure from an "
                           "AlphaFold model. A prediction is evidence of a "
                           "different kind and the model is a single chain, "
                           "so every assembly interface reads as exposed; "
                           "the report labels the tier and docs/BENCHMARK.md "
                           "reports what it agrees with")
    strc.add_argument("--min-plddt", type=float, default=70.0, metavar="X",
                      help="treat a predicted residue below this pLDDT as "
                           "unmodelled, so it falls back to propensity "
                           "(default 70, AlphaFold's confident boundary)")
    strc.add_argument("--no-glycan", action="store_true",
                      help="skip the N-glycan sequon and shielding analysis")
    strc.add_argument("--glycan-penalty", action="store_true",
                      help="also let glycan shielding lower the composite score; "
                           "off by default because, measured against antibody "
                           "footprints from solved complexes, shielding does not "
                           "predict which exposed residues antibodies reach")
    strc.add_argument("--conformational", action="store_true",
                      help="also grow discontinuous surface patches on the "
                           "solved structure, for sites a sliding sequence "
                           "window cannot express (needs coordinates)")
    strc.add_argument("--patch-limit", type=int, default=50, metavar="N",
                      help="keep at most N patches per antigen (default 50)")

    prac = s.add_argument_group("practical filters")
    prac.add_argument("--no-developability", action="store_true",
                      help="skip the chemical-liability and physicochemical "
                           "report for each candidate")
    prac.add_argument("--self-similarity", action="store_true",
                      help="screen candidates against the reviewed human "
                           "proteome for mimicry (downloads ~11 MB once)")
    prac.add_argument("--selfsim-shuffles", type=int, default=20, metavar="N",
                      help="shuffles per candidate for the mimicry null "
                           "(default 20; 0 to skip the control)")
    prac.add_argument("--no-cross-reactivity", action="store_true",
                      help="do not compare candidates with the other antigens "
                           "screened in the same run")
    prac.add_argument("--allele-frequencies", type=Path, default=None,
                      metavar="FILE",
                      help="HLA allele frequency table (allele, frequency "
                           "and optionally population columns) for projected "
                           "population coverage; needs --with-tcell")

    tc = s.add_argument_group("T-cell prediction")
    tc.add_argument("--with-tcell", action="store_true",
                    help="query IEDB for MHC class I/II binding (slow)")
    tc.add_argument("--alleles-i", nargs="+", metavar="ALLELE")
    tc.add_argument("--alleles-ii", nargs="+", metavar="ALLELE")
    tc.add_argument("--reference-panel", action="store_true",
                    help="use the full 25-allele IEDB class I reference panel")
    tc.add_argument("--no-class-ii", action="store_true")

    out = s.add_argument_group("output")
    out.add_argument("--out", type=Path, default=Path("episieve-results"))
    out.add_argument("--top", type=int, default=25,
                     help="candidate epitopes to show in the HTML report")
    out.add_argument("--peptides", type=int, default=100,
                     help="candidate peptides to write to FASTA (0 for all)")
    out.add_argument("--no-figures", action="store_true")
    out.add_argument("--quiet", action="store_true")

    return parser


def _parse_pdb_pins(items: Optional[Sequence[str]]) -> Optional[dict]:
    """Parse ``virus/GENE=PDBID`` pairs into the mapping RunConfig expects."""
    if not items:
        return None
    pins = {}
    for item in items:
        if "=" not in item:
            raise SystemExit(f"--pdb expects VIRUS/GENE=PDBID, got {item!r}")
        key, _, value = item.partition("=")
        if "/" not in key:
            raise SystemExit(f"--pdb expects VIRUS/GENE=PDBID, got {item!r}")
        virus, _, gene = key.partition("/")
        pins[f"{virus.lower()}/{gene}"] = value.strip().lower()
    return pins


def cmd_list() -> int:
    print(f"EpiSieve {__version__}: catalogued respiratory viruses\n")
    for key, virus in VIRUSES.items():
        print(f"  {key:12s} {virus.name}  [{virus.family}, taxid {virus.taxid}]")
        for ag in virus.antigens:
            print(f"               - {ag.gene:12s} {ag.name:42s} "
                  f"{ag.role:10s} {ag.reference}")
        print()
    print("Panels:")
    for name, keys in PANELS.items():
        print(f"  {name:14s} {', '.join(keys)}")
    return 0


# Warnings a user has to see before reading the numbers, because each one
# says a whole tier of the analysis did not run. A missing dependency or a
# refused annotation changes which peptides are reported, not merely how
# precisely they are described, and recording that in a column of
# antigens.tsv is not telling anyone.
_LOUD_PREFIXES = (
    "no structure used",
    # A predicted model is the one tier whose nature changes how a result
    # should be read, so it is said on the console and not only in the report.
    "no experimental structure for",
    "exposure is predicted",
    "developability not screened",
    "self-similarity not screened",
    "no conformational patch",
    "glycan shielding from sequence only",
    "curated topology was asked for",
    "only ",
)


def _loud(warnings: Sequence[str]) -> List[str]:
    return [w for w in warnings if w.startswith(_LOUD_PREFIXES)]


def _progress(quiet: bool):
    def hook(stage, i, total, virus, antigen, payload):
        if quiet:
            return
        tag = f"[{i}/{total}]"
        if stage == "start":
            print(f"{tag} {virus.key}/{antigen.gene} ... ", end="", flush=True)
        elif stage == "done":
            s = payload.summary
            print(f"{s.n_epitopes} epitope(s), score {s.antigen_score:.3f}", flush=True)
            for note in _loud(getattr(payload, "warnings", []) or []):
                print(f"        ! {note}", file=sys.stderr, flush=True)
        else:
            print(f"FAILED: {payload}", file=sys.stderr, flush=True)
    return hook


def _config_from_args(args: argparse.Namespace) -> RunConfig:
    alleles_i: Optional[Sequence[str]] = args.alleles_i
    if alleles_i is None and args.reference_panel:
        alleles_i = tcell_mod.MHCI_REFERENCE_PANEL
    return RunConfig(
        provider=args.provider,
        retmax=args.retmax,
        cache_dir=None if args.no_cache else args.cache,
        ncbi_api_key=args.ncbi_api_key,
        align_method=args.align_method,
        ebi_email=args.ebi_email,
        percentile=args.percentile if args.percentile >= 0 else None,
        threshold=args.threshold,
        min_length=args.min_length,
        max_length=args.max_length,
        merge_gap=args.merge_gap,
        min_conservation=args.min_conservation,
        avoid_escape=args.avoid_escape,
        **({} if args.max_escape_fraction is None
           else {"max_escape_fraction": args.max_escape_fraction}),
        use_topology=True,
        allow_topology_network=not args.offline_topology,
        require_accessible=not args.no_topology_filter,
        min_accessible_fraction=args.min_accessible,
        use_structure=not args.no_structure,
        use_transfer=not args.no_transfer,
        use_predicted=args.predicted_structure,
        min_plddt=args.min_plddt,
        pdb_ids=_parse_pdb_pins(args.pdb),
        prefer_conformation=None if args.conformation == "any" else args.conformation,
        use_glycan=not args.no_glycan,
        apply_glycan_penalty=args.glycan_penalty,
        conformational=args.conformational,
        patch_limit=args.patch_limit if args.patch_limit > 0 else None,
        use_developability=not args.no_developability,
        use_selfsim=args.self_similarity,
        selfsim_shuffles=max(0, args.selfsim_shuffles),
        cross_reactivity=not args.no_cross_reactivity,
        allele_frequencies=args.allele_frequencies,
        with_tcell=args.with_tcell,
        alleles_i=alleles_i,
        alleles_ii=args.alleles_ii,
        skip_class_ii=args.no_class_ii,
    )


def _runs_from_fasta(path: Path, cfg: RunConfig) -> List[AntigenRun]:
    """Screen user-supplied sequences as a single ad-hoc antigen."""
    from .catalog import Antigen, Virus
    from .seqio import dedupe, read_fasta
    from .acquire import AntigenSequences
    from . import align as align_mod
    from . import bcell, conservation, score as score_mod, topology as topo_mod
    from . import developability as dev_mod, selfsim as selfsim_mod

    records = dedupe(read_fasta(path))
    if not records:
        raise SystemExit(f"no sequences found in {path}")
    reference = records[0]

    virus = Virus(key="user", name=f"user input ({path.name})", organism="",
                  taxid=0, family="", antigens=[])
    antigen = Antigen(gene="query", name=reference.description or reference.id,
                      reference=reference.id, role="surface")

    alignment = align_mod.align(records, reference.id, method=cfg.align_method,
                                ebi_email=cfg.ebi_email)
    cons = conservation.analyse(alignment, weighted=cfg.weighted_conservation)
    ref_seq = cons.reference_seq
    topology = (topo_mod.predict(ref_seq) if cfg.require_accessible
                else topo_mod.predict(ref_seq, ectodomain=(1, len(ref_seq))))
    profiles = bcell.profile(ref_seq)
    eligible = topology.accessible_mask() if cfg.require_accessible else None
    if eligible is not None and not eligible.any():
        eligible = None
    regions = bcell.call_regions(
        profiles, threshold=cfg.threshold, percentile=cfg.percentile,
        min_length=cfg.min_length, max_length=cfg.max_length, merge_gap=cfg.merge_gap,
        conservation=cons.conservation, identity=cons.identity, eligible=eligible,
    )
    tcell_result = tcell_mod.predict(
        ref_seq, alleles_i=cfg.alleles_i, alleles_ii=cfg.alleles_ii,
        skip_class_ii=cfg.skip_class_ii,
    ) if cfg.with_tcell else None

    epitopes = score_mod.score_epitopes(
        virus, antigen, regions, profiles, cons, topology, tcell_result,
        require_accessible=cfg.require_accessible,
        min_accessible_fraction=cfg.min_accessible_fraction,
        min_conservation=cfg.min_conservation,
    )
    warnings: List[str] = []
    if len(records) < 5:
        # One sequence is not a thin alignment but no alignment: every column
        # has a single residue, so conservation is 1.000 everywhere by
        # construction and the conservation term contributes nothing. Saying
        # "unreliable" understates that.
        if len(records) == 1:
            warnings.append(
                "only 1 sequence, so every conservation value is 1.000 by "
                "construction and the conservation term carries no "
                "information; supply homologues in the same FASTA to make it "
                "mean anything")
        else:
            warnings.append(
                f"only {len(records)} sequence(s); conservation is unreliable")

    # Options that this route cannot honour are named, not passed over. A
    # sequence supplied as FASTA has no accession, so nothing keyed on one can
    # be fetched for it, and nothing that needs coordinates can be measured.
    unavailable = []
    if cfg.avoid_escape:
        unavailable.append("--avoid-escape (escape annotations are keyed on a "
                           "UniProt accession, which a supplied sequence has not)")
    if cfg.conformational:
        unavailable.append("--conformational (no structure is resolved for a "
                           "supplied sequence)")
    if cfg.apply_glycan_penalty:
        unavailable.append("--glycan-penalty (shielding is measured from "
                           "coordinates)")
    if cfg.allele_frequencies and not cfg.with_tcell:
        unavailable.append("--allele-frequencies (population coverage needs "
                           "--with-tcell)")
    for note in unavailable:
        warnings.append(f"not applied: {note}")

    peptide_spans = [(e.peptide, e.start, e.end) for e in epitopes]
    developability = None
    if cfg.use_developability and peptide_spans:
        try:
            developability = dev_mod.screen(ref_seq, peptide_spans)
        except Exception as exc:  # noqa: BLE001 - reported, not hidden
            warnings.append(
                f"developability not screened ({pipe_mod._explain(exc)})")
    selfsim = None
    if cfg.use_selfsim and peptide_spans:
        try:
            selfsim = selfsim_mod.screen(
                peptide_spans, selfsim_mod.fetch_human_proteome(cfg.cache_dir),
                shuffles=cfg.selfsim_shuffles)
        except Exception as exc:  # noqa: BLE001 - reported, not hidden
            warnings.append(
                f"self-similarity not screened ({pipe_mod._explain(exc)})")
    summary = score_mod.score_antigen(
        virus, antigen, epitopes, cons, topology, n_homologues=len(records),
        alignment_method=alignment.method,
        tcell_available=bool(tcell_result and tcell_result.available),
        notes="; ".join(warnings),
    )
    seqs = AntigenSequences(virus=virus, antigen=antigen, reference=reference,
                            homologues=records, provider="fasta")
    return [AntigenRun(virus=virus, antigen=antigen, sequences=seqs,
                       alignment=alignment, conservation=cons, topology=topology,
                       profiles=profiles, epitopes=epitopes, summary=summary,
                       tcell=tcell_result, developability=developability,
                       selfsim=selfsim, warnings=warnings)]


def cmd_screen(args: argparse.Namespace) -> int:
    cfg = _config_from_args(args)

    if args.fasta:
        runs = _runs_from_fasta(args.fasta, cfg)
        # This route has no progress hook, so its warnings had nowhere to go
        # but the notes column. The console reported "cons 1.000" for an
        # antigen supplied as a single sequence, which is what a one-record
        # alignment always gives and means nothing at all; the person
        # screening their own antigen is exactly the one who will not check a
        # TSV for it.
        if not args.quiet:
            for r in runs:
                for note in _loud(r.warnings or []):
                    print(f"        ! {r.antigen.gene}: {note}",
                          file=sys.stderr, flush=True)
    else:
        if not args.viruses:
            print("error: --viruses or --fasta is required", file=sys.stderr)
            return 2
        try:
            viruses = resolve_viruses(args.viruses)
        except KeyError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        runs = run(viruses, cfg, genes=args.genes, roles=args.roles,
                   on_progress=_progress(args.quiet))

    if not runs:
        print("no antigens were screened successfully", file=sys.stderr)
        return 1

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    n_epi = report_mod.write_epitope_table(runs, out / "epitopes.tsv")
    report_mod.write_antigen_table(runs, out / "antigens.tsv")
    n_patch = report_mod.write_patch_table(runs, out / "patches.tsv")
    n_pep = report_mod.write_peptide_fasta(
        runs, out / "candidate_peptides.fasta",
        limit=args.peptides if args.peptides > 0 else None,
    )
    tracks = out / "tracks"
    for r in runs:
        report_mod.write_tracks(r, tracks / f"{r.virus.key}_{r.antigen.gene}.tsv")

    figures = {}
    if not args.no_figures:
        figdir = out / "figures"
        for r in runs:
            name = f"{r.virus.key}_{r.antigen.gene}.png"
            if report_mod.plot_antigen(r, figdir / name):
                figures[f"{r.virus.key}/{r.antigen.gene}"] = f"figures/{name}"

    report_mod.write_html(runs, out / "report.html", cfg,
                          figures=figures, top_n=args.top)
    report_mod.write_methods(cfg, runs, out / "methods.txt")

    if not args.quiet:
        best = sorted((r.summary for r in runs), key=lambda s: -s.antigen_score)
        print(f"\nScreened {len(runs)} antigen(s); {n_epi} candidate epitope(s).")
        print("Top antigens:")
        for s in best[:5]:
            print(f"  {s.antigen_score:.3f}  {s.virus_name} {s.gene} "
                  f"({s.n_epitopes} epitopes, cons {s.mean_conservation:.3f})")
        print(f"\nWrote {out}/")
        print("  report.html              interactive summary")
        print(f"  epitopes.tsv             {n_epi} ranked epitopes")
        print(f"  antigens.tsv             {len(runs)} ranked antigens")
        if n_patch:
            print(f"  patches.tsv              {n_patch} conformational patches")
        print(f"  candidate_peptides.fasta {n_pep} peptides")
        print("  tracks/                  per-residue profiles")
        if figures:
            print(f"  figures/                 {len(figures)} figure(s)")
        print("  methods.txt              methods paragraph")
    return 0


_UNIT_LABELS = {
    "peptide": "linear peptide assays, scored per assayed peptide",
    "residue": "linear peptide assays, projected onto residues",
    "contact": "antibody footprints from solved complexes, whole chain",
    "exposed": "antibody footprints from solved complexes, exposed residues only",
    "patch": "conformational patches against individual antibody footprints",
    "escape": "positions named by mutagenesis and antibody-escape mapping",
}


def _structural_labels(args: argparse.Namespace, accession: str, run,
                       cfg: RunConfig):
    """The footprint label set read from coordinates, or None for IEDB's.

    Built once per antigen and held, because the contact and exposed units
    score the same labels and reading every complex of an antigen twice would
    double the only expensive part of this route.
    """
    if getattr(args, "contact_source", "iedb") != "structure":
        return None
    from . import complexes as cx

    held = getattr(args, "_footprint_labels", None)
    if held is None:
        held = {}
        args._footprint_labels = held
    if accession not in held:
        kwargs = {}
        if args.contact_cutoff is not None:
            kwargs["cutoff"] = args.contact_cutoff
        relatives = None
        if args.contact_relatives:
            near = cx.relatives_with_complexes(
                accession, run.profiles.sequence, cache_dir=cfg.cache_dir)
            relatives = [m for m, _, _ in near] or None
            print(f"  relatives with complexes: {len(near)}")
        found = cx.harvest(accession, run.profiles.sequence,
                           cache_dir=cfg.cache_dir, library=args.hmm,
                           limit=args.contact_entries, relatives=relatives,
                           **kwargs)
        print(f"  footprints: {found.summary()}")
        held[accession] = cx.labels(
            found, run.profiles.sequence,
            min_agreement=args.contact_min_agreement)
    return held[accession]


def cmd_footprints(args: argparse.Namespace) -> int:
    """Read antibody footprints out of every deposited complex of an antigen.

    Reported in the antigen's own UniProt numbering, which is the frame SIFTS
    hands back, so a footprint printed here is directly comparable with a
    published epitope without anything having to be shifted.
    """
    import numpy as np

    from . import complexes as cx
    from . import transfer as transfer_mod
    from .catalog import uniprot_for

    cache = None if args.no_cache else args.cache
    if cache is not None:
        Path(cache).mkdir(parents=True, exist_ok=True)
    try:
        library = cx.hmm_library(args.hmm)
    except cx.ComplexesUnavailable as exc:
        print(f"unavailable: {exc}", file=sys.stderr)
        return 2
    print(f"germline library: {library}")

    wanted = {g.upper() for g in args.genes} if args.genes else None
    kwargs = {} if args.cutoff is None else {"cutoff": args.cutoff}
    if args.relative_identity is not None:
        kwargs["min_identity"] = args.relative_identity
    rows = []
    failures = 0
    for virus in resolve_viruses(args.viruses):
        for antigen in virus.antigens:
            if wanted and antigen.gene.upper() not in wanted:
                continue
            acc = uniprot_for(virus, antigen)
            name = f"{virus.key}/{antigen.gene}"
            print(f"\n=== {name} ({acc or 'no UniProt accession'}) ===",
                  flush=True)
            if not acc:
                print("  skipped: a complex is found by UniProt accession")
                continue
            try:
                reference = transfer_mod.fetch_sequence(acc, cache)
                relatives = list(args.relatives or ())
                if args.find_relatives:
                    near = cx.relatives_with_complexes(
                        acc, reference, cache_dir=cache,
                        **{k: v for k, v in kwargs.items()
                           if k == "min_identity"})
                    for member, ident, n in near:
                        print(f"  relative {member} at {ident:.3f} identity, "
                              f"{n} entr(ies)")
                    relatives += [m for m, _, _ in near]
                found = cx.harvest(acc, reference, cache_dir=cache,
                                   library=library, limit=args.limit,
                                   relatives=relatives or None, **kwargs)
            except Exception as exc:  # noqa: BLE001 - reported, not hidden
                print(f"  failed: {exc}", file=sys.stderr)
                failures += 1
                continue
            print(f"  {found.summary()}")
            unique = [ab for ab in found.distinct()
                      if ab.agreement >= args.min_agreement]
            if len(unique) != len(found.distinct()):
                print(f"  {len(found.distinct()) - len(unique)} footprint(s) "
                      f"below the {args.min_agreement:.2f} agreement floor")
            if args.antibodies:
                for ab in unique:
                    entries = ",".join(found.entries_of(ab))
                    via = (f"  via {ab.source} at {ab.agreement:.2f}"
                           if ab.source else "")
                    print(f"    {ab.label:18s} {len(ab.residues):3d} res  "
                          f"{'+'.join(ab.germlines):24s} {entries}{via}")
            rows.append((name, acc, len(reference), found, unique))

    if not rows:
        return 1 if failures else 0
    print(f"\n{'antigen':22s} {'acc':10s} {'len':>5s} {'abs':>5s} "
          f"{'copies':>6s} {'entries':>7s} {'median':>6s} {'cover':>6s}")
    primary = args.label_set == "primary"

    def contributed(ab):
        return ab.identical if primary else ab.residues

    for name, acc, length, found, unique in rows:
        sizes = [len(contributed(ab)) for ab in unique if contributed(ab)]
        covered = len({r for ab in unique for r in contributed(ab)})
        print(f"{name[:22]:22s} {acc:10s} {length:5d} {len(sizes):5d} "
              f"{len(found.copies):6d} {found.entries_used:7d} "
              f"{np.median(sizes) if sizes else float('nan'):6.1f} "
              f"{covered / length:6.3f}")
    total = sum(1 for _, _, _, _, u in rows for ab in u if contributed(ab))
    print(f"\n{total} footprint(s) over {len(rows)} antigen(s), "
          f"{args.label_set} label set")

    if args.out is not None:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w") as fh:
            fh.write("antigen\taccession\tantibody\tchains\tgermlines\t"
                     "pdb_ids\tsource\tagreement\tn_residues\t"
                     "n_identical\tresidues\tidentical\n")
            for name, acc, _, found, unique in rows:
                for ab in unique:
                    fh.write(f"{name}\t{acc}\t{ab.label}\t"
                             f"{'/'.join(ab.chains)}\t"
                             f"{'/'.join(ab.germlines)}\t"
                             f"{','.join(found.entries_of(ab))}\t"
                             f"{ab.source or acc}\t"
                             f"{ab.agreement:.3f}\t"
                             f"{len(ab.residues)}\t"
                             f"{len(ab.identical)}\t"
                             f"{','.join(str(r) for r in ab.residues)}\t"
                             f"{','.join(str(r) for r in ab.identical)}\n")
        print(f"wrote {out}")
        from . import manifest as manifest_mod

        declared = manifest_mod.write(
            out.with_suffix(out.suffix + ".manifest.json"),
            run=out.stem, shards=[out],
            parameters={
                "antigens": [name for name, _, _, _, _ in rows],
                "contact_cutoff": args.cutoff if args.cutoff is not None
                else cx.CONTACT_CUTOFF,
                "entry_limit": args.limit,
                "find_relatives": bool(args.find_relatives),
                "relative_identity": (args.relative_identity
                                      if args.relative_identity is not None
                                      else cx.MIN_RELATIVE_IDENTITY),
                "min_agreement": args.min_agreement,
                "label_set": args.label_set,
                "germline_library": library.name,
            })
        print(f"wrote {out.with_suffix(out.suffix + '.manifest.json')} "
              f"({declared['rows']} row(s) declared)")
    return 1 if failures else 0


def _print_pairs(rows, *, by_identity: bool) -> None:
    """One line per pair, then the medians the documented bands come from."""
    import numpy as np

    print(f"\n{'pair':34s} {'ident':>6s} {'n':>5s} {'rho':>6s} "
          f"{'exposed':>7s} {'MAE':>6s} state assembly")
    for r in sorted(rows, key=lambda x: -x.identity):
        print(f"{r.label[:34]:34s} {r.identity:6.3f} {r.compared:5d} "
              f"{r.rho:6.3f} {r.exposed_agreement:7.3f} {r.mae:6.3f} "
              f"{'same' if r.same_state else 'diff':5s} "
              f"{'same' if r.same_assembly else 'diff'}")
    from . import calibrate as calib

    rho = np.array([r.rho for r in rows])
    exposed = np.array([r.exposed_agreement for r in rows])
    mae = np.array([r.mae for r in rows])
    prot = np.array([r.rho_protrusion for r in rows])
    prot = prot[~np.isnan(prot)]
    print(f"\n{len(rows)} pair(s)")
    print(f"  relative accessibility, Spearman: median {np.median(rho):.3f} "
          f"[{rho.min():.3f}-{rho.max():.3f}]")
    print(f"  exposed/buried call at RSA >= 0.25: median "
          f"{np.median(exposed):.3f} [{exposed.min():.3f}-{exposed.max():.3f}]")
    print(f"  mean absolute error in RSA: median {np.median(mae):.3f}")
    if len(prot):
        print(f"  CX protrusion, Spearman: median {np.median(prot):.3f}")
    groups = [
        ("same state and assembly",
         [r for r in rows if r.same_state and r.same_assembly]),
        ("state or assembly differs",
         [r for r in rows if not (r.same_state and r.same_assembly)]),
        # State alone, because the control's result is that conformational
        # state and not method is what separates two experiments of one
        # protein, and the band quoted elsewhere is this split.
        ("same conformational state", [r for r in rows if r.same_state]),
        ("different state", [r for r in rows if not r.same_state]),
    ]
    for label, sel in groups:
        if sel:
            print(f"  {label:26s} n={len(sel):3d}  median rho "
                  f"{np.median([r.rho for r in sel]):.3f}  exposed "
                  f"{np.median([r.exposed_agreement for r in sel]):.3f}"
                  f"  MAE {np.median([r.mae for r in sel]):.3f}")
    if by_identity and len(rows) >= 3:
        # The question the pair list was built to answer: does agreement
        # follow sequence identity, or something else? Both coefficients are
        # printed because the documented figure is the product-moment one and
        # the rank one does not assume the relation is linear.
        ident = [r.identity for r in rows]
        print(f"  identity vs accessibility agreement: r = "
              f"{calib.pearson(ident, list(rho)):+.3f}, Spearman "
              f"{calib.spearman(ident, list(rho)):+.3f}")
        print(f"  identity vs exposed/buried agreement: r = "
              f"{calib.pearson(ident, list(exposed)):+.3f}")


def cmd_calibrate(args: argparse.Namespace) -> int:
    """Measure a substituted exposure track against a measured one.

    Printed rather than scored: the figures are the evidence for two of the
    three structural tiers, and a reader who wants to challenge them needs the
    per-pair rows and not a verdict.
    """
    import math

    import numpy as np

    from . import calibrate as calib

    cache = None if args.no_cache else args.cache

    if args.tier in ("transfer", "control"):
        rows: List["calib.PairAgreement"] = []
        shared: dict = {}
        if args.tier == "transfer":
            for source, target, label in calib.TRANSFER_PAIRS:
                try:
                    rows.append(calib.transfer_agreement(
                        source, target, f"{label} ({source}->{target})",
                        cache_dir=cache, cache=shared))
                except Exception as exc:
                    print(f"{source} -> {target}: {str(exc)[:60]}", flush=True)
        else:
            for accession in calib.CONTROL_ACCESSIONS:
                try:
                    found = calib.control_pairs(accession, cache_dir=cache)
                except Exception as exc:
                    print(f"{accession}: {str(exc)[:60]}", flush=True)
                    continue
                print(f"{accession}: {len(found)} pair(s)", flush=True)
                rows.extend(found)
        if not rows:
            print("\nno pair could be compared")
            return 1
        _print_pairs(rows, by_identity=args.tier == "transfer")
        return 0
    wanted = {g.upper() for g in args.genes} if args.genes else None
    print(f"{'antigen':18s} {'acc':9s} {'pdb':6s} {'chains':>6s} "
          f"{'shared':>6s} {'rho':>6s} {'rho70':>6s} {'n70':>6s} "
          f"{'kept':>5s} {'mean':>6s} {'model':>6s}")
    rows: List["calib.Agreement"] = []
    splits: List["calib.Burial"] = []
    for virus in resolve_viruses(args.viruses):
        for antigen in virus.antigens:
            if wanted and antigen.gene.upper() not in wanted:
                continue
            label = f"{virus.key}/{antigen.gene}"
            # One pipeline run serves both comparisons: it is the expensive
            # part, and asking for the burial split should not pay for it
            # twice.
            try:
                run = calib.run_for(virus, antigen, cache_dir=cache,
                                    retmax=args.retmax)
                row = calib.agreement(virus, antigen, cache_dir=cache,
                                      min_plddt=args.min_plddt, run=run)
            except Exception as exc:
                print(f"{label:18s} {str(exc)[:60]}", flush=True)
                continue
            rows.append(row)
            print(f"{row.antigen:18s} {row.accession:9s} {row.pdb_id:6s} "
                  f"{row.chains:6d} {row.shared:6d} {row.rho:6.3f} "
                  f"{row.rho_gated:6.3f} {row.shared_gated:6d} "
                  f"{row.kept:5.2f} {row.mean_plddt:6.1f} "
                  f"{row.model_plddt:6.1f}", flush=True)
            if args.burial:
                try:
                    splits.append(calib.burial(virus, antigen,
                                               cache_dir=cache, run=run))
                except Exception as exc:
                    print(f"{label:18s}   burial split: {str(exc)[:46]}",
                          flush=True)
    if not rows:
        print("\nno antigen could referee the comparison")
        return 1
    raw = np.array([r.rho for r in rows])
    gated = np.array([r.rho_gated for r in rows])
    gated = gated[~np.isnan(gated)]
    print(f"\n{len(rows)} antigen(s) with both a deposited and a predicted model")
    print(f"  every modelled residue:  median {np.median(raw):.3f} "
          f"[{raw.min():.3f}-{raw.max():.3f}]")
    if len(gated):
        print(f"  pLDDT >= {args.min_plddt:g} only:      median "
              f"{np.median(gated):.3f} [{gated.min():.3f}-{gated.max():.3f}]"
              f"  ({len(gated)} antigen(s))")
    kept = np.array([r.kept for r in rows])
    print(f"  shared residues kept by the floor: median {np.median(kept):.3f} "
          f"[{kept.min():.3f}-{kept.max():.3f}]")
    rho_c, rho_cg, n_c = calib.chain_correlation(rows)
    print(f"  copies of the chain in the entry vs agreement: "
          f"{rho_c:+.3f} ({rho_cg:+.3f} gated) over {n_c}")
    for k in sorted({r.chains for r in rows}):
        sel = [r for r in rows if r.chains == k]
        med = np.median([r.rho for r in sel])
        print(f"    {k:2d} copy/copies: n={len(sel)}, median rho {med:.3f}")
    print("\n  reference bands, from docs/BENCHMARK.md:")
    print(f"    same protein, same conformational state   {calib.BAND_SAME_STATE:.3f}")
    print(f"    homologue transfer                        {calib.BAND_TRANSFER:.3f}")
    print(f"    same protein, different state             {calib.BAND_OTHER_STATE:.3f}")

    if args.burial and splits:
        print(f"\n{'antigen':18s} {'rho(RSA)':>9s} {'near':>7s} {'far':>7s} "
              f"{'gap':>7s} {'n':>6s}")
        for b in sorted(splits, key=lambda x: x.gap):
            flag = "" if math.isnan(b.gap) or b.gap < 0.05 else "  <-"
            print(f"{b.antigen:18s} {b.rho_rsa:9.3f} {b.rho_near:7.3f} "
                  f"{b.rho_far:7.3f} {b.gap:+7.3f} {b.shared:6d}{flag}")
        print("  near: burial by partners within 30 positions in sequence; "
              "far: beyond that.")
        print("  A marked row is a model whose distant partners agree worse "
              "than its near ones,")
        print("  which is a wrong domain arrangement and not a wrong local "
              "fold. No pLDDT floor")
        print("  sees it, because pLDDT is a local measure.")
    return 0


def cmd_benchmark(args: argparse.Namespace) -> int:
    from . import benchmark as bench_mod
    from .catalog import uniprot_for
    from .pipeline import run_antigen

    cfg = RunConfig(
        retmax=args.retmax,
        cache_dir=None if args.no_cache else args.cache,
        ncbi_api_key=args.ncbi_api_key,
        align_method=args.align_method,
        ebi_email=args.ebi_email,
        use_structure=not args.no_structure,
        use_transfer=not args.no_transfer,
        use_predicted=args.predicted_structure,
        min_plddt=args.min_plddt,
        pdb_ids=_parse_pdb_pins(args.pdb),
        prefer_conformation=None if args.conformation == "any" else args.conformation,
        apply_glycan_penalty=args.glycan_penalty,
        conformational="patch" in args.unit,
        patch_limit=None,
    )
    wanted = {g.upper() for g in args.genes} if args.genes else None
    failures = 0
    # Per-antigen avoidance results, kept so they can be pooled once every
    # antigen has been scored.
    pooled: List = []
    for virus in resolve_viruses(args.viruses):
        for antigen in virus.antigens:
            if wanted and antigen.gene.upper() not in wanted:
                continue
            acc = uniprot_for(virus, antigen)
            print(f"\n=== {virus.key}/{antigen.gene} "
                  f"({acc or 'no UniProt accession'}) ===", flush=True)
            if not acc:
                print("  skipped: IEDB is queried by UniProt accession")
                continue
            try:
                r = run_antigen(virus, antigen, cfg)
            except Exception as exc:  # noqa: BLE001 - reported, not hidden
                print(f"  pipeline failed: {exc}", file=sys.stderr)
                failures += 1
                continue
            if r.structure is not None:
                print(f"  structure: {r.structure.record.describe()}")
            for unit in args.unit:
                print(f"\n  -- {_UNIT_LABELS[unit]} --")
                try:
                    if unit == "patch":
                        # Reported at each threshold rather than one, so the
                        # figure carries its own sensitivity.
                        for tau in bench_mod.PATCH_OVERLAP_TAUS:
                            try:
                                ev = bench_mod.benchmark_patches(
                                    r, cache_dir=cfg.cache_dir, tau=tau)
                            except bench_mod.BenchmarkUnavailable as exc:
                                print(f"  tau {tau:.2f}: unavailable: {exc}")
                                continue
                            print(f"  {ev.note}")
                            print(ev.table())
                        continue
                    if unit == "escape":
                        ev = bench_mod.benchmark_escape(
                            r, cache_dir=cfg.cache_dir)
                        print(f"  {ev.note}")
                        print(ev.table())
                        print("\n  -- the same labels against the reported "
                              "shortlist --")
                        av = bench_mod.benchmark_escape_avoidance(
                            r, cache_dir=cfg.cache_dir)
                        print(av.table())
                        pooled.append(av)
                        continue
                    elif unit in ("peptide", "residue"):
                        ev = bench_mod.benchmark_run(
                            r, unit=unit, host_contains=args.host,
                            cache_dir=cfg.cache_dir)
                    else:
                        ev = bench_mod.benchmark_contacts(
                            r, cache_dir=cfg.cache_dir,
                            exposed_only=(unit == "exposed"),
                            labels=_structural_labels(args, acc, r, cfg))
                except bench_mod.BenchmarkUnavailable as exc:
                    print(f"  unavailable: {exc}")
                    continue
                print(f"  {ev.note}")
                print(ev.table())
    # One antigen's shortlist is a dozen peptides on a few hundred residues,
    # which cannot resolve the size of shift this unit measures, so the
    # antigens that produced a null are pooled into a joint permutation test.
    # Printed only when more than one did, because with one it would restate
    # the per-antigen block above.
    if len(pooled) > 1:
        print("\n=== escape annotations, pooled across antigens ===")
        try:
            print(bench_mod.pool_escape_avoidance(pooled).table())
        except bench_mod.BenchmarkUnavailable as exc:
            print(f"  unavailable: {exc}")
    return 1 if failures else 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "list":
            return cmd_list()
        if args.command == "screen":
            return cmd_screen(args)
        if args.command == "benchmark":
            return cmd_benchmark(args)
        if args.command == "calibrate":
            return cmd_calibrate(args)
        if args.command == "footprints":
            return cmd_footprints(args)
    except BrokenPipeError:
        # Reading output through `head` or `less` closes the pipe early; that
        # is not an error. Redirect stdout to devnull so the interpreter does
        # not report the failure again while flushing at exit.
        import os
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return 0
    except KeyboardInterrupt:
        print("\ninterrupted", file=sys.stderr)
        return 130
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
