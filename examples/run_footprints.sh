#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
#
# Build the antibody footprint label set from solved complexes.
#
# The contact benchmark was built on IEDB's curated discontinuous epitopes,
# and it rests on one antigen: SARS-CoV-2 spike supplies 772 footprints and no
# other catalogued antigen reaches sixty. The limit is in the curation, not in
# the evidence. Every antibody-antigen complex in the PDB already carries the
# footprint in its coordinates, and reading it needs no curator: the antigen
# residues within 4.5 A of the antibody are the epitope.
#
# Two things have to be installed first, because neither is a plain Python
# dependency and the detector is useless without both:
#
#   pip install 'episieve[complexes]'   # ANARCI, for its germline HMM library
#   apt-get install hmmer               # or: conda install -c bioconda hmmer
#
# ANARCI can be skipped if a copy of its ALL.hmm is pointed at instead:
#
#   export EPISIEVE_IG_HMM=/path/to/ALL.hmm
#
# Expect this to take a while. Each entry is one coordinate download, and a
# spike trimer runs to tens of megabytes; --limit bounds it for a first look.
set -euo pipefail

# One antigen, every footprint listed, so the output can be read against the
# published epitopes of the antibodies it names.
episieve footprints \
  --viruses rsv --genes F \
  --antibodies \
  --cache .episieve-cache \
  | tee footprints-rsv-F.txt

echo
echo "Now the same antigen with its relatives' complexes read in as well."
echo "SIFTS assigns each entry to the accession of the isolate it was solved"
echo "from, so a protein sequenced in many strains has its complexes split"
echo "across accessions and most of them are invisible to any one of them."
echo "Each transferred footprint carries the fraction of its own residues the"
echo "relative shares with the antigen, which is a sharper figure than the"
echo "whole-chain identity: a conserved epitope transfers at 1.00 and a"
echo "variable loop does not."
episieve footprints \
  --viruses rsv --genes F \
  --find-relatives --antibodies \
  --cache .episieve-cache \
  | tee footprints-rsv-F-relatives.txt

echo
echo "The whole catalogue, written out one row per footprint."
echo "--out writes both label sets in one table. A footprint transferred from"
echo "a relative lands on the right positions whether or not the side chains"
echo "there are the same, so the primary set takes only the positions where"
echo "the relative carries the same residue, residue by residue rather than by"
echo "a threshold on a footprint average, and the sensitivity set takes every"
echo "position the antibody touched. The residues and identical columns hold"
echo "them; --label-set chooses which the printed summary counts."
echo "A sibling manifest records the thresholds and the table's digest, so the"
echo "next stage names its inputs instead of matching them with a glob."
episieve footprints \
  --find-relatives \
  --label-set primary \
  --out footprints.tsv \
  --cache .episieve-cache \
  | tee footprints-all.txt

echo
echo "And the benchmark scored against these labels instead of IEDB's."
echo "Same tracks, same evaluation, different evidence -- which is the point:"
echo "the two answers can be compared rather than argued about."
episieve benchmark \
  --viruses rsv --genes F \
  --unit contact exposed \
  --contact-source structure --contact-relatives \
  --cache .episieve-cache \
  | tee benchmark-rsv-F-structural-labels.txt
