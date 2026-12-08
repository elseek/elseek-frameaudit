#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
#
# Check a substituted structure against the one it stands in for.
#
# Two of the three structural tiers put coordinates in place of coordinates
# the antigen does not have: a curated relative's entry, or a model a program
# built. Neither may be trusted because it is available, and neither has to be
# taken on trust, because the comparison is free. Every antigen that has its
# own deposited structure can also be given a predicted one, so the two
# exposure tracks can be ranked against each other residue by residue.
#
# This is the command behind the predicted-model chapter of docs/BENCHMARK.md.
# It prints one row per antigen that can referee the comparison, the median
# against the bands the transfer calibration established, and the correlation
# between a chain's agreement and the number of copies of it the deposited
# entry holds -- the directional test of whether the monomer artefact explains
# where the tier does worst.
#
# --burial adds the measurement that settles the one outlier the monomer
# artefact does not reach. Each residue's burial is split into contacts with
# partners near in sequence and contacts with partners far from it. A model
# with the local fold right and its domains packed wrongly agrees on the first
# and not the second, and no confidence floor can catch that, because pLDDT is
# a local measure.
#
# Expect this to take tens of minutes: it is a full pipeline run per antigen.
set -euo pipefail

episieve calibrate \
  --cache .episieve-cache \
  --burial \
  | tee calibration-predicted.txt

echo
echo "Rows marked <- are models whose distant partners agree worse than their"
echo "near ones. That is a wrong domain arrangement, not a wrong local fold."

echo
echo "The other two tiers, for the bands the first one is read against:"
episieve calibrate --tier transfer --cache .episieve-cache \
  | tee calibration-transfer.txt | tail -12
episieve calibrate --tier control --cache .episieve-cache \
  | tee calibration-control.txt | tail -10
