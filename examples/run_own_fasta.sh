#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
# Screen your own sequences. The first FASTA record is taken as the reference
# (it defines the coordinate frame); the remaining records form the
# conservation set. Use this for GISAID downloads or unpublished isolates.
set -euo pipefail

episieve screen \
  --fasta "${1:?usage: run_own_fasta.sh <sequences.fasta>}" \
  --percentile 75 \
  --out results/custom
