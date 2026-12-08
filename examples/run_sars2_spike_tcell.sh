#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
# Deep screen of a single antigen, including MHC class I/II binding.
# This queries IEDB once per allele, so it takes a few minutes.
set -euo pipefail

episieve screen \
  --viruses sars2 --genes S \
  --retmax 400 \
  --with-tcell --reference-panel \
  --cache .episieve-cache \
  --out results/sars2-spike

echo "Top 10 epitopes:"
cut -f1,8,9,11,12,14,31 results/sars2-spike/epitopes.tsv | column -t | head -11
