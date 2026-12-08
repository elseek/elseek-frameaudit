#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
# Screen the surface antigens of the core respiratory panel:
# influenza A/B, SARS-CoV-2, RSV and hMPV.
set -euo pipefail

episieve screen \
  --viruses core \
  --roles surface \
  --retmax 400 \
  --percentile 75 \
  --min-length 8 --max-length 25 \
  --cache .episieve-cache \
  --out results/core-panel

echo "Top antigens:"
column -t -s $'\t' results/core-panel/antigens.tsv | head -6
