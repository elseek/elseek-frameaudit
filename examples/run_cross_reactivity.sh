#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
# The positive control for the panel cross-reactivity screen: two spike
# glycoproteins that genuinely resemble each other, HCoV-OC43 and HCoV-HKU1,
# 66 % identical. Across the core panel no candidate shares a six-residue run
# with another antigen; this run shows that the screen fires when one does.
# The measured result is in docs/BENCHMARK.md.
set -euo pipefail

episieve screen \
  --viruses hcov_oc43 hcov_hku1 \
  --genes S \
  --retmax 400 \
  --percentile 75 \
  --min-length 8 --max-length 25 \
  --self-similarity \
  --cache .episieve-cache \
  --out results/cross-reactivity

echo "Candidates sharing a stretch with the other spike:"
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) col[$i] = i
                      print "virus\tstart\tend\tpeptide\trun\tidentity\tnearest"; next}
             $col["panel_nearest"] != "" {
                 print $col["virus"] "\t" $col["start"] "\t" $col["end"] "\t" \
                       $col["peptide"] "\t" $col["panel_identical_run"] "\t" \
                       $col["panel_local_identity"] "\t" $col["panel_nearest"]}' \
  results/cross-reactivity/epitopes.tsv | column -t -s $'\t'
