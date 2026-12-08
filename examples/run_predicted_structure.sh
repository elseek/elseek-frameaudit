#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
#
# Screen the antigens that have no coordinates in either experimental tier.
#
# Eight of the thirty-seven catalogued antigens have nothing deposited under
# their own UniProt accession and no curated relative close enough to transfer
# from, so their exposure falls back to sequence propensity, which benchmarks
# at chance against antibody footprints. --predicted-structure adds a third
# and last tier for exactly those: an AlphaFold model, used only after both
# experimental tiers have failed.
#
# A prediction is not a measurement, and the run says so in four places: a
# console line prefixed with "!", the provenance line in report.html, the
# structure_tier column of antigens.tsv, and a Methods sentence that calls it
# a prediction. Two screens are withheld from a predicted model, because the
# database serves one chain and both are claims about a surface: glycan
# shielding falls back to the sequence sequon inventory, and no conformational
# patch is grown.
#
# Of the eight antigens, four have a model at all and two of those clear the
# mean-pLDDT floor. The two that are refused are the two that should be:
# influenza A M2, whose model is 60 % low-confidence because the protein is
# mostly a transmembrane helix, and hMPV G, which is 65 % very low because it
# is a mucin-like glycoprotein with little ordered structure. A predicted
# surface for either would be a guess wearing a measurement's clothes.
set -euo pipefail

episieve screen \
  --viruses flua flub rsv hmpv piv1 piv2 hcov_229e \
  --genes M2 M1 G F HN N \
  --retmax 200 \
  --predicted-structure \
  --cache .episieve-cache \
  --out results/predicted-on

echo
echo "Which tier stood behind each antigen:"
awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
            {printf "  %-10s %-5s %s\n", $c["virus"], $c["gene"], $c["structure_tier"]}' \
  results/predicted-on/antigens.tsv

echo
echo "What the report says about the models used:"
grep -o 'Models used:[^.]*\.' results/predicted-on/methods.txt || true

echo
echo "And the same run without the tier, for comparison:"
episieve screen \
  --viruses flua flub rsv hmpv piv1 piv2 hcov_229e \
  --genes M2 M1 G F HN N \
  --retmax 200 \
  --cache .episieve-cache \
  --out results/predicted-off >/dev/null
awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) c[$i]=i; next}
            {printf "  %-10s %-5s %s\n", $c["virus"], $c["gene"], $c["structure_tier"]}' \
  results/predicted-off/antigens.tsv
