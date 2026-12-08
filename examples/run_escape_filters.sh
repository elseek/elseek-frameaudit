#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
#
# The conservation term, and the two filters the escape benchmark produced.
#
# Conservation carries the largest single weight in the composite and is the
# one component the peptide and footprint label sets cannot test: a footprint
# records where an antibody reached, not whether the virus can afford to change
# there. The escape unit tests it, against IEDB's discontinuous records that
# cite no structure -- alanine scans, mutagenesis panels and escape selections.
#
# Run in order. The first command gives the per-residue table and then the same
# labels against the reported shortlist; the rest show what the two filters do
# to that shortlist. Results and their limits are in docs/BENCHMARK.md.
set -euo pipefail

CACHE=${CACHE:-.episieve-cache}
OUT=${OUT:-out-escape}

# 1. The measurement. Both permutation tails are printed, because the result
#    is enrichment rather than depletion and a one-sided table would read as
#    reassurance.
episieve benchmark --viruses sars2 flua --genes S HA \
    --unit escape --cache "$CACHE"

# 2. The default shortlist, for reference.
episieve screen --viruses sars2 --genes S \
    --cache "$CACHE" --out "$OUT/default"

# 3. A hard conservation floor. A strain-coverage constraint, not escape
#    protection: escape substitutions are rare variants that a few hundred
#    homologues cannot resolve. Influenza A HA yields nothing at 0.90 or above,
#    which is a fact about the antigen rather than a defect in the filter.
episieve screen --viruses sars2 --genes S \
    --min-conservation 0.95 --cache "$CACHE" --out "$OUT/floor"

# 4. The annotations themselves, in place of the proxy. On spike this keeps 4
#    of 12 candidates; demanding no annotated residue at all keeps none, since
#    445 of its 1273 positions carry one.
episieve screen --viruses sars2 --genes S \
    --avoid-escape --cache "$CACHE" --out "$OUT/escape"

# 5. Both. The three survivors on spike sit at 1136, 570 and 36 -- outside the
#    receptor-binding domain, which is where the mapped escape is.
episieve screen --viruses sars2 --genes S \
    --min-conservation 0.95 --avoid-escape \
    --cache "$CACHE" --out "$OUT/both"

echo
echo "Shortlist sizes:"
for d in default floor escape both; do
    printf '  %-8s %s\n' "$d" "$(($(wc -l < "$OUT/$d/epitopes.tsv") - 1))"
done
echo
echo "The methods paragraph records both filters and both caveats:"
echo "  $OUT/both/methods.txt"
