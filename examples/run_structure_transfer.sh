#!/usr/bin/env bash
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
#
# Screen antigens that have no deposited structure of their own.
#
# Human parainfluenza 1/2/3 and adenovirus C are the part of the catalogue
# where this matters: several of their antigens have nothing filed under their
# own UniProt accession, so without a relative's coordinates they would be
# scored on propensity alone, which benchmarks at chance. Where a curated
# relative exists its exposure is transferred into the antigen's own numbering
# and the transfer is named in the report and in methods.txt.
#
# Compare the two runs below: the second disables the transfer, and the
# accessibility column falls back to propensity for every antigen that depended
# on it.
set -euo pipefail

episieve screen \
  --viruses piv1 piv2 piv3 hadv_c \
  --roles surface \
  --retmax 200 \
  --conformational \
  --cache .episieve-cache \
  --out results/transfer-on

episieve screen \
  --viruses piv1 piv2 piv3 hadv_c \
  --roles surface \
  --retmax 200 \
  --no-transfer \
  --cache .episieve-cache \
  --out results/transfer-off

echo
echo "Structures used, with transfer:"
grep -o 'Structures used:[^.]*\.' results/transfer-on/methods.txt || true
echo
echo "Transfers:"
grep -o 'Transfers used:[^.]*\.' results/transfer-on/methods.txt || true
echo
echo "Structures used, without transfer:"
grep -o 'Structures used:[^.]*\.' results/transfer-off/methods.txt || true
