#!/bin/sh
# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
#
# One figure of the paper, from coordinates, in under two minutes.
#
# Decompresses the fifteen cases' coordinate files, computes every feature on
# the bound and the unbound structures of each, and recomputes the
# bound-against-free drop of `bfactor_z`, comparing it with the figure the
# run behind the paper produced. Needs no network and no cache.
#
# Usage: ./run.sh            (from this directory, or by its full path)
set -eu

here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
work=${1:-$here/work}
root=$(CDPATH= cd -- "$here/../../.." && pwd)

mkdir -p "$work/structures"
for f in "$here"/structures/*.pdb.gz; do
    out="$work/structures/$(basename "$f" .gz)"
    [ -f "$out" ] || gzip -dc "$f" > "$out"
done
echo "coordinates: $(ls "$work/structures" | wc -l) files in $work/structures"

rm -f "$work/features.jsonl"
python3 "$here/../features.py" \
    --cases "$here/cases.txt" \
    --structures "$work/structures" \
    --out "$work/features.jsonl"
echo

PYTHONPATH="$root${PYTHONPATH:+:$PYTHONPATH}" \
    python3 "$here/reproduce.py" --features "$work/features.jsonl"
