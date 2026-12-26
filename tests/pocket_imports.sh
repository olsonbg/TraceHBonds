#!/usr/bin/env bash
# Linux, Blender 5.3.1. Optional local file is a single FreeVolume snapshot.
set -euo pipefail
if (( $# > 1 )); then
    echo "Usage: bash tests/pocket_imports.sh [snapshot.json]" >&2
    exit 2
fi
snapshot=""
if (( $# )); then snapshot=$(realpath -e "$1"); fi
cd "$(dirname "$0")/.."
mkdir -p build/work/bl12
run=$(mktemp -d build/work/bl12/run.XXXXXX)
echo "$run"
python3 - "$run/lattice.json" <<'PY'
import json
from itertools import product
import sys

# BL09 stress geometry. Volume is an illustrative field, unused by ID coloring.
groups = []
for i in range(3):
    xyz = [[2 + 30*i + x/2, 2 + y/2, 2 + z/2] for x, y, z in product(range(48), repeat=3)]
    groups.append(dict(id=i, count=len(xyz), volume=16431, locations=xyz))
with open(sys.argv[1], "x") as output:
    json.dump([dict(PBC=dict(xyz=[90, 30, 30], angles=[90]*3),
                    probe=dict(size=1), freevolume=groups)], output)
PY
measure() {
    local log="$run/$round-$1.log"
    shift
    blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 \
        -P tests/measure_pocket_import.py -- "$@" > "$log" 2>&1
    grep '^BL12 ' "$log" | cut -d' ' -f2- | tee -a "$run/results.jsonl"
}
sha256sum "$run/lattice.json" examples/blender_pockets.json > "$run/inputs"
if [[ -n "$snapshot" ]]; then sha256sum "$snapshot" >> "$run/inputs"; fi
round=example
measure points -f examples/blender_pockets.json --color-by volume --white 0.883573
measure mesh -f examples/blender_pockets.json --surface --placement unwrap --color-by id
for round in 1 2 3; do
    case $round in
        1) modes=(points 4 8) ;;
        2) modes=(4 8 points) ;;
        3) modes=(8 points 4) ;;
    esac
    for mode in "${modes[@]}"; do
        options=()
        if [[ $mode != points ]]; then options=(--surface --resolution "$mode"); fi
        measure "lattice-$mode" -f "$run/lattice.json" --color-by id "${options[@]}"
    done
    if [[ -n "$snapshot" ]]; then
        measure local-points -f "$snapshot" --color-by count
        measure local-mesh -f "$snapshot" --color-by count --min-count 10 --max-count 100 \
            --surface --placement unwrap --resolution 4
    fi
done
sha256sum -c "$run/inputs"
