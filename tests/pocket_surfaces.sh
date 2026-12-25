#!/usr/bin/env bash
# Each process gets a fresh RSS high-water mark.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p build/work/bl08
run=$(mktemp -d build/work/bl08/run.XXXXXX)
echo "$run"
for round in 1 2 3; do
    case $round in
        1) methods=(density sdf default) ;;
        2) methods=(sdf default density) ;;
        3) methods=(default density sdf) ;;
    esac
    if (( $# )); then methods=("$@"); fi
    for case in single pair large; do
        for resolution in 4 8; do
            for method in "${methods[@]}"; do
                log="$run/$round-$case-$resolution-$method.log"
                blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 \
                    -P tests/benchmark_pocket_surfaces.py -- "$method" "$case" "$resolution" >"$log" 2>&1
                grep '^BL08 ' "$log" | cut -d' ' -f2- | tee -a "$run/results.jsonl"
            done
        done
    done
done
