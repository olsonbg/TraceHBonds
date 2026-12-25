#!/usr/bin/env bash
# Optional Blender 5 checks, independent of the four-tool build.
set -Eeuo pipefail
cd "$(dirname "$0")/.."
if (( $# > 2 )); then
    echo "Usage: bash tests/blender.sh [CHAINS.json [STRUCTURE.json]]" >&2
    exit 2
fi
mkdir -p build/work/bl06
run=$(mktemp -d "$PWD/build/work/bl06/run.XXXXXX")
echo "Blender logs and PNG files in $run"
trap 'echo "Blender check failed. See $run" >&2' ERR
blender_check=(blender -b --factory-startup -t 4 -noaudio --python-exit-code 1)
inputs=()
if (( $# )); then
    inputs=(-- "$@")
fi
"${blender_check[@]}" -P tests/check_blender.py "${inputs[@]}" > "$run/geometry.log" 2>&1
grep 'Blender import checks passed' "$run/geometry.log"
check_views() {
    local prefix="$run/$1" input="$2"
    "${blender_check[@]}" -P blender/hbchain.py \
        --python-expr 'import bpy; s=bpy.context.scene; s.cycles.samples=8; s.render.resolution_percentage=50' \
        -o "$prefix-####" -f 1,31 -P tests/check_blender_render.py \
        -- -f "$input" > "$prefix.log" 2>&1
    grep 'Rendered views passed' "$prefix.log"
}
check_views synthetic tests/blender_chains.json
if (( $# )); then
    check_views reference "$1"
fi
