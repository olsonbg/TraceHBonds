#!/usr/bin/env bash
# Run from the repository root. CI supplies its fresh directory for fixture reuse.
set -euo pipefail
ulimit -c 0
build=$(realpath "${1:?Pass the CMake build directory}")
if [[ $# == 1 ]]; then
    run=$(mktemp -d "$build/cli.XXXXXX")
elif [[ $# == 2 && -d $2 && -z $(find "$2" -mindepth 1 -print -quit) ]]; then
    run=$(realpath "$2")
else
    echo "Usage: bash tests/cli.sh BUILD_DIRECTORY [EMPTY_DIRECTORY]" >&2
    exit 1
fi
echo "CLI regression outputs in $run"
# The Python drivers use assertions to verify results.
unset PYTHONOPTIMIZE

version=$(sed -n 's/^CMAKE_PROJECT_VERSION:STATIC=//p' "$build/CMakeCache.txt")
# CMake 3.10 generates the version header without caching CMAKE_PROJECT_VERSION.
if [[ -z $version ]]; then
    version=$(sed -n 's/^#define TraceHBonds_VERSION "\(.*\)"$/\1/p' "$build/TraceHBondsConfig.h")
fi
python3 -B tests/check_version.py "$build" "$version"
python3 -B tests/check_molecule_sources.py "$build"
python3 -B tests/check_freevolume_cli.py "$build/src/FreeVolume"
python3 -B tests/check_atom_radii.py "$build/src/FreeVolume" "$run/maps"
python3 -B tests/check_probe_radius.py "$build" "$run/probes"
python3 -B tests/check_volume_json.py "$build" "$run/probes" "$run/volume-json"
python3 -B tests/check_volume_messages.py "$build" "$run/probes" "$run/messages"
python3 -B tests/check_lammps_ids.py "$build" "$run/ids"
python3 -B tests/check_help_examples.py "$build" "$run" "$run/help-examples"
python3 -B tests/check_analysis_output.py "$build" "$run/ids" "$run/output"
python3 -B tests/check_output_collisions.py "$build" "$run/ids" "$run/collisions"
python3 -B tests/check_filename_arguments.py "$build" "$run/ids" "$run/filenames"
bash tests/check_legacy_cleanup.sh "$build" "$run/ids" "$run/legacy-cleanup"
python3 -B tests/check_pairdist_frames.py "$build/src/PairDist" "$run/ids" "$run/pairdist"
python3 -B tests/check_analysis_frames.py "$build" "$run" "$run/analysis"
python3 -B tests/check_pairdist_reference.py
python3 -B tests/check_pair_distribution.py "$build/src/PairDist" "$run/distributions"
python3 -B tests/check_pair_partials.py "$build/src/PairDist" "$run/partials"

echo "CLI regression suite passed for all five tools"
