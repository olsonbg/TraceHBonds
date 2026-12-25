#!/usr/bin/env bash
# Run from the repository root after a Linux Release build with Unix Makefiles.
set -euo pipefail
ulimit -c 0
build=$(realpath "${1:?Pass the CMake build directory}")
run=$(mktemp -d "$build/ci.XXXXXX")
echo "Regression outputs in $run"

# Repeated declarations are legal, so syntax checking alone misses a broken guard.
printf '#include "sizehistPrint.h"\n%.0s' 1 2 > "$run/histogram.cpp"
header_flags=(-Wall -Wextra -Werror -DPTHREADS -Isrc -I"$build")
c++ "${header_flags[@]}" -fsyntax-only "$run/histogram.cpp"
c++ "${header_flags[@]}" -E -P "$run/histogram.cpp" > "$run/histogram.ii"
for name in PrintHistogramChain PrintHistogramMolecules; do
    if [[ $(grep -Ec "\\b$name[[:space:]]*\\(" "$run/histogram.ii") != 1 ]]; then
        echo "Expected one declaration of $name after including sizehistPrint.h twice" >&2
        exit 1
    fi
done

version=$(sed -n 's/^CMAKE_PROJECT_VERSION:STATIC=//p' "$build/CMakeCache.txt")
# CMake 3.10 generates the version header without caching CMAKE_PROJECT_VERSION.
if [[ -z $version ]]; then
    version=$(sed -n 's/^#define TraceHBonds_VERSION "\(.*\)"$/\1/p' "$build/TraceHBondsConfig.h")
fi
python3 -B tests/check_version.py "$build" "$version"
python3 -B tests/check_molecule_sources.py "$build"
python3 -B tests/check_archive.py "$build"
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

flags=(-O3 -march=native -flto=auto -Isrc)
libs=(-pthread -lboost_iostreams -lbz2 -llzma -lz)
if grep -qx 'TRACE_ZSTD:INTERNAL=ON' "$build/CMakeCache.txt"; then
    libs+=(-lzstd)
fi
for unit in frame_selection pointer_cleanup pair_grid arc_snapshot lammps_snapshot lammps_frames lifetime minimum_image_distance angle_controls freevolume_groups lammps_molecules; do
    c++ "${flags[@]}" -DPTHREADS -I"$build" "tests/$unit.cpp" "$build/src/libTraceCore.a" \
        "${libs[@]}" -o "$run/$unit"
done
"$run/pointer_cleanup"
timeout 10 "$run/frame_selection"
"$run/pair_grid"
c++ "${flags[@]}" -DPTHREADS -DTHB_TEST_PAIR_ORDER -I"$build" \
    src/pairDistMain.cpp src/WorkerThreads.cpp tests/pair_order.cpp "$build/src/libTraceCore.a" \
    "${libs[@]}" -o "$run/pair_order"
python3 -B tests/check_pair_workers.py "$build/src/PairDist" "$run/pair_order" "$run/ids" "$run/workers"
python3 -B tests/check_lammps_frames.py "$run/lammps_frames" "$run/ids/atoms" "$run/frames"
python3 -B tests/check_zstd_input.py "$build" "$run" "$run/zstd"
python3 -B tests/check_molecule_ids.py "$build" "$run"
python3 -B tests/check_molassign.py "$build" "$run"
for workers in 1 4; do
    SLURM_CPUS_PER_TASK=$workers timeout 30 "$run/arc_snapshot" tests/arc_snapshot.arc
    SLURM_CPUS_PER_TASK=$workers timeout 30 "$run/lammps_snapshot" tests/lammps_snapshot.dump
    SLURM_CPUS_PER_TASK=$workers timeout 30 "$run/lifetime"
done
python3 -B tests/audit_lammps_indexing.py "$build" "$run/lammps_snapshot" "$run/index"
"$run/minimum_image_distance"
"$run/angle_controls" raw
"$run/angle_controls" periodic
(ulimit -s 128 && "$run/freevolume_groups")

# Explicit draws exercise the grid and pocket geometry without a trajectory.
c++ "${flags[@]}" -DTHB_REPLAY_FREEVOLUME -DTHB_PROFILE_FREEVOLUME \
    tests/freevolume_replay.cpp src/freeVolume.cpp src/Point.cpp -o "$run/replay"
python3 -B tests/check_freevolume_replay.py "$run/replay" "$run/replayed"
python3 -B tests/check_volume_bounds.py "$run/replay" "$run/volumes"
c++ "${flags[@]}" tests/integration_stopping.cpp -o "$run/integration"
"$run/integration"
c++ "${flags[@]}" tests/cell_stopping.cpp src/Point.cpp -o "$run/cell"
"$run/cell"
