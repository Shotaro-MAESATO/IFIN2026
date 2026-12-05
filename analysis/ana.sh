#!/usr/bin/env bash
# Run from the analysis directory. Build manually before running:
#   make analyzer
#   ./ana.sh 0020     # Analyze individual signals from completed wave splits.
#   ./ana.sh 0020 -b  # Build coincidence events from completed wave splits.
#   ./ana.sh 0020 -b --wave --verbose 1  # Save processed waveforms.
#   ./ana.sh 0077 --wave -b  # Save original waveforms in built events.
#   ./ana.sh 0077 --wave -b -n 3  # Use at most the first three completed splits.
#   ./ana.sh 0020 --raw  # Read data/run0020.root instead.
# Completed splits are snapshotted at startup and read one at a time.
# No merged input ROOT file is created.
# Outputs are written to rootfile/run0020.root or rootfile/event0020.root.

set -euo pipefail

usage() {
    printf 'Usage: %s run_num [--raw] [--wave] [-n N|--max-files N] [-b] [--verbose 0|1]\n' "$0" >&2
    exit 1
}

if [[ $# -eq 0 || "${1-}" == -* ]]; then
    printf 'Error: run number is required.\n' >&2
    usage
fi
run_number="$1"
shift
if [[ "$run_number" =~ ^run([0-9]{4})\.root$ ]]; then
    run_number="${BASH_REMATCH[1]}"
fi
[[ "$run_number" =~ ^[0-9]{1,4}$ ]] || usage

max_files=0
use_wave_splits=true
build_events=false
save_waveforms=false
verbose_level=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --wave)
            save_waveforms=true
            shift
            ;;
        --raw)
            use_wave_splits=false
            shift
            ;;
        -n|--max-files)
            [[ $# -ge 2 && "${2-}" =~ ^[1-9][0-9]{0,8}$ ]] || usage
            max_files="$2"
            shift 2
            ;;
        -b)
            build_events=true
            shift
            ;;
        --no-waveforms)
            save_waveforms=false
            shift
            ;;
        --verbose)
            [[ $# -ge 2 && "${2-}" =~ ^[01]$ ]] || usage
            verbose_level="$2"
            shift 2
            ;;
        *) usage ;;
    esac
done
if [[ "$use_wave_splits" == false && "$max_files" != 0 ]]; then
    printf 'Error: --max-files cannot be used with --raw.\n' >&2
    exit 1
fi
printf -v run_id '%04d' "$((10#$run_number))"

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
if [[ ! -x ./analyzer ]]; then
    printf 'Analyzer not found. Run make analyzer in %s first.\n' "$PWD" >&2
    exit 1
fi

filename="run${run_id}.root"
input=""
if [[ "$use_wave_splits" == false ]]; then
    input_directory=$(./analyzer --print-input-path)
    input="$input_directory/$filename"
    if [[ ! -f "$input" ]]; then
        printf 'Input not found: %s\n' "$input" >&2
        exit 1
    fi
fi

output="rootfile/$filename"
if [[ "$build_events" == true ]]; then
    output="rootfile/event${run_id}.root"
fi
mkdir -p rootfile
stage_dir=$(mktemp -d "rootfile/.ana-${run_id}.XXXXXX")
staged_output="$stage_dir/${output##*/}"
trap 'rm -f -- "$staged_output"; rmdir -- "$stage_dir"' EXIT

# Let the foreground analyzer finalize its ROOT file on terminal interrupt.
trap ':' INT
options=(--verbose "$verbose_level")
if [[ "$build_events" == true ]]; then
    options+=(-b)
fi
if [[ "$save_waveforms" == true ]]; then
    options+=(--wave)
fi
if [[ "$use_wave_splits" == true ]]; then
    options+=(--wave-run "$((10#$run_id))")
    if [[ "$max_files" != 0 ]]; then
        options+=(--max-files "$max_files")
    fi
    ./analyzer "${options[@]}" "$staged_output"
else
    ./analyzer "${options[@]}" "$input" "$staged_output"
fi
mv -f -- "$staged_output" "$output"
printf 'Saved: %s\n' "$output"
