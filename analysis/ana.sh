#!/usr/bin/env bash
# Run from the analysis directory. Build manually before running:
#   make analyzer
#   ./ana.sh 0020     # Analyze individual signals from data/run0020.root.
#   ./ana.sh 0020 -b  # Build coincidence events from data/run0020.root.
# Outputs are written to rootfile/run0020.root or rootfile/event0020.root.

set -euo pipefail

run_number="${1-0020}"
mode="${2-}"
if [[ "$run_number" =~ ^run([0-9]{4})\.root$ ]]; then
    run_number="${BASH_REMATCH[1]}"
fi
if [[ $# -gt 2 || ! "$run_number" =~ ^[0-9]{1,4}$ || ( -n "$mode" && "$mode" != -b ) ]]; then
    printf 'Usage: %s [run_num [-b]]\n' "$0" >&2
    exit 1
fi
printf -v run_id '%04d' "$((10#$run_number))"

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
filename="run${run_id}.root"
input="data/$filename"
if [[ ! -f "$input" && -f "$filename" ]]; then
    input="$filename"
fi
if [[ ! -f "$input" ]]; then
    printf 'Input not found: %s\n' "$input" >&2
    exit 1
fi

output="rootfile/$filename"
if [[ "$mode" == -b ]]; then
    output="rootfile/event${run_id}.root"
fi
if [[ ! -x ./analyzer ]]; then
    printf 'Analyzer not found. Run make analyzer in %s first.\n' "$PWD" >&2
    exit 1
fi

stage_dir=$(mktemp -d "rootfile/.ana-${run_id}.XXXXXX")
staged_output="$stage_dir/${output##*/}"
trap 'rm -f -- "$staged_output"; rmdir -- "$stage_dir"' EXIT

if [[ "$mode" == -b ]]; then
    ./analyzer -b "$input" "$staged_output"
else
    ./analyzer "$input" "$staged_output"
fi
mv -f -- "$staged_output" "$output"
printf 'Saved: %s\n' "$output"
