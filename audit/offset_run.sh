#!/usr/bin/env bash
set -euo pipefail
unset AUDIT_BENCH HL_TRACE
out=${1:-results/offset}
mkdir -p "$out"
key=$(cat results/offset/holdout.key)
sha256sum -c results/offset/binaries.sha256
for d in 10 20; do
    n=5000
    if [[ $d == 20 ]]; then n=1000; fi
    for solver in hl offset; do
        python3 scripts/run.py "$solver" holdout "$out/${solver}_${d}.csv" -k "$key" -f 12 -d "$d" -n "$n" -j "${JOBS:-6}"
    done
done
