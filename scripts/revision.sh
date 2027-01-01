#!/usr/bin/env bash
set -e
make build/hl
name="$1"
shift
cp build/hl "build/$name"
cp src/hl.cpp "versions/$name.cpp"
python3 scripts/run.py "$name" dev "results/$name.csv" -j 7 "$@"
python3 scripts/summary.py "results/$name.csv"
