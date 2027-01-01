#!/usr/bin/env bash
# Keep the secondary search separate from the v8 and v7 executables.
set -euo pipefail
d=build/independent-resurvey
mkdir -p "$d/src"
cp src/*.hpp src/hl.cpp "$d/src/"
patch -s -d "$d" -p1 <audit/resurvey.patch
/usr/bin/g++ -std=c++20 -O3 -march=native -fno-math-errno -ffp-contract=off -DNDEBUG -Ibuild -Isrc -Wall -Wextra build/judge.o "$d/src/hl.cpp" -o "$d/resurvey"
cmp "$d/src/section.hpp" <(git show hl-f12-resurvey:src/section.hpp)
if [[ -e build/resurvey ]]; then
    cmp "$d/resurvey" build/resurvey
else
    cp "$d/resurvey" build/resurvey
fi
sha256sum -c results/resurvey/binaries.sha256
