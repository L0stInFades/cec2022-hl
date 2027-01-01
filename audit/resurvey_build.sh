#!/usr/bin/env bash
# Build either follow-up in isolation. Leave matching executables untouched.
set -euo pipefail
name=${1:-resurvey}
case "$name" in
    resurvey|offset) ;;
    *) exit 2 ;;
esac
d=build/independent-$name
mkdir -p "$d/src"
cp src/*.hpp src/hl.cpp "$d/src/"
patch -s -d "$d" -p1 <"audit/$name.patch"
/usr/bin/g++ -std=c++20 -O3 -march=native -fno-math-errno -ffp-contract=off -DNDEBUG -Ibuild -Isrc -Wall -Wextra build/judge.o "$d/src/hl.cpp" -o "$d/$name"
if git rev-parse --verify --quiet "hl-f12-$name^{commit}" >/dev/null; then
    cmp "$d/src/section.hpp" <(git show "hl-f12-$name:src/section.hpp")
fi
if [[ -e build/$name ]]; then
    cmp "$d/$name" "build/$name"
else
    cp "$d/$name" "build/$name"
fi
sha256sum -c "results/$name/binaries.sha256"
