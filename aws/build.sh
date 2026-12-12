#!/usr/bin/env bash
# Builds every program used by jobs.txt and runs their self-tests. Exits non-zero if anything fails,
# in which case no job is started.
set -euo pipefail
cd "$(dirname "$0")/.."
if [ "$(uname -m)" = "aarch64" ] || [ "$(uname -m)" = "arm64" ]; then ARCH=-mcpu=native; else ARCH=-march=native; fi
CXX=${CXX:-g++}
build() {  # folder output source
  echo "== building $1/$2"
  (cd "$1" && $CXX -O3 -std=c++17 $ARCH -pthread -o "$2" "$3")
}
build A392188-circulant circ circ.cpp
build A403256-distinct-sums-products a403256 a403256.cpp
build A399959-klein-bottle-dimers klein klein.cpp
echo "== self-tests"
(cd A392188-circulant && ./circ selftest)
(cd A403256-distinct-sums-products && ./a403256 selftest 13)
(cd A399959-klein-bottle-dimers && ./klein selftest)
echo "== all programs built and tested"
