#!/usr/bin/env bash
# Builds every program used by jobs.txt and runs their self-tests. Exits non-zero if anything fails,
# in which case no job is started. (Earlier runs also built A392188-circulant, A403256 and A399959;
# add them back here if jobs.txt uses them again.)
set -euo pipefail
cd "$(dirname "$0")/.."
if [ "$(uname -m)" = "aarch64" ] || [ "$(uname -m)" = "arm64" ]; then ARCH=-mcpu=native; else ARCH=-march=native; fi
CC=${CC:-gcc}
echo "== building A350953-symmetric-toeplitz/stoep"
(cd A350953-symmetric-toeplitz && $CC -O3 $ARCH -pthread -o stoep stoep.c -lm)
echo "== building A131482-tree-polyominoes/polytree"
(cd A131482-tree-polyominoes && $CC -O3 $ARCH -pthread -o polytree polytree.c)
echo "== self-tests"
(cd A350953-symmetric-toeplitz && python3 check.py "$(nproc)" 11 9)
(cd A131482-tree-polyominoes && python3 check.py "$(nproc)" 20)
echo "== all programs built and tested"
