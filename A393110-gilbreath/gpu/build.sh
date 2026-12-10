#!/bin/bash
# Builds the GPU benchmark. Needs primesieve (brew install primesieve) and the Xcode command line tools.
set -e
cd "$(dirname "$0")"
P=$(brew --prefix)
clang++ -O3 -std=c++17 -fobjc-arc -I"$P/include" gpu_bench.mm -L"$P/lib" -lprimesieve \
  -framework Metal -framework Foundation -o gpu_bench
echo "Built ./gpu_bench - now run:  ./gpu_bench"
