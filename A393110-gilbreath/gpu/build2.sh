#!/bin/bash
# Builds the v3 GPU benchmark (barrier-free kernel + CPU/GPU pipeline test).
set -e
cd "$(dirname "$0")"
P=$(brew --prefix)
clang++ -O3 -std=c++17 -fobjc-arc -I"$P/include" gpu_bench2.mm -L"$P/lib" -lprimesieve \
  -framework Metal -framework Foundation -o gpu_bench2
echo "Built ./gpu_bench2 - now run:  ./gpu_bench2"
