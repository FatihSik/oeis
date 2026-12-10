#!/usr/bin/env bash
# One-time setup on the cloud machine:  cd ~/ht && bash setup.sh
set -euo pipefail
cd "$(dirname "$0")"
echo "== Turning off the old Gilbreath run (its log is kept)"
sudo systemctl disable --now gilbreath 2>/dev/null || true
echo "== Building"
command -v g++ >/dev/null || { sudo apt-get update -q && sudo apt-get install -y -q build-essential; }
g++ -O3 -std=c++17 -mcpu=native -pthread -o ht ht.cpp
echo "== Selftest"
./ht selftest
chmod +x run_all.sh
echo "== Installing the service"
sudo cp ht.service /etc/systemd/system/ht.service
sudo systemctl daemon-reload
sudo systemctl enable ht
sudo systemctl restart ht
sleep 3
echo
echo "Started on $(nproc) cores. Useful commands (in ~/ht):"
echo "  tail -f run.out            live progress (Ctrl-C only stops the viewing)"
echo "  ./ht status 13             progress / best so far for n = 13 (same for 14, 15, 16)"
echo "  cat results.txt            finished values"
