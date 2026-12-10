#!/usr/bin/env bash
# One-time setup on a cloud machine. Run from ~/gilbreath after copying the code over:
#   bash cloud/setup.sh            # one machine does everything
#   bash cloud/setup.sh 2/4        # this machine is shard 2 of 4 (log: a17-s2.log)
# Builds the program, runs the selftest, and installs a service that starts the run now and
# again automatically every time the machine boots (e.g. after a spot interruption).
set -euo pipefail
cd "$(dirname "$0")/.."
SHARD=${1:-}

if [ -n "$SHARD" ]; then
  LOG="a17-s${SHARD%%/*}.log"
  EXTRA="--shard $SHARD"
else
  LOG="a17.log"
  EXTRA=""
fi

echo "== Installing compiler and primesieve"
sudo apt-get update -q
sudo apt-get install -y -q build-essential libprimesieve-dev

echo "== Building"
make clean >/dev/null 2>&1 || true
make CXXFLAGS="-O3 -std=c++17 -mcpu=native"

echo "== Selftest"
./gilbreath selftest | tail -3

echo "== Installing the service (log: $LOG ${EXTRA})"
sed -e "s|--log /home/ubuntu/gilbreath/a17.log|--log /home/ubuntu/gilbreath/$LOG $EXTRA|" \
  cloud/gilbreath.service | sudo tee /etc/systemd/system/gilbreath.service >/dev/null
sudo systemctl daemon-reload
sudo systemctl enable gilbreath
sudo systemctl restart gilbreath   # starts it, or restarts it on the new build if it was running

sleep 5
echo
echo "Started on $(nproc) cores. Useful commands:"
echo "  ./gilbreath status --log $LOG     this machine's progress"
echo "  tail -f run.out                    live output (Ctrl-C only stops the viewing)"
echo "  sudo systemctl stop gilbreath      pause (resume: sudo systemctl start gilbreath)"
