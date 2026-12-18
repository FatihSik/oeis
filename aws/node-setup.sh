#!/usr/bin/env bash
# Runs once, as root, on the cloud machine's first boot (from the user-data that launch.sh passes):
# installs the compiler, builds and self-tests the programs, then installs and starts the
# oeis-jobs service. If anything fails, the machine shuts itself down instead of idling.
set -uo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
console() {  # see run-jobs.sh
  printf '%s\n' "$*" > /dev/console 2>/dev/null || true
  printf '<3>%s\n' "$*" > /dev/kmsg 2>/dev/null || true
}
fail() { console "OEIS-SETUP-FAILED: $*"; echo "setup failed: $*"; shutdown -h +5; exit 1; }

console "OEIS-PROGRESS setup started"
shutdown -h +90   # safety net if setup hangs; run-jobs.sh replaces it with the queue's own deadline
export DEBIAN_FRONTEND=noninteractive
apt-get update -q || fail "apt-get update"
apt-get install -y -q build-essential python3 || fail "apt-get install"
chown -R ubuntu:ubuntu "$REPO"
mkdir -p "$REPO/aws/state" && chown ubuntu:ubuntu "$REPO/aws/state"
sudo -u ubuntu bash "$REPO/aws/build.sh" > "$REPO/aws/state/build.out" 2>&1 || { tail -20 "$REPO/aws/state/build.out" | while IFS= read -r l; do console "OEIS-SETUP $l"; done; fail "build or self-test (see aws/state/build.out)"; }
console "OEIS-PROGRESS build and self-tests passed on $(nproc) cores"
sed "s#@REPO@#$REPO#g" "$REPO/aws/oeis-jobs.service" > /etc/systemd/system/oeis-jobs.service
systemctl daemon-reload
systemctl enable --now oeis-jobs || fail "starting the service"
console "OEIS-PROGRESS job queue started"
