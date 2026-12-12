#!/usr/bin/env bash
# Runs the jobs in aws/jobs.txt one after another (each job uses every core). Started by the
# oeis-jobs systemd service, which restarts it after a reboot or a spot stop; finished jobs are
# remembered in aws/state/done.txt and every job resumes from its own log, so nothing is redone.
# A job that fails 3 times is skipped. When the queue is finished the results are printed to the
# machine's console (readable with aws/fetch.sh even after the machine has stopped) and the machine
# shuts itself down to stop the billing.
set -u
cd "$(dirname "$0")/.."
ROOT=$(pwd)
STATE=$ROOT/aws/state
mkdir -p "$STATE"
touch "$STATE/done.txt" "$STATE/fails.txt"

# messages for the console log (aws ec2 get-console-output): written to /dev/console and, as a
# kernel message, to every kernel console, so they reach the serial console whatever its device name
console() {
  printf '%s\n' "$*" | sudo tee -a /dev/console >/dev/null 2>&1 || true
  printf '<3>%s\n' "$*" | sudo tee /dev/kmsg >/dev/null 2>&1 || true
}
stamp() { date -u +%Y-%m-%dT%H:%M:%SZ; }

if [ -f "$STATE/ALL_DONE" ]; then
  # restarted after finishing (e.g. to copy files off): stop again later so it does not idle for long
  echo "$(stamp) queue already finished - shutting down in 60 minutes (sudo shutdown -c to cancel)"
  sudo shutdown -h +60
  exit 0
fi
console "OEIS-PROGRESS $(stamp) queue started on $(nproc) cores"

for pass in 1 2 3; do
  pending=0
  while IFS= read -r raw || [ -n "$raw" ]; do
    line=$(printf '%s' "${raw%%#*}" | sed 's/[[:space:]]*$//')
    [ -z "$line" ] && continue
    grep -qxF -- "$line" "$STATE/done.txt" && continue
    if [ "$(grep -cxF -- "$line" "$STATE/fails.txt")" -ge 3 ]; then continue; fi
    dir=${line%% *}; cmd=${line#* }
    echo "$(stamp) START  [$dir] $cmd"
    console "OEIS-PROGRESS $(stamp) start: $line"
    if (cd "$ROOT/$dir" && eval "$cmd" < /dev/null); then
      echo "$line" >> "$STATE/done.txt"
      echo "$(stamp) DONE   [$dir] $cmd"
      console "OEIS-PROGRESS $(stamp) done: $line"
    else
      echo "$line" >> "$STATE/fails.txt"
      pending=1
      echo "$(stamp) FAILED [$dir] $cmd"
      console "OEIS-PROGRESS $(stamp) FAILED: $line"
    fi
  done < "$ROOT/aws/jobs.txt"
  [ "$pending" = 0 ] && break
done

{
  echo "# OEIS job queue finished $(stamp) on $(hostname)"
  echo "# jobs that failed 3 times (if any):"
  sort "$STATE/fails.txt" | uniq -c | awk '$1 >= 3 {$1=""; print "#  " $0}'
  for f in "$ROOT"/A*/results.txt; do
    [ -f "$f" ] || continue
    echo "## $(basename "$(dirname "$f")")"
    cat "$f"
  done
} > "$STATE/summary.txt"
touch "$STATE/ALL_DONE"

console "OEIS-RESULTS-BEGIN"
while IFS= read -r l; do console "$l"; sleep 0.6; done < "$STATE/summary.txt"  # stay under the kernel's message rate limit
console "OEIS-RESULTS-END"
echo "$(stamp) all done - see aws/state/summary.txt; shutting down in 20 minutes"
sudo shutdown -h +20
