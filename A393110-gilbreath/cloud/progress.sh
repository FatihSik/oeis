#!/usr/bin/env bash
# Combined progress of the cloud run, from your Mac. Give the IP of every running cloud machine:
#   bash cloud/progress.sh 40.192.34.192
#   bash cloud/progress.sh 40.192.34.192 18.60.1.2 18.60.3.4
# Copies each machine's shard log (only the new part), shows each shard, then merges all of
# them with this Mac's gilbreath.log and shows the combined verified range, pi(x) and G.
set -uo pipefail
cd "$(dirname "$0")/.."
KEY=${KEY:-$HOME/Downloads/gilbreath-hyd.pem}
D=cloud-logs
mkdir -p "$D"

for ip in "$@"; do
  rsync -az -e "ssh -i $KEY -o StrictHostKeyChecking=accept-new -o ConnectTimeout=10" \
    "ubuntu@$ip:gilbreath/a17*.log" "$D/" 2>/dev/null \
    || echo "($ip not reachable right now - using its last copy, if any)"
done

shopt -s nullglob
logs=("$D"/a17*.log)
if [ ${#logs[@]} -eq 0 ]; then echo "No cloud logs copied yet."; exit 1; fi

for f in "${logs[@]}"; do
  echo "== $(basename "$f")"
  ./gilbreath status --log "$f" | sed -n '3,5p'
done

extra=()
[ -f gilbreath.log ] && extra=(gilbreath.log)
rm -f "$D/combined.log"
if ! ./gilbreath merge "${logs[@]}" "${extra[@]}" --out "$D/combined.log" > "$D/merge.txt"; then
  echo; echo "*** The merge found a problem: ***"; cat "$D/merge.txt"; exit 1
fi
echo
echo "== Combined: cloud shards + this Mac's log ($(grep -o 'Chunks in more than one log: .*' "$D/merge.txt"))"
./gilbreath status --log "$D/combined.log"
