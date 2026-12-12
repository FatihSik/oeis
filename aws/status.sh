#!/usr/bin/env bash
# Run on the cloud machine:  bash oeis/aws/status.sh
cd "$(dirname "$0")/.."
S=aws/state
echo "== machine: $(nproc) cores, up $(uptime -p)"
[ -f $S/build.out ] && echo "== build: $(tail -1 $S/build.out)"
total=$(grep -cv '^\s*\(#\|$\)' aws/jobs.txt)
done_n=$(wc -l < $S/done.txt 2>/dev/null || echo 0)
echo "== jobs finished: $done_n of $total"
[ -s $S/fails.txt ] && { echo "== failures:"; sort $S/fails.txt | uniq -c; }
[ -f $S/ALL_DONE ] && echo "== ALL DONE - summary in aws/state/summary.txt"
echo "== latest output:"
tail -4 $S/run.out 2>/dev/null
echo "== results so far:"
for f in A*/results.txt; do [ -f "$f" ] && { echo "-- $(dirname "$f")"; cut -c1-220 "$f"; }; done
