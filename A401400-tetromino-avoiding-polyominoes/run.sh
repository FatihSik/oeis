#!/bin/bash
# Extend A401400 (O), A401401 (T), A401402 (S), A401403 (I): free polyominoes avoiding a tetromino.
# Uses half the cores. Each sequence gets an equal share of the time budget (default 3 hours total);
# within its share it runs N = (published + 1), (published + 2), ... and stops before a run that would
# not finish in the remaining share (predicted from the growth of the previous runs). Every finished
# run is kept in results/, so stopping the script early loses only the run in progress.
#   ./run.sh            (3 hours)      ./run.sh 2            (2 hours)
set -e
cd "$(dirname "$0")"
HOURS=${1:-3}
THREADS=${THREADS:-$(( $(sysctl -n hw.logicalcpu 2>/dev/null || nproc) / 2 ))}
[ "$THREADS" -lt 1 ] && THREADS=1
echo "Building..."
cc -O3 -pthread -o polyavoid polyavoid.c
echo "Self-test (checks every published term; takes a few seconds)..."
python3 check.py "$THREADS"
mkdir -p results
SHARE=$(( HOURS * 3600 / 4 ))
echo "Using $THREADS threads, $SHARE seconds per sequence. Started $(date)."
for job in "O 19 A401400" "T 22 A401401" "S 19 A401402" "I 21 A401403"; do
  set -- $job; P=$1; N=$2; SEQ=$3
  START=$(date +%s); PREV=0
  while true; do
    T0=$(date +%s)
    ./polyavoid "$P" "$N" "$THREADS" 10 > "results/$SEQ-n$N.tmp"
    mv "results/$SEQ-n$N.tmp" "results/$SEQ-n$N.txt"
    T1=$(date +%s); DT=$(( T1 - T0 )); [ "$DT" -lt 1 ] && DT=1
    echo "$SEQ: n = $N done in $DT s ($(date +%H:%M))"
    if [ "$PREV" -gt 0 ]; then RATIO10=$(( 10 * DT / PREV )); else RATIO10=40; fi
    [ "$RATIO10" -lt 20 ] && RATIO10=20
    NEXT=$(( DT * RATIO10 / 10 ))
    LEFT=$(( SHARE - (T1 - START) ))
    if [ "$NEXT" -gt "$LEFT" ]; then break; fi
    PREV=$DT; N=$(( N + 1 ))
  done
done
echo "All done $(date). Results are in results/ (the largest n for each sequence is the one to use)."
