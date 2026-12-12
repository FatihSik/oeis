#!/usr/bin/env bash
# Run in CloudShell:  bash fetch.sh [INSTANCE_ID]
# Shows the progress messages and (once the queue is finished) every result, read from the
# machine's console log. This works whether the machine is running or stopped.
set -euo pipefail
NAME=${NAME:-oeis-batch}
ID=${1:-$(aws ec2 describe-instances --filters Name=tag:Name,Values="$NAME" \
          --query 'Reservations[].Instances[] | sort_by(@, &LaunchTime)[-1].InstanceId' --output text)}
[ "$ID" = "None" ] && { echo "no instance named $NAME"; exit 1; }
aws ec2 describe-instances --instance-ids "$ID" \
  --query 'Reservations[0].Instances[0].[InstanceId,InstanceType,State.Name,PublicIpAddress]' --output text
# strip kernel timestamps and drop the duplicate copy of each message
OUT=$(aws ec2 get-console-output --instance-id "$ID" --latest --output text --query Output | tr -d '\r' \
      | sed -E 's/^\[ *[0-9]+\.[0-9]+\] //' | awk '!seen[$0]++' || true)
echo "== progress"
printf '%s\n' "$OUT" | grep -a 'OEIS-PROGRESS\|OEIS-SETUP' | sed 's/^.*OEIS-/OEIS-/' | tail -25
if printf '%s\n' "$OUT" | grep -aq OEIS-RESULTS-END; then
  echo "== results"
  printf '%s\n' "$OUT" | sed -n '/OEIS-RESULTS-BEGIN/,/OEIS-RESULTS-END/p' | grep -av 'OEIS-RESULTS'
fi
