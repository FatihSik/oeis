#!/usr/bin/env bash
# Run in CloudShell once the results are safe:  bash cleanup.sh
# Cancels the spot request(s) and terminates the machine(s) named oeis-batch (this deletes their
# disks). Asks before doing anything.
set -euo pipefail
NAME=${NAME:-oeis-batch}
IDS=$(aws ec2 describe-instances --filters Name=tag:Name,Values="$NAME" \
      Name=instance-state-name,Values=pending,running,stopping,stopped --query 'Reservations[].Instances[].InstanceId' --output text)
[ -z "$IDS" ] && { echo "nothing named $NAME"; exit 0; }
SIRS=$(aws ec2 describe-instances --instance-ids $IDS --query 'Reservations[].Instances[].SpotInstanceRequestId' --output text)
echo "Instances: $IDS"
echo "Spot requests: $SIRS"
read -r -p "Cancel these spot requests and terminate these instances (their disks are deleted)? [y/N] " a
[ "$a" = "y" ] || { echo "nothing done"; exit 0; }
[ -n "$SIRS" ] && [ "$SIRS" != "None" ] && aws ec2 cancel-spot-instance-requests --spot-instance-request-ids $SIRS --output text
aws ec2 terminate-instances --instance-ids $IDS --output text
echo "done"
