#!/usr/bin/env bash
# Launches one spot machine that clones this repository, builds and self-tests the programs, and
# works through aws/jobs.txt on its own. Run it in AWS CloudShell (any region with Graviton4).
#
#   bash launch.sh --key KEY_PAIR_NAME --sg SECURITY_GROUP_ID [--max-price 1.60] [--name oeis-batch]
#                  [--repo https://github.com/FatihSik/oeis.git] [--dry-run]
#
# It tries every 192-core Graviton4 type (c8g/m8g/r8g, .48xlarge and .metal-48xl) in every zone of
# the security group's VPC, cheapest current spot price first, skipping any above --max-price, until
# one launch succeeds (spot capacity for these sizes is often short in one zone or type).
# The request is persistent with stop-on-interruption: if AWS reclaims the machine it is stopped,
# not deleted, and restarted automatically when capacity returns; the work resumes from the logs.
set -euo pipefail

KEY=""; SG=""; MAXP="1.60"; NAME="oeis-batch"; REPO="https://github.com/FatihSik/oeis.git"; DRY=0
while [ $# -gt 0 ]; do
  case "$1" in
    --key) KEY=$2; shift 2 ;;
    --sg) SG=$2; shift 2 ;;
    --max-price) MAXP=$2; shift 2 ;;
    --name) NAME=$2; shift 2 ;;
    --repo) REPO=$2; shift 2 ;;
    --dry-run) DRY=1; shift ;;
    *) echo "unknown option $1"; exit 1 ;;
  esac
done
[ -n "$KEY" ] && [ -n "$SG" ] || { echo "usage: bash launch.sh --key KEY_PAIR_NAME --sg SECURITY_GROUP_ID [--max-price 1.60]"; exit 1; }

REGION=${AWS_REGION:-$(aws configure get region)}
echo "Region: $REGION"
if [ "$(aws ec2 describe-instances --filters Name=tag:Name,Values="$NAME" Name=instance-state-name,Values=pending,running,stopping,stopped \
       --query 'length(Reservations[].Instances[])' --output text)" != "0" ]; then
  echo "An instance named $NAME already exists (running or stopped). Use cleanup.sh first, or --name something-else."
  exit 1
fi

AMI=$(aws ssm get-parameter --name /aws/service/canonical/ubuntu/server/24.04/stable/current/arm64/hvm/ebs-gp3/ami-id \
      --query Parameter.Value --output text)
VPC=$(aws ec2 describe-security-groups --group-ids "$SG" --query 'SecurityGroups[0].VpcId' --output text)
echo "Ubuntu 24.04 arm64 image: $AMI   VPC: $VPC"

USERDATA=$(mktemp)
cat > "$USERDATA" <<EOF
#!/bin/bash
exec > >(tee -a /var/log/oeis-setup.log) 2>&1
echo "OEIS-PROGRESS cloning $REPO" > /dev/console
sudo -u ubuntu git clone --depth 1 "$REPO" /home/ubuntu/oeis || { echo "OEIS-SETUP-FAILED: git clone" > /dev/console; shutdown -h +5; exit 1; }
bash /home/ubuntu/oeis/aws/node-setup.sh
EOF

TYPES="c8g.48xlarge c8g.metal-48xl m8g.48xlarge m8g.metal-48xl r8g.48xlarge r8g.metal-48xl"
CANDS=$(mktemp)
for t in $TYPES; do
  aws ec2 describe-spot-price-history --instance-types "$t" --product-descriptions Linux/UNIX \
    --start-time "$(date -u +%Y-%m-%dT%H:%M:%S)" \
    --query 'SpotPriceHistory[].[SpotPrice,InstanceType,AvailabilityZone]' --output text >> "$CANDS" || true
done
sort -n "$CANDS" -o "$CANDS"
echo "Current spot prices (USD/hour), cheapest first:"
cat "$CANDS"

launched=""
while read -r price type az; do
  [ -z "$price" ] && continue
  if awk -v p="$price" -v m="$MAXP" 'BEGIN{exit !(p > m)}'; then echo "  $type $az at \$$price is above the cap \$$MAXP - skipped"; continue; fi
  SUB=$(aws ec2 describe-subnets --filters Name=vpc-id,Values="$VPC" Name=availability-zone,Values="$az" \
        --query 'Subnets[0].SubnetId' --output text)
  [ "$SUB" = "None" ] && continue
  echo "Trying $type in $az (\$$price/h)..."
  if [ "$DRY" = 1 ]; then echo "  (dry run - not launching)"; continue; fi
  if ID=$(aws ec2 run-instances --image-id "$AMI" --instance-type "$type" --key-name "$KEY" \
        --subnet-id "$SUB" --security-group-ids "$SG" --associate-public-ip-address \
        --instance-market-options "{\"MarketType\":\"spot\",\"SpotOptions\":{\"MaxPrice\":\"$MAXP\",\"SpotInstanceType\":\"persistent\",\"InstanceInterruptionBehavior\":\"stop\"}}" \
        --block-device-mappings '[{"DeviceName":"/dev/sda1","Ebs":{"VolumeSize":40,"VolumeType":"gp3","DeleteOnTermination":true}}]' \
        --metadata-options HttpTokens=required \
        --tag-specifications "ResourceType=instance,Tags=[{Key=Name,Value=$NAME}]" \
        --user-data "file://$USERDATA" --query 'Instances[0].InstanceId' --output text 2>/tmp/launch-err); then
    launched=$ID; echo "Launched $ID ($type, $az)"; break
  else
    echo "  failed: $(tail -1 /tmp/launch-err)"
  fi
done < "$CANDS"
rm -f "$USERDATA" "$CANDS"

if [ -z "$launched" ]; then
  [ "$DRY" = 1 ] && exit 0
  echo "No spot capacity at or below \$$MAXP/h right now. Try again later or raise --max-price."; exit 1
fi
aws ec2 wait instance-running --instance-ids "$launched"
IP=$(aws ec2 describe-instances --instance-ids "$launched" --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
cat <<EOF

Machine $launched is running at $IP. It now installs the compiler, builds and self-tests the
programs (a few minutes) and then works through aws/jobs.txt by itself.

From your laptop:
  ssh -i ~/Downloads/$KEY.pem ubuntu@$IP 'bash oeis/aws/status.sh'
From CloudShell (works even after the machine has stopped):
  bash fetch.sh            progress messages and, at the end, all results
EOF
