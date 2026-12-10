#!/usr/bin/env bash
# Runs n = 13, 14, 15, 16 in turn. Each run resumes from its log, so this script can be
# restarted at any time (the systemd service does that after a reboot or spot interruption).
# When everything is finished it shuts the machine down once, to stop the billing.
cd "$(dirname "$0")"
[ -f ALL_DONE ] && { echo "$(date -u) already finished - see results.txt"; exit 0; }
for n in 13 14 15 16; do
  ./ht run $n || exit 1
done
touch ALL_DONE
echo "$(date -u) all done - shutting the machine down in 10 minutes to stop the billing"
sudo shutdown -h +10
