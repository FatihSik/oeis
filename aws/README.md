# Running the queue on AWS

One spot machine with 192 Graviton4 cores works through [`jobs.txt`](jobs.txt) by itself:
A399959 antidiagonals 7–20, the circulant determinants n = 14–18 and permanents n = 12–15, and
A403256 n = 15–20. Estimated total about 25–30 hours, about $40–45 at current spot prices (the
last job, A403256 n = 20, is about 15 of those hours; delete its line from `jobs.txt` to skip it).

## Launch (in AWS CloudShell)

```
git clone --depth 1 https://github.com/FatihSik/oeis.git && cd oeis/aws
bash launch.sh --key YOUR_KEY_PAIR --sg YOUR_SECURITY_GROUP_ID          # add --dry-run to only list prices
```

`launch.sh` lists the current spot prices of every 192-core Graviton4 type (c8g, m8g, r8g; .48xlarge
and .metal-48xl) in every zone, and tries them cheapest first, up to `--max-price` (default $1.60/h),
until one launch succeeds. The machine then, on its own:

1. clones this repository, installs the compiler, builds the three programs and runs their self-tests
   (if anything fails it writes `OEIS-SETUP-FAILED` to its console and shuts down);
2. starts the `oeis-jobs` service, which runs the jobs in order. Every job resumes from its own log, so
   a spot interruption (the machine is stopped and restarted automatically when capacity returns) or
   a reboot loses at most the tasks in progress;
3. when the queue is finished, writes every result to its console log and shuts itself down 20
   minutes later (the disk is kept).

## Watching it

```
bash fetch.sh                                                   # CloudShell: progress, and all results at the end
ssh -i ~/Downloads/KEY.pem ubuntu@IP 'bash oeis/aws/status.sh'   # laptop, while it is running
```

`fetch.sh` reads the console log, so it works even after the machine has stopped. The full logs
stay on the machine's disk (`~/oeis/A*/`, `~/oeis/aws/state/`) until it is terminated.

## Afterwards

`bash cleanup.sh` (CloudShell) cancels the spot request and terminates the machine, deleting its
disk. It asks first.

## Files

| | |
|---|---|
| `launch.sh` | finds capacity and launches the machine (CloudShell) |
| `jobs.txt` | the queue, in order, with time estimates |
| `node-setup.sh`, `build.sh`, `oeis-jobs.service`, `run-jobs.sh` | what runs on the machine |
| `status.sh` | progress, on the machine |
| `fetch.sh`, `cleanup.sh` | results and clean-up, from CloudShell |
