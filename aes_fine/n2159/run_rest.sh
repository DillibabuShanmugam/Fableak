#!/usr/bin/env bash
# Simulate the 1159 Table I plaintexts not in the 1000-trace fine campaign, 100 ps bins (same worker, same binaries)
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; export ROOT
cd $ROOT/aes_fine
echo "[$(date +%H:%M:%S)] start"
xargs -P 10 -L1 bash -c 'python3 worker_fine.py "$0" "$1" $ROOT/aes_fine/n2159/data /dev/shm' < $ROOT/aes_fine/n2159/pts_rest.txt 2> $ROOT/aes_fine/n2159/campaign.err
echo "[$(date +%H:%M:%S)] DONE $(ls $ROOT/aes_fine/n2159/data/f0*.npz | wc -l) traces"
