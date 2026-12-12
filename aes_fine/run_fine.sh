#!/usr/bin/env bash
# Description: Run the AES 100 ps capture campaign
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
W=$ROOT/aes_fine
echo "[$(date +%H:%M:%S)] start"; cd $W/sca
xargs -P 12 -L1 bash -c 'python3 worker_fine.py "$0" "$1" ../data /dev/shm' < pts_1000.txt 2> ../data/campaign.err
echo "[$(date +%H:%M:%S)] DONE $(ls $W/data/f*.npz | wc -l) traces"
