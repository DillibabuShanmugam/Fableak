#!/usr/bin/env bash
# Description: AES route-delay campaign to N=10000: waits for the cell-delay backfill job to finish, then simulates the 7841
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
W=$ROOT/aes_n10000
B=$ROOT/cell_delay_backfill/run_sims_2026-09-22.log
log(){ echo "[$(date +%H:%M:%S)] $*"; }
log "waiting for backfill DONE"
while ! grep -q DONE "$B" 2>/dev/null && pgrep -f "worker_rounds_l2.py|campaign_n1000.py" >/dev/null; do sleep 60; done
log "start, $(nproc) cores, 12 workers"
cd $W/sca
xargs -P 12 -L1 bash -c 'python3 worker_rounds_l3.py "$0" "$1" ../data/rounds /dev/shm' < pts_new.txt 2> ../data/campaign.err
log "sims done: $(ls $W/data/rounds/*.npz | wc -l) new traces"
python3 $W/sca/build_archive_10k.py
log "DONE"
