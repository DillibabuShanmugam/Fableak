#!/usr/bin/env bash
# Second placement-and-route seed for the AES vehicle (2026-09-21).
# Same synthesis JSON (openflow_35t/cw305_top.json, Yosys 0.50+56), same XDC, same chipdb,
# same fasm2bels, same testbenches and per-net capture (worker_rounds.py) as seed 1
# (cw305_aes_opensource_2026-07-22 + aes_naive_sca_L1L2L3_2026-07-27). Only change:
# nextpnr-xilinx --seed 2. N traces = first N plaintexts of rounds_pts.txt (paired with seed 1).
set -eo pipefail
S=$ROOT
D=$S/aes_seed2
O=${OPENFLOW_35T:?set OPENFLOW_35T to the openflow_35t folder}
NPX=${NEXTPNR_XILINX:?set NEXTPNR_XILINX to the nextpnr-xilinx folder}
NEXTPNR="$NPX/build/nextpnr-xilinx"; CHIPDB="$NPX/xilinx/xc7a35tftg256-2.bin"
DBROOT="$NPX/xilinx/external/prjxray-db/artix7"; PART=xc7a35tftg256-2
REPO=${FASM2BELS:?set FASM2BELS to the f4pga-xc-fasm2bels folder}
PY=${PY:-python3}
DB=${FASM2BELS_DB:?set FASM2BELS_DB to the xc7a35tftg256-2_channels.db file}
export SEED=${SEED:-2}; N=${N:-1000}; J=${J:-14}
cd "$D"; log(){ echo "[$(date +%H:%M:%S)] $*"; }
log "1/8 nextpnr --seed $SEED (same JSON and XDC as seed 1)"
"$NEXTPNR" --chipdb "$CHIPDB" --xdc "$O/cw305_io.xdc" --json "$O/cw305_top.json" --seed "$SEED" \
  --write flow/cw305_sdfrun_routed.json --fasm flow/cw305_sdfrun.fasm --sdf flow/cw305_sdfrun.sdf --sdf-cvc \
  > flow/0_nextpnr.log 2>&1
log "2/8 fasm2bels"
( cd "$REPO" && PYTHONPATH="$REPO" "$PY" -m fasm2bels --connection_database "$DB" --db_root "$DBROOT" --part "$PART" \
  --allow_orphan_sinks --fasm_file "$D/flow/cw305_sdfrun.fasm" --top cw305_top \
  --verilog_file "$D/flow/cw305_sdfrun_phys.v" --xdc_file "$D/flow/cw305_sdfrun_phys.xdc" 2> "$D/flow/0_fasm2bels.log" )
log "3/8 pin map and SDF translations"
cd flow; python3 build_pinmap.py > 0_pinmap.log 2>&1; python3 build_l2_iopath_sdf.py > 0_l2_sdf.log 2>&1; python3 build_phys_sdf.py > 0_phys_sdf.log 2>&1
log "4/8 CVC compile L2 / L3 and NIST KAT"
cvc64 +2012 -o cvcsim_l2 tb_cpa_l2.v dut_wrap.v cw305_sdfrun_phys.v cvc_models.v > 0_cl2.log 2>&1
cvc64 +2012 -o cvcsim_l3 tb_cpa_l3.v dut_wrap.v cw305_sdfrun_phys.v cvc_models.v > 0_cl3.log 2>&1
./cvcsim_l2 +vcd=/dev/null 2>/dev/null | grep -oE 'CT=[0-9a-f]{32}' | tee 0_kat_l2.txt
./cvcsim_l3 +vcd=/dev/null 2>/dev/null | grep -oE 'CT=[0-9a-f]{32}' | tee 0_kat_l3.txt
grep -q 69c4e0d86a7b0430d8cdb78070b4c55a 0_kat_l2.txt && grep -q 69c4e0d86a7b0430d8cdb78070b4c55a 0_kat_l3.txt || { echo "KAT FAILED"; exit 1; }
log "5/8 net map"
cd ../sca; python3 build_netmap.py > ../flow/0_netmap.log 2>&1; python3 -c "import json;print('netmap nets',len(json.load(open('../netmap.json'))))"
log "6/8 campaign N=$N, $J workers"
head -n "$N" rounds_pts.txt | xargs -P "$J" -L1 bash -c 'python3 worker_rounds.py "$0" "$1" ../data/rounds ../scratch' 2> ../data/0_campaign.err
echo "traces: $(ls ../data/rounds/*.npz | wc -l)"
log "7/8 archive"
python3 - <<'PYA'
import numpy as np, os, glob
fs=sorted(glob.glob("../data/rounds/r*.npz")); T2=[];T3=[];pt=[];ct=[];ids=[]
for f in fs:
    d=np.load(f); T2.append(d["T2"].astype(np.int16)); T3.append(d["T3"].astype(np.int16)); pt.append(str(d["pt"])); ct.append(str(d["ct"])); ids.append(int(os.path.basename(f)[1:6]))
np.savez_compressed("../data/rounds_archive.npz", T2=np.stack(T2), T3=np.stack(T3), pt=np.array(pt), ct=np.array(ct), ids=np.array(ids))
print("archive", np.stack(T2).shape)
PYA
log "8/8 analyses"
# analyze_layers.py / independence.py expect the older 4-window capture (WIN["ct"]=3) and are
# invalid on the 12-window rounds archive; the validated pipeline is aes_glitch_split.py.
python3 aes_glitch_split.py > ../results/aes_glitch_split.txt 2>&1
python3 aes_tvla_netset_check.py > ../results/aes_tvla_netset_check.txt 2>&1
mv -f aes_glitch_split.json aes_tvla_netset_check.json ../results/
log "DONE seed=$SEED N=$N"
