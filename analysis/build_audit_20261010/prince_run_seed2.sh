#!/usr/bin/env bash
# Second placement-and-route seed for the PRINCE vehicle (2026-09-21).
# Same sources, same flow, same scripts as prince_cw305_2026-07-30; only the
# nextpnr seed changes (SEED, default 2; seed 1 was the nextpnr default).
set -eo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
D=$ROOT/prince_seed2
export SEED=${SEED:-2}
cd "$D"; mkdir -p build results_seed2_n1000
log(){ echo "[$(date +%H:%M:%S)] $*"; }
log "1/7 flow (yosys, nextpnr --seed $SEED, fasm, bit)"
bash flow/run_flow.sh > build/0_run_flow.log 2>&1
log "2/7 fasm2bels"
bash flow/run_fasm2bels.sh > build/0_fasm2bels.log 2>&1
log "3/7 pin map and SDF annotations"
python3 flow/build_pinmap.py > build/0_pinmap.log 2>&1
python3 flow/build_phys_sdf.py > build/0_phys_sdf.log 2>&1
python3 flow/build_l2_iopath_sdf.py > build/0_l2_sdf.log 2>&1
python3 flow/merge_sdf.py build/prince_cw305_l2_iopath.sdf build/prince_cw305_phys.sdf build/prince_cw305_full.sdf > build/0_merge.log 2>&1
log "4/7 CVC compile (L2, L3, FULL)"
cd build
cp ../sca/tb_prince_trace.v ../sca/cvc_models.v ../sca/cvc_extra.v .
SRC="tb_prince_trace.v dut_wrap.v prince_cw305_phys.v cvc_models.v cvc_extra.v"
cvc64 +2012 +define+L2   -o cvcsim_l2   $SRC > cl2.log 2>&1
cvc64 +2012              -o cvcsim_l3   $SRC > cl3.log 2>&1
cvc64 +2012 +define+FULL -o cvcsim_full $SRC > clf.log 2>&1
ls -la cvcsim_l2 cvcsim_l3 cvcsim_full
log "5/7 cone net map"
cd ../sca && python3 build_netmap.py LS0_ ../build/netmap_sbox1.json > ../build/0_netmap.log 2>&1
log "6/7 campaign N=1000 x 3 annotations"
cd ../build
for ann in l2 l3 full; do
  log "   campaign $ann"
  python3 ../sca/campaign_n1000.py --sim ./cvcsim_$ann --n 1000 --out ../build/n1000_$ann.npz -j 14 > camp_${ann}_n1000.log 2>&1
done
log "7/7 analyses"
cd ../sca
python3 an_tvla.py        > ../results_seed2_n1000/A_tvla.txt 2>&1
python3 an_cpa.py         > ../results_seed2_n1000/B_cpa.txt 2>&1
python3 an_sdf_audit.py   > ../results_seed2_n1000/E_sdf_audit.txt 2>&1
( cd ../build && python3 ../sca/an_glitch_audit.py --n 100 -j 14 > ../results_seed2_n1000/D_glitch_audit.txt 2>&1 )
python3 prince_residual_control_seed2.py > ../results_seed2_n1000/residual_control.txt 2>&1
mv -f prince_residual_control.json ../results_seed2_n1000/ 2>/dev/null || true
log "DONE seed=$SEED"
