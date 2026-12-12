#!/usr/bin/env bash
# Description: Open-source flow for the unrolled LUT-based PRINCE CW305 vehicle
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
set -eo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
RTL="$HERE/../rtl"
OUT="$HERE/../build"
mkdir -p "$OUT"

YOSYS=${YOSYS:-yosys}
YSHARE=${YSHARE:-$(yosys-config --datdir)}

NPX=${NEXTPNR_XILINX:?set NEXTPNR_XILINX to the nextpnr-xilinx folder}
NEXTPNR="$NPX/build/nextpnr-xilinx"
CHIPDB="$NPX/xilinx/xc7a35tftg256-2.bin"
DBROOT="$NPX/xilinx/external/prjxray-db/artix7"
PART=xc7a35tftg256-2
XDC="$HERE/cw305_io_prince.xdc"

XRAY=${PRJXRAY:?set PRJXRAY to the prjxray folder}
FASM2FRAMES="$XRAY/utils/fasm2frames.py"
FRAMES2BIT="$XRAY/build_ssd/tools/xc7frames2bit"

TOP=cw305_top

echo "########## [0/5] regenerate PRINCE core ##########"
( cd "$RTL" && python3 gen_princelut.py PLcore.v )
( cd "$HERE/../sca" && python3 kat_netlist.py ../rtl/PLcore.v | tail -2 )

echo "########## [1/5] yosys synth ##########"
cat > "$OUT/synth.ys" <<EOF
read_verilog -lib $YSHARE/xilinx/cells_sim.v
read_verilog -lib $YSHARE/xilinx/cells_xtra.v
verilog_defaults -add -I $RTL
read_verilog -DPRINCE_LUT $RTL/cdc_pulse.v $RTL/clocks.v \
                          $RTL/cw305_usb_reg_fe.v $RTL/cw305_reg_aes.v \
                          $RTL/PLcore.v $RTL/prince_core.v $RTL/cw305_top.v
synth_xilinx -family xc7 -flatten -nosrl -nobram -nodsp -top $TOP
chtype -set IBUF t:IBUFG
write_json $OUT/prince_cw305.json
write_verilog $OUT/prince_cw305_synth.v
stat
EOF
"$YOSYS" -s "$OUT/synth.ys" 2>&1 | tee "$OUT/1_yosys.log" | tail -35

echo "########## [2/5] nextpnr-xilinx place & route ##########"
"$NEXTPNR" --chipdb "$CHIPDB" --xdc "$XDC" --seed "${SEED:-2}" \
           --json "$OUT/prince_cw305.json" \
           --write "$OUT/prince_cw305_routed.json" \
           --fasm "$OUT/prince_cw305.fasm" \
           --sdf  "$OUT/prince_cw305.sdf" --sdf-cvc \
           2>&1 | tee "$OUT/2_nextpnr.log" | tail -25

echo "########## [3/5] fasm2frames ##########"
python3 "$FASM2FRAMES" --part "$PART" --db-root "$DBROOT" \
        "$OUT/prince_cw305.fasm" > "$OUT/prince_cw305.frames" \
        2> "$OUT/3_fasm2frames.log" || { echo "fasm2frames FAILED"; tail -20 "$OUT/3_fasm2frames.log"; }

echo "########## [4/5] xc7frames2bit ##########"
"$FRAMES2BIT" --part_file "$DBROOT/$PART/part.yaml" --part_name "$PART" \
        --frm_file "$OUT/prince_cw305.frames" --output_file "$OUT/prince_cw305.bit" \
        2>&1 | tee "$OUT/4_frames2bit.log" | tail -5 || echo "frames2bit FAILED"

echo "########## [5/5] artifacts ##########"
ls -la "$OUT"/prince_cw305.json "$OUT"/prince_cw305.fasm "$OUT"/prince_cw305.sdf \
       "$OUT"/prince_cw305.frames "$OUT"/prince_cw305.bit 2>/dev/null
