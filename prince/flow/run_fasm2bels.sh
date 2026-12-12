#!/usr/bin/env bash
# Description: Run fasm2bels to rebuild the physical netlist
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
set -eo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HERE/../build"

REPO=${FASM2BELS:?set FASM2BELS to the f4pga-xc-fasm2bels folder}
PY=${PY:-python3}
DB=${FASM2BELS_DB:?set FASM2BELS_DB to the xc7a35tftg256-2_channels.db file}
DBROOT=${PRJXRAY_DB:?set PRJXRAY_DB to the prjxray-db folder}/artix7
PART=xc7a35tftg256-2

cd "$REPO"
PYTHONPATH="$REPO" "$PY" -m fasm2bels \
    --connection_database "$DB" \
    --db_root "$DBROOT" \
    --part "$PART" \
    --allow_orphan_sinks \
    --fasm_file  "$OUT/prince_cw305.fasm" \
    --top        cw305_top \
    --verilog_file "$OUT/prince_cw305_phys.v" \
    --xdc_file     "$OUT/prince_cw305_phys.xdc" \
    2> "$OUT/5_fasm2bels.log"

echo "exit=$?"
ls -la "$OUT/prince_cw305_phys.v" "$OUT/prince_cw305_phys.xdc" 2>/dev/null
echo "--- cell census ---"
grep -oE "^ *(LUT6_2|LUT[1-6]|FDRE|FDSE|CARRY4|IBUF|OBUF|IOBUF|BUFG|BUFGCTRL|ODDR)" \
     "$OUT/prince_cw305_phys.v" 2>/dev/null | sort | uniq -c | sort -rn | head -15
