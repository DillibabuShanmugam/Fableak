#!/usr/bin/env python3
# Description: [PRINCE vehicle] L2 ONLY: translate the nextpnr per-cell IOPATH (cell-delay) records into a physical-named
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import json, re, collections

BASE = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "prince_seed2/build")
ROUTED  = f"{BASE}/prince_cw305_routed.json"
NETLIST = f"{BASE}/prince_cw305_phys.v"
SDF     = f"{BASE}/prince_cw305.sdf"
OUT     = f"{BASE}/prince_cw305_l2_iopath.sdf"

# logical cell -> (site, belword)
routed = json.load(open(ROUTED))
cells = routed["modules"]["top"]["cells"]
log2site = {}
for name, c in cells.items():
    bel = c.get("attributes", {}).get("NEXTPNR_BEL", "")
    if "SLICE_" in bel:
        log2site[name] = bel.rsplit("/", 1)

# physical instances: (site, belpref, kind) -> (name, module)
tok_re = re.compile(r'([A-Za-z0-9_$.:]*SLICE_X\d+Y\d+_(?:[A-D]5?(?:LUT|_FDRE|_FDSE|_CARRY4)|MUXF7[AB]|MUXF8))\b')
part_re = re.compile(r'(SLICE_X\d+Y\d+)_(?:([A-D]5?)(LUT|_FDRE|_FDSE|_CARRY4)|(MUXF7)([AB])|(MUXF8)())')
phys = {}
for L in open(NETLIST):
    for iname in tok_re.findall(L):
        sm = part_re.search(iname)
        site = sm.group(1)
        if sm.group(2):
            bl, typ = sm.group(2), sm.group(3)
            if typ == "LUT":
                k, mod = "LUT", "LUT6_2"
            elif "CARRY" in typ:
                k, mod = "CARRY4", "CARRY4"
            else:
                k, mod = "FF", ("FDSE" if typ == "_FDSE" else "FDRE")
        elif sm.group(4):
            bl, k, mod = sm.group(5), "MUXF7", "MUXF7"
        else:
            bl, k, mod = "", "MUXF8", "MUXF8"
        phys[(site, bl, k)] = (iname, mod)

def resolve(logcell):
    if logcell not in log2site:
        return None
    site, bw = log2site[logcell]
    letter = bw[0] if bw[:1] in "ABCD" else "A"
    if "LUT" in bw:
        return phys.get((site, letter, "LUT"))
    if "FF" in bw:
        pref = letter + ("5" if bw[1:2] == "5" else "")
        return phys.get((site, pref, "FF"))
    if bw.startswith("F7"):
        return phys.get((site, bw[2], "MUXF7"))
    if bw.startswith("F8"):
        return phys.get((site, "", "MUXF8"))
    if "CARRY" in bw:
        return phys.get((site, "A", "CARRY4"))
    return None

PIN = {"A1": "I0", "A2": "I1", "A3": "I2", "A4": "I3", "A5": "I4", "A6": "I5"}
def rp(p):
    return PIN.get(p, p)

# parse per-cell IOPATH blocks
cur_type = None
cur_inst = None
cur_paths = []
blocks_in = 0
mapped = 0
skipped = collections.Counter()
out = ['(DELAYFILE', '  (SDFVERSION "3.0")', '  (DESIGN "cw305_top")',
       '  (VENDOR "l2-iopath-phys")', '  (TIMESCALE 1ps)']

def flush():
    global mapped
    if not cur_type or not cur_paths:
        return
    if cur_type in ("SLICE_LUTX", "CARRY4"):
        r = resolve(cur_inst)
        if not r:
            skipped[cur_type] += 1
            return
        iname, mod = r
        out.append("  (CELL")
        out.append(f'    (CELLTYPE "{mod}")')
        out.append(f"    (INSTANCE {iname})")
        out.append("    (DELAY (ABSOLUTE")
        for (i, o, d) in cur_paths:
            out.append(f"      (IOPATH {rp(i)} {rp(o)} ({d}) ({d}))")
        out.append("    ))")
        out.append("  )")
        mapped += 1
    else:
        skipped[cur_type] += 1

iop_re = re.compile(r'\(IOPATH\s+(\S+)\s+(\S+)\s+\(([^)]*)\)')
for line in open(SDF):
    m = re.search(r'\(CELLTYPE "([^"]*)"', line)
    if m:
        flush()
        cur_type = m.group(1); cur_inst = None; cur_paths = []
        if cur_type not in ("top",):
            blocks_in += 1
        continue
    m = re.search(r'\(INSTANCE\s+(\S+)\s*\)', line)
    if m:
        cur_inst = m.group(1).replace("\\", "")
        continue
    m = iop_re.search(line)
    if m:
        cur_paths.append((m.group(1), m.group(2), m.group(3)))
flush()
out += [")"]
open(OUT, "w").write("\n".join(out) + "\n")
print(f"IOPATH cell-blocks seen: {blocks_in}  mapped: {mapped}")
print(f"skipped by celltype: {dict(skipped)}")
print("wrote", OUT)
