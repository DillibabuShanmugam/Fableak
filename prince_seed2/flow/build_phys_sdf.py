#!/usr/bin/env python3
# Description: [PRINCE vehicle] Translate a nextpnr SDF (logical names) into a physical SDF whose instance paths match the
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import json, re, sys, collections

BASE = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "prince_seed2/build")
ROUTED  = f"{BASE}/prince_cw305_routed.json"
NETLIST = f"{BASE}/prince_cw305_phys.v"
SDF     = f"{BASE}/prince_cw305.sdf"
OUT     = f"{BASE}/prince_cw305_phys.sdf"

routed = json.load(open(ROUTED))
cells = routed["modules"]["top"]["cells"]
log2site = {}
for name, c in cells.items():
    bel = c.get("attributes", {}).get("NEXTPNR_BEL", "")
    if "SLICE_" in bel:
        site, belword = bel.rsplit("/", 1)         # SLICE_X38Y72 , AFF / D5LUT / CARRY4
        log2site[name] = (site, belword)

phys = {}   # (site, belletter, kind) -> instance_name
tok_re = re.compile(r'([A-Za-z0-9_$.:]*SLICE_X\d+Y\d+_(?:[A-D]5?(?:LUT|_FDRE|_FDSE|_CARRY4)|MUXF7[AB]|MUXF8))\b')
part_re = re.compile(r'(SLICE_X\d+Y\d+)_(?:([A-D]5?)(LUT|_FDRE|_FDSE|_CARRY4)|(MUXF7)([AB])|(MUXF8)())')
for L in open(NETLIST):
    for iname in tok_re.findall(L):
        sm = part_re.search(iname)
        site = sm.group(1)
        if sm.group(2):                       # LUT / FF / CARRY4
            bl, typ = sm.group(2), sm.group(3)
            k = "LUT" if typ == "LUT" else ("CARRY4" if "CARRY" in typ else "FF")
        elif sm.group(4):                     # MUXF7A / MUXF7B
            bl, k = sm.group(5), "MUXF7"
        else:                                 # MUXF8
            bl, k = "", "MUXF8"
        phys[(site, bl, k)] = iname

def resolve(logcell):
    if logcell not in log2site:
        return None
    site, belword = log2site[logcell]      # e.g. "B6LUT" / "A5FF" / "AFF" / "CARRY4"
    letter = belword[0] if belword[:1] in "ABCD" else "A"
    if "LUT" in belword:                   # A5LUT/A6LUT -> combined ALUT (letter only)
        return phys.get((site, letter, "LUT"))
    if "FF" in belword:                    # A5FF -> "A5", AFF -> "A"
        pref = letter + ("5" if belword[1:2] == "5" else "")
        return phys.get((site, pref, "FF"))
    if belword.startswith("F7"):
        return phys.get((site, belword[2], "MUXF7"))
    if belword.startswith("F8"):
        return phys.get((site, "", "MUXF8"))
    if "CARRY" in belword:
        return phys.get((site, "A", "CARRY4"))
    return None

# ---- 3. parse SDF INTERCONNECT arcs, translate ----
arc_re = re.compile(r'\(INTERCONNECT\s+(\S+)\s+(\S+)\s+\(([^)]*)\)')
def unesc(s): return s.replace("\\", "")
def split_pin(tok):
    t = unesc(tok)
    if "." in t:
        cell, pin = t.rsplit(".", 1)
        return cell, pin
    return t, None

PIN_REMAP = {"A1": "I0", "A2": "I1", "A3": "I2", "A4": "I3", "A5": "I4", "A6": "I5"}
def rp(p, inst=""):
    if not p:
        return p
    if p == "SR":                      # FF set/reset: FDSE has S, FDRE has R
        return "S" if "FDSE" in inst else "R"
    if "MUXF7" in inst or "MUXF8" in inst:
        if p == "S0":
            return "S"
        if p == "OUT":
            return "O"
        if p in ("0", "I0"):
            return "I0"
        if p in ("1", "I1"):
            return "I1"
    return PIN_REMAP.get(p, p)

total = mapped = 0
unmapped_drv = collections.Counter()
out = ["(DELAYFILE", '  (SDFVERSION "3.0")', '  (DESIGN "cw305_top")',
       '  (VENDOR "phys-translate")', '  (TIMESCALE 1ps)', "  (CELL",
       '    (CELLTYPE "cw305_top")', "    (INSTANCE )", "      (DELAY (ABSOLUTE"]
for line in open(SDF):
    m = arc_re.search(line)
    if not m: continue
    total += 1
    dcell, dpin = split_pin(m.group(1))
    scell, spin = split_pin(m.group(2))
    dly = m.group(3)
    di = resolve(dcell); si = resolve(scell)
    if di and si and dpin and spin:
        mapped += 1
        out.append(f"        (INTERCONNECT {di}.{rp(dpin, di)} {si}.{rp(spin, si)} ({dly}) ({dly}))")
    else:
        # classify why unmapped (IOB/PAD endpoints are expected misses)
        tag = "iob/pad" if any("PAD" in x or "iopadmap" in x for x in (dcell, scell)) else "internal"
        unmapped_drv[tag] += 1
out += ["      ))", "  )", ")"]
open(OUT, "w").write("\n".join(out) + "\n")

print(f"routed-json placed cells: {len(log2site)}")
print(f"fasm2bels phys instances indexed: {len(phys)}")
print(f"SDF INTERCONNECT arcs: total={total}  mapped={mapped}  ({100*mapped/total:.1f}%)")
print(f"unmapped by class: {dict(unmapped_drv)}")
print(f"wrote {OUT}")
