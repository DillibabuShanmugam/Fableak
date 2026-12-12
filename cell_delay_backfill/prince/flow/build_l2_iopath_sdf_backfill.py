#!/usr/bin/env python3
# Description: L2 cell-delay SDF with CARRY4 / MUXF7 / MUXF8 arcs backfilled from prjxray-db
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import collections
import json
import os
import re
import sys

BASE = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "build")
SLICEL = (sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith("--")
          else os.path.join(os.environ.get("PRJXRAY_DB", "prjxray-db"), "artix7/timings/slicel.sdf"))
DESIGN = os.environ.get("DESIGN", "prince_cw305")
ROUTED = f"{BASE}/{DESIGN}_routed.json"
NETLIST = f"{BASE}/{DESIGN}_phys.v"
SDF = f"{BASE}/{DESIGN}.sdf"
OUT = f"{BASE}/{DESIGN}_l2_iopath_backfill.sdf"
TOP = os.environ.get("TOP", "cw305_top")

routed = json.load(open(ROUTED))
cells = routed["modules"]["top"]["cells"]
log2site = {}
for name, c in cells.items():
    bel = c.get("attributes", {}).get("NEXTPNR_BEL", "")
    if "SLICE_" in bel:
        log2site[name] = bel.rsplit("/", 1)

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


cur_type = None
cur_inst = None
cur_paths = []
blocks_in = 0
mapped = 0
skipped = collections.Counter()
nextpnr_arcs = collections.Counter()      # celltype -> IOPATH arcs nextpnr emitted
nextpnr_blocks = collections.Counter()    # celltype -> blocks with >=1 arc
nextpnr_vals = collections.defaultdict(collections.Counter)   # (celltype, in, out) -> delay counter
out = ['(DELAYFILE', '  (SDFVERSION "3.0")', f'  (DESIGN "{TOP}")',
       '  (VENDOR "l2-iopath-phys+backfill")', '  (TIMESCALE 1ps)']


def flush():
    global mapped
    if not cur_type or not cur_paths:
        return
    nextpnr_arcs[cur_type] += len(cur_paths)
    nextpnr_blocks[cur_type] += 1
    for (i, o, d) in cur_paths:
        nextpnr_vals[(cur_type, i, o)][d.split(":")[0]] += 1
    if cur_type in ("SLICE_LUTX",):          # LUT part unchanged from the original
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
lut_blocks = mapped
print(f"[part 1] nextpnr IOPATH cell-blocks seen: {blocks_in}  LUT6_2 mapped: {mapped}")
print(f"[part 1] skipped by celltype: {dict(skipped)}")
print("[diagnosis] nextpnr SDF blocks with IOPATH arcs, by celltype:",
      {k: (nextpnr_blocks[k], nextpnr_arcs[k]) for k in sorted(nextpnr_blocks)})

def parse_slicel(path):
    txt = open(path).read()
    res = {}
    for cm in re.finditer(r'\(CELL\s*\(CELLTYPE "([^"]+)"\)\s*\(INSTANCE ([^)]*)\)(.*?)\n\s*\)\s*\n\s*\)', txt, re.S):
        ct, inst, body = cm.group(1), cm.group(2).strip(), cm.group(3)
        arcs = {}
        for am in re.finditer(r'\(IOPATH\s+(\S+)\s+(\S+)\s+\(([^)]*)\)\s*\(([^)]*)\)', body):
            fa = am.group(3).split("::"); sl = am.group(4).split("::")
            arcs[(am.group(1), am.group(2))] = (float(fa[0]), float(fa[1]), float(sl[0]), float(sl[1]))
        if arcs:
            res[(ct, inst)] = arcs
    return res


db = parse_slicel(SLICEL)
carry = db[("CARRY4", "SLICEL")]
f7a = db[("SELMUX2_1", "SLICEL/F7AMUX")]
f7b = db[("SELMUX2_1", "SLICEL/F7BMUX")]
f8 = db[("SELMUX2_1", "SLICEL/F8MUX")]
assert len(carry) == 36 and len(f7a) == 3 and len(f7b) == 3 and len(f8) == 3
CORNER = 3          # index into (fast_min, fast_max, slow_min, slow_max): slow-corner max


def ps(v):
    return int(round(v * 1000))


# port renames: slicel.sdf -> CVC cell model
def carry_port(p):
    if p == "CIN":
        return "CI"
    if p == "CYINIT":
        return "CYINIT"
    m = re.fullmatch(r'(S|O|CO)(\d)', p)
    return f"{m.group(1)}[{m.group(2)}]"


MUXPORT = {"0": "I0", "1": "I1", "S0": "S", "OUT": "O"}

inst_re = re.compile(r'^\s*(CARRY4|MUXF7|MUXF8)\s*#\(\s*\)\s*(\S+)\s*\(', re.M)
netlist_txt = open(NETLIST).read()
insts = inst_re.findall(netlist_txt)
n_added = collections.Counter()
arcs_added = collections.Counter()
for typ, iname in insts:
    if typ == "CARRY4":
        arcs = [(carry_port(i), carry_port(o), ps(v[CORNER])) for (i, o), v in carry.items()]
        mod = "CARRY4"
    elif typ == "MUXF7":
        src = f7a if iname.endswith("MUXF7A") else f7b
        assert iname.endswith(("MUXF7A", "MUXF7B")), iname
        arcs = [(MUXPORT[i], MUXPORT[o], ps(v[CORNER])) for (i, o), v in src.items()]
        mod = "MUXF7"
    else:
        arcs = [(MUXPORT[i], MUXPORT[o], ps(v[CORNER])) for (i, o), v in f8.items()]
        mod = "MUXF8"
    out.append("  (CELL")
    out.append(f'    (CELLTYPE "{mod}")')
    out.append(f"    (INSTANCE {iname})")
    out.append("    (DELAY (ABSOLUTE")
    for (i, o, d) in arcs:
        out.append(f"      (IOPATH {i} {o} ({d}:{d}:{d}) ({d}:{d}:{d}))")
    out.append("    ))")
    out.append("  )")
    n_added[mod] += 1
    arcs_added[mod] += len(arcs)

out += [")"]
open(OUT, "w").write("\n".join(out) + "\n")
print(f"[part 2] backfilled blocks: {dict(n_added)}  arcs: {dict(arcs_added)}")
print(f"[part 2] CARRY4 slow-max arcs (ps): " +
      ", ".join(f"{i}->{o}={ps(v[CORNER])}" for (i, o), v in carry.items()))
print(f"[part 2] F7AMUX slow-max (ps): " + ", ".join(f"{i}->{o}={ps(v[CORNER])}" for (i, o), v in f7a.items()))
print(f"[part 2] F7BMUX slow-max (ps): " + ", ".join(f"{i}->{o}={ps(v[CORNER])}" for (i, o), v in f7b.items()))
print(f"[part 2] F8MUX  slow-max (ps): " + ", ".join(f"{i}->{o}={ps(v[CORNER])}" for (i, o), v in f8.items()))

print("[cross-check] nextpnr SDF arc values vs slicel.sdf slow-max:")
for (ct, i, o), cnt in sorted(nextpnr_vals.items()):
    if ct == "CARRY4":
        ref = carry.get((i.replace("CIN", "CIN"), o))
        refv = ps(ref[CORNER]) if ref else None
        print(f"   CARRY4 {i}->{o}: nextpnr {dict(cnt)}  slicel slow-max {refv}")
    elif ct == "SELMUX2_1":
        print(f"   SELMUX2_1 {i}->{o}: nextpnr {dict(cnt)}  slicel F7A/F7B/F8 slow-max "
              f"{ps(f7a[(i, o)][CORNER])}/{ps(f7b[(i, o)][CORNER])}/{ps(f8[(i, o)][CORNER])}")

lut6 = db[("LUT6", "SLICEL/A6LUT")]
lut_anchor = max(v[CORNER] for v in lut6.values())
print(f"[ratio] LUT6 A6LUT slow-max anchor = {lut_anchor:.3f} ns")
for nm, src in (("F7AMUX", f7a), ("F7BMUX", f7b), ("F8MUX", f8)):
    vals = [v[CORNER] for v in src.values()]
    data = [src[("0", "OUT")][CORNER], src[("1", "OUT")][CORNER]]
    print(f"[ratio] {nm}: all-3-arc mean {sum(vals)/3:.4f} ns -> {sum(vals)/3/lut_anchor:.3f}; "
          f"data-arc mean (0,1->OUT) {sum(data)/2:.4f} ns -> {sum(data)/2/lut_anchor:.3f}; "
          f"S0->OUT {src[('S0','OUT')][CORNER]:.3f} ns -> {src[('S0','OUT')][CORNER]/lut_anchor:.3f}")
print("wrote", OUT, "  LUT6_2 blocks", lut_blocks, " total CELL blocks", lut_blocks + sum(n_added.values()))
