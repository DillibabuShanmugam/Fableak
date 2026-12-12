#!/usr/bin/env python3
# Description: Per-layer SAIF files from AES VCDs
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os, re, sys, subprocess, json, time, numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); A = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27")
FLOW = os.path.join(M, "aes"); OUT = os.path.join(M, "aes_fine", "saif")
sys.path.insert(0, os.path.join(A, "sca")); from netpower import build_index, scan_header  # noqa
W0, W1 = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2_570_000, 2_590_000)
NM, KEYS, KIDX = build_index(os.path.join(A, "netmap.json"))
arch = np.load(os.path.join(A, "data", "rounds_archive.npz"), allow_pickle=True); pt = str(arch["pt"][0]); tid = int(arch["ids"][0])
state = np.array([NM[k]["cell"] == "FF" and ".sbb_i[" in NM[k]["net"] for k in KEYS]); comb = np.array([NM[k]["cell"] != "FF" for k in KEYS])
print("plaintext", pt, "archive id", tid, "| state FFs", state.sum(), "comb nets", comb.sum(), "| window [%d, %d) ps" % (W0, W1))
def simulate(exe, vcd):
    r = subprocess.run([os.path.join(FLOW, exe), f"+pt={pt}", f"+vcd={vcd}"], cwd=FLOW, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    return re.search(rb'CT=([0-9a-f]{32})', r.stdout).group(1).decode()
def parse(vcd):
    ch = {}; t = 0
    with open(vcd) as f:
        col = scan_header(f, KIDX)
        for line in f:
            if line[0] == '#': t = int(line[1:]); continue
            c = line[0]
            if c == 'b':                                   # CVC writes 1-bit changes as 'b<v> <code>'
                parts = line.split()
                if len(parts) == 2 and parts[1] in col: ch.setdefault(col[parts[1]], []).append((t, parts[0][1:]))
            elif c in '01xz':
                code = line[1:].strip()
                if code in col: ch.setdefault(col[code], []).append((t, c))
    return ch
def window_stats(ch, mask):
    tc = np.zeros(len(KEYS), int); t1 = np.zeros(len(KEYS), int); hist = np.zeros((W1 - W0) // 100, int); last = {}
    for i, ev in ch.items():
        if not mask[i]: continue
        v = None; tprev = W0
        for (t, c) in ev:
            if t < W0: v = c; continue
            if t >= W1: break
            if v is not None and c in '01' and v in '01' and c != v:
                tc[i] += 1; hist[(t - W0) // 100] += 1
            if v == '1': t1[i] += t - tprev
            tprev = t; v = c
        if v == '1': t1[i] += W1 - tprev
    return tc, t1, hist
def write_saif(path, tc, t1, mask, design):
    with open(path, "w") as f:
        f.write('(SAIFILE\n(SAIFVERSION "2.0")\n(DIRECTION "backward")\n(DESIGN %s)\n(DATE "%s")\n(VENDOR "FabLeak")\n(PROGRAM_NAME "vcd2saif_layers.py")\n(VERSION "1.0")\n(DIVIDER / )\n(TIMESCALE 1 ps)\n(DURATION %d)\n(INSTANCE %s\n  (NET\n' % (design, time.strftime("%Y-%m-%d %H:%M"), W1 - W0, design))
        for i in np.where(mask)[0]:
            f.write('    (%s\n      (T0 %d) (T1 %d) (TX 0) (TC %d) (IG 0)\n    )\n' % (NM[KEYS[i]]["net"].replace("\\", "").replace(" ", ""), W1 - W0 - t1[i], t1[i], tc[i]))
        f.write('  )\n)\n)\n')
os.makedirs(OUT, exist_ok=True)
v2, v3 = os.path.join(OUT, "trace%d_celldelay.vcd" % tid), os.path.join(OUT, "trace%d_routedelay.vcd" % tid)
ct2 = simulate("cvcsim_l2", v2) if not os.path.exists(v2) else "(kept VCD)"; ct3 = simulate("cvcsim_l3", v3) if not os.path.exists(v3) else "(kept VCD)"; print("ciphertext cell-delay run", ct2, "route-delay run", ct3, "archive", str(arch["ct"][0]))
c2 = parse(v2); c3 = parse(v3)
tcL1, t1L1, hL1 = window_stats(c2, state); tcL2, t1L2, hL2 = window_stats(c2, comb); tcL3, t1L3, hL3 = window_stats(c3, comb)
write_saif(os.path.join(OUT, "L1_registers_%d_%d.saif" % (W0, W1)), tcL1, t1L1, state, "cw305_top")
write_saif(os.path.join(OUT, "L2_cells_%d_%d.saif" % (W0, W1)), tcL2, t1L2, comb, "cw305_top")
write_saif(os.path.join(OUT, "L3_routes_%d_%d.saif" % (W0, W1)), tcL3, t1L3, comb, "cw305_top")
T2 = arch["T2"][0, 11, :].astype(int); T3 = arch["T3"][0, 11, :].astype(int)
print("window toggle totals   L1 %d (archive %d)   L2 %d (archive %d)   L3 %d (archive %d)" % (tcL1.sum(), T2[state].sum(), tcL2.sum(), T2[comb].sum(), tcL3.sum(), T3[comb].sum()))
print("nets toggling          L1 %d   L2 %d   L3 %d ; nets with >1 edge: L1 %d  L2 %d  L3 %d" % ((tcL1 > 0).sum(), (tcL2 > 0).sum(), (tcL3 > 0).sum(), (tcL1 > 1).sum(), (tcL2 > 1).sum(), (tcL3 > 1).sum()))
def span(h): nz = np.where(h > 0)[0]; return ("%.1f to %.1f ns after the edge" % (nz[0] * 0.1, (nz[-1] + 1) * 0.1)) if len(nz) else "none"
print("toggle time span       L1 %s | L2 %s | L3 %s" % (span(hL1), span(hL2), span(hL3)))
print("per-100 ps toggles (first 2 ns)  L1", hL1[:20].tolist()); print("                                 L2", hL2[:20].tolist()); print("                                 L3", hL3[:20].tolist())
json.dump({"pt": pt, "id": tid, "window_ps": [W0, W1], "hist100ps": {"L1": hL1.tolist(), "L2": hL2.tolist(), "L3": hL3.tolist()}}, open(os.path.join(OUT, "hist_%d_%d.json" % (W0, W1)), "w"))
print("SAIF files in", OUT)
