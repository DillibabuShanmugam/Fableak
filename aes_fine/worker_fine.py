#!/usr/bin/env python3
# Description: One AES trace in 100 ps bins
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os, re, subprocess, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(HERE)
FLOW = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "aes")
sys.path.insert(0, HERE)
import netpower
from netpower import build_index, extract
from analyze_layers import weights
NM, KEYS, KIDX = build_index(os.path.join(BASE, "netmap.json")); NK = len(KEYS)
W = weights(os.path.join(BASE, "netmap.json"))
CT_RE = re.compile(rb'CT=([0-9a-f]{32})')
def one(exe, pt, vcd):
    r = subprocess.run([exe, f"+pt={pt}", f"+vcd={vcd}"], cwd=FLOW, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    m = CT_RE.search(r.stdout); T, fine = extract(vcd, KIDX, NK, want_fine=True); os.unlink(vcd)
    return (m.group(1).decode() if m else ""), fine.astype(np.float64)
def main():
    tid, pt, outdir = sys.argv[1], sys.argv[2], sys.argv[3]; scratch = sys.argv[4] if len(sys.argv) > 4 else outdir
    dst = os.path.join(outdir, f"f{int(tid):05d}.npz")
    if os.path.exists(dst): return
    ct, f2 = one(os.path.join(FLOW, "cvcsim_l2"), pt, os.path.join(scratch, f"f{tid}_l2.vcd"))
    _, f3 = one(os.path.join(FLOW, "cvcsim_l3"), pt, os.path.join(scratch, f"f{tid}_l3.vcd"))
    L1 = W["l1_state"] @ f2; L2 = W["l2"] @ f2; L3 = W["l3"] @ f3; L3g = W["l3"] @ (f3 * (f3 > 1))
    np.savez_compressed(dst + ".tmp.npz", pt=pt, ct=ct, L1=L1.astype(np.float32), L2=L2.astype(np.float32), L3=L3.astype(np.float32), L3multi=L3g.astype(np.float32))
    os.replace(dst + ".tmp.npz", dst)
if __name__ == "__main__": main()
