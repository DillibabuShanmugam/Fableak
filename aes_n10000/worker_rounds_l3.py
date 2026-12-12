#!/usr/bin/env python3
# Description: Route-delay (L3) run only: per-net toggle counts for the 12 crypt cycles of one AES trace
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os, re, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(HERE)
FLOW = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "aes")
sys.path.insert(0, HERE)
import netpower
T0, STEP, NCYC = 2_350_000, 20_000, 12
netpower.WINDOWS = [("c%d" % i, T0 + i * STEP, T0 + (i + 1) * STEP) for i in range(NCYC)]
from netpower import build_index, extract
NM, KEYS, KIDX = build_index(os.path.join(BASE, "netmap.json")); NK = len(KEYS)
CT_RE = re.compile(rb'CT=([0-9a-f]{32})')
def main():
    tid, pt, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    scratch = sys.argv[4] if len(sys.argv) > 4 else outdir
    dst = os.path.join(outdir, f"r{int(tid):05d}")
    if os.path.exists(dst + ".npz"): return
    vcd = os.path.join(scratch, f"r{tid}_l3.vcd")
    r = subprocess.run([os.path.join(FLOW, "cvcsim_l3"), f"+pt={pt}", f"+vcd={vcd}"], cwd=FLOW,
                       stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    m = CT_RE.search(r.stdout)
    T3, _ = extract(vcd, KIDX, NK, want_fine=False); os.unlink(vcd)
    np.savez_compressed(dst + ".tmp.npz", T3=T3.astype(np.int16), pt=pt, ct=(m.group(1).decode() if m else ""))
    os.replace(dst + ".tmp.npz", dst + ".npz")
if __name__ == "__main__": main()
