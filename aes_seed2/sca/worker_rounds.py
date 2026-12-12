#!/usr/bin/env python3
# Description: Per-net toggle counts for EVERY round cycle, not just four of them
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
FLOW = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_seed2/flow")
sys.path.insert(0, HERE)
import netpower                                            # noqa: E402

T0, STEP, NCYC = 2_350_000, 20_000, 12
netpower.WINDOWS = [("c%d" % i, T0 + i * STEP, T0 + (i + 1) * STEP)
                    for i in range(NCYC)]

from netpower import build_index, extract                  # noqa: E402

NM, KEYS, KIDX = build_index(os.path.join(BASE, "netmap.json"))
NK = len(KEYS)
CT_RE = re.compile(rb'CT=([0-9a-f]{32})')


def one_sim(exe, pt, vcd):
    r = subprocess.run([exe, f"+pt={pt}", f"+vcd={vcd}"], cwd=FLOW,
                       stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    m = CT_RE.search(r.stdout)
    T, _ = extract(vcd, KIDX, NK, want_fine=False)
    os.unlink(vcd)
    return (m.group(1).decode() if m else None), T


def main():
    tid, pt, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
    scratch = sys.argv[4] if len(sys.argv) > 4 else outdir
    dst = os.path.join(outdir, f"r{int(tid):05d}.npz")
    if os.path.exists(dst):
        return
    ct, T2 = one_sim(os.path.join(FLOW, "cvcsim_l2"), pt,
                     os.path.join(scratch, f"r{tid}_l2.vcd"))
    _, T3 = one_sim(os.path.join(FLOW, "cvcsim_l3"), pt,
                    os.path.join(scratch, f"r{tid}_l3.vcd"))
    np.savez_compressed(dst + ".tmp.npz", T2=T2, T3=T3, pt=pt, ct=ct or "")
    os.replace(dst + ".tmp.npz", dst)


if __name__ == "__main__":
    main()
