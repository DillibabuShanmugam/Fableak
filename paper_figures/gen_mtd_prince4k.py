#!/usr/bin/env python3
# Description: PRINCE round-1 cone MTD to N=4000 on both placements (prince_n4000_2026-09-22/seed{1,2}/n4000_l3.npz):
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, sys, numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); OUT = os.path.dirname(os.path.abspath(__file__))
PRI1 = os.path.join(M, "prince"); sys.path.insert(0, os.path.join(PRI1, "sca"))
from common_n1000 import hyp_hw, true_key_nibbles, corr  # noqa
from tvla_campaign import C_ROUTE  # noqa
def resid(y, x):
    X = np.column_stack([np.ones(len(y)), x]); b, *_ = np.linalg.lstsq(X, y, rcond=None); return y - X @ b
def mtd_of(rt, env, n):
    above = np.array(rt) > np.array(env)
    for i in range(len(n)):
        if above[i:].all(): return int(n[i])
    return None
R = json.load(open(os.path.join(OUT, "mtd_vs_n.json")))
for s, orig in ((1, os.path.join(PRI1, "build", "n1000_l3.npz")), (2, os.path.join(M, "prince_seed2", "build", "n1000_l3.npz"))):
    d = np.load(os.path.join(M, "prince_n4000", "seed%d" % s, "n4000_l3.npz"), allow_pickle=True)
    o = np.load(orig, allow_pickle=True)
    same = np.array_equal(d["pts"][:1000], o["pts"]) and np.array_equal(d["Tcone"][:1000], o["Tcone"]) and np.allclose(d["S"][:1000], o["S"])
    pts = d["pts"].astype(np.uint64); N = len(pts); H = hyp_hw(pts); tk = true_key_nibbles()
    L1 = d["S"][:, 0].astype(float); P3 = C_ROUTE * d["Tcone"].astype(np.int64).reshape(N, 16, 4).sum(2).astype(float)
    grid = list(range(20, N + 1, 20)); out = {"N": N, "n": grid, "first1000_equal_paper": bool(same), "raw_true": [], "raw_env": [], "res_true": [], "res_env": []}
    for n in grid:
        for lab, P in (("raw", P3[:n]), ("res", np.column_stack([resid(P3[:n, i], L1[:n]) for i in range(16)]))):
            rt, env = [], []
            for nib in range(16):
                c = np.abs(np.array([corr(P[:, nib], H[:n, nib, kg]) for kg in range(16)])); rt.append(float(c[tk[nib]])); env.append(float(np.delete(c, tk[nib]).max()))
            out[lab + "_true"].append(rt); out[lab + "_env"].append(env)
    for lab in ("raw", "res"):
        out[lab + "_mtd"] = [mtd_of([r[m] for r in out[lab + "_true"]], [e[m] for e in out[lab + "_env"]], grid) for m in range(16)]
    R["prince_4k_seed%d" % s] = out
    print("seed", s, "N", N, "first 1000 equal paper:", same, "\n  raw MTD", out["raw_mtd"], "\n  res MTD", out["res_mtd"])
json.dump(R, open(os.path.join(OUT, "mtd_vs_n.json"), "w"))
