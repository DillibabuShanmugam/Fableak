#!/usr/bin/env python3
# Description: Measurements to disclosure (MTD): correct-key correlation |r| of every key unit versus trace count, with the
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, sys
import numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); OUT = os.path.dirname(os.path.abspath(__file__))
AES1 = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); AES2 = os.path.join(M, "aes_seed2")
PRI1 = os.path.join(M, "prince"); PRI2 = os.path.join(M, "prince_seed2")
sys.path.insert(0, os.path.join(AES1, "sca")); sys.path.insert(0, os.path.join(PRI1, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, HW, NP_INV, corr_rows  # noqa
from analyze_layers import weights  # noqa
from common_n1000 import hyp_hw, true_key_nibbles, corr  # noqa
from tvla_campaign import C_ROUTE  # noqa
CT_WIN = 11

def resid(y, x):
    X = np.column_stack([np.ones(len(y)), np.asarray(x, float)]); b, *_ = np.linalg.lstsq(X, y, rcond=None); return y - X @ b

def mtd_of(rt, env, n):
    above = np.array(rt) > np.array(env)
    for i in range(len(n)):
        if above[i:].all(): return int(n[i])
    return None

def aes(root, grid):
    d = np.load(os.path.join(root, "data", "rounds_archive.npz"), allow_pickle=True)
    T2 = d["T2"][:, CT_WIN, :].astype(np.int64); T3 = d["T3"][:, CT_WIN, :].astype(np.int64)
    ct = np.array([[int(c[2*i:2*i+2], 16) for i in range(16)] for c in d["ct"]], dtype=np.int64); N = len(ct)
    w = weights(os.path.join(root, "netmap.json")); k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int)
    g = np.arange(256, dtype=np.int64)[:, None]
    H = [HW[NP_INV[ct[:, m][None, :] ^ g] ^ ct[:, SR_SRC[m]][None, :]] for m in range(16)]
    L1 = T2 @ w["l1_state"]; L3 = T3 @ w["l3"]
    out = {"N": N, "n": [], "raw_true": [], "raw_env": [], "res_true": [], "res_env": []}
    for n in [x for x in grid if x <= N]:
        out["n"].append(n)
        for lab, tr in (("raw", L3[:n]), ("res", resid(L3[:n], L1[:n]))):
            rt, env = [], []
            for m in range(16):
                c = np.abs(corr_rows(H[m][:, :n], tr)); rt.append(float(c[k10[m]]))
                cw = np.delete(c, k10[m]); env.append(float(cw.max()))
            out[lab + "_true"].append(rt); out[lab + "_env"].append(env)
    for lab in ("raw", "res"):
        out[lab + "_mtd"] = [mtd_of([r[m] for r in out[lab + "_true"]], [e[m] for e in out[lab + "_env"]], out["n"]) for m in range(16)]
    return out

def prince(root, grid):
    d = {k: np.load(os.path.join(root, "build", "n1000_%s.npz" % k), allow_pickle=True) for k in ("l2", "l3")}
    pts = d["l3"]["pts"].astype(np.uint64); N = len(pts); H = hyp_hw(pts); tk = true_key_nibbles()
    L1 = d["l2"]["S"][:, 0].astype(float); T3 = d["l3"]["Tcone"].astype(np.int64)
    P3 = C_ROUTE * T3.reshape(N, 16, 4).sum(2).astype(float)
    out = {"N": N, "n": [], "raw_true": [], "raw_env": [], "res_true": [], "res_env": []}
    for n in [x for x in grid if x <= N]:
        out["n"].append(n)
        for lab, P in (("raw", P3[:n]), ("res", np.column_stack([resid(P3[:n, i], L1[:n]) for i in range(16)]))):
            rt, env = [], []
            for nib in range(16):
                c = np.abs(np.array([corr(P[:, nib], H[:n, nib, kg]) for kg in range(16)])); rt.append(float(c[tk[nib]]))
                cw = np.delete(c, tk[nib]); env.append(float(cw.max()))
            out[lab + "_true"].append(rt); out[lab + "_env"].append(env)
    for lab in ("raw", "res"):
        out[lab + "_mtd"] = [mtd_of([r[m] for r in out[lab + "_true"]], [e[m] for e in out[lab + "_env"]], out["n"]) for m in range(16)]
    return out

if __name__ == "__main__":
    ga = list(range(50, 2160, 25)) + [2159]; gp = list(range(20, 1001, 10))
    R = {"aes_seed1": aes(AES1, ga), "aes_seed2": aes(AES2, ga), "prince_seed1": prince(PRI1, gp), "prince_seed2": prince(PRI2, gp)}
    json.dump(R, open(os.path.join(OUT, "mtd_vs_n.json"), "w"), indent=1)
    for k, v in R.items():
        print(k, "N", v["N"], "MTD raw", v["raw_mtd"], "\n   MTD res", v["res_mtd"], "\n   env raw at last N (median over units) %.3f" % float(np.median(v["raw_env"][-1])))
