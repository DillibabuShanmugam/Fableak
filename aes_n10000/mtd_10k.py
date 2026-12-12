#!/usr/bin/env python3
# Description: AES MTD to N=10000 from the route-delay archive (rounds_archive_10k.npz, T3 only)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, sys, numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); W = os.path.join(M, "aes_n10000")
AES = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); FIG = os.path.join(M, "esl_crosslayer_paper_2026-07-16/fableak_loop_2026-09-21/figures")
sys.path.insert(0, os.path.join(AES, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, HW, NP_INV, corr_rows  # noqa
from analyze_layers import weights  # noqa
CT_WIN, UNIT = 11, 8
def resid(y, x):
    X = np.column_stack([np.ones(len(y)), x]); b, *_ = np.linalg.lstsq(X, y, rcond=None); return y - X @ b
def mtd_of(rt, env, n):
    above = np.array(rt) > np.array(env)
    for i in range(len(n)):
        if above[i:].all(): return int(n[i])
    return None
d = np.load(os.path.join(W, "data", "rounds_archive_10k.npz"), allow_pickle=True)
T3 = d["T3"][:, CT_WIN, :].astype(np.int64)
ct = np.array([[int(c[2*i:2*i+2], 16) for i in range(16)] for c in d["ct"]], dtype=np.int64); N = len(ct)
w = weights(os.path.join(AES, "netmap.json")); k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int)
g = np.arange(256, dtype=np.int64)[:, None]
H = [HW[NP_INV[ct[:, m][None, :] ^ g] ^ ct[:, SR_SRC[m]][None, :]] for m in range(16)]
L1 = T3 @ w["l1_state"]; L3 = T3 @ w["l3"]
grid = sorted(set(list(range(100, N, 100)) + [N]))
out = {"N": N, "n": grid, "raw_true": [], "raw_env": [], "res_true": [], "res_env": []}
band = {"unit": UNIT, "N": N, "n": grid}
bt = {"raw": [], "res": []}; bw = {"raw": [], "res": []}
for n in grid:
    for lab, tr in (("raw", L3[:n]), ("res", resid(L3[:n], L1[:n]))):
        rt, env = [], []
        for m in range(16):
            c = np.abs(corr_rows(H[m][:, :n], tr)); rt.append(float(c[k10[m]])); cw = np.delete(c, k10[m]); env.append(float(cw.max()))
            if m == UNIT: bt[lab].append(float(c[k10[m]])); bw[lab].append(cw.tolist())
        out[lab + "_true"].append(rt); out[lab + "_env"].append(env)
for lab in ("raw", "res"):
    out[lab + "_mtd"] = [mtd_of([r[m] for r in out[lab + "_true"]], [e[m] for e in out[lab + "_env"]], grid) for m in range(16)]
    band[lab + "_true"], band[lab + "_wrong"], band[lab + "_mtd"] = bt[lab], bw[lab], mtd_of(bt[lab], np.array(bw[lab]).max(1), grid)
for f, key, val in ((os.path.join(FIG, "mtd_vs_n.json"), "aes_10k", out), (os.path.join(FIG, "mtd_band.json"), "aes_10k", band)):
    J = json.load(open(f)); J[key] = val; json.dump(J, open(f, "w"))
ranks = {}
for lab, tr in (("raw", L3), ("res", resid(L3, L1))):
    r = np.array([int((corr_rows(H[m], tr) > corr_rows(H[m], tr)[k10[m]]).sum()) for m in range(16)]); ranks[lab] = (int((r == 0).sum()), float(r.mean()), r.tolist())
print("N", N, "raw MTD", out["raw_mtd"], "\nres MTD", out["res_mtd"], "\nranks at N (bytes at 0, mean, per byte):", ranks)
