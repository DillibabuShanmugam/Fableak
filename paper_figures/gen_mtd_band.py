#!/usr/bin/env python3
# Description: MTD bands: |r| of the correct key and of every wrong key versus trace count, for one key unit, raw L3 and
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, sys
import numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); OUT = os.path.dirname(os.path.abspath(__file__))
AES1 = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); PRI1 = os.path.join(M, "prince")
sys.path.insert(0, os.path.join(AES1, "sca")); sys.path.insert(0, os.path.join(PRI1, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, HW, NP_INV, corr_rows  # noqa
from analyze_layers import weights  # noqa
from common_n1000 import hyp_hw, true_key_nibbles, corr  # noqa
from tvla_campaign import C_ROUTE  # noqa
AES_UNIT, PRI_UNIT, CT_WIN = 8, 2, 11

def resid(y, x):
    X = np.column_stack([np.ones(len(y)), np.asarray(x, float)]); b, *_ = np.linalg.lstsq(X, y, rcond=None); return y - X @ b

def mtd(true, wrong, n):
    above = np.array(true) > np.array(wrong).max(1)
    for i in range(len(n)):
        if above[i:].all(): return int(n[i])
    return None

def aes():
    d = np.load(os.path.join(AES1, "data", "rounds_archive.npz"), allow_pickle=True)
    T2 = d["T2"][:, CT_WIN, :].astype(np.int64); T3 = d["T3"][:, CT_WIN, :].astype(np.int64)
    ct = np.array([[int(c[2*i:2*i+2], 16) for i in range(16)] for c in d["ct"]], dtype=np.int64); N = len(ct)
    w = weights(os.path.join(AES1, "netmap.json")); k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int)
    m = AES_UNIT; g = np.arange(256, dtype=np.int64)[:, None]
    H = HW[NP_INV[ct[:, m][None, :] ^ g] ^ ct[:, SR_SRC[m]][None, :]]
    L1 = T2 @ w["l1_state"]; L3 = T3 @ w["l3"]
    grid = list(range(50, N, 25)) + [N]; out = {"unit": m, "N": N, "n": grid}
    for lab, mk in (("raw", lambda n: L3[:n]), ("res", lambda n: resid(L3[:n], L1[:n]))):
        tr_, wr_ = [], []
        for n in grid:
            c = np.abs(corr_rows(H[:, :n], mk(n))); tr_.append(float(c[k10[m]])); wr_.append(np.delete(c, k10[m]).tolist())
        out[lab + "_true"], out[lab + "_wrong"], out[lab + "_mtd"] = tr_, wr_, mtd(tr_, wr_, grid)
    return out

def prince():
    d = {k: np.load(os.path.join(PRI1, "build", "n1000_%s.npz" % k), allow_pickle=True) for k in ("l2", "l3")}
    pts = d["l3"]["pts"].astype(np.uint64); N = len(pts); H = hyp_hw(pts); tk = true_key_nibbles()
    L1 = d["l2"]["S"][:, 0].astype(float); T3 = d["l3"]["Tcone"].astype(np.int64)
    P3 = C_ROUTE * T3.reshape(N, 16, 4).sum(2).astype(float); nib = PRI_UNIT
    grid = list(range(20, N, 10)) + [N]; out = {"unit": nib, "N": N, "n": grid}
    for lab, mk in (("raw", lambda n: P3[:n, nib]), ("res", lambda n: resid(P3[:n, nib], L1[:n]))):
        tr_, wr_ = [], []
        for n in grid:
            p = mk(n); c = np.abs(np.array([corr(p, H[:n, nib, kg]) for kg in range(16)]))
            tr_.append(float(c[tk[nib]])); wr_.append(np.delete(c, tk[nib]).tolist())
        out[lab + "_true"], out[lab + "_wrong"], out[lab + "_mtd"] = tr_, wr_, mtd(tr_, wr_, grid)
    return out

if __name__ == "__main__":
    R = {"aes": aes(), "prince": prince()}
    json.dump(R, open(os.path.join(OUT, "mtd_band.json"), "w"))
    for k, v in R.items(): print(k, "unit", v["unit"], "MTD raw", v["raw_mtd"], "res", v["res_mtd"])
