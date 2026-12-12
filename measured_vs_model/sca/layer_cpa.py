#!/usr/bin/env python3
# Description: CPA on measured CW305 traces with a hypothesis fitted to each simulated layer model (bit-weighted state transition)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import glob, json, os, sys
import numpy as np
M = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(HERE)
AES = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); sys.path.insert(0, os.path.join(AES, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, NP_INV
from analyze_layers import weights
w = weights(os.path.join(AES, "netmap.json")); W11 = 11
k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int)
BITS = ((np.arange(256)[:, None] >> np.arange(8)[None, :]) & 1).astype(float)      # 256 x 8
def cts(hexs): return np.array([[int(c[2*i:2*i+2], 16) for i in range(16)] for c in hexs], dtype=np.int64)
def feats(ct):                       # N x 128: toggled bits of every state byte in the final cycle, correct key
    return np.hstack([BITS[NP_INV[ct[:, m] ^ k10[m]] ^ ct[:, SR_SRC[m]]] for m in range(16)])
def fit(ct, y):                      # least squares, returns 16 x 8 bit weights and held-out r
    X = np.column_stack([np.ones(len(y)), feats(ct)]); n = len(y) * 4 // 5
    b = np.linalg.lstsq(X[:n], y[:n], rcond=None)[0]; rho = np.corrcoef(X[n:] @ b, y[n:])[0, 1]
    b = np.linalg.lstsq(X, y, rcond=None)[0]; return b[1:].reshape(16, 8), rho
# simulated layer traces
a = np.load(os.path.join(M, "aes_n10000/data/rounds_archive_10k_w11.npz"), allow_pickle=True)   # window 11 only
ct3 = cts(a["ct"]); T = a["T3"].astype(np.int64); L3 = T @ w["l3"]; L1 = T @ w["l1_state"]
c = np.load(os.path.join(M, "cell_delay_backfill/aes/data/rounds_archive.npz"), allow_pickle=True)
ct2 = [cts(c["ct"])]; L2 = [c["T2"][:, W11, :].astype(np.int64) @ w["l2"]]
new = [f for f in sorted(glob.glob(os.path.join(BASE, "data/rounds/r*.npz"))) if not f.endswith(".tmp.npz")]
d = [np.load(f, allow_pickle=True) for f in new]
ct2.append(cts([str(x["ct"]) for x in d])); L2.append(np.array([x["T2"][W11].astype(np.int64) @ w["l2"] for x in d]))
ct2 = np.vstack(ct2); L2 = np.concatenate(L2)
WT = {}
for k, (ct, y) in {"L1": (ct3, L1), "L2": (ct2, L2), "L3": (ct3, L3)}.items():
    WT[k], rho = fit(ct, y)
    print("%s fit on %5d simulated traces: held-out r %.3f, bit weights min %.2f max %.2f (relative to mean)" % (k, len(y), rho, WT[k].min() / WT[k].mean(), WT[k].max() / WT[k].mean()))
# CPA on the measured traces
meas = np.load(os.path.join(M, "silicon/openflow/openflow_cpa_5000.npz"))
Y = meas["traces"].astype(float); CT = meas["ct"].astype(np.int64); g = np.arange(256)
def cpa(wt, n):
    Yc = Y[:n] - Y[:n].mean(0); Yn = np.sqrt((Yc ** 2).sum(0)); rk = []
    for m in range(16):
        dx = NP_INV[CT[:n, m][:, None] ^ g[None, :]] ^ CT[:n, SR_SRC[m]][:, None]          # n x 256
        H = BITS[dx] @ wt[m]; Hc = H - H.mean(0)
        r = np.abs(Hc.T @ Yc) / (np.sqrt((Hc ** 2).sum(0))[:, None] * Yn[None, :] + 1e-30); s = r.max(1)
        rk.append(int((s > s[k10[m]]).sum()))
    return rk
out = {}
for n in (1000, 2000, 5000):
    for k in ("L1", "L2", "L3"):
        rk = cpa(WT[k], n); out["%s_%d" % (k, n)] = rk
        print("measured N=%4d  hypothesis from %s: %2d/16 bytes  ranks %s" % (n, k, sum(r == 0 for r in rk), rk))
json.dump({"n_fit": {"L1": len(L1), "L2": len(L2), "L3": len(L3)}, "ranks": out, "weights": {k: v.tolist() for k, v in WT.items()}}, open(os.path.join(BASE, "layer_cpa.json"), "w"))
