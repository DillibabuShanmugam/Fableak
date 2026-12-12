#!/usr/bin/env python3
# Description: Which net set gives the paper's AES TVLA row (6.28 / 3.18 / 4.39 at N=2159)? The whole-layer definition gives
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, re, sys
import numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."))
AES = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_naive_sca_L1L2L3_2026-07-27")
PRI = os.path.join(M, "prince")
OUT = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_seed2/results/seed1_N1000")
sys.path.insert(0, os.path.join(AES, "sca")); sys.path.insert(0, os.path.join(PRI, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, HW, NP_INV, corr_rows
from analyze_layers import weights
from common_n1000 import welch_all, corr

arch = os.path.join(AES, "data", "rounds_archive.npz")
d = np.load(arch, allow_pickle=True)
T2 = d["T2"][:1000, 11, :].astype(np.int64); T3 = d["T3"][:1000, 11, :].astype(np.int64)
ct = np.array([[int(c[2*i:2*i+2], 16) for i in range(16)] for c in d["ct"][:1000]], dtype=np.int64)
N = len(ct)
w = weights(os.path.join(AES, "netmap.json"))
nm = json.load(open(os.path.join(AES, "netmap.json"))); keys = sorted(nm); kidx = {k: i for i, k in enumerate(keys)}
state = [k for k in keys if nm[k]["net"].startswith("aes_core.sbb_i[")]; sset = set(state)
phys = open(os.path.join(M, "aes", "cw305_sdfrun_phys.v")).read()
FF = re.compile(r"\b(FDRE|FDSE)\b\s*#\((.*?)\)\s*(\S+)\s*\((.*?)\);", re.S)
drv = []
for m in FF.finditer(phys):
    b = m.group(4)
    q = re.search(r"\.Q\(\s*([^)]*?)\s*\)", b); dd = re.search(r"\.D\(\s*([^)]*?)\s*\)", b)
    if not (q and dd): continue
    sq = re.search(r"(SLICE_X\d+Y\d+_[A-D]5?Q)$", q.group(1)); sd = re.search(r"(SLICE_X\d+Y\d+_[A-D]O[56])$", dd.group(1))
    if sq and sd and sq.group(1) in sset: drv.append(sd.group(1))
poi = np.zeros(len(keys), bool); poi[sorted({kidx[k] for k in set(drv)})] = True
k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int)
cols = []
for m in range(16):
    v = NP_INV[ct[:, m] ^ k10[m]] ^ ct[:, SR_SRC[m]]
    cols += [((v >> b) & 1) for b in range(8)]
B = np.stack(cols, 1).astype(float)
g = np.arange(256)[:, None]
H = [HW[NP_INV[ct[:, m][None, :] ^ g] ^ ct[:, SR_SRC[m]][None, :]] for m in range(16)]
rng = np.random.default_rng(3)
def tv(tr, nperm=500):
    t = welch_all(tr, B); null = np.array([welch_all(tr[rng.permutation(N)], B).max() for _ in range(nperm)])
    return float(t.max()), float(np.percentile(null, 95))
def cpa(tr):
    r = [int((corr_rows(H[m], tr) > corr_rows(H[m], tr)[k10[m]]).sum()) for m in range(16)]
    return int(sum(x == 0 for x in r)), float(np.mean(r))
print("PoI net set = LUT outputs driving the 128 state FFs: %d nets" % poi.sum())
res = {"poi_nets": int(poi.sum())}
F2, G2 = T2 % 2, T2 - T2 % 2; F3, G3 = T3 % 2, T3 - T3 % 2
w2 = np.where(poi, w["l2"], 0); w3 = np.where(poi, w["l3"], 0)
for lab, tr in [("L2 PoI whole", T2 @ w2), ("L2 PoI function-only", F2 @ w2), ("L2 PoI glitch-only", G2 @ w2),
                ("L3 PoI whole", T3 @ w3), ("L3 PoI function-only", F3 @ w3), ("L3 PoI glitch-only", G3 @ w3)]:
    if tr.std() == 0: print("  %-24s zero variance" % lab); continue
    t, p95 = tv(tr); nb, mr = cpa(tr)
    print("  %-24s max|t| %.2f (null p95 %.2f)   CPA %2d/16 mean rank %6.2f   r(L1)=%+.4f" % (lab, t, p95, nb, mr, corr(tr, T2 @ w["l1_state"])))
    res[lab] = {"max_t": t, "null_p95": p95, "bytes": nb, "mean_rank": mr}
print("  glitch share on PoI set: L2 %.3f  L3 %.3f" % (G2[:, poi].sum() / T2[:, poi].sum(), G3[:, poi].sum() / T3[:, poi].sum()))
json.dump(res, open(os.path.join(OUT, "aes_tvla_netset_check.json"), "w"), indent=1)
