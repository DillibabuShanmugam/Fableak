#!/usr/bin/env python3
# Description: AES residual control under three register models (whole-state HD, per-byte HD, per-bit HD), cross-fitted, N=2159 and the 10000-trace sweep
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, sys, numpy as np
M = os.environ.get("FABLEAK_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
AES = os.path.join(M, sys.argv[1] if len(sys.argv) > 1 else "aes_naive_sca_L1L2L3_2026-07-27"); PRI = os.path.join(M, "prince")
TENK = os.path.join(M, "aes_n10000", "data", "rounds_archive_10k_w11.npz")   # window 11 only
sys.path.insert(0, os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27", "sca")); sys.path.insert(0, os.path.join(PRI, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, HW, NP_INV, corr_rows  # noqa
from analyze_layers import weights  # noqa
from common_n1000 import welch_all, corr  # noqa
OUT = os.path.dirname(os.path.abspath(__file__)); CT_WIN = 11; K = 5; C_REG = 0.77

def design(X): return np.column_stack([np.ones(len(X)), np.asarray(X, float).reshape(len(X), -1)])
def resid_in(y, X):
    D = design(X); return y - D @ np.linalg.lstsq(D, y, rcond=None)[0]
def resid_cross(y, X, k=K, seed=1):
    N = len(y); f = np.random.default_rng(seed).permutation(N) % k; D = design(X); e = np.empty(N)
    for j in range(k):
        tr, te = f != j, f == j; b = np.linalg.lstsq(D[tr], y[tr], rcond=None)[0]; e[te] = y[te] - D[te] @ b
    return e
def hyps(ct, k10):
    g = np.arange(256, dtype=np.int64)[:, None]
    H = [HW[NP_INV[ct[:, m][None, :] ^ g] ^ ct[:, SR_SRC[m]][None, :]] for m in range(16)]
    hb = np.column_stack([H[m][k10[m]] for m in range(16)])
    cols = []
    for m in range(16):
        v = NP_INV[ct[:, m] ^ k10[m]] ^ ct[:, SR_SRC[m]]; cols += [((v >> b) & 1) for b in range(8)]
    return H, hb, np.stack(cols, 1).astype(float)
def cpa(tr, H, k10):
    r = [int((corr_rows(H[m], tr) > corr_rows(H[m], tr)[k10[m]]).sum()) for m in range(16)]
    return int(sum(x == 0 for x in r)), float(np.mean(r)), r
def main():
    d = np.load(os.path.join(AES, "data", "rounds_archive.npz"), allow_pickle=True)
    T2 = d["T2"][:, CT_WIN, :].astype(np.int64); T3 = d["T3"][:, CT_WIN, :].astype(np.int64)
    ct = np.array([[int(c[2 * i:2 * i + 2], 16) for i in range(16)] for c in d["ct"]], dtype=np.int64); N = len(ct)
    w = weights(os.path.join(AES, "netmap.json")); k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int)
    H, hb, B = hyps(ct, k10); ff = w["l1_state"] > 0
    L1 = T2 @ w["l1_state"]; L3 = T3 @ w["l3"]; G3 = T3 - T3 % 2; L3g = G3 @ w["l3"]; L3f = (T3 % 2) @ w["l3"]
    bits = T2[:, ff].astype(float)
    res = {"N": N, "window": "[2570,2590) ns, index 11", "folds": K}
    print("AES N=%d window 11; register models: scalar = C_reg * sum of 128 state-bit HDs, per-byte = 16 byte HDs of the state register, per-bit = 128 state-bit HDs" % N)
    print("  sum of the 16 correct-key byte hypotheses == L1/C_reg: %s" % np.allclose(hb.sum(1), L1 / C_REG))
    print("  bits (128 FF toggles) sum == L1/C_reg: %s" % np.allclose(bits.sum(1), L1 / C_REG))
    rb = np.array([corr(hb[:, m], L1) for m in range(16)])
    print("  r(byte hypothesis, L1) per byte: min %.3f mean %.3f max %.3f" % (rb.min(), rb.mean(), rb.max()))
    e = resid_in(L3, L1); print("  in-sample residual L3|L1: cov(e, L1) = %.3e, r(e, L1) = %.2e" % (np.cov(e, L1)[0, 1], corr(e, L1)))
    res["r_byte_hyp_vs_L1"] = {"min": float(rb.min()), "mean": float(rb.mean()), "max": float(rb.max())}
    res["cov_resid_L1_in_sample"] = float(np.cov(e, L1)[0, 1])
    rows = []
    for lab, y in (("L3 whole", L3), ("L3 glitch part", L3g), ("L3 function part", L3f), ("L1", L1)):
        rows += [(lab + " raw", y), (lab + " | scalar, in-sample", resid_in(y, L1)), (lab + " | scalar, cross-fit", resid_cross(y, L1)),
                 (lab + " | per-byte, in-sample", resid_in(y, hb)), (lab + " | per-byte, cross-fit", resid_cross(y, hb)),
                 (lab + " | per-bit, cross-fit", resid_cross(y, bits))]
    rows.append(("L1 | L3 whole, cross-fit", resid_cross(L1, L3)))
    print("\n  %-36s %7s %9s %8s %9s" % ("trace", "bytes@0", "mean rank", "max|t|", "r(hb sum)"))
    out = {}
    for lab, tr in rows:
        if tr.std() < 1e-9: print("  %-36s zero variance" % lab); out[lab] = None; continue
        nb, mr, ranks = cpa(tr, H, k10); t = float(welch_all(tr, B).max()); rs = corr(tr, hb.sum(1))
        out[lab] = {"bytes": nb, "mean_rank": mr, "ranks": ranks, "max_t": t, "r_hyp_sum": rs}
        print("  %-36s %4d/16 %9.2f %8.2f %+9.4f" % (lab, nb, mr, t, rs))
    res["n2159"] = out
    tag = "" if len(sys.argv) < 2 else "_" + os.path.basename(AES.rstrip("/"))
    if tag:
        json.dump(res, open(os.path.join(OUT, "aes_register_models%s.json" % tag), "w"), indent=1); print("\nwrote aes_register_models%s.json" % tag); return
    # ---- 10 000-trace sweep, MTD per byte under each register model -------------------------------
    d = np.load(TENK, allow_pickle=True); T3 = d["T3"].astype(np.int64)
    ct = np.array([[int(c[2 * i:2 * i + 2], 16) for i in range(16)] for c in d["ct"]], dtype=np.int64); N = len(ct)
    H, hb, B = hyps(ct, k10); L1 = T3 @ w["l1_state"]; L3 = T3 @ w["l3"]; bits = T3[:, ff].astype(float)
    assert np.allclose(hb.sum(1), L1 / C_REG)
    grid = sorted(set(list(range(100, N, 100)) + [N])); models = ("raw", "scalar", "per-byte", "per-bit")
    true = {m: [] for m in models}; env = {m: [] for m in models}
    for n in grid:
        tr = {"raw": L3[:n], "scalar": resid_in(L3[:n], L1[:n]), "per-byte": resid_cross(L3[:n], hb[:n]), "per-bit": resid_cross(L3[:n], bits[:n])}
        for m in models:
            rt, ev = [], []
            for b in range(16):
                c = np.abs(corr_rows(H[b][:, :n], tr[m])); rt.append(float(c[k10[b]])); ev.append(float(np.delete(c, k10[b]).max()))
            true[m].append(rt); env[m].append(ev)
    def mtd_of(rt, ev):
        above = np.array(rt) > np.array(ev)
        for i in range(len(grid)):
            if above[i:].all(): return int(grid[i])
        return None
    sweep = {"N": N, "grid": grid}
    print("\n  10000-trace sweep, MTD per byte (persistent lead to N=%d), register model fitted at each n:" % N)
    for m in models:
        mt = [mtd_of([r[b] for r in true[m]], [e[b] for e in env[m]]) for b in range(16)]
        last = int(np.sum(np.array(true[m][-1]) > np.array(env[m][-1])))
        sweep[m] = {"mtd": mt, "disclosed": int(sum(x is not None for x in mt)), "leading_at_N": last}
        print("    %-9s disclosed %2d/16  leading at N %2d/16  MTD %s" % (m, sweep[m]["disclosed"], last, mt))
    res["sweep_10k"] = sweep
    json.dump(res, open(os.path.join(OUT, "aes_register_models.json"), "w"), indent=1)
    print("\nwrote aes_register_models.json")
if __name__ == "__main__":
    main()
