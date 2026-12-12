#!/usr/bin/env python3
# Description: fit a time-invariant board response h (free FIR, 1-pole RC, 2-pole RC with recharge) from the simulated per-cycle AES estimates to CW305 traces, fit on half the traces, score on the other half
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import glob, os, sys
import numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); AES = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); sys.path.insert(0, os.path.join(AES, "sca"))
from analyze_layers import weights
HERE = os.path.dirname(os.path.abspath(__file__)); BRD = os.path.join(M, "silicon_aes_cw305_16spc_2026-11-17")
SETS = {16: ("aes_16spc_n5000_off144.npz", 5), 32: ("aes_32spc_n2000_off280.npz", 12), 64: ("aes_64spc_n2000_off560.npz", 20)}
w = weights(os.path.join(AES, "netmap.json")); T2, T3 = [], []
for f in sorted(glob.glob(os.path.join(M, "fableak_measured_vs_model_2026-11-11/data/rounds/r*.npz"))):
    if f.endswith(".tmp.npz"): continue
    d = np.load(f, allow_pickle=True); T2.append(d["T2"]); T3.append(d["T3"])
T2 = np.array(T2, dtype=np.int64); T3 = np.array(T3, dtype=np.int64); N = len(T3)          # (N, 12 cycles, nets)
X = {"L1": T3 @ w["l1_state"], "L2": T2 @ w["l2"], "L3": T3 @ w["l3"]}; X["L1+L3"] = X["L1"] + X["L3"]   # (N, 12) per-cycle estimates
rng = np.random.default_rng(1); perm = rng.permutation(N); TR, TE = perm[: N // 2], perm[N // 2:]

def design(x, spc, e9, ns, lags):
    """rows (trace, sample), columns lag k: sum over cycles c of x[n,c] where sample s = start(c) + k"""
    A = np.zeros((x.shape[0], ns, len(lags)))
    for c in range(x.shape[1]):
        s0 = e9 + (c - 9) * spc
        for j, k in enumerate(lags):
            s = s0 + k
            if 0 <= s < ns: A[:, s, j] += x[:, c]
    return A

def corr(a, b): a = a - a.mean(0); b = b - b.mean(0); return (a * b).sum(0) / np.sqrt((a * a).sum(0) * (b * b).sum(0) + 1e-30)
def r2(p, y): return 1 - ((y - p) ** 2).sum() / (y ** 2).sum()

np.set_printoptions(precision=3, suppress=True, linewidth=200)
for spc in (32, 64, 16):
    f, e9 = SETS[spc]; m = np.load(os.path.join(BRD, f)); Y = m["traces"][:N].astype(float); ns = Y.shape[1]
    t = 9 + (np.arange(ns) - e9) / spc; ld = (t >= 11)                                            # samples from the ciphertext-load edge onwards
    lags = np.arange(-spc // 2, 3 * spc)                                                           # half a cycle before the edge to three cycles after
    print("\n=== %d samples per cycle (%.1f MHz), %d traces, fit %d / test %d ===" % (spc, 96 / spc, N, len(TR), len(TE)))
    for name in ("L1", "L3", "L1+L3"):
        x = X[name] - X[name][TR].mean(0); y = Y - Y[TR].mean(0)
        A = design(x, spc, e9, ns, lags); Atr = A[TR].reshape(-1, len(lags)); ytr = y[TR].ravel()
        lam = 1e-3 * np.trace(Atr.T @ Atr) / len(lags); h = np.linalg.solve(Atr.T @ Atr + lam * np.eye(len(lags)), Atr.T @ ytr)
        P = A[TE] @ h; rp = corr(P[:, ld], y[TE][:, ld]); rb = corr(x[TE, 11][:, None], y[TE][:, ld])
        out = {"FIR": (h, P)}
        tk = lags / spc                                                                                # lag in cycles
        best = {}
        for kind, taus in (("RC1", [(a,) for a in np.geomspace(0.02, 3, 60)]), ("RC2", [(a, b) for a in np.geomspace(0.02, 1, 25) for b in np.geomspace(0.1, 4, 25)])):
            bb = None
            for tau in taus:
                d0 = int(np.argmin(np.abs(h)) * 0) ; B = []
                for ta in tau: B.append(np.where(tk >= 0, np.exp(-np.clip(tk, 0, None) / ta), 0.0))
                B = np.array(B).T; G = (Atr @ B); amp = np.linalg.lstsq(G, ytr, rcond=None)[0]; e = ((G @ amp - ytr) ** 2).sum()
                if bb is None or e < bb[0]: bb = (e, tau, amp, B @ amp)
            best[kind] = bb; out[kind] = (bb[3], A[TE] @ bb[3])
        print("-- input %s" % name)
        print("   baseline, load-cycle estimate alone vs each sample: peak r %.3f (min) %.3f (max)" % (rb.min(), rb.max()))
        for kind in ("FIR", "RC1", "RC2"):
            hh, PP = out[kind]; rr = corr(PP[:, ld], y[TE][:, ld]); i = np.argmax(np.abs(rr))
            extra = "" if kind == "FIR" else "  tau %s cycles, amp %s" % (np.round(best[kind][1], 3), np.round(best[kind][2], 4))
            print("   %-3s held-out: R2 over window %.3f, peak |r| %.3f at %.2f cycles after load%s" % (kind, r2(PP[:, ld], y[TE][:, ld]), abs(rr[i]), t[ld][i] - 11, extra))
        hf = out["FIR"][0]; n0 = np.argmin(hf); p0 = np.argmax(hf); area_neg = hf[hf < 0].sum(); area_pos = hf[hf > 0].sum()
        print("   FIR h: most negative tap %.4f at lag %.2f cycles, most positive tap %.4f at lag %.2f cycles, negative area %.3f, positive area %.3f" % (hf[n0], tk[n0], hf[p0], tk[p0], area_neg, area_pos))
        print("   FIR h per quarter cycle:", np.add.reduceat(hf, np.arange(0, len(hf), spc // 4)))
        np.savez(os.path.join(HERE, "h_%dspc_%s.npz" % (spc, name.replace("+", "p"))), lags=lags, spc=spc, h_fir=hf, h_rc1=out["RC1"][0], h_rc2=out["RC2"][0])
