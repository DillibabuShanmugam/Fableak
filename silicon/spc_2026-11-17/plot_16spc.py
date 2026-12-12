#!/usr/bin/env python3
# Description: signed correlation of the AES layer estimates with the CW305 measurement at 16 samples per clock cycle, rounds 9 and 10, the ciphertext load and the cycle after, N=2000 (same plaintexts as the simulation)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import glob, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 7.6, "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold", "axes.linewidth": 0.9, "xtick.major.width": 0.9, "ytick.major.width": 0.9})
HERE = os.path.dirname(os.path.abspath(__file__)); M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); AES = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); sys.path.insert(0, os.path.join(AES, "sca"))
from analyze_layers import weights
w = weights(os.path.join(AES, "netmap.json")); meas = np.load(os.path.join(HERE, "aes_16spc_n5000_off144.npz")); old = np.load(os.path.join(M, "silicon_aes_cw305_2026-09-23/openflow/openflow_cpa_5000.npz"))
assert (meas["ct"] == old["ct"]).all()                                    # same plaintext order as the earlier capture that the simulation follows
ids, T2, T3 = [], [], []
for f in sorted(glob.glob(os.path.join(M, "fableak_measured_vs_model_2026-11-11/data/rounds/r*.npz"))):
    if f.endswith(".tmp.npz"): continue
    d = np.load(f, allow_pickle=True); ids.append(int(os.path.basename(f)[1:6])); T2.append(d["T2"][9:12]); T3.append(d["T3"][9:12])
T2 = np.array(T2, dtype=np.int64); T3 = np.array(T3, dtype=np.int64); Y = meas["traces"][np.array(ids)].astype(float); N = len(ids); OFF = int(meas["offset"])
X = {"L1": T3[:, 2] @ w["l1_state"], "L2": T2[:, 2] @ w["l2"], "L3": T3[:, 2] @ w["l3"]}; XR = {"round 9": T3[:, 0] @ w["l1_state"], "round 10": T3[:, 1] @ w["l1_state"]}
def corr(a, B): a = a - a.mean(); B = B - B.mean(0); return (a @ B) / np.sqrt((a @ a) * (B * B).sum(0))
COL = {"L1": "#0072B2", "L2": "#009E73", "L3": "#D55E00"}; R = {k: corr(X[k], Y) for k in X}; thr = 4.5 / np.sqrt(N); t = (OFF + np.arange(Y.shape[1]) - 5) / 16.0   # model clock cycle
fig = plt.figure(figsize=(3.45, 1.15)); go = fig.add_gridspec(1, 2, width_ratios=[3.2, 2.6], wspace=0.22, left=0.115, right=0.995, top=0.84, bottom=0.25); gs = go[1].subgridspec(1, 3, wspace=0.1)
a = fig.add_subplot(go[0])
for c, lab, g in ((9, "R9", "0.93"), (10, "R10", "0.86"), (11, "load", "0.78")): a.axvspan(c, c + 1, color=g, lw=0, zorder=0); a.text(c + 0.5, 0.52, lab, ha="center", va="bottom", fontsize=6.4, clip_on=False)
for k in ("L1", "L2", "L3"): a.plot(t, R[k], color=COL[k], lw=1.0, label=k)
for v in (thr, -thr): a.axhline(v, color="0.2", lw=0.7, ls="--")
a.axhline(0, color="0.6", lw=0.4); a.set_xlim(t[0], t[-1]); a.set_ylim(-0.7, 0.5); a.set_yticks([-0.5, 0, 0.4]); a.set_xticks([9, 10, 11, 12, 13]); a.set_xlabel("(a) clock cycle, 16 samples each", labelpad=1); a.set_ylabel("correlation r", labelpad=0)
a.legend(frameon=False, fontsize=6, ncol=1, loc="lower left", handlelength=0.9, borderaxespad=0.0, labelspacing=0.05, handletextpad=0.3)
s = int(np.abs(R["L1"]).argmax()); y = (Y[:, s] - Y[:, s].mean()) / Y[:, s].std()
for j, k in enumerate(("L1", "L2", "L3")):
    b = fig.add_subplot(gs[j]); x = (X[k] - X[k].mean()) / X[k].std(); r = np.corrcoef(x, y)[0, 1]; b.scatter(x, y, s=0.6, color=COL[k], alpha=0.25, linewidths=0, rasterized=True); b.plot([-3, 3], [-3 * r, 3 * r], color="black", lw=1.0)
    b.set_xlim(-3.3, 3.3); b.set_ylim(-3.3, 3.3); b.set_xticks([-2, 0, 2]); b.set_yticks([-2, 0, 2]); b.set_yticklabels([]) if j else None; b.set_title("%s %.2f" % (k, r), fontsize=6, pad=2); b.tick_params(length=2, pad=1, labelsize=6.8)
    if j == 0: b.set_ylabel("measured", labelpad=-1, fontsize=7)
    if j == 1: b.set_xlabel("(b) simulated estimate", labelpad=1)
for ax in fig.axes: ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.tick_params(length=2, pad=1)
for e in ("pdf", "png"): fig.savefig(os.path.join(HERE, "aes_16spc_measured_corr." + e), bbox_inches="tight", pad_inches=0.01, dpi=400)
np.set_printoptions(precision=2, suppress=True, linewidth=250); print("N", N, "threshold %.3f" % thr, "peak sample", s, "= cycle %.2f" % t[s], {k: round(float(R[k][s]), 3) for k in R})
for k in R: print(k, "min %.3f at cycle %.2f, max %.3f at cycle %.2f" % (R[k].min(), t[R[k].argmin()], R[k].max(), t[R[k].argmax()]))
print("L1 per sample, one row per clock cycle from 8.69:"); print(R["L1"][:96].reshape(6, 16))
for k in XR: r = corr(XR[k], Y); print("register estimate of %s: min %.3f at cycle %.2f, max %.3f at cycle %.2f" % (k, r.min(), t[r.argmin()], r.max(), t[r.argmax()]))
print("std per sample:"); print(np.round(Y.std(0).reshape(6, 16), 3))
z = Y[:, 37:53].sum(1); print("sum over the 16 samples of the load cycle:", {k: round(float(np.corrcoef(X[k], z)[0, 1]), 3) for k in X})
