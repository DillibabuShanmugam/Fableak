#!/usr/bin/env python3
# Description: signed correlation of the AES layer estimates (ciphertext-load cycle) with CW305 measurements at 16, 32 and 64 samples per clock cycle, from round 9 onwards, and the register estimate against time after the load edge for the three clock rates, N=2000
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import glob, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 7.6, "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold", "axes.linewidth": 0.9, "xtick.major.width": 0.9, "ytick.major.width": 0.9})
HERE = os.path.dirname(os.path.abspath(__file__)); M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); AES = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); sys.path.insert(0, os.path.join(AES, "sca"))
from analyze_layers import weights
w = weights(os.path.join(AES, "netmap.json")); old = np.load(os.path.join(M, "silicon_aes_cw305_2026-09-23/openflow/openflow_cpa_5000.npz")); T2, T3 = [], []
for f in sorted(glob.glob(os.path.join(M, "fableak_measured_vs_model_2026-11-11/data/rounds/r*.npz"))):
    if f.endswith(".tmp.npz"): continue
    d = np.load(f, allow_pickle=True); T2.append(d["T2"][11]); T3.append(d["T3"][11])
T2 = np.array(T2, dtype=np.int64); T3 = np.array(T3, dtype=np.int64); N = len(T3); X = {"L1": T3 @ w["l1_state"], "L2": T2 @ w["l2"], "L3": T3 @ w["l3"]}
def corr(a, B): a = a - a.mean(); B = B - B.mean(0); return (a @ B) / np.sqrt((a @ a) * (B * B).sum(0))
COL = {"L1": "#0072B2", "L2": "#009E73", "L3": "#D55E00"}; thr = 4.5 / np.sqrt(N); SETS = [(16, "aes_16spc_n5000_off144.npz", 5), (32, "aes_32spc_n2000_off280.npz", 4 + 8), (64, "aes_64spc_n2000_off560.npz", 4 + 16)]
fig, axs = plt.subplots(4, 1, figsize=(3.45, 4.3), gridspec_kw={"hspace": 0.62, "left": 0.15, "right": 0.985, "top": 0.97, "bottom": 0.085}); keep = {}
np.set_printoptions(precision=2, suppress=True, linewidth=250)
for a, (spc, f, e9) in zip(axs, SETS):
    m = np.load(os.path.join(HERE, f)); assert (m["ct"][:N] == old["ct"][:N]).all(); Y = m["traces"][:N].astype(float); t = 9 + (np.arange(Y.shape[1]) - e9) / spc; R = {k: corr(X[k], Y) for k in X}; keep[spc] = (t, R["L1"])
    for c, lab, g in ((9, "round 9", "0.93"), (10, "round 10", "0.86"), (11, "load", "0.78")): a.axvspan(c, c + 1, color=g, lw=0, zorder=0); a.text(c + 0.5, 0.47, lab, ha="center", va="top", fontsize=5.8)
    for k in ("L1", "L2", "L3"): a.plot(t, R[k], color=COL[k], lw=1.0, label=k)
    for v in (thr, -thr): a.axhline(v, color="0.2", lw=0.7, ls="--")
    a.axhline(0, color="0.6", lw=0.4); a.set_xlim(8.75, 14.7); a.set_ylim(-0.7, 0.5); a.set_yticks([-0.5, 0, 0.4]); a.set_xticks(range(9, 15)); a.set_ylabel("r", labelpad=0)
    a.text(0.995, 0.06, "%d samples per cycle, %.1f MHz clock" % (spc, 96.0 / spc), transform=a.transAxes, ha="right", va="bottom", fontsize=6.2)
    if spc == 16: a.legend(frameon=False, fontsize=6, ncol=1, loc="lower left", handlelength=0.9, borderaxespad=0.1, labelspacing=0.05, handletextpad=0.3)
    i = int(R["L1"].argmin()); j = int(R["L1"].argmax()); z = np.where((t >= 11) & (R["L1"] > 0))[0]
    print("%d spc: peaks L1 %.3f L2 %.3f L3 %.3f at cycle %.2f (%.0f ns after the load edge); positive peak L1 %.3f at %.0f ns; sign change at %.0f ns" % (spc, R["L1"][i], R["L2"].min(), R["L3"].min(), t[i], (t[i] - 11) * spc / 0.096, R["L1"][j], (t[j] - 11) * spc / 0.096, (t[z[0]] - 11) * spc / 0.096))
    lo = (t >= 9) & (t < 11); print("   largest |r| of L1 during rounds 9 and 10: %.3f" % np.abs(R["L1"][lo]).max())
axs[2].set_xlabel("clock cycle", labelpad=1); a = axs[3]
for spc, ls in ((16, "-"), (32, "--"), (64, ":")): t, r = keep[spc]; a.plot((t - 11) * spc / 0.096, r, color=COL["L1"], lw=1.1, ls=ls, label="%d per cycle" % spc)
a.axhline(0, color="0.6", lw=0.4); a.set_xlim(-50, 450); a.set_ylim(-0.7, 0.5); a.set_yticks([-0.5, 0, 0.4]); a.set_xlabel("time after the load edge (ns), L1", labelpad=1); a.set_ylabel("r", labelpad=0); a.legend(frameon=False, fontsize=6, loc="lower right", handlelength=1.6, labelspacing=0.05)
for ax in axs: ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.tick_params(length=2, pad=1)
for e in ("pdf", "png"): fig.savefig(os.path.join(HERE, "aes_spc_compare." + e), bbox_inches="tight", pad_inches=0.01, dpi=300)
