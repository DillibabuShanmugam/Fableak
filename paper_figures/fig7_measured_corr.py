# Description: Fig. 7, correlation of each AES layer estimate with the CW305 measurements (N = 2000) and the measured power at the peak
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import glob, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42; matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 7.6, "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold", "axes.linewidth": 0.9, "xtick.major.width": 0.9, "ytick.major.width": 0.9})
OUT = os.path.dirname(os.path.abspath(__file__)); M = os.path.dirname(OUT)
AES = os.path.join(M, "aes_naive_sca_L1L2L3_2026-07-27"); sys.path.insert(0, os.path.join(AES, "sca"))
from analyze_layers import weights
w = weights(os.path.join(AES, "netmap.json")); meas = np.load(os.path.join(M, "silicon/openflow/openflow_cpa_5000.npz"))
ids, T2, T3 = [], [], []
for f in sorted(glob.glob(os.path.join(M, "measured_vs_model/data/rounds/r*.npz"))):
    if f.endswith(".tmp.npz"): continue
    d = np.load(f, allow_pickle=True); ids.append(int(os.path.basename(f)[1:6])); T2.append(d["T2"][11]); T3.append(d["T3"][11])
T2 = np.array(T2, dtype=np.int64); T3 = np.array(T3, dtype=np.int64); Y = meas["traces"][np.array(ids)].astype(float); N = len(ids)
X = {"L1": T3 @ w["l1_state"], "L2": T2 @ w["l2"], "L3": T3 @ w["l3"]}
def corr(a, B): a = a - a.mean(); B = B - B.mean(0); return (a @ B) / np.sqrt((a @ a) * (B * B).sum(0))
COL = {"L1": "#9B2D86", "L2": "#0072B2", "L3": "#D55E00"}; LS = {"L1": "-", "L2": (0, (2.4, 1.2)), "L3": "-"}; NAME = {"L1": "L1 registers", "L2": "L2 logic cells", "L3": "L3 interconnect"}
R = {k: corr(X[k], Y) for k in X}; s = int(np.abs(R["L1"]).argmax()); thr = 4.5 / np.sqrt(N)
fig = plt.figure(figsize=(3.45, 1.3)); go = fig.add_gridspec(1, 2, width_ratios=[2.5, 3.3], wspace=0.24, left=0.115, right=0.995, top=0.88, bottom=0.27); gs = go[1].subgridspec(1, 3, wspace=0.1)
a = fig.add_subplot(go[0])
for k in ("L1", "L2", "L3"): a.plot(np.arange(Y.shape[1]) / 4.0, R[k], color=COL[k], lw=(1.3 if k == "L2" else 1.1), ls=LS[k], label=k)
for v in (thr, -thr): a.axhline(v, color="black", lw=0.7, ls="--")
a.axhline(0, color="black", lw=0.4); a.axvspan(12.125, 13.125, color="0.85", lw=0, zorder=0); a.text(12.625, 0.47, "R10 update", ha="center", va="bottom", fontsize=6.2, clip_on=False); a.set_xlim(8, 15.75); a.set_ylim(-0.66, 0.45); a.set_yticks([-0.5, 0, 0.4]); a.set_xticks(range(8, 16, 2))
a.set_xlabel("(a) clock cycle, measured", labelpad=1); a.set_ylabel("correlation r", labelpad=0)
a.legend(frameon=False, fontsize=6.2, ncol=1, loc="lower left", handlelength=0.9, borderaxespad=0.0, labelspacing=0.05, handletextpad=0.3, bbox_to_anchor=(0.0, -0.03))
y = (Y[:, s] - Y[:, s].mean()) / Y[:, s].std()
for j, k in enumerate(("L1", "L2", "L3")):
    b = fig.add_subplot(gs[j]); x = (X[k] - X[k].mean()) / X[k].std(); r = np.corrcoef(x, y)[0, 1]
    b.scatter(x, y, s=0.6, color=COL[k], alpha=0.25, linewidths=0, rasterized=True); xx = np.array([-3, 3]); b.plot(xx, r * xx, color="black", lw=1.0)
    b.set_xlim(-3.3, 3.3); b.set_ylim(-3.3, 3.3); b.set_xticks([-2, 0, 2]); b.set_yticks([-2, 0, 2]); b.set_yticklabels([]) if j else None
    b.set_title("%s: %.2f" % (k, r), fontsize=7, pad=2); b.tick_params(length=2, pad=1, labelsize=6.8)
    if j == 0: b.set_ylabel("measured", labelpad=-1, fontsize=7)
    if j == 1: b.set_xlabel("(b) simulated estimate", labelpad=1)
for ax in fig.axes: ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.tick_params(length=2, pad=1)
fig.savefig(os.path.join(OUT, "fig7_measured_corr.pdf"), bbox_inches="tight", pad_inches=0.01, dpi=400)
print("N", N, "peak sample", s, {k: round(float(R[k][s]), 3) for k in R}, "threshold %.3f" % thr)
