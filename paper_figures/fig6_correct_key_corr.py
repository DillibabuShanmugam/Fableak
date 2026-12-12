# Description: Fig. 6, correct-key correlation of the interconnect trace and of the residual for AES-P1 and PRINCE-P1 against the number of traces
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
OUT = os.path.dirname(os.path.abspath(__file__))
MT = json.load(open(os.path.join(OUT, "mtd_vs_n.json")))
aes, pri = MT["aes_10k"], MT["prince_4k_seed1"]
RED, GREY = "#d62728", "0.62"
plt.rcParams.update({"font.size": 8, "font.family": "serif", "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold", "mathtext.fontset": "stix", "mathtext.default": "bf", "axes.linewidth": 0.9})
fig, ax = plt.subplots(1, 4, figsize=(3.45, 1.12))
panels = [(aes, "raw", "(a) trace"), (aes, "res", "(b) residual"),
          (pri, "raw", "(c) trace"), (pri, "res", "(d) residual")]
for i, (a, (v, lab, title)) in enumerate(zip(ax, panels)):
    n = np.array(v["n"]); T = np.array(v[lab + "_true"]); E = np.array(v[lab + "_env"]); mt = v[lab + "_mtd"]
    for k in range(16):
        d = mt[k] is not None
        a.plot(n, T[:, k], color=RED if d else GREY, lw=0.8, zorder=3 if d else 2)
    a.plot(n, np.median(E, 1), color="black", lw=1.0, ls="--", zorder=4)
    isaes = v is aes
    a.set_title(title, fontsize=8, pad=2)
    a.set_xlim(0, v["N"] * 1.03); a.set_ylim(0, 0.38 if isaes else 1.0)
    a.set_yticks([0, 0.1, 0.2, 0.3] if isaes else [0, 0.4, 0.8])
    if i in (1, 3): a.set_yticklabels([])
    a.set_xticks([0, 5000, 10000] if isaes else [0, 2000, 4000])
    a.set_xticklabels(["0", "5k", "10k"] if isaes else ["0", "2k", "4k"])
    a.tick_params(length=1.8, pad=1.2, labelsize=7.5, width=0.9)
    a.get_xticklabels()[-1].set_ha("right")
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
ax[0].set_ylabel("correct-key |r|", fontsize=8, labelpad=1)
fig.text(0.0, 0.045, "traces N", fontsize=8, va="center")
fig.legend(handles=[Line2D([], [], color=RED, lw=0.9, label="recovered"), Line2D([], [], color=GREY, lw=0.9, label="not recovered"),
                    Line2D([], [], color="black", lw=0.8, ls="--", label="wrong key")],
           frameon=False, loc="lower right", ncol=3, fontsize=7.6, handlelength=1.2, columnspacing=0.8, handletextpad=0.4,
           bbox_to_anchor=(1.0, -0.03))
for a, x0 in zip(ax, (0.115, 0.33, 0.585, 0.80)): a.set_position([x0, 0.30, 0.185, 0.57])
fig.savefig(os.path.join(OUT, "fig6_correct_key_corr.pdf"))
