#!/usr/bin/env python3
# Description: Fig. 4, per-layer TVLA |t| and CPA recovery in 100 ps bins, AES-P1 (N=2159) and PRINCE-P1 (N=1000). Data: {tvla,cpa}_time_aes_n2159.json, {tvla,cpa}_time_prince.json
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
matplotlib.rcParams["pdf.fonttype"] = 42; matplotlib.rcParams["ps.fonttype"] = 42
HERE = os.path.dirname(os.path.abspath(__file__))
D = HERE
L = lambda f: json.load(open(os.path.join(D, f)))
O = HERE
LO = lambda f: json.load(open(os.path.join(O, f)))
DATA = [("AES-P1 ($N=2159$)", LO("tvla_time_aes_n2159.json"), LO("cpa_time_aes_n2159.json"), 10, [0, 2, 4, 6, 8, 10], 3),
        ("PRINCE-P1 ($N=1000$)", L("tvla_time_prince.json"), L("cpa_time_prince.json"), 30, [0, 10, 20, 30], 7)]
rows = [("L1", "L1", "#1f77b4"), ("L2", "L2", "#2ca02c"),
        ("L3", "L3", "#d62728"), ("L3resL1", "L3 res.", "#d62728")]
plt.rcParams.update({"font.size": 7.5, "font.family": "serif", "mathtext.fontset": "stix", "axes.linewidth": 0.5})
fig, ax = plt.subplots(4, 2, figsize=(3.5, 2.6), sharex="col")
for c, (title, T, C, xmax, xt, chance) in enumerate(DATA):
    tt = np.array(T["t_ns"])
    for r, (k, nm, col) in enumerate(rows):
        a = ax[r, c]; t = np.array(T[k]); i = int(t.argmax())
        a.set_ylim(0, max(7.0, t.max() * 1.4))
        u = np.array(C[k]["rank0"]); b = a.twinx()
        b.bar(tt, u, width=0.12 if c == 0 else 0.1, color="0.55", lw=0, zorder=1)
        b.set_ylim(0, 16 / 0.62); b.set_yticks([0, 16]); b.tick_params(length=1.5, pad=1, labelsize=6.5, colors="black")
        b.spines["top"].set_visible(False)
        a.set_zorder(b.get_zorder() + 1); a.patch.set_visible(False)
        a.plot(tt, t, color=col, lw=0.8); a.axhline(4.5, color="black", lw=0.45, ls="--")
        a.annotate("%.1f" % t[i], (tt[i], t[i]), xytext=(3, -1), textcoords="offset points", fontsize=6.5, color=col, va="center")
        a.text(0.98, 0.93, "%d of 16" % u.max(), transform=a.transAxes, fontsize=6.3, ha="right", va="top", color="black")
        a.tick_params(length=1.5, pad=1, labelsize=6.5); a.spines["top"].set_visible(False)
        if c == 0: a.set_ylabel(nm, labelpad=2, fontsize=7, family="sans-serif")
    ax[0, c].set_title(title, fontsize=7.5, pad=2)
    ax[3, c].set_xlim(-0.025 * xmax, xmax); ax[3, c].set_xticks(xt); ax[3, c].set_xlabel("time after the clock edge (ns)", labelpad=1, fontsize=7)
fig.subplots_adjust(left=0.1, right=0.93, top=0.93, bottom=0.15, hspace=0.35, wspace=0.42)
fig.savefig(os.path.join(HERE, "fig4_tvla_time.pdf"))
print("ok")
