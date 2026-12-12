# Description: Fig. 3, simulated power per layer (L1, L2, L3) of AES-P1 and PRINCE-P1, with the settling times
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import csv, glob, os, sys
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42; matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(os.path.dirname(HERE), "power_traces")
STY = [("registers", "L1 registers", "#9B2D86", "-"), ("lut_cells", "L2 logic cells", "#0072B2", (0, (2.4, 1.2))), ("route_nets", "L3 interconnect", "#D55E00", "-")]
def load(veh, comp):
    rows = []
    for f in sorted(glob.glob(os.path.join(SRC, veh, "*_%s.csv" % comp))):
        r = [x for x in csv.reader(open(f)) if x and not x[0].startswith("#") and x[0] != "time_ps"]
        rows.append([float(x[3]) for x in r]); t = np.array([int(x[0]) for x in r])
    m = np.array(rows).mean(0); return (t - t[0]) / 1000.0, m
def settle(veh, comp, a, b, q=0.999):
    t, m = load(veh, comp); s = (t >= a) & (t < b); c = np.cumsum(m[s]) / m[s].sum(); return t[s][np.searchsorted(c, q)] - a
def draw(ax, veh, t0, t1, off=0.0):
    for comp, name, col, ls in STY:
        ns, y = load(veh, comp); sel = (ns >= t0) & (ns <= t1); x, y = ns[sel] - off, y[sel]; y = y / y.max()
        if comp == "registers": k = y > 0.02; ax.vlines(x[k], 0, y[k], color=col, lw=1.6, label=name, zorder=3)
        else: ax.plot(x, y, lw=(1.2 if comp == "lut_cells" else 1.0), color=col, ls=ls, label=name)
    ax.set_ylim(0, 1.25); ax.set_yticks([0, 1]); ax.tick_params(length=2.5, pad=1.5, width=0.9)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
def mark(ax, x, txt, col):
    ax.axvline(x, color=col, ls="--", lw=0.9); ax.text(x, 1.28, " " + txt, ha="left", va="center", fontsize=7.5, color=col)
plt.rcParams.update({"font.size": 8.5, "font.family": "serif", "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold", "axes.linewidth": 0.9})
E = 230.0
a2, a3 = settle("aes", "lut_cells", E, E + 19.9), settle("aes", "route_nets", E, E + 19.9)
p2, p3 = settle("prince", "lut_cells", 0, 40), settle("prince", "route_nets", 0, 40)
print("settling (99.9%% of switching): AES L2 %.1f L3 %.1f ns, PRINCE L2 %.1f L3 %.1f ns" % (a2, a3, p2, p3))
fig = plt.figure(figsize=(3.5, 2.6)); gs = fig.add_gridspec(2, 2, hspace=1.0, wspace=0.28, left=0.1, right=0.99, top=0.93, bottom=0.27)
a = fig.add_subplot(gs[0, :]); a.axvspan(E, E + 20, color="0.85", lw=0); draw(a, "aes", 0, 270); a.set_xlim(0, 270); a.set_ylim(0, 1.3)
for r in range(1, 11): a.text(30 + 20 * r + 6, 1.1, str(r), ha="center", va="bottom", fontsize=7)
a.set_title("(a) AES-P1, one encryption (R10 update shaded)", fontsize=8.5, pad=8); a.set_xlabel("time (ns)", labelpad=1)
b = fig.add_subplot(gs[1, 0]); draw(b, "aes", E - 0.5, E + 10, off=E); b.set_xlim(-0.5, 10); b.set_ylim(0, 1.45)
mark(b, a2, "%.0f" % a2, "#0072B2"); mark(b, a3, "%.0f ns" % a3, "#D55E00")
b.set_title("(b) AES-P1, R10 update cycle", fontsize=8, pad=3)
c = fig.add_subplot(gs[1, 1]); draw(c, "prince", 0, 34); c.set_xlim(-1, 34); c.set_ylim(0, 1.45)
mark(c, p2, "%.0f" % p2, "#0072B2"); mark(c, p3, "%.0f ns" % p3, "#D55E00")
c.set_title("(c) PRINCE-P1, one cycle", fontsize=8, pad=3)
fig.text(0.55, 0.125, "time after the clock edge (ns)", ha="center", va="center")
fig.text(0.015, 0.58, "power (normalized)", rotation=90, ha="center", va="center")
h, l = c.get_legend_handles_labels(); fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.55, -0.03), ncol=3, frameon=False, fontsize=8, handlelength=1.3, columnspacing=0.8, handletextpad=0.4)
fig.savefig(os.path.join(HERE, "fig3_power_layers.pdf"), bbox_inches="tight", pad_inches=0.01)
