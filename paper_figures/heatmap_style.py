# Description: Shared drawing of the transition heat maps of Figs. 5 and 8 (layer labels L1 to L3, gaps between the layers, colour scale)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, ListedColormap
from matplotlib.patches import Rectangle

plt.rcParams.update({"font.family": "serif", "font.serif": ["TeX Gyre Termes", "Nimbus Roman", "Times New Roman", "STIXGeneral"],
                     "mathtext.fontset": "stix"})


def draw(rows, groups, cycles, heads, out, bottom_label, cell_w=0.19, row_h=0.135,
         fs=7.6, fs_big=6.8, vmax=1500, ticks=(10, 100, 1000), tick_labels=None,
         cyc_gap=0.3, grp_gap=0.4, stat_x=(0.55, 1.55, 2.45), stat_w=2.95, fs_head=None, fs_huge=None, bottom_x=None, scale_bar=True, col_w=(1, 1, 1, 1)):
    """rows: (label, values of 4*len(cycles) samples, 3*len(cycles) statistics)
    groups: (first row, last row, layer label); cycles: titles, or [None] for one cycle
    heads: titles of the three statistic columns"""
    ncyc = len(cycles); n = len(rows); fs_head = fs_head or fs - 0.6; fs_huge = fs_huge or fs_big - 0.6
    Z = np.array([r[1] for r in rows], float)
    norm = LogNorm(vmin=10, vmax=max(vmax, Z.max()))
    # YlOrRd up to a medium red, so that black numbers read on every cell
    cmap = ListedColormap(plt.get_cmap("YlOrRd")(np.linspace(0.0, 0.68, 256)))
    grp = np.zeros(n, int)
    for k, (g0, g1, _) in enumerate(groups): grp[g0:g1 + 1] = k
    Y = np.arange(n) + grp_gap * grp                       # gap between the layers
    CW = np.array(list(col_w) * ncyc, float)                 # width of each sample column
    L = -0.5 + np.concatenate([[0], np.cumsum(CW)[:-1]]) + cyc_gap * (np.arange(4 * ncyc) // 4)
    X = L + CW / 2                                         # column centres
    xh = L[-1] + CW[-1]                                    # right edge of the heat map
    xr = xh + 0.55                                         # start of the statistics
    SX = [xr + k * stat_w + s for k in range(ncyc) for s in stat_x]
    x1 = xr + ncyc * stat_w - 0.25
    corner = scale_bar == "corner"                      # colour scale in the empty top-left corner
    top = -2.55 if cycles[0] else (-2.1 if corner else -1.25)
    y_end = Y[-1] + 0.5; bot = y_end + (1.55 if scale_bar is True else 0.12)
    W = (x1 + 0.6) * cell_w; H = (bot - top) * row_h
    fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0.6 / (x1 + 0.6), 0, 1 - 0.6 / (x1 + 0.6), 1])
    ax.set_xlim(-0.6, x1); ax.set_ylim(bot, top); ax.axis("off")
    big = 0.25 * max(vmax, Z.max())
    for i in range(n):
        for j in range(4 * ncyc):
            z = Z[i, j]; on = z >= 0.5
            ax.add_patch(Rectangle((L[j], Y[i] - 0.5), CW[j], 1, facecolor=cmap(norm(z)) if on else "0.94", edgecolor="white", lw=0.7))
            ax.text(X[j], Y[i], ("%.0f" % z) if on else "0", ha="center", va="center_baseline",
                    fontsize=(fs if z < 999.5 else fs_big if z < 9999.5 else fs_huge) if on else fs - 0.6, fontweight="bold" if on else "normal",
                    color="black" if on else "0.55")
        ax.text(-0.75, Y[i], rows[i][0], ha="right", va="center_baseline", fontsize=fs, fontweight="bold")
        for k, t in enumerate(rows[i][2]):
            ax.text(SX[k], Y[i], t, ha="center", va="center_baseline", fontsize=fs - 0.3,
                    fontweight="bold" if k % 3 == 1 and re.match(r"^0\.[2-9]|^1\.", t) else "normal")
    # statistics: thin frame per layer, line between the cycles
    for g0, g1, _ in groups:
        ax.add_patch(Rectangle((xr, Y[g0] - 0.5), x1 - xr, Y[g1] - Y[g0] + 1, fill=False, lw=0.6, edgecolor="black"))
        for k in range(1, ncyc):
            xs = xr + k * stat_w - 0.12; ax.plot([xs, xs], [Y[g0] - 0.5, Y[g1] + 0.5], color="black", lw=0.6)
    # header: cycle titles, sample numbers and statistic names
    yh = -0.62
    t_sample = ax.text(-0.75, yh, "sample", ha="right", va="bottom", fontsize=fs - 0.3, style="italic")
    for j in range(4 * ncyc): ax.text(X[j], yh, str(j % 4 + 1), ha="center", va="bottom", fontsize=fs, fontweight="bold")
    for k in range(3 * ncyc): ax.text(SX[k], yh, heads[k % 3], ha="center", va="bottom", fontsize=fs_head, fontweight="bold")
    if cycles[0]:
        for k, c in enumerate(cycles):
            a0, a1 = L[4 * k] + 0.05, L[4 * k + 3] + CW[4 * k + 3] - 0.05
            b0, b1 = xr + k * stat_w + 0.05, xr + (k + 1) * stat_w - 0.3
            for u0, u1 in ((a0, a1), (b0, b1)):
                ax.text((u0 + u1) / 2, -1.93, c, ha="center", va="bottom", fontsize=fs, fontweight="bold")
                ax.plot([u0, u1], [-1.86, -1.86], color="black", lw=0.6)
    # layer labels with a bracket, left of the row labels
    fig.canvas.draw(); rr = fig.canvas.get_renderer(); inv = ax.transData.inverted()
    xmin = min(inv.transform(t.get_window_extent(rr))[0, 0] for t in ax.texts if t.get_ha() == "right")
    for g0, g1, lab in groups:
        ax.plot([xmin - 0.25, xmin - 0.25], [Y[g0] - 0.4, Y[g1] + 0.4], color="black", lw=0.9, clip_on=False)
        ax.text(xmin - 0.45, (Y[g0] + Y[g1]) / 2, lab, ha="right", va="center_baseline", fontsize=fs + 0.8, fontweight="bold")
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    if corner:
        fig.canvas.draw(); ext = lambda t: inv.transform(t.get_window_extent(rr))
        xl = min(ext(t)[0, 0] for t in ax.texts)            # left edge of the layer labels
        yb0, yb1 = (-1.98, -1.66) if cycles[0] else (-1.45, -1.15)
        ax.text(xl, yb0 - 0.1, "scale", ha="left", va="bottom", fontsize=fs - 1.2, fontweight="bold")
        xb0 = xl + 0.1; xb1 = ext(t_sample)[0, 0] - 0.6
        cax = ax.inset_axes([xb0, yb0, xb1 - xb0, yb1 - yb0], transform=ax.transData)
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal"); cb.set_ticks(list(ticks)); cb.ax.minorticks_off()
        cb.set_ticklabels(tick_labels or [str(v) for v in ticks]); cb.outline.set_linewidth(0.5)
        cb.ax.tick_params(length=1.5, pad=0.8, labelsize=fs - 1.6)
        fig.savefig(out, bbox_inches="tight", pad_inches=0.01); return W, H
    # bottom: what the cells count, and the colour scale under the statistics
    if not scale_bar:
        fig.savefig(out, bbox_inches="tight", pad_inches=0.01); return W, H
    ax.text((X[0] + X[-1]) / 2 if bottom_x is None else xh, y_end + 0.85, bottom_label, ha="center" if bottom_x is None else "right", va="center", fontsize=fs - 0.3, fontweight="bold")
    cax = ax.inset_axes([xr + 1.35, y_end + 0.55, x1 - xr - 1.45, 0.55], transform=ax.transData)
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal"); cb.set_ticks(list(ticks)); cb.ax.minorticks_off()
    cb.set_ticklabels(tick_labels or [str(v) for v in ticks]); cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(length=1.5, pad=1, labelsize=fs - 1.2)
    ax.text(xr + 1.2, y_end + 0.82, "scale", ha="right", va="center", fontsize=fs - 0.8, fontweight="bold")
    fig.savefig(out, bbox_inches="tight", pad_inches=0.01)
    return W, H
