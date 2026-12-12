# Description: Fig. 8, PRINCE-P1 transitions per layer and operation in the clock cycle, with glitches, correlation and recovered nibbles (N = 1000)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import glob, os, sys, io, re, contextlib
import numpy as np
FIG = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, FIG); OUT = os.path.join(FIG, "fig8_prince_transitions.pdf")
import heatmap_style
HERE = os.path.join(os.path.dirname(FIG), "rca", "scripts"); sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import prince_ops_analysis as P
from common_n1000 import hyp_hw, true_key_nibbles
# ---------------- PRINCE, the single clock cycle, N = 1000
Z = P.Z; G = P.G; pts = Z["l3"]["pts"]; H3 = hyp_hw(pts); kk = true_key_nibbles(); H = P.H; log = [str(x) for x in Z["l3"]["logical"]]
def recn(x, nib):
    if x.std() == 0: return False
    r = np.abs(np.array([np.corrcoef(x, H3[:, nib, c])[0, 1] if H3[:, nib, c].std() > 0 else 0 for c in range(16)])); return (r > r[kk[nib]] + 1e-12).sum() == 0
def idx(pred): return [i for i, l in enumerate(log) if pred(l)]
later = [g for g in G if g not in ("IW", "LS0", "LM0")]
rows = []; reg = Z["l3"]["REG"].astype(float)
rows.append(("Registers", reg.mean(0).reshape(4, 21).sum(1), "-", "%.2f" % np.corrcoef(reg.sum(1), H)[0, 1], "%d" % sum(recn(reg.sum(1), n) for n in range(16))))
for run in ("l2", "l3"):
    T = Z[run]["T"].astype(float)
    for lab, gs in (("S-box, round 1", ["LS0"]), ("M-layer, round 1", ["LM0"]), ("Later rounds", later)):
        gi = [G.index(x) for x in gs]; X = Z[run]["X"][:, gi].sum(1).astype(float); tot = X.sum(1); F = Z[run]["F"][:, gi].sum(1).astype(float)
        if gs == ["LS0"]: n = sum(recn(T[:, idx(lambda l, a=4 * nb: re.match(r"LS0_(\d+)$", l) and a <= int(l[4:]) < a + 4)].sum(1), nb) for nb in range(16))
        else: sel = idx(lambda l: any(l.startswith(x if x in ("IW", "FW") else x + "_") or l.startswith(x) for x in gs)); n = sum(recn(T[:, sel].sum(1), nb) for nb in range(16))
        ctrl = "" if (gs == ["LS0"] and (tot - F).mean() < 0.01) else ""
        rows.append((lab, X.mean(0).reshape(4, 21).sum(1), "%.0f" % (tot - F).mean(), "%.2f" % np.corrcoef(tot, H)[0, 1], "%d%s" % (n, ctrl)))
print("PRINCE-P1, N = %d: label | 4 samples | glitches | r with hypothesis | nibbles recovered" % len(H))
for r in rows: print("%-18s %s  %6s %6s %5s" % (r[0], " ".join("%8.1f" % v for v in r[1]), r[2], r[3], r[4]))
W, H = heatmap_style.draw([(r[0], r[1], list(r[2:5])) for r in rows], [(0, 0, "L1"), (1, 3, "L2"), (4, 6, "L3")], [None], ["glitches", "$r$", "nibbles"], OUT, "transitions per sample (21 ns each)", cell_w=0.235, row_h=0.12, fs_big=6.8, fs_huge=6.3, bottom_x="right", vmax=1500, ticks=(10, 100, 1000, 10000), tick_labels=["10", "$10^2$", "$10^3$", "$10^4$"], stat_x=(1.0, 2.45, 3.65), stat_w=4.6, grp_gap=0.38, fs_head=6.9, scale_bar="corner")
