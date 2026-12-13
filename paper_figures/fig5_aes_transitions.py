# Description: Fig. 5, AES-P1 transitions per layer and operation in the R9 and R10 update cycles, with glitches, correlation and recovered bytes (N = 2000)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import glob, os, sys, io, re, contextlib
import numpy as np
FIG = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, FIG); OUT = os.path.join(FIG, "fig5_aes_transitions.pdf")
HERE = os.path.join(os.path.dirname(FIG), "rca", "scripts"); sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import stage_timing_lastround as S
sys.path.insert(0, os.path.join(S.AES, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, HW, NP_INV, corr_rows
keys = sorted(S.nm); opk = np.array([S.op(k) for k in keys]); A2 = []; A3 = []; CT = []
# the 2000-trace set (windows 10 and 11 = R9 and R10 update)
for f in sorted(glob.glob(os.path.join(S.M, "measured_vs_model/data/rounds/r*.npz"))):
    if f.endswith(".tmp.npz"): continue
    d = np.load(f, allow_pickle=True); A2.append(d["T2"][10:12].astype(np.int16)); A3.append(d["T3"][10:12].astype(np.int16)); CT.append([int(str(d["ct"])[2 * i:2 * i + 2], 16) for i in range(16)])
A2 = np.array(A2, float); A3 = np.array(A3, float); CT = np.array(CT, np.int64); HYP = A3[:, 1][:, opk == "state register"].sum(1)
k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int); g = np.arange(256, dtype=np.int64)[:, None]
HY = [HW[NP_INV[CT[:, m][None, :] ^ g] ^ CT[:, SR_SRC[m]][None, :]] for m in range(16)]
def rec(tr):
    if tr.std() == 0: return 0
    return int(sum((corr_rows(HY[m], tr) > corr_rows(HY[m], tr)[k10[m]]).sum() == 0 for m in range(16)))
def share(run, o):                   # time profile of trace 0 in the ciphertext cycle, applied to both cycles
    t = np.array([x for k, v in S.tog[run].items() if S.op(k) == o for x in v["times_ps"]]) // 5000
    return np.array([(t == i).sum() for i in range(4)], float) / max(len(t), 1)
rows = []; reg = [A3[:, c][:, opk == "state register"].sum(1) for c in (0, 1)]
rows.append(("State reg", np.concatenate([reg[0].mean() * np.array([1, 0, 0, 0.]), reg[1].mean() * np.array([1, 0, 0, 0.])]), ["-", "%.2f" % np.corrcoef(reg[0], HYP)[0, 1], "%d" % rec(reg[0]), "-", "1.00", "16"]))
for A, run in ((A2, "cell"), (A3, "route")):
    for o, lab in (("SubBytes", "SBox"), ("ShiftRows and MixColumns", "MixCol"), ("AddRoundKey", "ARK"), ("key schedule", "Key sched")):
        z = []; st = []
        for c in (0, 1):
            x = A[:, c][:, opk == o]; tot = x.sum(1); G = tot - (x % 2).sum(1); const = tot.std() == 0
            z.append(tot.mean() * share(run, o)); st += ["%.0f" % G.mean(), "const." if const else "%.2f" % np.corrcoef(tot, HYP)[0, 1], "0" if const else "%d" % rec(tot)]
        rows.append((lab, np.concatenate(z), st))
print("AES-P1, N = %d: label | 4 samples round-10 cycle | 4 samples ciphertext cycle | glitches, r, bytes per cycle" % len(HYP))
for r in rows: print("%-15s %s | %s" % (r[0], " ".join("%6.0f" % v for v in r[1]), " ".join("%6s" % v for v in r[2])))
import heatmap_style
W, H = heatmap_style.draw(rows, [(0, 0, "L1"), (1, 4, "L2"), (5, 8, "L3")], ["R9 update", "R10 update"], ["glitches", "$r$", "bytes"], OUT, "transitions per sample (5 ns each)", cell_w=0.172, row_h=0.125, fs=8.0, fs_big=6.4, stat_x=(0.95, 2.5, 3.75), stat_w=4.8, grp_gap=0.42, cyc_gap=0.75, fs_head=7.0, scale_bar="corner", col_w=(1.2, 1.05, 0.62, 0.62), tick_labels=["10", "$10^2$", "$10^3$"])
