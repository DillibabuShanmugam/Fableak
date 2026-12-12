#!/usr/bin/env python3
# Description: AES emergent-glitch evidence at N=2159 (the paper's Table I dataset)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json
import os
import sys

import numpy as np

M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."))
AES = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_naive_sca_L1L2L3_2026-07-27")
PRI = os.path.join(M, "prince")
OUT = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_seed2/results/seed1_N1000")
sys.path.insert(0, os.path.join(AES, "sca"))
sys.path.insert(0, os.path.join(PRI, "sca"))
from aescore import KEY_CW305, key_expansion, SR_SRC, HW, NP_INV, corr_rows  # noqa
from analyze_layers import weights  # noqa
from common_n1000 import welch_all, corr  # noqa

CT_WIN = 11          # window index of [2570, 2590) ns in rounds_archive.npz
NPERM = 1000


def resid(y, x):
    X = np.column_stack([np.ones(len(y)), np.asarray(x, float).reshape(len(y), -1)])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def cpa(tr, H, k10):
    if np.std(tr) == 0:
        return None, None, None
    ranks = []
    for m in range(16):
        c = corr_rows(H[m], tr)
        ranks.append(int((c > c[k10[m]]).sum()))
    ranks = np.array(ranks)
    return int((ranks == 0).sum()), float(ranks.mean()), ranks.tolist()


def tvla(tr, B, rng, nperm=NPERM):
    if np.std(tr) == 0:
        return None, None, None
    t = welch_all(tr, B)
    obs = float(t.max())
    bit = int(t.argmax())
    null = np.empty(nperm)
    for k in range(nperm):
        null[k] = welch_all(tr[rng.permutation(len(tr))], B).max()
    return obs, float(np.percentile(null, 95)), bit


def main():
    arch = os.path.join(AES, "data", "rounds_archive.npz")
    d = np.load(arch, allow_pickle=True)
    NMAX = int(os.environ.get("NMAX", "1000"))
    T2 = d["T2"][:NMAX, CT_WIN, :].astype(np.int64)
    T3 = d["T3"][:NMAX, CT_WIN, :].astype(np.int64)
    ct = np.array([[int(c[2 * i:2 * i + 2], 16) for i in range(16)] for c in d["ct"][:NMAX]], dtype=np.int64)
    N = len(ct)
    w = weights(os.path.join(AES, "netmap.json"))
    k10 = np.frombuffer(key_expansion(KEY_CW305)[10], dtype=np.uint8).astype(int)
    g = np.arange(256, dtype=np.int64)[:, None]
    H = [HW[NP_INV[ct[:, m][None, :] ^ g] ^ ct[:, SR_SRC[m]][None, :]] for m in range(16)]
    cols = []
    for m in range(16):
        v = NP_INV[ct[:, m] ^ k10[m]] ^ ct[:, SR_SRC[m]]
        cols += [((v >> b) & 1) for b in range(8)]
    B = np.stack(cols, 1).astype(float)
    hyp_sum = sum(HW[NP_INV[ct[:, m] ^ k10[m]] ^ ct[:, SR_SRC[m]]] for m in range(16))
    hyp_byte = np.column_stack([HW[NP_INV[ct[:, m] ^ k10[m]] ^ ct[:, SR_SRC[m]]] for m in range(16)])
    rng = np.random.default_rng(20260921)

    comb = (w["l2"] > 0)
    print("AES source %s  N=%d  window index %d = [2570,2590) ns" % (os.path.basename(arch), N, CT_WIN))
    print("  L1 nets %d, L2/L3 nets %d, distinct L3 loads %d"
          % (int((w["l1_state"] > 0).sum()), int(comb.sum()), len(set(w["l3"][comb]))))
    res = {"N": N, "source": arch, "window": "[2570,2590) ns, index 11", "nperm": NPERM}

    # ---- split -------------------------------------------------------------
    F2, G2 = T2 % 2, T2 - T2 % 2
    F3, G3 = T3 % 2, T3 - T3 % 2
    same_F = bool(np.array_equal(F2[:, comb], F3[:, comb]))
    print("  functional content identical across the two streams on the comb nets: %s" % same_F)
    l1_ix = w["l1_state"] > 0
    print("  L1 (state FFs) max toggles per net in window: %d  (glitch-free check)" % T2[:, l1_ix].max())
    res["functional_identical_across_streams"] = same_F

    L1 = T2 @ w["l1_state"]
    L2 = T2 @ w["l2"]
    L3 = T3 @ w["l3"]
    L3_G = G3 @ w["l3"]
    L3_F = F3 @ w["l3"]
    L2_G = G2 @ w["l2"]
    L2_F = F2 @ w["l2"]
    assert np.allclose(L3, L3_F + L3_G) and np.allclose(L2, L2_F + L2_G)

    # glitch shares, count-based and load-weighted
    share = {
        "L1_count": float(0.0),
        "L2_count_G_over_T": float(G2[:, comb].sum() / T2[:, comb].sum()),
        "L3_count_G_over_T": float(G3[:, comb].sum() / T3[:, comb].sum()),
        "L2_load_G_over_T": float(L2_G.sum() / L2.sum()),
        "L3_load_G_over_T": float(L3_G.sum() / L3.sum()),
        "L2_pct_nets_gt1_of_switching": float(100 * (T2[:, comb] > 1).sum() / (T2[:, comb] > 0).sum()),
        "L3_pct_nets_gt1_of_switching": float(100 * (T3[:, comb] > 1).sum() / (T3[:, comb] > 0).sum()),
        "L2_toggles_per_trace": float(T2[:, comb].sum() / N),
        "L3_toggles_per_trace": float(T3[:, comb].sum() / N),
        "L1_toggles_per_trace": float(T2[:, l1_ix].sum() / N),
    }
    print("\n  glitch share G/T   count-based: L2 %.3f  L3 %.3f   load-weighted: L2 %.3f  L3 %.3f"
          % (share["L2_count_G_over_T"], share["L3_count_G_over_T"],
             share["L2_load_G_over_T"], share["L3_load_G_over_T"]))
    print("  transitions per trace: L1 %.0f  L2 %.0f  L3 %.0f ; nets with >1 edge (of switching): L2 %.1f%%  L3 %.1f%%"
          % (share["L1_toggles_per_trace"], share["L2_toggles_per_trace"], share["L3_toggles_per_trace"],
             share["L2_pct_nets_gt1_of_switching"], share["L3_pct_nets_gt1_of_switching"]))
    res["glitch_share"] = share

    # ---- correlations ------------------------------------------------------
    def rstats(tr):
        per = np.array([corr(tr, hyp_byte[:, m]) for m in range(16)])
        return {"r_with_hyp_sum": corr(tr, hyp_sum), "r_with_L1": corr(tr, L1),
                "mean_signed_r_per_byte": float(per.mean()), "mean_abs_r_per_byte": float(np.abs(per).mean()),
                "min_abs_r_per_byte": float(np.abs(per).min()), "max_abs_r_per_byte": float(np.abs(per).max())}

    traces = [
        ("L1 (state FFs)", L1, None),
        ("L2 whole", L2, None), ("L2 function-only", L2_F, None), ("L2 glitch-only", L2_G, None),
        ("L3 whole", L3, None), ("L3 function-only", L3_F, None), ("L3 glitch-only", L3_G, None),
        ("L3 whole | L1", L3, L1), ("L3 glitch-only | L1", L3_G, L1), ("L3 function-only | L1", L3_F, L1),
        ("L2 glitch-only | L1", L2_G, L1), ("L1 | L3 whole", L1, L3), ("L1 | L3 glitch-only", L1, L3_G),
        ("L3 glitch-only | L3 function-only", L3_G, L3_F),
    ]
    print("\n  corr(L1, L3)=%.4f  corr(L1, L3 glitch-only)=%.4f  corr(L1, L3 function-only)=%.4f  "
          "corr(L3 F, L3 G)=%.4f  corr(L2, L3)=%.4f"
          % (corr(L1, L3), corr(L1, L3_G), corr(L1, L3_F), corr(L3_F, L3_G), corr(L2, L3)))
    res["corr"] = {"L1_L3": corr(L1, L3), "L1_L3G": corr(L1, L3_G), "L1_L3F": corr(L1, L3_F),
                   "L3F_L3G": corr(L3_F, L3_G), "L1_L2": corr(L1, L2), "L2_L3": corr(L2, L3),
                   "L2G_L3G": corr(L2_G, L3_G)}

    print("\n  %-34s %7s %9s | %9s %8s %5s | %9s %9s %9s"
          % ("trace", "bytes@0", "mean rank", "max|t|", "null p95", "bit", "r(hypSum)", "r(L1)", "mean|r|/B"))
    out = {}
    for lab, y, nz in traces:
        tr = y if nz is None else resid(y, nz)
        nb, mr, ranks = cpa(tr, H, k10)
        t, p95, bit = tvla(tr, B, rng)
        rs = rstats(tr)
        out[lab] = {"bytes": nb, "mean_rank": mr, "ranks": ranks, "tvla_max_t": t, "null_p95": p95,
                    "tvla_bit": bit, **rs}
        print("  %-34s %4s/16 %9s | %9s %8s %5s | %+9.4f %+9.4f %9.4f"
              % (lab, nb, "%.2f" % mr if mr is not None else "-", "%.2f" % t if t else "-",
                 "%.2f" % p95 if p95 else "-", bit, rs["r_with_hyp_sum"], rs["r_with_L1"], rs["mean_abs_r_per_byte"]))
    res["traces"] = out

    print("\n  eta sweep, whole-layer L3 = (F + eta*G) @ c_route: bytes at rank 0 (raw / |L1)")
    sweep = {}
    for eta in (0.0, 0.25, 0.5, 0.75, 1.0):
        y = L3_F + eta * L3_G
        a = cpa(y, H, k10)
        b = cpa(resid(y, L1), H, k10)
        sweep["%g" % eta] = {"raw_bytes": a[0], "raw_mean_rank": a[1], "given_L1_bytes": b[0], "given_L1_mean_rank": b[1]}
        print("    eta=%.2f  raw %2d/16 (mean rank %6.2f)   L3|L1 %2d/16 (mean rank %6.2f)"
              % (eta, a[0], a[1], b[0], b[1]))
    res["eta_sweep_L3"] = sweep

    print("\n  glitch-only L3 bytes at rank 0 vs trace count (first n traces)")
    curve = {}
    for n in [k for k in (250, 500, 1000, 1500, 2159) if k <= N]:
        a = cpa(L3_G[:n], [h[:, :n] for h in H], k10)
        b = cpa(resid(L3_G[:n], L1[:n]), [h[:, :n] for h in H], k10)
        c = cpa(L3[:n], [h[:, :n] for h in H], k10)
        curve[str(n)] = {"L3_glitch_only": a[0], "L3_glitch_only_given_L1": b[0], "L3_whole": c[0]}
        print("    N=%4d  L3 whole %2d/16   glitch-only %2d/16   glitch-only|L1 %2d/16" % (n, c[0], a[0], b[0]))
    res["curve"] = curve

    json.dump(res, open(os.path.join(OUT, "aes_glitch_split.json"), "w"), indent=1)
    print("\nwrote", os.path.join(OUT, "aes_glitch_split.json"))


if __name__ == "__main__":
    main()
