#!/usr/bin/env python3
# Description: PRINCE residual control (negative control for the AES L3|L1 collapse)
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json
import os
import sys

import numpy as np

M = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRI = os.path.join(M, "prince")
OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(PRI, "sca"))
from common_n1000 import hyp_hw, true_key_nibbles, corr, transition_bits, max_t, perm_null  # noqa
from tvla_campaign import C_ROUTE, C_LUT  # noqa

ETAS = [0.0, 1.0]


def resid(y, x):
    X = np.column_stack([np.ones(len(y)), np.asarray(x, float).reshape(len(y), -1)])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def cpa_scalar(tr, H, tk):
    if np.std(tr) < 1e-12 * (abs(np.mean(tr)) + 1):
        return None, None, None          # zero-variance residual: every guess ties at r=0
    ranks = []
    for nib in range(16):
        c = np.abs(np.array([corr(tr, H[:, nib, kg]) for kg in range(16)]))
        ranks.append(int((c > c[tk[nib]]).sum()))
    ranks = np.array(ranks)
    return int((ranks == 0).sum()), float(ranks.mean()), ranks.tolist()


def cpa_pernib(P, H, tk):
    if np.all(P.std(axis=0) < 1e-9 * (np.abs(P).max() + 1)):
        return None, None, None          # zero-variance residual: every guess ties at r=0
    ranks = []
    for nib in range(16):
        c = np.abs(np.array([corr(P[:, nib], H[:, nib, kg]) for kg in range(16)]))
        ranks.append(int((c > c[tk[nib]]).sum()))
    ranks = np.array(ranks)
    return int((ranks == 0).sum()), float(ranks.mean()), ranks.tolist()


def main():
    d = {k: np.load(os.path.join(PRI, "build", "n1000_%s.npz" % k), allow_pickle=True)
         for k in ("l2", "l3", "full")}
    pts = d["l3"]["pts"].astype(np.uint64)
    assert np.array_equal(d["l2"]["pts"], pts) and np.array_equal(d["full"]["pts"], pts)
    N = len(pts)
    H = hyp_hw(pts)
    tk = true_key_nibbles()
    B = transition_bits(pts)
    rng = np.random.default_rng(20260921)
    res = {"N": N, "source": [os.path.relpath(os.path.join(PRI, "build", "n1000_%s.npz" % k), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) for k in ("l2", "l3", "full")],
           "loads": {"C_ROUTE": C_ROUTE, "C_LUT": C_LUT}}

    L1 = d["l2"]["S"][:, 0].astype(float)
    assert np.allclose(L1, d["l3"]["S"][:, 0])
    L2 = d["l2"]["S"][:, 1].astype(float)
    L3 = d["l3"]["S"][:, 2].astype(float)
    L3f = d["full"]["S"][:, 2].astype(float)
    layer = {}
    print("=" * 76)
    print("PRINCE residual control, N=%d, whole-design layer scalars (stored S, eta=1)" % N)
    print("=" * 76)
    print("  corr(L1,L2)=%+.4f  corr(L1,L3)=%+.4f  corr(L2,L3)=%+.6f  corr(L1,L3full)=%+.4f"
          % (corr(L1, L2), corr(L1, L3), corr(L2, L3), corr(L1, L3f)))
    layer["corr"] = {"L1_L2": corr(L1, L2), "L1_L3": corr(L1, L3), "L2_L3": corr(L2, L3),
                     "L1_L3full": corr(L1, L3f)}
    rows = [("L1 raw", L1), ("L2 raw", L2), ("L3 raw", L3), ("L3full raw", L3f),
            ("L3 | L1", resid(L3, L1)), ("L1 | L3", resid(L1, L3)),
            ("L3 | L2", resid(L3, L2)), ("L2 | L3", resid(L2, L3)),
            ("L2 | L1", resid(L2, L1)), ("L1 | L2", resid(L1, L2)),
            ("L3full | L1", resid(L3f, L1))]
    print("  %-14s %8s %10s   %s" % ("trace", "nib@0", "mean rank", "TVLA max|t| (null p95)"))
    for lab, tr in rows:
        if tr.std() == 0:
            print("  %-14s zero-variance residual (undefined)" % lab)
            layer[lab] = {"nibbles": None, "mean_rank": None, "note": "zero variance"}
            continue
        nb, mr, ranks = cpa_scalar(tr, H, tk)
        t = max_t(tr, B)
        null = perm_null(tr, B, 200, rng)
        p95 = float(np.percentile(null, 95))
        print("  %-14s %5d/16 %10.2f   %.2f (%.2f)" % (lab, nb, mr, t, p95))
        layer[lab] = {"nibbles": nb, "mean_rank": mr, "ranks": ranks, "tvla_max_t": t, "null_p95_200perm": p95}
    res["layer_scalar"] = layer

    print()
    print("=" * 76)
    print("Round-1 cone (64 nets, 4 per nibble), per-nibble power, E = F + eta*G")
    print("  L2 cone: cell annotation x C_LUT; L3 cone: routing annotation x C_ROUTE")
    print("  L1 = whole-design register scalar (the cone holds no register)")
    print("=" * 76)
    T2 = d["l2"]["Tcone"].astype(np.int64)
    T3 = d["l3"]["Tcone"].astype(np.int64)
    Tf = d["full"]["Tcone"].astype(np.int64)
    F2, G2 = T2 % 2, T2 - T2 % 2
    F3, G3 = T3 % 2, T3 - T3 % 2
    Ff, Gf = Tf % 2, Tf - Tf % 2
    assert np.array_equal(F2, F3), "functional content differs between annotations"
    hw_true = np.array([H[:, nib, tk[nib]] for nib in range(16)]).T   # (N,16)
    cone = {}
    for eta in ETAS:
        P2 = C_LUT * (F2 + eta * G2).reshape(N, 16, 4).sum(2)
        P3 = C_ROUTE * (F3 + eta * G3).reshape(N, 16, 4).sum(2)
        Pf = C_ROUTE * (Ff + eta * Gf).reshape(N, 16, 4).sum(2)
        P3tot, P2tot = P3.sum(1), P2.sum(1)
        c13 = np.mean([corr(L1, P3[:, i]) for i in range(16)])
        c23 = np.mean([corr(P2[:, i], P3[:, i]) for i in range(16)])
        c3h = np.mean([corr(P3[:, i], hw_true[:, i]) for i in range(16)])
        c2h = np.mean([corr(P2[:, i], hw_true[:, i]) for i in range(16)])
        print("\n  eta=%.0f  mean per-nibble corr: r(L1,L3)=%+.4f  r(L2,L3)=%+.4f  "
              "r(L3,hyp)=%+.4f  r(L2,hyp)=%+.4f ; totals r(L1,L3tot)=%+.4f r(L2tot,L3tot)=%+.4f"
              % (eta, c13, c23, c3h, c2h, corr(L1, P3tot), corr(P2tot, P3tot)))
        e = {"corr_pernib_mean": {"L1_L3": c13, "L2_L3": c23, "L3_hyp": c3h, "L2_hyp": c2h},
             "corr_totals": {"L1_L3tot": corr(L1, P3tot), "L2tot_L3tot": corr(P2tot, P3tot)}}
        rows = [
            ("L2 cone raw", cpa_pernib(P2, H, tk)),
            ("L3 cone raw", cpa_pernib(P3, H, tk)),
            ("L3full cone raw", cpa_pernib(Pf, H, tk)),
            ("L3 | L1", cpa_pernib(np.column_stack([resid(P3[:, i], L1) for i in range(16)]), H, tk)),
            ("L3full | L1", cpa_pernib(np.column_stack([resid(Pf[:, i], L1) for i in range(16)]), H, tk)),
            ("L2 | L1", cpa_pernib(np.column_stack([resid(P2[:, i], L1) for i in range(16)]), H, tk)),
            ("L3 | L2 (same nib)", cpa_pernib(np.column_stack([resid(P3[:, i], P2[:, i]) for i in range(16)]), H, tk)),
            ("L2 | L3 (same nib)", cpa_pernib(np.column_stack([resid(P2[:, i], P3[:, i]) for i in range(16)]), H, tk)),
            ("L1 | L3cone total", cpa_scalar(resid(L1, P3tot), H, tk)),
            ("L1 | L3 layer", cpa_scalar(resid(L1, L3), H, tk)),
            ("L1 raw", cpa_scalar(L1, H, tk)),
        ]
        print("  %-22s %8s %10s" % ("trace", "nib@0", "mean rank"))
        for lab, (nb, mr, ranks) in rows:
            if nb is None:
                print("  %-22s   zero-variance residual (undefined; all guesses tie)" % lab)
                e[lab] = {"nibbles": None, "mean_rank": None, "note": "zero-variance residual"}
                continue
            print("  %-22s %5d/16 %10.2f" % (lab, nb, mr))
            e[lab] = {"nibbles": nb, "mean_rank": mr, "ranks": ranks}
        cone["eta=%g" % eta] = e
    res["cone"] = cone

    sweep = {}
    print("\n  eta sweep on the cone (nibbles at rank 0): raw L3 vs L3|L1")
    for eta in [0, 0.25, 0.5, 0.637, 0.7, 0.85, 0.908, 1.0]:
        P3 = C_ROUTE * (F3 + eta * G3).reshape(N, 16, 4).sum(2)
        a = cpa_pernib(P3, H, tk)[0]
        b = cpa_pernib(np.column_stack([resid(P3[:, i], L1) for i in range(16)]), H, tk)[0]
        sweep["%g" % eta] = {"raw": a, "L3_given_L1": b}
        print("    eta=%.3f  raw %2d/16   L3|L1 %2d/16" % (eta, a, b))
    res["cone_eta_sweep"] = sweep

    json.dump(res, open(os.path.join(OUT, "prince_residual_control.json"), "w"), indent=1)
    print("\nwrote", os.path.join(OUT, "prince_residual_control.json"))


if __name__ == "__main__":
    main()
