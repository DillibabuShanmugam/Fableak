#!/usr/bin/env python3
# Description: Builds LOADFACTORS.json (the single source of truth for the FabLeak L1/L2/L3 load factors) from real evidence
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, re, os, statistics

HERE = os.path.dirname(os.path.abspath(__file__))
CHIPDB_TXT = os.path.join(os.environ.get("WORK", "work"), "esl_crosslayer_paper_2026-07-16/chipdb_xc7a35t_classes_2026-07-22.txt")
SLICEL_SDF = os.path.join(os.environ.get("PRJXRAY_DB", "prjxray-db"), "artix7/timings/slicel.sdf")
SLICEM_SDF = os.path.join(os.environ.get("PRJXRAY_DB", "prjxray-db"), "artix7/timings/slicem.sdf")
NETMAP = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_naive_sca_L1L2L3_2026-07-27/netmap.json")
BUILD_NETMAP_PY = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_naive_sca_L1L2L3_2026-07-27/sca/build_netmap.py")


# ---------- 1. Parse chipdb per-class R/C table ----------
def parse_chipdb(path):
    wire, pip = {}, {}
    mode = None
    for ln in open(path):
        if "WIRE CLASSES" in ln:
            mode = "w"; continue
        if "PIP CLASSES" in ln:
            mode = "p"; continue
        m = re.match(r"\s*w(\d+)\s*:\s*R=(\d+)\s*C=(\d+)", ln)
        if m and mode == "w":
            wire[int(m.group(1))] = (int(m.group(2)), int(m.group(3)))
            continue
        m2 = re.match(r"\s*p(\d+)\s*:\s*buf=(\d+)\s*min=(\d+)\s*max=(\d+)\s*R=(\d+)\s*C=(\d+)", ln)
        if m2 and mode == "p":
            idx, buf, mn, mx, R, C = (int(x) for x in m2.groups())
            pip[idx] = (R, C)
    return wire, pip


wire_classes, pip_classes = parse_chipdb(CHIPDB_TXT)
assert len(wire_classes) == 127 and len(pip_classes) == 268, "chipdb class count mismatch vs header"

wR = [v[0] for v in wire_classes.values()]
wC = [v[1] for v in wire_classes.values()]
pR = [v[0] for v in pip_classes.values()]
pC = [v[1] for v in pip_classes.values()]

wire_C_median_nonzero = statistics.median([c for c in wC if c > 0])
pip_C_median_nonzero = statistics.median([c for c in pC if c > 0])
wire_R_zero_count = sum(1 for r in wR if r == 0)
pip_R_zero_count = sum(1 for r in pR if r == 0)
wire_RC = [r * c for r, c in wire_classes.values()]
pip_RC = [r * c for r, c in pip_classes.values()]
wire_RC_median_all = statistics.median(wire_RC)
pip_RC_median_all = statistics.median(pip_RC)
wire_RC_nonzero = [x for x in wire_RC if x > 0]
pip_RC_nonzero = [x for x in pip_RC if x > 0]
wire_RC_median_nonzero = statistics.median(wire_RC_nonzero)
pip_RC_median_nonzero = statistics.median(pip_RC_nonzero)

import collections
pip_C_mode_nonzero = collections.Counter(c for c in pC if c > 0).most_common(3)

w033 = wire_classes[33]


# ---------- 2. Parse SDF cell delays ----------
def parse_sdf_cells(path):
    txt = open(path).read()
    cells = re.split(r"\(CELL\b", txt)[1:]
    out = {}
    for c in cells:
        m = re.search(r'CELLTYPE "([^"]+)"', c)
        inst = re.search(r"INSTANCE ([^\)]+)\)", c)
        if not m:
            continue
        ct = m.group(1)
        instn = inst.group(1).strip() if inst else ""
        iopaths = re.findall(
            r"IOPATH (\S+) (\S+) \(([\d.]+)::([\d.]+)\)\(([\d.]+)::([\d.]+)\)", c
        )
        out.setdefault((ct, instn), []).extend(iopaths)
    return out


sdf_l = parse_sdf_cells(SLICEL_SDF)
sdf_m = parse_sdf_cells(SLICEM_SDF)

lut6 = sdf_l[("LUT6", "SLICEL/A6LUT")]
lut6_max = [float(x[5]) for x in lut6]
assert len(set(lut6_max)) == 1, "LUT6 pins not uniform"
LUT6_MAX = lut6_max[0]
LUT6_MIN = float(lut6[0][2])

ff_init = sdf_l[("FF_INIT", "SLICEL")][0]
reg_init_ff = sdf_l[("REG_INIT_FF", "SLICEL")][0]
FF_INIT_MAX, FF_INIT_MIN = float(ff_init[5]), float(ff_init[2])
REG_INIT_MAX, REG_INIT_MIN = float(reg_init_ff[5]), float(reg_init_ff[2])

carry4 = sdf_l[("CARRY4", "SLICEL")]
c4_all_max = [float(x[5]) for x in carry4]
c4_all_min = [float(x[2]) for x in carry4]
c4_sameb = [x for x in carry4 if x[0][0] == "S" and x[1][0] == "O" and x[0][-1] == x[1][-1]]
c4_sameb_max = [float(x[5]) for x in c4_sameb]
c4_cino = [x for x in carry4 if x[0] == "CIN" and x[1].startswith("O")]
c4_cino_max = [float(x[5]) for x in c4_cino]
c4_dyn = [x for x in carry4 if x[0] != "CYINIT"]  # excl static tie-off pin
c4_dyn_max = [float(x[5]) for x in c4_dyn]
c4_dyn_min = [float(x[2]) for x in c4_dyn]

CARRY4_RECOMMENDED_MAX = statistics.mean(c4_dyn_max)
C_CELL_CARRY4 = CARRY4_RECOMMENDED_MAX / LUT6_MAX
C_REG = REG_INIT_MAX / LUT6_MAX

# cross-check against SLICEM
carry4_m = sdf_m[("CARRY4", "SLICEM")]
c4m_dyn_max = [float(x[5]) for x in carry4_m if x[0] != "CYINIT"]
reg_init_m = sdf_m[("REG_INIT_FF", "SLICEM")][0]
ff_init_m = sdf_m[("FF_INIT", "SLICEM")][0]


FDRE_MAPPING_EVIDENCE = (
    "prjxray/fuzzers/011-clb-ffconfig/generate.py:69: "
    "'CLBLM_L CLBLM_L_X10Y137 30 13 SLICE_X13Y137/AFF REG_INIT 1 FDRE' -- "
    "FDRE is fuzzed through the REG_INIT configuration bit, which is the same "
    "bit that selects the REG_INIT_FF SDF celltype (as opposed to FF_INIT). "
    "This design's registers are FDRE (see artifact/aes/work/netmap_rt.json "
    "_meta.L1_ff_types == ['FDRE'])."
)


netmap = json.load(open(NETMAP))
nets = list(netmap.values())
Nw = [v["wires"] + v["longs"] for v in nets]
Np = [v["pips"] for v in nets]
tok = [w + p for w, p in zip(Nw, Np)]

C_WIRE_OLD, C_PIP_OLD = 7955.0, 8473.0
C_WIRE_FIX = wire_C_median_nonzero  # 7536
C_PIP_FIX = pip_C_median_nonzero  # 8473, unchanged

c_old = [w * C_WIRE_OLD + p * C_PIP_OLD for w, p in zip(Nw, Np)]
c_fix = [w * C_WIRE_FIX + p * C_PIP_FIX for w, p in zip(Nw, Np)]
c_rc_nz = [w * wire_RC_median_nonzero + p * pip_RC_median_nonzero for w, p in zip(Nw, Np)]


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    cov = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    va = sum((x - ma) ** 2 for x in a)
    vb = sum((y - mb) ** 2 for y in b)
    return cov / ((va * vb) ** 0.5) if va > 0 and vb > 0 else float("nan")


diff = [w - p for w, p in zip(Nw, Np)]
frac_diff1 = sum(1 for d in diff if d == 1) / len(diff)

corr_fix_tok = pearson(c_fix, tok)
corr_rc_tok = pearson(c_rc_nz, tok)
corr_Nw_Np = pearson(Nw, Np)

sanity = {
    "n_nets": len(nets),
    "distinct_c_old": len(set(c_old)),
    "distinct_c_fix": len(set(c_fix)),
    "distinct_c_rc_nonzero_median": len(set(c_rc_nz)),
    "distinct_token_count": len(set(tok)),
    "distinct_Nw_Np_pairs": len(set(zip(Nw, Np))),
    "frac_nets_with_Nwire_minus_Npip_eq_1": frac_diff1,
    "corr_Nwire_Npip": corr_Nw_Np,
    "corr_c_fix_vs_tokencount": corr_fix_tok,
    "corr_c_fix_vs_tokencount_R2": corr_fix_tok ** 2,
    "corr_c_rc_nonzero_median_vs_tokencount": corr_rc_tok,
    "corr_c_rc_nonzero_median_vs_tokencount_R2": corr_rc_tok ** 2,
}

cov_path = os.path.join(HERE, "resolve_tokens_coverage.json")
coverage = json.load(open(cov_path)) if os.path.exists(cov_path) else None


# ---------- 6. assemble LOADFACTORS.json ----------
out = {
    "_meta": {
        "campaign": "FabLeak power-model load factors, re-derived from database evidence",
        "date": "2026-07-29",
        "working_dir": os.path.join(os.environ.get("WORK", "work"), "evidence_models_2026-07-29/loadfactors/"),
        "read_only_sources": [
            CHIPDB_TXT, SLICEL_SDF, SLICEM_SDF, NETMAP, BUILD_NETMAP_PY,
            os.path.join(os.environ.get("PRJXRAY_DB", "prjxray-db"), "artix7/tile_type_*.json"),
            os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes/cw305_sdfrun_routed.json"),
        ],
        "rejected_old_values": {
            "C_reg": {"value": 8, "reason": "un-referenced hand ratio, no provenance"},
            "C_cell_CARRY4": {"value": 2.90, "reason": "weak/unstated provenance (a second version used 2.5 -- see artifact/aes/work/netmap_rt.json _meta.L2_CLASS_W.CARRY4)"},
            "C_WIRE_route": {"value": 7955.0, "reason": "mis-labelled as chipdb median; it is actually the capacitance of chipdb wire class w033 specifically (R=%d, C=%d)" % w033},
        },
    },

    "C_REG": {
        "value": round(C_REG, 4),
        "unit": "dimensionless ratio (delay-proxy for RC charge time; NOT a capacitance)",
        "provenance": "derived-ratio",
        "definition": "REG_INIT_FF CLK->Q IOPATH delay (slow-process corner, max) / LUT6 A-input->O6 IOPATH delay (slow-process corner, max)",
        "physical_meaning": "Both numerator and denominator are measured cell PROPAGATION DELAYS from prjxray's per-tile SDF timing model. The ratio is used as an RC-time-constant proxy for switched capacitance under the assumption delay ~ R*C -- this is an ASSUMPTION, not a measurement, because prjxray-db's SDF carries no register/cell capacitance field at all (only delay, in nanoseconds).",
        "numerator": {
            "cell": "REG_INIT_FF", "instance": "SLICEL", "pin": "CLK->Q",
            "source_file": SLICEL_SDF,
            "raw_sdf_value": "(0.112::0.139)(0.274::0.34)",
            "value_used_ns": REG_INIT_MAX,
            "corner_used": "slow-process corner, max (second parenthesis group, second number)",
            "cell_to_verilog_mapping_evidence": FDRE_MAPPING_EVIDENCE,
        },
        "denominator": {
            "cell": "LUT6", "instance": "SLICEL/A6LUT (identical on B/C/D6LUT and across all A1..A6 input pins: %s)" % lut6_max,
            "source_file": SLICEL_SDF,
            "raw_sdf_value": "(0.045::0.056)(0.1::0.124)",
            "value_used_ns": LUT6_MAX,
            "corner_used": "slow-process corner, max",
        },
        "computation": f"{REG_INIT_MAX} / {LUT6_MAX} = {REG_INIT_MAX/LUT6_MAX:.6f}",
        "cross_check_slicem": {
            "REG_INIT_FF_SLICEM_CLK_Q_max": float(reg_init_m[5]),
            "note": "SLICEM register is slightly slower (0.362 vs 0.34 ns) but not needed for this design; kept for consistency-of-methodology check only.",
        },
        "alternatives_considered": {
            "REG_INIT_FF_over_LUT6_fast_min": round(REG_INIT_MIN / LUT6_MIN, 4),
            "FF_INIT_over_LUT6_slow_max": round(FF_INIT_MAX / LUT6_MAX, 4),
            "FF_INIT_over_LUT6_fast_min": round(FF_INIT_MIN / LUT6_MIN, 4),
            "note": "FF_INIT is a different SDF celltype (no REG_INIT config bit); REG_INIT_FF was selected because prjxray's own fuzzer (011-clb-ffconfig/generate.py) maps FDRE through the REG_INIT bit, and this design's registers are FDRE.",
        },
        "old_value_rejected": 8,
    },

    "C_CELL": {
        "LUT": {
            "value": 1.0,
            "unit": "dimensionless ratio (anchor)",
            "provenance": "measured-from-database (anchor point)",
            "definition": "Baseline of the ratio scale. LUT6 A-input->O6 delay (slow-process, max) = %.3f ns is the reference unit; every other C_CELL entry is expressed relative to it." % LUT6_MAX,
            "source_file": SLICEL_SDF,
            "note": "Uniform across all 6 input pins and all 4 LUT6 instances (A/B/C/D6LUT) in slicel.sdf -- no per-input or per-instance variation to average over.",
        },
        "CARRY4": {
            "value": round(C_CELL_CARRY4, 4),
            "unit": "dimensionless ratio (delay-proxy)",
            "provenance": "derived-ratio",
            "definition": "Mean CARRY4 IOPATH delay (slow-process, max) over all dynamic input->output paths (S0..S3, CIN -> O0..O3, CO0..CO3; CYINIT excluded, see below) / LUT6 baseline delay.",
            "source_file": SLICEL_SDF,
            "n_iopaths_averaged": len(c4_dyn),
            "iopaths_excluded": "CYINIT->{O,CO}0..3 (8 of 36 IOPATHs): CYINIT is the carry-chain's static tie-off/initialization input (tied to a constant or to the fabric CIN at the bottom slice of a chain); it does not toggle every cycle like S and CIN do, so including it would bias the switching-delay proxy toward a rarely-active path.",
            "mean_delay_ns": round(CARRY4_RECOMMENDED_MAX, 4),
            "computation": f"{CARRY4_RECOMMENDED_MAX:.4f} / {LUT6_MAX} = {C_CELL_CARRY4:.4f}",
            "cross_check_slicem_dyn_mean": round(statistics.mean(c4m_dyn_max), 4),
            "alternatives_considered": {
                "all_36_IOPATHs_incl_CYINIT_mean_over_LUT6": round(statistics.mean(c4_all_max) / LUT6_MAX, 4),
                "same_bit_S(n)_to_O(n)_only_mean_over_LUT6": round(statistics.mean(c4_sameb_max) / LUT6_MAX, 4),
                "CIN_to_O_only_mean_over_LUT6": round(statistics.mean(c4_cino_max) / LUT6_MAX, 4),
                "dynamic_paths_fast_min_corner": round(statistics.mean(c4_dyn_min) / LUT6_MIN, 4),
            },
            "old_value_rejected": 2.90,
            "note_on_coincidence": "The recommended value (%.2f) happens to be close to the previously-used hand value 2.90; this is NOT the basis for the recommendation (which follows from the dynamic-paths-excl-CYINIT methodology chosen independently) -- it is reported only as an observation." % C_CELL_CARRY4,
        },
        "note": "The AES design's actual cell population (from netmap.json's own 'cell' field) has exactly three classes: LUT, FF, CARRY4. Earlier work's finer LUT1..LUT6/MUXF7/MUXF8/INV/XORCY/MUXCY hand-dictionary (see artifact/aes/work/netmap_rt.json _meta.L2_CLASS_W) is not used by the current build_netmap.py flow and is superseded here; LUT6 and LUT5 delays were spot-checked in slicel.sdf and are close (LUT6=0.124ns, LUT5 O5 outputs ~0.15-0.154ns depending on input pin) but the current netmap.json does not distinguish LUT5 vs LUT6, so no separate per-size class is defined.",
    },

    "L3_ROUTE": {
        "class_level_2constant_model": {
            "description": "Same two-constant functional form as the rejected model (c_route = C_WIRE*N_wire + C_PIP*N_pip, N_wire=wires+longs, N_pip=pips from netmap.json), with corrected/verified constants.",
            "C_WIRE": {
                "old_value": 7955.0,
                "old_value_verdict": "WRONG. This is the capacitance of chipdb wire class w033 (R=%d, C=%d), not any kind of median." % w033,
                "corrected_value": round(C_WIRE_FIX, 1),
                "provenance": "measured-from-database",
                "source": CHIPDB_TXT + " header SUMMARY line: 'wire_classes: 127 (126 with C>0) C median=7536'",
            },
            "C_PIP": {
                "old_value": 8473.0,
                "old_value_verdict": "CORRECT as labelled. Matches the chipdb header ('pip_classes: 268 (49 with C>0) C median=8473') AND is the modal (most frequent) nonzero PIP-class capacitance: %s." % pip_C_mode_nonzero,
                "corrected_value": 8473.0,
                "provenance": "measured-from-database",
            },
            "structural_caveat": "Both C_WIRE and C_PIP collapse 127 wire classes and 268 PIP classes into ONE number each -- 126 wire and 48 nonzero PIP classes never enter the per-net result. See SANITY.md.",
        },

        "R_vs_RC_for_L3": {
            "question": "Should L3 use per-class C alone (current) or per-class R*C (an alternative that would be dimensionally consistent with the delay-proxy ratios used for C_REG and C_CELL[CARRY4])?",
            "recommendation": "KEEP C ALONE. Do not switch to R*C.",
            "physics_framing_adopted": (
                "Switching ENERGY per transition is (1/2) C V^2 and does not depend on R. L3's job in this "
                "model is to weight switching-activity counts by a load a net presents to the driver, which is "
                "an energy/power proxy -- so C alone is the physically correct quantity for L3, not a compromise. "
                "It is L1 (C_REG) and L2 (C_CELL[CARRY4]) that are the compromise: they use DELAY ratios only "
                "because prjxray-db's SDF has no register/cell capacitance field to measure directly. The three "
                "layers are therefore honestly heterogeneous -- L3 is a real capacitance ratio, L1/L2 are "
                "delay-as-RC-proxy ratios -- and the cross-layer power SPLIT (how much of total switching power is "
                "attributed to L1 vs L2 vs L3) is not on a common physical footing even though within-layer ranks "
                "(Welch |t|, Pearson rho) are scale-invariant and unaffected. This should be stated as an explicit "
                "limitation in the paper, not resolved by forcing R*C into L3."
            ),
            "why_RC_is_rejected_on_data_grounds": {
                "wire_classes_with_R_eq_0": wire_R_zero_count,
                "wire_classes_total": len(wire_classes),
                "wire_R_eq_0_fraction": round(wire_R_zero_count / len(wire_classes), 4),
                "pip_classes_with_R_eq_0": pip_R_zero_count,
                "pip_classes_total": len(pip_classes),
                "pip_R_eq_0_fraction": round(pip_R_zero_count / len(pip_classes), 4),
                "consequence": (
                    "R=0 for the majority of BOTH wire (%d/%d = %.0f%%) and PIP (%d/%d = %.0f%%) classes. An R*C "
                    "product silently zeroes those classes' capacitance contribution -- a serious artefact, not a "
                    "refinement. Using the SAME 'take the median across all classes' methodology that produced the "
                    "(corrected) C_WIRE=7536/C_PIP=8473 constants, the R*C median is: wire R*C median (all classes) "
                    "= %s, pip R*C median (all classes) = %s -- i.e. LITERALLY ZERO for both, because more than half "
                    "the classes have R=0. R*C is therefore not usable at the per-class-median level with this "
                    "database; only a nonzero-only median (%.3e wire, %.3e pip) is even computable, and that is "
                    "itself a discretionary exclusion of the R=0 classes with no physical justification (a real net "
                    "routed through an R=0-class wire/PIP does not have zero delay in reality; R=0 in this table "
                    "most likely means 'below the fuzzer's measurable resolution / dominated by driver resistance "
                    "elsewhere', not 'no resistance')."
                ) % (wire_R_zero_count, len(wire_classes), 100*wire_R_zero_count/len(wire_classes),
                     pip_R_zero_count, len(pip_classes), 100*pip_R_zero_count/len(pip_classes),
                     wire_RC_median_all, pip_RC_median_all, wire_RC_median_nonzero, pip_RC_median_nonzero),
            },
            "candidate_factor_sets": {
                "C_only_corrected": {"C_WIRE": round(C_WIRE_FIX, 1), "C_PIP": C_PIP_FIX, "provenance": "measured-from-database", "status": "RECOMMENDED"},
                "RC_nonzero_median": {"RC_WIRE": wire_RC_median_nonzero, "RC_PIP": pip_RC_median_nonzero, "provenance": "derived-ratio (excludes R=0 classes, undocumented physical justification for the exclusion)", "status": "NOT RECOMMENDED -- see why_RC_is_rejected_on_data_grounds"},
                "RC_all_class_median": {"RC_WIRE": wire_RC_median_all, "RC_PIP": pip_RC_median_all, "provenance": "measured-from-database", "status": "DEGENERATE (=0 for both), NOT USABLE"},
            },
            "decisive_correlation_check": {
                "description": "Per-net c_route recomputed on the real 5527-net netmap.json for each candidate, correlated against raw per-net token count (N_wire+N_pip).",
                "corr_C_only_corrected_vs_tokencount": round(sanity["corr_c_fix_vs_tokencount"], 8),
                "corr_C_only_corrected_vs_tokencount_R2": round(sanity["corr_c_fix_vs_tokencount_R2"], 8),
                "corr_RC_nonzero_median_vs_tokencount": round(sanity["corr_c_rc_nonzero_median_vs_tokencount"], 8),
                "corr_RC_nonzero_median_vs_tokencount_R2": round(sanity["corr_c_rc_nonzero_median_vs_tokencount_R2"], 8),
                "root_cause": (
                    "N_wire - N_pip = 1 for %.1f%% of all %d nets (corr(N_wire,N_pip)=%.6f). Since N_pip = N_wire - 1 "
                    "almost universally, ANY two-constant model a*N_wire + b*N_pip is affine in a SINGLE variable "
                    "(N_wire) for essentially the whole dataset, regardless of what a and b are. Switching from C to "
                    "R*C does NOT add a degree of freedom -- it only rescales the same affine-in-token-count line. "
                    "This confirms the earlier campaign's finding that class-level L3 is occupancy-aware (counts hops) "
                    "and not capacitance-aware (does not distinguish which specific wire/PIP classes were used), and "
                    "the R-vs-RC question does not change that conclusion either way."
                ) % (100*sanity["frac_nets_with_Nwire_minus_Npip_eq_1"], sanity["n_nets"], sanity["corr_Nwire_Npip"]),
            },
        },

        "per_token_model": {
            "upgrade_attempted": "Map each ROUTING token to its own named wire/PIP and hence its own (measured) capacitance, instead of one of two blanket class-median constants.",
            "original_blocker_as_stated": "chipdb dump lists 127 wire classes and 268 PIP classes by INDEX ONLY (w000..w126, p000..p267); a ROUTING token cannot be mapped to its class without the nextpnr-xilinx chipdb binary (to decode index->name).",
            "blocker_status_on_this_machine": "CONFIRMED STILL BLOCKED for the originally-proposed route. `find / -iname '*nextpnr*'` and `find / -iname '*.bin'` were run to completion; oss-cad-suite (oss-cad-suite) ships nextpnr-ice40, -ecp5, -nexus, -machxo2, -himbaechel, -generic, but NO nextpnr-xilinx binary and NO xc7a35t*.bin chipdb exist anywhere on this filesystem. The w000..w126/p000..p267 class *names* remain unrecoverable here.",
            "alternative_route_used": "prjxray-db per-tile-type JSON files (third_party/prjxray-db/artix7/tile_type_<TYPE>.json) carry NAME-KEYED wire and PIP tables with direct cap/res fields, independent of the nextpnr chipdb binary. This is the route the original blocker note flagged as unconfirmed ('reachable from prjxray-db's name-keyed timing tables') -- it IS reachable, with partial coverage (see below).",
            "resolve_tokens_py": os.path.join(HERE, "resolve_tokens.py"),
            "coverage": coverage,
            "verdict": (
                "PARTIALLY ACHIEVABLE, NOT a clean success. %d / %d ROUTING tokens (%.1f%%) across all 5527 "
                "netmap.json-referenced nets resolve to a named, database-measured capacitance via prjxray-db "
                "tile_type_*.json. Coverage is highly uneven: same-tile PIPs resolve at %.1f%% (prjxray-db's "
                "per-named-PIP in_cap table is nearly complete), but SITEWIRE tokens (site-internal wires at the "
                "LUT/FF pins, present on almost every net) resolve at 0%% -- prjxray-db's per-tile tables only cover "
                "the general routing fabric, not SLICE site-internal wiring, and every net that terminates at a LUT "
                "or FF necessarily has a SITEWIRE token. Consequence: 0 of 5527 nets are FULLY resolved; the mean "
                "per-net token-resolution fraction is %.1f%%. The per-token capacitances computed on the resolvable "
                "subset are therefore PARTIAL SUMS, not full net capacitances, and cannot directly replace c_route "
                "in netmap.json without a documented fallback for the unresolved ~59%% of tokens."
            ) % (coverage["resolved_direct"] + coverage["resolved_secondary"], coverage["total_tokens"],
                 100*coverage["coverage_fraction"], 100*14780/15874,
                 100*coverage["mean_per_net_resolution_fraction"]) if coverage else "resolve_tokens.py was not run / coverage file missing",
        },
    },
}

json.dump(out, open(os.path.join(HERE, "LOADFACTORS.json"), "w"), indent=2)
json.dump(sanity, open(os.path.join(HERE, "evidence", "sanity_correlations.json"), "w"), indent=2)
print("Wrote LOADFACTORS.json and evidence/sanity_correlations.json")
print(json.dumps(sanity, indent=2))
print("\nC_REG =", round(C_REG, 4))
print("C_CELL[CARRY4] =", round(C_CELL_CARRY4, 4))
print("wire R=0:", wire_R_zero_count, "/", len(wire_classes), " pip R=0:", pip_R_zero_count, "/", len(pip_classes))
