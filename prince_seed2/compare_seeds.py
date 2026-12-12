#!/usr/bin/env python3
# Description: Seed 1 (prince_cw305_2026-07-30) versus seed 2: placement, routing, timing, and the Table III / Table II
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, re, os, numpy as np
M=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
S1=f"{M}/prince"; S2=f"{M}/prince_seed2"
def bels(p):
    c=json.load(open(p))["modules"]["top"]["cells"]
    return {k:v.get("attributes",{}).get("NEXTPNR_BEL","") for k,v in c.items()}
b1,b2=bels(f"{S1}/build/prince_cw305_routed.json"),bels(f"{S2}/build/prince_cw305_routed.json")
common=[k for k in b1 if k in b2]; moved=sum(1 for k in common if b1[k]!=b2[k])
print(f"placement: {len(common)} common cells, {moved} placed on a different BEL ({100*moved/len(common):.1f} %)")
for tag,S in (("seed1",S1),("seed2",S2)):
    sdf=open(f"{S}/build/prince_cw305.sdf").read(); phys=open(f"{S}/build/prince_cw305_phys.sdf").read()
    iop=sdf.count("(IOPATH"); ic=sdf.count("(INTERCONNECT"); icp=phys.count("(INTERCONNECT")
    d=[float(x) for x in re.findall(r"\(INTERCONNECT[^\n]*?\((\d+(?:\.\d+)?)",phys)]
    fasm=os.path.getsize(f"{S}/build/prince_cw305.fasm")
    print(f"{tag}: IOPATH {iop}, INTERCONNECT {ic} -> resolved {icp} ({100*icp/ic:.1f} %), route delay max {max(d) if d else 0:.0f} ps, fasm {fasm} B")
for tag,S,R in (("seed1",S1,"results_n1000_2026-07-31"),("seed2",S2,"results_seed2_n1000")):
    print(f"--- {tag} ---")
    for f in ("A_tvla.txt","B_cpa.txt","D_glitch_audit.txt","residual_control.txt"):
        p=f"{S}/{R}/{f}"
        if os.path.exists(p):
            t=open(p).read()
            for line in t.splitlines():
                if re.search(r"L1 registers|L2 cells|L3 routing|max\|t\||nibbles|G/T|median|r\(|L3 \| L1|L1 \| L3|corr",line): print("  ",line[:110])

for tag,S in (("seed1",S1),("seed2",S2)):
    h=np.load(f"{S}/build/n1000_l3.npz")["widths"]; n=int(h.sum()); c=np.cumsum(h)
    med=int(np.searchsorted(c,n/2)); q1=int(np.searchsorted(c,n/4)); q3=int(np.searchsorted(c,3*n/4))
    print(f"{tag}: whole-design route-annotation gaps {n:,}, median {med*100} ps, quartiles {q1*100}/{q3*100} ps (uncensored, 6.4 ns cap)")
