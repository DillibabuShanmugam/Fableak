#!/usr/bin/env python3
# Description: Per-NET routed capacitance for L3, from the routed JSON + chipdb class caps. C_route(net) =
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import json, re

BASE = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_seed2/flow")
C_WIRE = 7955.0
C_PIP = 8473.0

d = json.load(open(f"{BASE}/cw305_sdfrun_routed.json"))
nets = d["modules"]["top"]["netnames"]

caps = {}   # "SITE_pin" -> C_route
n_keyed = 0
for name, net in nets.items():
    r = net.get("attributes", {}).get("ROUTING", "")
    if not r:
        continue
    toks = r.split(";")
    npip = sum(1 for t in toks if "->" in t)
    nwire = sum(1 for t in toks if t and "->" not in t and not t.isdigit())
    croute = nwire * C_WIRE + npip * C_PIP
    for t in toks:
        m = re.match(r"SITEWIRE/(SLICE_X\d+Y\d+)/(\S+)", t)
        if not m:
            continue
        site, pin = m.group(1), m.group(2)
        mm = re.match(r"([A-D])\d?LUT_(O[56])", pin)
        if mm:
            key = f"{site}_{mm.group(1)}{mm.group(2)}"        # AO6 / BO5 ...
        else:
            key = f"{site}_{pin}"
        if caps.get(key, 0) < croute:
            caps[key] = croute
            n_keyed += 1
        break

json.dump(caps, open(f"{BASE}/route_caps.json", "w"))
vals = list(caps.values())
print(f"route-cap keys: {len(caps)}  (from {len(nets)} nets)")
if vals:
    print(f"C_route range: {min(vals):.0f} .. {max(vals):.0f}  median~{sorted(vals)[len(vals)//2]:.0f}")
print("wrote route_caps.json")
