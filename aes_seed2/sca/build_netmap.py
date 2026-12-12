#!/usr/bin/env python3
# Description: Per-net metadata for the three power models: routed capacitance, cell class, and which module the net belongs
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import json, os, re, collections

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
FLOW = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_seed2/flow")

C_WIRE, C_PIP = 7955.0, 8473.0
LONG_RE = re.compile(r'/(LH|LV|LVB)[-B]?\d*')

PIN = {"A6LUT": "AO6", "B6LUT": "BO6", "C6LUT": "CO6", "D6LUT": "DO6",
       "A5LUT": "AO5", "B5LUT": "BO5", "C5LUT": "CO5", "D5LUT": "DO5",
       "AFF": "AQ", "BFF": "BQ", "CFF": "CQ", "DFF": "DQ",
       "A5FF": "A5Q", "B5FF": "B5Q", "C5FF": "C5Q", "D5FF": "D5Q"}
CARRY_PIN = {"O0": "A_XOR", "O1": "B_XOR", "O2": "C_XOR", "O3": "D_XOR",
             "CO0": "A_CY", "CO1": "B_CY", "CO2": "C_CY", "CO3": "D_CY"}
OUT_PORTS = ("O6", "O5", "Q", "O", "CO")


def route_cost(routing):
    w = p = lg = 0
    for t in routing.split(";"):
        if not t or t.isdigit():
            continue
        if "->" in t:
            p += 1
        elif LONG_RE.search(t):
            lg += 1
        else:
            w += 1
    return w, p, lg


def module_of(name):
    n = name.lstrip("\\$")
    for probe in ("aes_core", "U_reg_aes", "U_usb_reg_fe", "ks_inst", "sbox_inst"):
        if probe in name:
            return "aes_core" if probe in ("aes_core", "ks_inst", "sbox_inst") else probe
    return "other"


def main():
    d = json.load(open(os.path.join(FLOW, "cw305_sdfrun_routed.json")))
    top = d["modules"]["top"]
    nets, cells = top["netnames"], top["cells"]

    bit2net = {}
    for name, v in nets.items():
        for b in v.get("bits", []):
            if isinstance(b, int):
                bit2net[b] = name
    cost = {}
    for name, v in nets.items():
        r = v.get("attributes", {}).get("ROUTING", "")
        cost[name] = route_cost(r) if r else (0, 0, 0)

    out = {}
    miss = collections.Counter()
    for cname, c in cells.items():
        bel = c.get("attributes", {}).get("NEXTPNR_BEL", "")
        if "/" not in bel:
            miss["no-bel"] += 1
            continue
        site, belname = bel.split("/", 1)
        for port, bits in c["connections"].items():
            if port not in OUT_PORTS and not port.startswith(("O", "CO")):
                continue
            if not bits or not isinstance(bits[0], int):
                continue
            net = bit2net.get(bits[0])
            if net is None:
                continue
            if belname in PIN:
                if port not in ("O6", "O5", "Q"):
                    continue
                pin = PIN[belname]
                if belname.endswith("LUT"):
                    pin = pin[0] + ("O5" if port == "O5" else "O6")
                cls = "FF" if belname.endswith("FF") else "LUT"
            elif belname == "CARRY4":
                pin = CARRY_PIN.get(port)
                if pin is None:
                    continue
                cls = "CARRY4"
            else:
                miss[belname] += 1
                continue
            w, p, lg = cost[net]
            out[f"{site}_{pin}"] = {
                "c_route": (w + lg) * C_WIRE + p * C_PIP,
                "wires": w, "pips": p, "longs": lg,
                "cell": cls, "net": net, "mod": module_of(net)}

    dst = os.path.join(BASE, "netmap.json")
    json.dump(out, open(dst, "w"))
    byc = collections.Counter(v["cell"] for v in out.values())
    bym = collections.Counter(v["mod"] for v in out.values())
    caps = sorted(v["c_route"] for v in out.values())
    print(f"wrote {dst}: {len(out)} keyed nets")
    print("  by cell class :", dict(byc))
    print("  by module     :", dict(bym))
    print(f"  C_route min/median/max: {caps[0]:.0f} / {caps[len(caps)//2]:.0f} / {caps[-1]:.0f}")
    print("  unmapped BELs :", dict(miss.most_common(6)))


if __name__ == "__main__":
    main()
