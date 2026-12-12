#!/usr/bin/env python3
# Description: Generate a wrapper (module cw305_top_rtl, RTL-named ports) that instantiates the fasm2bels physical
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import re, sys, collections

XDC = os.path.join(os.environ.get("OPENFLOW_35T", "openflow_35t"), "cw305_io.xdc")
CSV = os.path.join(os.environ.get("PRJXRAY_DB", "prjxray-db"), "artix7/xc7a35tftg256-2/package_pins.csv")
NET = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_seed2/flow/cw305_sdfrun_phys.v")
OUT = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "aes_seed2/flow/dut_wrap.v")

# 1. signal(+bit) -> pin
sig2pin = {}
for L in open(XDC):
    m = re.search(r'PACKAGE_PIN\s+(\S+)\s+\[\s*get_ports\s+"?([A-Za-z0-9_]+)(\[\d+\])?"?\s*\]', L)
    if m:
        sig2pin[m.group(2) + (m.group(3) or '')] = m.group(1)

# 2. pin -> IOB site
pin2site = {}
for L in open(CSV):
    p = L.rstrip("\n").split(",")
    if len(p) >= 3 and p[0] != "pin":
        pin2site.setdefault(p[0], p[2])

# 3. physical ports -> site
src = open(NET).read()
mod = re.search(r'module cw305_top\((.*?)\);', src, re.S).group(1)
ports = []
site2port = {}
for line in mod.split(","):
    line = line.strip()
    mm = re.match(r'(input|output|inout)\s+(\S+)', line)
    if mm:
        d, name = mm.group(1), mm.group(2)
        ports.append((d, name))
        sm = re.search(r'(IOB_X\d+Y\d+)', name)
        if sm:
            site2port[sm.group(1)] = (d, name)

# 4. site -> signal
site2sig = {}
for sig, pin in sig2pin.items():
    s = pin2site.get(pin)
    if s:
        site2sig[s] = sig

site2sig.setdefault("IOB_X0Y97", "usb_clk")
site2sig.setdefault("IOB_X0Y99", "pll_clk1")
site2sig.setdefault("IOB_X1Y99", "tio_clkin")

# RTL port declarations expected by the testbench
rtl_ports = [
    ("input", "usb_clk"), ("inout", "[7:0] usb_data"), ("input", "[20:0] usb_addr"),
    ("input", "usb_rdn"), ("input", "usb_wrn"), ("input", "usb_cen"), ("input", "usb_trigger"),
    ("input", "j16_sel"), ("input", "k16_sel"), ("input", "k15_sel"), ("input", "l14_sel"),
    ("input", "pushbutton"), ("output", "led1"), ("output", "led2"), ("output", "led3"),
    ("input", "pll_clk1"), ("output", "tio_trigger"), ("output", "tio_clkout"), ("input", "tio_clkin"),
]
conns, mapped, unmapped = [], 0, []
for d, name in ports:
    sm = re.search(r'(IOB_X\d+Y\d+)', name)
    sig = site2sig.get(sm.group(1)) if sm else None
    if sig:
        conns.append(f"    .{name}({sig})")   # verilog: sig may be 'usb_data[6]'
        mapped += 1
    else:
        # unmapped: tie input low, leave output open
        if d == "input":
            conns.append(f"    .{name}(1'b0)")
        else:
            conns.append(f"    .{name}()")
        unmapped.append((d, name))

w = ["// auto-generated pin-map wrapper: RTL ports -> physical cw305_top", "module cw305_top_rtl("]
w.append(",\n".join(f"  {d} {p}" for d, p in rtl_ports))
w.append(");")
w.append("  cw305_top phys(")
w.append(",\n".join(conns))
w.append("  );")
w.append("endmodule")
open(OUT, "w").write("\n".join(w) + "\n")
print(f"physical ports: {len(ports)}  mapped: {mapped}  unmapped: {len(unmapped)}")
print("unmapped:", unmapped[:8])
print("wrote", OUT)
