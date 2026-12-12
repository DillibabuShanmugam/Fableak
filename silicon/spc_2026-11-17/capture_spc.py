#!/usr/bin/env python3
# Description: CW305 AES capture at 16, 32 or 64 samples per clock cycle, synchronous to the target clock (96 MHz divided by the sample count), window from round 9 to one cycle after the ciphertext load
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import sys, time, numpy as np, chipwhisperer as cw
from Crypto.Cipher import AES
BS = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "board_flow/work/cw305_top_tq.bit")
N = int(sys.argv[1]) if len(sys.argv) > 1 else 0; OFF = int(sys.argv[2]) if len(sys.argv) > 2 else 0; NS = int(sys.argv[3]) if len(sys.argv) > 3 else 400; SPC = int(sys.argv[5]) if len(sys.argv) > 5 else 16; FT = 96E6 / SPC; GAIN = float(sys.argv[4]) if len(sys.argv) > 4 else 25; KEY = bytes(range(16))
scope = cw.scope(); target = cw.target(scope, cw.targets.CW305, bsfile=BS, force=True); print("programmed:", target.fpga.isFPGAProgrammed())
target.vccint_set(1.0); target.pll.pll_enable_set(True); target.pll.pll_outenable_set(False, 0); target.pll.pll_outenable_set(True, 1); target.pll.pll_outenable_set(False, 2)
target.pll.pll_outfreq_set(FT, 1); target.clkusbautooff = True; target.clksleeptime = 1; time.sleep(0.3)
scope.io.tio1 = "serial_rx"; scope.io.tio2 = "serial_tx"; scope.io.hs2 = "disabled"
if SPC <= 16: scope.clock.clkgen_src = "extclk"; scope.clock.extclk_freq = int(FT); scope.clock.clkgen_mul = SPC // 4; scope.clock.clkgen_div = 1; scope.clock.adc_src = "clkgen_x4"      # locked to the target clock
else: scope.clock.clkgen_src = "system"; scope.clock.clkgen_freq = 96E6; scope.clock.adc_src = "clkgen_x1"                                                                              # the scope clock cannot lock below about 5 MHz, free-running 96 MS/s
time.sleep(0.5); scope.clock.reset_dcms(); time.sleep(0.5)
scope.gain.db = GAIN; scope.adc.samples = NS; scope.adc.offset = OFF; scope.adc.basic_mode = "rising_edge"; scope.trigger.triggers = "tio4"
print("target clock %.0f, clkgen %.0f locked %s, adc %.0f locked %s" % (scope.clock.freq_ctr, scope.clock.clkgen_freq, scope.clock.clkgen_locked, scope.clock.adc_freq, scope.clock.adc_locked))
rng = np.random.default_rng(20260924); W, C, bad = [], [], 0                         # plaintexts of the earlier open-flow capture and of the simulation
for i in range(max(N, 20)):
    pt = rng.integers(0, 256, 16).astype(np.uint8).tobytes(); tr = cw.capture_trace(scope, target, bytearray(pt), bytearray(KEY))
    if tr is None or bytes(tr.textout) != AES.new(KEY, AES.MODE_ECB).encrypt(pt): bad += 1; continue
    W.append(tr.wave); C.append(np.frombuffer(bytes(tr.textout), np.uint8))
    if (i + 1) % 1000 == 0: print("  %d" % (i + 1), flush=True)
W = np.array(W); print("captured", len(W), "rejected", bad, "range %.3f %.3f" % (W.min(), W.max()))
np.savez("aes_%dspc_n%d_off%d.npz" % (SPC, len(W), OFF), traces=W, ct=np.array(C), key=np.frombuffer(KEY, np.uint8), offset=OFF, f_target=FT, spc=SPC)
np.set_printoptions(precision=2, suppress=True, linewidth=250); print("mean trace:"); print(W.mean(0))
scope.dis(); target.dis()
