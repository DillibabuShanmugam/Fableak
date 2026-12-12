#!/usr/bin/env python3
# Description: Characterise where activity sits in the dump window, to choose the analysis window
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "prince_seed2/sca"))
from tvla_campaign import net_classes

BUILD = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "prince_seed2/build")
cls = net_classes()
cone = set(l.strip() for l in open(BUILD + '/netmap_sbox1_keys.txt') if l.strip())

code_of, last, times = {}, {}, {}
cur, in_defs = 0, True
for line in open(sys.argv[1]):
    if in_defs:
        ls = line.lstrip()
        if ls.startswith('$var'):
            p = ls.split()
            if len(p) >= 6 and p[4] in cls:
                code_of[p[3]] = p[4]
        elif ls.startswith('$enddefinitions'):
            in_defs = False
        continue
    c = line[0]
    if c == '#':
        cur = int(line[1:]); continue
    if c in 'bB':
        parts = line.split()
        if len(parts) < 2:
            continue
        val, code = parts[0][1:], parts[1]
    elif c in '01xzXZ':
        val, code = c, line[1:].strip()
    else:
        continue
    n = code_of.get(code)
    if n is None:
        continue
    v = val[-1] if val else 'x'
    if v not in '01':
        last[n] = None; continue
    if last.get(n) is not None and last[n] != v:
        times.setdefault(n, []).append(cur)
    last[n] = v

t0 = min(min(times[n]) for n in cone if n in times)
print('cone t0 = %d ps' % t0)
print('dump window spans %d .. %d ps' % (
    min(min(v) for v in times.values()), max(max(v) for v in times.values())))

for kind in ('comb', 'reg'):
    ev = np.array(sorted(t - t0 for n, ts in times.items()
                         if cls[n][0] == kind for t in ts))
    qs = [int(np.percentile(ev, q)) for q in (0, 1, 25, 50, 75, 90, 99, 100)]
    print('%-5s %6d events  rel-time pct [0,1,25,50,75,90,99,100] = %s' % (kind, len(ev), qs))

ev = np.array(sorted(t - t0 for n, ts in times.items()
                     if cls[n][0] == 'comb' for t in ts))
tot = len(ev)
print('\ncumulative combinational events after t0:')
for hi in (1000, 2000, 5000, 10000, 20000, 42000, 84000, 168000):
    k = ((ev >= 0) & (ev < hi)).sum()
    print('   within %7d ps : %5d  (%5.1f%% of all comb events)' % (hi, k, 100.0 * k / tot))

print('\ncomb events before t0: %d (%.1f%%)' % ((ev < 0).sum(), 100.0 * (ev < 0).mean()))

# register events relative to t0
evr = np.array(sorted(t - t0 for n, ts in times.items() if cls[n][0] == 'reg' for t in ts))
print('reg events before t0: %d ; within one 84 ns cycle after t0: %d' % (
    (evr < 0).sum(), ((evr >= 0) & (evr < 84000)).sum()))
