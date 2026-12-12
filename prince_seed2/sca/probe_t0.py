#!/usr/bin/env python3
# Description: Is the load-edge time origin stable across plaintexts and across annotations?
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import os
import subprocess
import sys
import tempfile

import numpy as np

SCA = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "prince_seed2/sca")
BUILD = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")), "prince_seed2/build")
sys.path.insert(0, SCA)
from run_campaign import parse_vcd

KEY = "0000000000000000fedcba9876543210"
order = [l.strip() for l in open(BUILD + '/netmap_sbox1_keys.txt') if l.strip()]
wanted = set(order)

rng = np.random.default_rng(1)
pts = rng.integers(0, 1 << 64, size=6, dtype=np.uint64)

for ann in ('l2', 'l3', 'full'):
    firsts = []
    for pt in pts:
        fd, v = tempfile.mkstemp(suffix='.vcd', dir='/dev/shm')
        os.close(fd)
        try:
            subprocess.run(['./cvcsim_' + ann, '+pt=%016x' % int(pt), '+key=' + KEY,
                            '+vcd=' + v], cwd=BUILD,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            t = parse_vcd(v, wanted)
        finally:
            os.unlink(v)
        ev = [min(ts) for ts in t.values() if ts]
        firsts.append(min(ev) if ev else None)
    print('%-5s first cone event per trace: %s   spread=%s ps'
          % (ann, firsts, (max(firsts) - min(firsts)) if None not in firsts else 'n/a'))
