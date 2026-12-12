#!/usr/bin/env python3
# Description: Merge the 2159 archive traces (T3 only) with the new ones into rounds_archive_10k.npz
# Authors: Dillibabu Shanmugam, Patrick Schaumont
# Affiliation: WPI
import numpy as np, os
W=os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "aes_n10000")
A=os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "aes_naive_sca_L1L2L3_2026-07-27")
o=np.load(f"{A}/data/rounds_archive.npz",allow_pickle=True)
T3=[o["T3"].astype(np.int16)]; pt=list(map(str,o["pt"])); ct=list(map(str,o["ct"])); ids=[int(i) for i in o["ids"]]
miss=0
for line in open(f"{W}/sca/pts_new.txt"):
    i,p=line.split(); f=f"{W}/data/rounds/r{int(i):05d}.npz"
    if not os.path.exists(f): miss+=1; continue
    d=np.load(f,allow_pickle=True)
    if len(str(d["ct"]))!=32: miss+=1; continue
    T3.append(d["T3"][None]); pt.append(str(d["pt"])); ct.append(str(d["ct"])); ids.append(int(i))
T3=np.concatenate(T3); np.savez_compressed(f"{W}/data/rounds_archive_10k.npz",T3=T3,pt=np.array(pt),ct=np.array(ct),ids=np.array(ids))
np.savez_compressed(f"{W}/data/rounds_archive_10k_w11.npz",T3=T3[:, 11, :],pt=np.array(pt),ct=np.array(ct),ids=np.array(ids),window=np.array(11))   # the window the analyses read
print("archive",T3.shape,"missing/invalid",miss)
