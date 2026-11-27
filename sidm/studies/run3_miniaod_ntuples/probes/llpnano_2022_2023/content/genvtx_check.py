"""Are GenPart_vx/vy/vz filled (simulation)? Per file: GenPart rows, fraction with vx == vy == vz == 0, median vx, vy, vz
of status-1 muons, fraction of status-1 muons with transverse displacement from the event's first GenPart vertex > 1 mm,
and GenVtx_x/y/z medians. Usage: python -I genvtx_check.py TAG=PATH [...]"""
import sys
import numpy as np
import awkward as ak
import uproot
for arg in sys.argv[1:]:
    tag, path = arg.split("=", 1)
    a = uproot.open(path)["Events"].arrays(["GenPart_vx", "GenPart_vy", "GenPart_vz", "GenPart_pdgId", "GenPart_status",
                                            "GenVtx_x", "GenVtx_y", "GenVtx_z"])
    vx, vy, vz = a.GenPart_vx, a.GenPart_vy, a.GenPart_vz
    n = int(ak.sum(ak.num(vx)))
    zero = float(ak.sum((vx == 0) & (vy == 0) & (vz == 0))) / max(n, 1)
    mu = (abs(a.GenPart_pdgId) == 13) & (a.GenPart_status == 1)
    dxy = np.hypot(vx - a.GenVtx_x, vy - a.GenVtx_y)
    nm = int(ak.sum(mu))
    disp = float(ak.sum(mu & (dxy > 0.1))) / max(nm, 1)
    fl = lambda x: np.asarray(ak.flatten(x[mu]))
    print(f"{tag:7s} GenPart rows {n:8d}  all-zero vertex {zero:.4f}  status-1 muons {nm:6d}  median vx,vy,vz "
          f"{np.median(fl(vx)):.4f},{np.median(fl(vy)):.4f},{np.median(fl(vz)):.3f} cm  frac(dxy from GenVtx > 1 mm) {disp:.4f}  "
          f"GenVtx median x,y,z {np.median(np.asarray(a.GenVtx_x)):.4f},{np.median(np.asarray(a.GenVtx_y)):.4f},{np.median(np.asarray(a.GenVtx_z)):.3f}")
