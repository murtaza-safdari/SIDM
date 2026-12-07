"""Old (HEAD) vs new (analysis columns) outputs on the same events: every old branch identical, the new branches,
their size and their fill. usage: compare_extras.py OLD_DIR NEW_DIR NAME [NAME ...]"""
import sys, collections
import numpy as np, uproot, awkward as ak

def flat(x):
    x = ak.Array(x) if not isinstance(x, np.ndarray) else x
    if isinstance(x, np.ndarray):
        return x
    return ak.to_numpy(ak.flatten(x, axis=None))

od, nd = sys.argv[1], sys.argv[2]
for name in sys.argv[3:]:
    fo = uproot.open(f"{od}/{name}_production_ws20.root")["Events"]
    fn = uproot.open(f"{nd}/{name}_production_ws20.root")["Events"]
    n = fo.num_entries
    assert fn.num_entries == n, (name, n, fn.num_entries)
    ob, nb = set(fo.keys()), set(fn.keys())
    missing = sorted(ob - nb)
    diff = []
    # PFCand: the AK4 constituents are appended to the AK8 ones of standard NANO; the old rows must be the first rows
    pf_old = [b for b in ob if b.startswith("PFCand_")]
    if "nPFCand" in ob and fn["nPFCand"].array(library="np").sum() > fo["nPFCand"].array(library="np").sum():
        no = fo["nPFCand"].array(library="ak")
        pf_ok = all(ak.all(fn[b].array(library="ak")[ak.local_index(fn[b].array(library="ak")) < no] == fo[b].array(library="ak"))
                    for b in pf_old)
        print(f"  PFCand: {len(pf_old)} old columns equal to the first nPFCand(old) rows of the new table: {pf_ok}; "
              f"rows old {int(ak.sum(no))}, new {int(fn['nPFCand'].array(library='np').sum())}")
        ob = ob - set(pf_old) - {"nPFCand"}
    for b in sorted(ob & nb):
        a, c = fo[b].array(library="ak"), fn[b].array(library="ak")
        if a.ndim > 1 and not ak.all(ak.num(a, axis=1) == ak.num(c, axis=1)):
            diff.append(b); continue
        fa, fc = flat(a), flat(c)
        eq = np.array_equal(fa, fc, equal_nan=True) if fa.dtype.kind == "f" else np.array_equal(fa, fc)
        if not eq:
            diff.append(b)
    added = sorted(nb - ob)
    groups = collections.Counter()
    for b in added:
        groups[b.split("_")[0] if not b.startswith("n") else b[1:].split("_")[0]] += fn[b].compressed_bytes
    tot_o = sum(fo[b].compressed_bytes for b in ob) / n
    tot_n = sum(fn[b].compressed_bytes for b in nb) / n
    print(f"\n### {name}: {n} events; old branches {len(ob)}, identical {len(ob & nb) - len(diff)}, differ {len(diff)} {diff[:8]}, missing in new {missing[:8]}")
    print(f"  Events tree: old {tot_o/1024:.2f} kB/event, new {tot_n/1024:.2f} kB/event (+{(tot_n-tot_o)/1024:.2f})")
    def tab(t, pre):
        return sum(t[k].compressed_bytes for k in t.keys() if k.startswith((pre + "_", "n" + pre)) and not k.startswith(pre + "s")) / n / 1024
    print("  table sizes old -> new [kB/event]: " + ", ".join(f"{p} {tab(fo, p):.3f} -> {tab(fn, p):.3f}" for p in ("PFCand", "JetPFCand", "FatJetPFCand", "Muon", "DSAMuon", "Electron")))
    for g, v in sorted(groups.items(), key=lambda kv: -kv[1]):
        print(f"    added {g:<12} {v/n/1024:6.3f} kB/event")
    A = fn.arrays([b for b in added + ["Electron_mvaNoIso_WP90", "Electron_pt", "DSAMuon_pt", "DSAMuon_nSegments", "nJet", "nPFCand"]
                   if b in nb], library="ak")
    names = [b for b in added]
    print("  added branches:", " ".join(b for b in names if not b.startswith(("PFCands_", "JetPFCands_")))
          , f"| PFCands_* {sum(b.startswith('PFCands_') for b in names)} | JetPFCands_* {sum(b.startswith('JetPFCands_') for b in names)}")
    if "Electron_mvaFall17V2noIso_WPL" in A.fields:
        e = A["Electron_mvaFall17V2noIso_WPL"]
        s = flat(A["Electron_mvaFall17V2noIso"])
        print(f"  electrons {len(flat(e))}: Fall17V2 noIso WPL {int(flat(e).sum())}, WP90 {int(flat(A['Electron_mvaFall17V2noIso_WP90']).sum())}, "
              f"WP80 {int(flat(A['Electron_mvaFall17V2noIso_WP80']).sum())}; iso WPL {int(flat(A['Electron_mvaFall17V2Iso_WPL']).sum())}; "
              f"Winter22 noIso WP90 {int(flat(A['Electron_mvaNoIso_WP90']).sum())}; score range {s.min() if len(s) else 0:.3f}..{s.max() if len(s) else 0:.3f}")
    if "Muon_timeNDof" in A.fields:
        t = flat(A["Muon_timeNDof"]); r = flat(A["Muon_rpcTimeNDof"]); err = flat(A["Muon_timeAtIpInOutErr"])
        print(f"  PF muons {len(t)}: time nDof>0 {(t > 0).sum()}, RPC nDof>0 {(r > 0).sum()}, median InOut error {np.median(err[t > 0]) if (t > 0).any() else -1:.2f} ns")
    if "DSAMuon_timeNDof" in A.fields:
        t = flat(A["DSAMuon_timeNDof"]); r = flat(A["DSAMuon_rpcTimeNDof"]); err = flat(A["DSAMuon_timeAtIpInOutErr"])
        pt = flat(A["DSAMuon_pt"]); ns = flat(A["DSAMuon_nSegments"])
        q = (pt > 10) & (ns >= 2)
        print(f"  DSA muons {len(t)}: unlinked (-1) {(t == -1).sum()}, nDof 0 {(t == 0).sum()}, nDof>0 {(t > 0).sum()}, RPC nDof>0 {(r > 0).sum()}; "
              f"pt>10 and nSegments>=2: {q.sum()}, of them nDof>0 {(q & (t > 0)).sum()}; median InOut error {np.median(err[t > 0]) if (t > 0).any() else -1:.2f} ns")
    if "PFCand_fromPV" in A.fields:
        fp = flat(A["PFCand_fromPV"]); w = flat(A["PFCand_puppiWeight"]); dz = flat(A["PFCand_dz"])
        ji = A["JetPFCand_jetIdx"]; ci = A["JetPFCand_pfCandIdx"]
        ok_j = bool(ak.all(ji < A["nJet"])) and bool(ak.all(ci < A["nPFCand"])) and bool(ak.all(ji >= 0))
        print(f"  PFCand per event: mean {ak.to_numpy(A['nPFCand']).mean():.1f} (max {ak.to_numpy(A['nPFCand']).max()}); JetPFCand pairs mean "
              f"{ak.to_numpy(A['nJetPFCand']).mean():.1f}; indices in range {ok_j}; fromPV 0/1/2/3: {[(fp == k).sum() for k in range(4)]}; "
              f"puppiWeight in [0,1] {bool(((w >= 0) & (w <= 1)).all())}; with track details {(dz > -999).sum()} of {len(dz)}; nJet mean {ak.to_numpy(A['nJet']).mean():.1f}")
    if "nPFCands" in A.fields:
        c = ak.to_numpy(A["nPFCands"]); j = ak.to_numpy(A["nJetPFCands"]) if "nJetPFCands" in A.fields else c * 0
        print(f"  PFCands per event: mean {c.mean():.0f}, median {np.median(c):.0f}, max {c.max()}; JetPFCands pairs mean {j.mean():.0f}; nJet mean {ak.to_numpy(A['nJet']).mean():.1f}")
