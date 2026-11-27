"""Compact tables from objects_all.json and xclean_all.json (R-B). Usage: python -I summarize.py OBJ.json XCL.json"""
import json, sys
o = json.load(open(sys.argv[1])); x = json.load(open(sys.argv[2]))
tags = [k for k in o if isinstance(o[k], dict) and "n_events" in o[k]]
print("## object level (all events of the file)")
print(f"{'tag':8s} {'events':>7s} {'miss':>4s} {'tdiff':>5s} {'<nMu>':>6s} {'<nDSA>':>6s} {'<nEle>':>6s} {'<nPho>':>6s} {'<npvG>':>6s} "
      f"{'f0npvG':>7s} {'DSArows':>8s} {'slots>=1':>8s} {'noPF':>5s} {'L2Mu23':>7s} {'L2Mu23C':>7s} {'L2Mu25':>7s} {'L2Mu25C':>7s} {'OR':>7s}  not-built")
for t in tags:
    r = o[t]; m = r["multiplicity"]; mm = r["matched_muons"]; tf = r["trigger_fractions"]
    bad = sorted(k for k, v in r["objects"].items() if v != "OK")
    print(f"{t:8s} {r['n_events']:7d} {len(r['columns_missing']):4d} {len(r['columns_type_differs_from_ref']):5d} "
          f"{m['nMuon']['mean']:6.2f} {m['nDSAMuon']['mean']:6.2f} {m['nElectron']['mean']:6.2f} {m['nPhoton']['mean']:6.2f} "
          f"{m['PV_npvsGood']['mean']:6.1f} {m['PV_npvsGood']['frac0']:7.4f} {mm['dsa_rows']:8d} {mm['slots_numMatch_ge1']:8d} "
          f"{mm['slots_numMatch_ge1_and_none_pf']:5d} " + " ".join(f"{tf[k]:7.4f}" for k in
          ["HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed", "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
           "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4", "OR"]) + "  " + ",".join(bad))
for t in tags:
    if t.startswith("ref"):
        print(f"\n{t} columns missing ({len(o[t]['columns_missing'])}):", " ".join(o[t]["columns_missing"]))
        print(f"{t} type differs from ref:", o[t]["columns_type_differs_from_ref"])
print("\n## DSA segment identities and cross-cleaning inputs (pop = all DSA rows / preselected rows)")
for pop in ["all", "preselected"]:
    print(f"\n### {pop}")
    print(f"{'tag':8s} {'nDSA':>7s} | {'CSC>=1':>6s} {'=D+C':>6s} {'=2D':>5s} {'f(=2D)':>7s} | {'CSConly':>7s} {'=2D':>4s} | "
          f"{'nSeg0':>5s} | {'m>nSeg':>6s} | {'M1>=1':>6s} {'<0.34':>6s} {'.34-.5':>6s} {'.5-.75':>6s} {'.75-1':>6s} {'=1':>6s} {'>1':>3s} {'f(=1)':>6s} | "
          f"{'idx>=5':>6s} {'idx>=nMu':>8s} {'idx<0':>5s} {'rowsNmu>5':>9s} | outer(0,0/-5/-999/nonfin)")
    for t in x:
        r = x[t][pop]; c = r["nCSCSeg>=1"]; z = r["nCSCSeg==0"]; co = r["trkNumCSCHits>=1&nDTSeg==0"]
        h = r["best_shared_fraction_hist"]; n1 = r["rows_muonMatch1>=1"]; d = r["dsa_outer"]
        print(f"{t:8s} {r['n_dsa']:7d} | {c['n']:6d} {c['nSeg==nDT+nCSC']:6d} {c['nSeg==2nDT']:5d} {c['nSeg==2nDT']/max(c['n'],1):7.4f} | "
              f"{co['n']:7d} {co['nSeg==2nDT']:4d} | {c['nSeg==0']+z['nSeg==0']:5d} | {r['any_slot_numMatch>nSegments']:6d} | "
              f"{n1:6d} " + " ".join(f"{h[k]:6d}" for k in ["[0,0.34)", "[0.34,0.5)", "[0.5,0.75)", "[0.75,1)", "=1"]) +
              f" {h['>1']:3d} {h['=1']/max(n1,1):6.3f} | {r['slots_idx>=5']:6d} {r['slots_idx>=nMuon']:8d} {r['slots_idx<0']:5d} "
              f"{r['rows_nMuon>5']:9d} | {d['both==0']}/{d['-5,-5']}/{d['-999']}/{d['nonfinite']}")
print("\n## Muon outerEta/outerPhi placeholders")
for t in x:
    print(t, x[t]["muon_outer"])
