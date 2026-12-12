"""Trigger bits of the four DoubleL2Mu NoVtx paths, and the L1 bits of their seeds, in the central NanoAOD of given
runs (Muon0, PromptReco): per run, the events in the golden JSON with each bit and the ratio of the OR of the four
paths to HLT_IsoMu24, for the run and per lumisection.
Usage: python3 trigger_bits_in_data.py GOLDEN.json RUN [RUN ...]   (CMSSW environment, grid proxy)"""
import json, subprocess, sys
from collections import Counter
import numpy as np, uproot

PATHS = ("HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
         "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4")
REF = "HLT_IsoMu24"
SEEDS = ("L1_DoubleMu_15_5_SQ", "L1_DoubleMu_15_7", "L1_TripleMu_5_3_3", "L1_DoubleMu4p5_SQ_OS_dR_Max1p2",
         "L1_DoubleMu0er1p4_SQ_OS_dR_Max1p4", "L1_DoubleMu0er1p5_SQ_OS_dR_Max1p4", "L1_DoubleMu0_Upt15_Upt7",
         "L1_DoubleMu0_Upt6_IP_Min1_Upt4", "L1_DoubleMu0_Upt6_SQ_er2p0", "L1_DoubleMu0_Upt7_SQ_er2p0",
         "L1_DoubleMu0_Upt8_SQ_er2p0", "L1_DoubleMu6_Upt6_SQ_er2p0", "L1_DoubleMu7_Upt7_SQ_er2p0",
         "L1_DoubleMu8_Upt8_SQ_er2p0")
MIN_REF = 500  # a lumisection enters the per-lumisection ratios with at least this many HLT_IsoMu24 events


def das(query):
    return subprocess.run(["dasgoclient", "-query=" + query], capture_output=True, text=True).stdout.split()


golden = json.load(open(sys.argv[1]))
seed_lines = []
print("run | dataset | files read | golden lumisections in the JSON | of these with events (those without) | events in them | "
      + REF + " | each path | OR of the four | OR / " + REF + " | lumisections with events and none passing the OR"
      + f" | per lumisection with at least {MIN_REF} {REF} events: number, lowest, median, highest OR / {REF}")
for run in sys.argv[2:]:
    datasets = das(f"dataset dataset=/Muon0/Run2024*-PromptReco-v*/NANOAOD run={run}")
    files = das(f"file dataset={datasets[0]} run={run}") if datasets else []
    ranges = golden.get(run, [])
    n, ev_ls, ref_ls, or_ls, absent, read = Counter(), Counter(), Counter(), Counter(), set(), 0
    for f in files:
        t = uproot.open({"root://cmsxrootd.fnal.gov/" + f: "Events"}, handler=uproot.source.xrootd.XRootDSource)
        have = [b for b in PATHS + (REF,) + SEEDS if b in t]
        absent |= set(PATHS + (REF,) + SEEDS) - set(have)
        a = t.arrays(["run", "luminosityBlock"] + have, library="np")
        ls = a["luminosityBlock"]
        m = np.zeros(len(ls), bool)
        for lo, hi in ranges:
            m |= (a["run"] == int(run)) & (ls >= lo) & (ls <= hi)
        o = np.zeros(len(ls), bool)
        for p in PATHS:
            if p in a: o |= a[p]
        ref = a[REF] if REF in a else np.zeros(len(ls), bool)
        n["events"] += int(m.sum()); n["or"] += int((o & m).sum())
        for b in have: n[b] += int((a[b] & m).sum())
        for c, sel in ((ev_ls, m), (ref_ls, m & ref), (or_ls, m & o)):
            for k, v in zip(*np.unique(ls[sel], return_counts=True)): c[int(k)] += int(v)
        read += 1
    r = n["or"] / n[REF] if n[REF] else float("nan")
    e = r * (1 / max(n["or"], 1) + 1 / max(n[REF], 1)) ** 0.5
    none = sorted(k for k in ev_ls if or_ls[k] == 0)
    empty = sorted(k for lo, hi in ranges for k in range(lo, hi + 1) if k not in ev_ls)
    per = sorted(or_ls[k] / ref_ls[k] for k in ev_ls if ref_ls[k] >= MIN_REF)
    print(f"{run} | {datasets[0].split('/')[2] if datasets else 'none'} | {read}/{len(files)} | "
          f"{sum(hi - lo + 1 for lo, hi in ranges)} | {len(ev_ls)} ({empty[:12]}) | {n['events']} | {n[REF]} | "
          + " ".join(str(n[p]) for p in PATHS) + f" | {n['or']} | {r:.5f} +- {e:.5f} | {len(none)} {none[:8]} | "
          + (f"{len(per)}, {per[0]:.4f}, {per[len(per) // 2]:.4f}, {per[-1]:.4f}" if per else "none")
          + (f" | branches absent in some file: {sorted(absent)}" if absent else ""), flush=True)
    seed_lines.append(f"{run} | " + " | ".join(f"{s[3:]} {n[s]}" for s in SEEDS))
print()
print("L1 bits of the seeds: events with the bit, among the events in the golden lumisections")
for l in seed_lines: print(l)
