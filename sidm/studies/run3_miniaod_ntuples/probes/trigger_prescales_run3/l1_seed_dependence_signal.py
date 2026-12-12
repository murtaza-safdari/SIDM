"""Among simulated signal events that pass the OR of the four DoubleL2Mu NoVtx paths, the share whose L1 decision
holds with a reduced set of seeds. Reads the HLT and L1 bits of NanoAOD-format signal files.
Usage: python3 l1_seed_dependence_signal.py FILE [FILE ...]   (files are grouped by name up to the job index)"""
import re, sys
from collections import defaultdict
import numpy as np, uproot

HLT = ("HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
       "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4")
CORE = ("L1_DoubleMu_15_5_SQ", "L1_DoubleMu_15_7", "L1_TripleMu_5_3_3")
LOWMASS = ("L1_DoubleMu0er1p4_SQ_OS_dR_Max1p4", "L1_DoubleMu4p5_SQ_OS_dR_Max1p2")
LOWMASS23 = ("L1_DoubleMu0er1p5_SQ_OS_dR_Max1p4", "L1_DoubleMu4p5_SQ_OS_dR_Max1p2")
UPT = ("L1_DoubleMu0_Upt15_Upt7", "L1_DoubleMu0_Upt6_IP_Min1_Upt4")
LOOSE = ("L1_DoubleMu0_Upt6_SQ_er2p0", "L1_DoubleMu0_Upt7_SQ_er2p0", "L1_DoubleMu0_Upt8_SQ_er2p0")
OTHER = ("L1_DoubleMu0er1p5_SQ_OS_dR_Max1p4", "L1_DoubleMu6_Upt6_SQ_er2p0", "L1_DoubleMu7_Upt7_SQ_er2p0", "L1_DoubleMu8_Upt8_SQ_er2p0")
SETS = (("all 14 seeds", CORE + LOWMASS + UPT + LOOSE + OTHER),
        ("2024 from run 380377 (10 seeds)", CORE + LOWMASS + UPT + LOOSE),
        ("2024 up to run 380360 (7 seeds)", CORE + LOWMASS + UPT),
        ("the 2022-23 list (7 seeds)", CORE + LOWMASS23 + UPT),
        ("the 2022-23 list without the two Upt seeds (5 seeds)", CORE + LOWMASS23),
        ("the three seeds shared with 2018", CORE))

groups = defaultdict(list)
for f in sys.argv[1:]:
    groups[re.sub(r"_[a-z]\d+\.root$", "", f.split("/")[-1]).replace("SIDM_BsTo2DpTo", "")].append(f)
missing = set()
print("sample | files | events | pass the HLT OR | of these, L1 OR true with: " + " | ".join(n for n, _ in SETS))
for g in sorted(groups):
    n = np.zeros(2 + len(SETS), dtype=np.int64)
    for f in groups[g]:
        t = uproot.open(f)["Events"]
        names = set(t.keys(filter_name=["HLT_DoubleL2Mu2*", "L1_DoubleMu*", "L1_TripleMu_5_3_3"]))
        a = t.arrays([b for b in HLT + CORE + LOWMASS + UPT + LOOSE + OTHER if b in names], library="np")
        missing |= set(HLT + CORE + LOWMASS + UPT + LOOSE + OTHER) - names
        hlt = np.zeros(t.num_entries, bool)
        for b in HLT:
            if b in a: hlt |= a[b]
        n[0] += t.num_entries; n[1] += hlt.sum()
        for i, (_, seeds) in enumerate(SETS):
            l1 = np.zeros(t.num_entries, bool)
            for b in seeds:
                if b in a: l1 |= a[b]
            n[2 + i] += (hlt & l1).sum()
    print(f"{g} | {len(groups[g])} | {n[0]} | {n[1]} | " + " | ".join(f"{n[2+i]} ({100*n[2+i]/max(n[1],1):.2f}%)" for i in range(len(SETS))), flush=True)
print("branches absent in at least one file:", sorted(missing))
