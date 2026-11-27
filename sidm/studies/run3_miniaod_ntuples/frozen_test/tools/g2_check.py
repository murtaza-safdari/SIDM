#!/usr/bin/env python
"""Check of g2_make.py on the development samples: the decisions of the two column sets in its output file,
compared with the reference by g_vs_ref.py, must equal what succ_study.py computed in memory for the same
combination (window, PF direction) on the same sample.

usage: python -I g2_check.py TAG [TAG ...]     (reads g2/g_vs_ref_<TAG>_{G2,G}.txt, g2/g2_make_<TAG>.txt, succ/succ_<TAG>.json)
"""
import ast
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
src = open(os.path.join(HERE, "g2_make.py")).read()
WIN = re.search(r'^G2_WINDOW = "([^"]+)"', src, re.M).group(1)
PFD = re.search(r'^G2_PFDIR = "([^"]+)"', src, re.M).group(1)
FROZEN = "3 x 5 (frozen)"


def table(path):
    for line in open(path):
        if line.startswith("noveto_all_selected"):
            return ast.literal_eval(line.split(None, 1)[1])
    raise SystemExit(f"{path}: no noveto_all_selected line")


bad = 0
print(f"successor: window {WIN!r}, PF direction {PFD!r}")
print(f"{'sample':13s} {'n':>6s} | successor refK,varR / refR,varK / near (file | study) | frozen G (file | study) | self-check | verdict")
tot = {"n": 0, "a2": 0, "b2": 0, "n2": 0, "a": 0, "b": 0, "ng": 0, "nr": 0}
for tag in sys.argv[1:]:
    j = json.load(open(os.path.join(HERE, "succ", f"succ_{tag}.json")))
    s2, s1 = j["combos"][WIN][PFD], j["combos"][FROZEN]["prop"]
    t2 = table(os.path.join(HERE, "g2", f"g_vs_ref_{tag}_G2.txt"))
    t1 = table(os.path.join(HERE, "g2", f"g_vs_ref_{tag}_G.txt"))
    mk = open(os.path.join(HERE, "g2", f"g2_make_{tag}.txt")).read()
    m = re.search(r"differ from those in memory in (\d+) places", mk)
    selfc = int(m.group(1)) if m else -1
    f2 = (t2["kept_ref_removed_g"], t2["removed_ref_kept_g"], t2["kept_near_g"], t2["kept_near_ref"])
    f1 = (t1["kept_ref_removed_g"], t1["removed_ref_kept_g"], t1["kept_near_g"], t1["kept_near_ref"])
    e2 = (s2[0], s2[1], s2[2], j["near_ref"])   # [refK,varR ; refR,varK ; near] as succ_study.py stores them
    e1 = (s1[0], s1[1], s1[2], j["near_ref"])
    ok = f2 == e2 and f1 == e1 and selfc == 0 and t2["n"] == j["n_sel"] == t1["n"]
    bad += not ok
    print(f"{tag:13s} {t2['n']:6d} | {f2[0]}/{f2[1]} {f2[2]}/{f2[3]} | {e2[0]}/{e2[1]} {e2[2]}/{e2[3]} | {f1[0]}/{f1[1]} {f1[2]}/{f1[3]} | {e1[0]}/{e1[1]} {e1[2]}/{e1[3]} | {selfc} | {'ok' if ok else 'DIFFERS'}")
    for k, v in zip(("n", "a2", "b2", "n2", "a", "b", "ng", "nr"), (t2["n"], f2[0], f2[1], f2[2], f1[0], f1[1], f1[2], f1[3])):
        tot[k] += v
print(f"sum: n {tot['n']} | successor {tot['a2']}/{tot['b2']} near {tot['n2']}/{tot['nr']} | frozen G {tot['a']}/{tot['b']} near {tot['ng']}/{tot['nr']}")
print(f"samples that differ: {bad} (must be 0)")
sys.exit(1 if bad else 0)
