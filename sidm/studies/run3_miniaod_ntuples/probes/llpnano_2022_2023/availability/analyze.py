#!/usr/bin/env python3
"""Coverage, duplicates and missing golden lumi sections of the private 2022-2023 LLPNanoAOD muon data.

Reads the DBS dumps written by fetch_dbs.py (OUT/raw/*.json.gz), the golden JSONs and the pileup JSONs
(per-LS recorded luminosity, used as a luminosity proxy), and writes
  OUT/coverage.json, OUT/duplicates.json, OUT/missing_golden.json, OUT/summary.txt

    python3 analyze.py --out OUT --golden22 G22 --golden23 G23 [--alt22 ... --alt23 ... --muon22 ... --muon23 ...]
                       --pu22 PU22 --pu23 PU23

Definitions (all over DBS records, no ROOT file is opened here):
- private files counted = files with is_file_valid=1 in datasets with status VALID (what DAS serves);
  invalid files and the INVALID dataset are reported separately.
- reference = the central AOD datasets with role "ref" in the index (lumi lists + per-lumi event counts).
- trigger PD of a lumi section: DoubleMuon for runs <= 356386, Muon for 2022 runs >= 356426,
  Muon0 and Muon1 (each counted separately) in 2023.
- component check: valid files of one private dataset are linked when they share a (run, lumi);
  for each connected component, private events (sum of file event counts) are compared with the
  reference AOD events of the distinct lumis it holds (sum of per-lumi event counts of the AOD named in
  the publication). excess > 0 = events present more than once (lower bound); deficit > 0 = events of the
  input lumis absent from the output (partial lumis or lost events; lower bound).
"""
import argparse
import collections
import gzip
import json
import os
import re

ERA_RUNS = {  # acquisition-era run ranges, for labelling only
    "2022B": (355100, 355769), "2022C": (355862, 357482), "2022D": (357538, 357900),
    "2022E": (359022, 360331), "2022F": (360390, 362167), "2022G": (362433, 362760),
    "2023B": (366403, 367079), "2023C": (367080, 369802), "2023D": (369803, 370790),
}


def era_of(run):
    for e, (a, b) in ERA_RUNS.items():
        if a <= run <= b:
            return e
    return "other"


def load_json_ls(path):
    g = json.load(open(path))
    return {(int(r), l) for r, rngs in g.items() for a, b in rngs for l in range(a, b + 1)}


def load_pu(path):
    d = json.load(open(path))
    return {(int(r), int(x[0])): float(x[1]) for r, v in d.items() for x in v}


def compact(ls_set):
    out = collections.defaultdict(list)
    for r, l in sorted(ls_set):
        rr = out[str(r)]
        if rr and rr[-1][1] == l - 1:
            rr[-1][1] = l
        else:
            rr.append([l, l])
    return dict(out)


def trigger_pd_2022(run):
    if run <= 356386:
        return "DoubleMuon"
    if run >= 356426:
        return "Muon"
    return "gap"


class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def f(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def u(self, a, b):
        a, b = self.f(a), self.f(b)
        if a != b:
            self.p[a] = b


def aod_from_name(ds):
    pd = ds.split("/")[1]
    m = re.search(r"(Run20\d\d[A-Z])-(27Jun2023|PromptReco)[-_](v\d)", ds)
    return f"/{pd}/{m.group(1)}-{m.group(2)}-{m.group(3)}/AOD"


def task_dir(lfn):
    m = re.search(r"/(\d{6}_\d{6})/\d{4}/", lfn)
    return m.group(1) if m else "?"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    for k in ("golden22", "golden23", "pu22", "pu23"):
        ap.add_argument("--" + k, required=True)
    for k in ("alt22", "alt23", "muon22", "muon23"):
        ap.add_argument("--" + k)
    a = ap.parse_args()
    global GOLD_ALL, GOLD_OLD
    GOLD_ALL = load_json_ls(a.golden22) | load_json_ls(a.golden23)
    GOLD_OLD = (load_json_ls(a.alt22) | load_json_ls(a.alt23)) if (a.alt22 and a.alt23) else set()
    index = json.load(open(os.path.join(a.out, "raw", "index.json")))
    recs = {}
    for it in index:
        with gzip.open(os.path.join(a.out, "raw", it["file"]), "rt") as f:
            recs[it["dataset"]] = json.load(f)

    # ---------- reference AOD: per-lumi events and lumi -> datasets
    ref_ev = {}                      # dataset -> {(run, ls): events}
    ref_owner = collections.defaultdict(set)   # (pd, run, ls) -> ref datasets holding it
    for ds, r in recs.items():
        if r["role"] != "ref":
            continue
        pd = ds.split("/")[1]
        ev = collections.Counter()
        none = 0
        for fi, run, ls, n in r["lumis"]:
            if n is None:
                none += 1
            else:
                ev[(run, ls)] += n
            ref_owner[(pd, run, ls)].add(ds)
        ref_ev[ds] = ev
        r["_lumi_rows_without_events"] = none

    # ---------- private datasets
    priv = {ds: r for ds, r in recs.items() if r["role"] == "private"}
    pinfo, dup_out = {}, {}
    priv_ls = collections.defaultdict(lambda: collections.defaultdict(set))  # pd -> (run,ls) -> {datasets}
    for ds, r in priv.items():
        pd = ds.split("/")[1]
        files = r["files"]
        valid_idx = {i for i, f in enumerate(files) if f["valid"] == 1}
        ls_files = collections.defaultdict(set)
        ls_files_all = collections.defaultdict(set)
        for fi, run, ls, n in r["lumis"]:
            ls_files_all[(run, ls)].add(fi)
            if fi in valid_idx:
                ls_files[(run, ls)].add(fi)
        aod = aod_from_name(ds)
        aev = ref_ev.get(aod, {})
        sites = collections.Counter(b["origin_site_name"] for b in r["blocks"])
        tasks_valid = collections.Counter(task_dir(files[i]["lfn"]) for i in valid_idx)
        tasks_invalid = collections.Counter(task_dir(f["lfn"]) for i, f in enumerate(files) if i not in valid_idx)
        info = {
            "dataset": ds, "pd": pd, "status": r["status"], "input_aod_from_name": aod,
            "n_blocks": len(r["blocks"]), "origin_sites": dict(sites),
            "n_files_all": len(files), "n_files_valid": len(valid_idx),
            "events_valid": sum(files[i]["events"] for i in valid_idx),
            "bytes_valid": sum(files[i]["bytes"] for i in valid_idx),
            "events_invalid": sum(f["events"] for i, f in enumerate(files) if i not in valid_idx),
            "bytes_invalid": sum(f["bytes"] for i, f in enumerate(files) if i not in valid_idx),
            "crab_task_dirs_valid_files": dict(tasks_valid), "crab_task_dirs_invalid_files": dict(tasks_invalid),
            "lumi_rows_valid": sum(len(v) for v in ls_files.values()),
            "distinct_ls_valid": len(ls_files),
            "runs": sorted({k[0] for k in ls_files}),
            "aod_events": sum(aev.values()) if aev else None,
            "aod_distinct_ls": len(aev) if aev else None,
        }
        if r["status"] != "VALID":
            pinfo[ds] = info
            info["note"] = "dataset not VALID: not served by DAS; excluded from coverage"
            continue
        for k in ls_files:
            priv_ls[pd][k].add(ds)
        # duplicates inside the dataset
        multi = {k: v for k, v in ls_files.items() if len(v) > 1}
        # connected components of valid files
        vlist = sorted(valid_idx)
        pos = {fi: j for j, fi in enumerate(vlist)}
        uf = UF(len(vlist))
        for k, v in multi.items():
            v = sorted(v)
            for x in v[1:]:
                uf.u(pos[v[0]], pos[x])
        comps = collections.defaultdict(list)
        for fi in vlist:
            comps[uf.f(pos[fi])].append(fi)
        file_ls = collections.defaultdict(set)
        for k, v in ls_files.items():
            for fi in v:
                file_ls[fi].add(k)
        cstat = collections.Counter()
        excess_ev = deficit_ev = 0
        excess_ls = set()
        deficit_ls = set()
        not_in_aod = set()
        examples_excess, examples_deficit = [], []
        for c, fis in comps.items():
            lsu = set().union(*(file_ls[fi] for fi in fis)) if fis else set()
            ep = sum(files[fi]["events"] for fi in fis)
            missing = {k for k in lsu if k not in aev}
            not_in_aod |= missing
            ea = sum(aev.get(k, 0) for k in lsu)
            if not lsu:
                cstat["no_lumis"] += 1
                continue
            if ep == ea:
                cstat["exact"] += 1
            elif ep > ea:
                cstat["excess"] += 1
                excess_ev += ep - ea
                excess_ls |= {k for k in lsu if k in multi}
                if len(examples_excess) < 5:
                    examples_excess.append({"files": [files[fi]["lfn"] for fi in fis][:6], "n_files": len(fis),
                                            "n_ls": len(lsu), "private_events": ep, "aod_events": ea})
            else:
                cstat["deficit"] += 1
                deficit_ev += ea - ep
                deficit_ls |= lsu
                if len(examples_deficit) < 5:
                    examples_deficit.append({"files": [files[fi]["lfn"] for fi in fis][:6], "n_files": len(fis),
                                             "n_ls": len(lsu), "private_events": ep, "aod_events": ea})
        size_hist = collections.Counter(len(v) for v in comps.values())
        # invalid files: do their lumis overlap valid ones?
        inv_overlap = sum(1 for k, v in ls_files_all.items() if (v - valid_idx) and (v & valid_idx))
        inv_only = sum(1 for k, v in ls_files_all.items() if v and not (v & valid_idx))
        dup_out[ds] = {
            "pd": pd,
            "ls_in_more_than_one_valid_file": len(multi),
            "max_files_per_ls": max((len(v) for v in multi.values()), default=1),
            "components": dict(cstat), "component_size_hist": {str(k): v for k, v in sorted(size_hist.items())},
            "excess_events_lower_bound": excess_ev, "ls_shared_in_excess_components": len(excess_ls),
            "deficit_events_lower_bound": deficit_ev, "ls_in_deficit_components": len(deficit_ls),
            "ls_not_in_input_aod": len(not_in_aod), "ls_not_in_input_aod_examples": sorted(not_in_aod)[:10],
            "examples_excess": examples_excess, "examples_deficit": examples_deficit,
            "invalid_files_ls_overlapping_valid": inv_overlap, "invalid_files_ls_not_in_valid": inv_only,
        }
        info["events_minus_aod"] = (info["events_valid"] - info["aod_events"]) if aev else None
        # input-AOD lumis absent from the valid private files, and their golden status
        absent = set(aev) - set(ls_files)
        info["aod_ls_absent_from_private"] = len(absent)
        info["aod_events_in_absent_ls"] = sum(aev[k] for k in absent)
        info["aod_absent_ls_in_golden"] = sum(1 for k in absent if k in GOLD_ALL)
        info["aod_absent_ls_in_golden_before_review"] = sum(1 for k in absent if k in GOLD_OLD)
        info["private_ls_in_golden"] = sum(1 for k in ls_files if k in GOLD_ALL)
        info["private_ls_in_golden_before_review"] = sum(1 for k in ls_files if k in GOLD_OLD)
        info["aod_ls_in_golden"] = sum(1 for k in aev if k in GOLD_ALL)
        info["aod_ls_in_golden_before_review"] = sum(1 for k in aev if k in GOLD_OLD)
        info["absent_ls_runs"] = sorted({k[0] for k in absent})[:200]
        # bookkeeping identity: events_valid - aod_events = excess - deficit - aod_events_in_absent_ls + private events of comps whose lumis are not in the AOD (none expected)
        info["decomposition_residual"] = (info["events_minus_aod"] - (excess_ev - deficit_ev - info["aod_events_in_absent_ls"])) if aev else None
        pinfo[ds] = info

    # INVALID dataset(s): overlap with VALID datasets of the same PD
    for ds, r in priv.items():
        if r["status"] == "VALID":
            continue
        pd = ds.split("/")[1]
        lss = {(run, ls) for fi, run, ls, n in r["lumis"]}
        dup_out[ds] = {"pd": pd, "status": r["status"], "distinct_ls": len(lss),
                       "ls_also_in_valid_datasets": sum(1 for k in lss if k in priv_ls[pd]),
                       "lfn_dirs": sorted({re.sub(r"/\d{4}/output_\d+\.root$", "", f["lfn"]) for f in r["files"]})}

    # cross-dataset duplicates (same PD)
    cross = {}
    for pd, m in priv_ls.items():
        multi = {k: v for k, v in m.items() if len(v) > 1}
        pairs = collections.Counter(tuple(sorted(v)) for v in multi.values())
        cross[pd] = {"ls_in_more_than_one_dataset": len(multi),
                     "pairs": [{"datasets": list(p), "n_ls": n} for p, n in pairs.most_common()]}
    dup_doc = {"within_dataset": dup_out, "across_datasets_same_pd": cross}

    # ---------- coverage against golden
    pu = {}
    pu.update(load_pu(a.pu22))
    pu.update(load_pu(a.pu23))

    def lumi(s):
        return sum(pu.get(k, 0.0) for k in s) / 1e9  # /ub -> /fb

    def nolumi(s):
        return sum(1 for k in s if k not in pu)

    gsets = {"golden": (load_json_ls(a.golden22), load_json_ls(a.golden23))}
    if a.alt22 and a.alt23:
        gsets["golden_before_TrkML2026_review"] = (load_json_ls(a.alt22), load_json_ls(a.alt23))
    if a.muon22 and a.muon23:
        gsets["muon_json"] = (load_json_ls(a.muon22), load_json_ls(a.muon23))

    def plist(pd):
        return priv_ls.get(pd, {})

    # single-file / multi-file status per (pd, ls) in private, from valid files of VALID datasets
    ls_nfiles = collections.defaultdict(int)
    for ds, r in priv.items():
        if r["status"] != "VALID":
            continue
        pd = ds.split("/")[1]
        vi = {i for i, f in enumerate(r["files"]) if f["valid"] == 1}
        for fi, run, ls, n in r["lumis"]:
            if fi in vi:
                ls_nfiles[(pd, run, ls)] += 1

    cov, missing_doc = {}, {}
    for gname, (g22, g23) in gsets.items():
        rows = []
        miss = {"2022": {}, "2023": {}}
        groups = []  # (year, pd, golden subset)
        g22_by_pd = collections.defaultdict(set)
        for k in g22:
            g22_by_pd[trigger_pd_2022(k[0])].add(k)
        for pd in ("DoubleMuon", "Muon", "gap"):
            if g22_by_pd.get(pd):
                groups.append(("2022", pd, g22_by_pd[pd]))
        for pd in ("Muon0", "Muon1"):
            groups.append(("2023", pd, set(g23)))
        for year, pd, gs in groups:
            inref = {k for k in gs if (pd, k[0], k[1]) in ref_owner}
            notref = gs - inref
            p = plist(pd)
            present = {k for k in inref if k in p}
            once = {k for k in present if ls_nfiles[(pd,) + k] == 1 and len(p[k]) == 1}
            multi = present - once
            missing = inref - present
            miss[year][pd] = {"n_ls": len(missing), "lumi_fb_proxy": round(lumi(missing), 4),
                              "golden_ls_not_in_reference_aod": len(notref),
                              "ls": compact(missing)}
            per_era = collections.defaultdict(lambda: collections.Counter())
            per_era_l = collections.defaultdict(lambda: collections.defaultdict(float))
            for label, s in (("golden", gs), ("in_ref", inref), ("present", present), ("once", once),
                             ("multi", multi), ("missing", missing)):
                for k in s:
                    e = era_of(k[0])
                    per_era[e][label] += 1
                    per_era_l[e][label] += pu.get(k, 0.0) / 1e9
            for e in sorted(per_era):
                c = per_era[e]
                rows.append({"year": year, "pd": pd, "era": e,
                             "golden_ls": c["golden"], "golden_ls_in_reference_aod": c["in_ref"],
                             "present_ls": c["present"], "present_once_ls": c["once"],
                             "present_in_2plus_files_ls": c["multi"], "missing_ls": c["missing"],
                             "frac_present": round(c["present"] / c["in_ref"], 5) if c["in_ref"] else None,
                             "golden_fb_proxy": round(per_era_l[e]["in_ref"], 4),
                             "present_fb_proxy": round(per_era_l[e]["present"], 4),
                             "present_once_fb_proxy": round(per_era_l[e]["once"], 4),
                             "missing_fb_proxy": round(per_era_l[e]["missing"], 4),
                             "frac_present_lumi_proxy": round(per_era_l[e]["present"] / per_era_l[e]["in_ref"], 5)
                             if per_era_l[e]["in_ref"] else None})
            rows.append({"year": year, "pd": pd, "era": "TOTAL",
                         "golden_ls": len(gs), "golden_ls_in_reference_aod": len(inref),
                         "golden_ls_not_in_reference_aod": len(notref),
                         "present_ls": len(present), "present_once_ls": len(once),
                         "present_in_2plus_files_ls": len(multi), "missing_ls": len(missing),
                         "frac_present": round(len(present) / len(inref), 5) if inref else None,
                         "golden_fb_proxy": round(lumi(inref), 4), "present_fb_proxy": round(lumi(present), 4),
                         "present_once_fb_proxy": round(lumi(once), 4), "missing_fb_proxy": round(lumi(missing), 4),
                         "frac_present_lumi_proxy": round(lumi(present) / lumi(inref), 5) if inref else None,
                         "golden_ls_without_pileup_json_entry": nolumi(gs)})
        # 2022 total and 2023 both-PD view
        g22_ref = {k for k in g22 if (trigger_pd_2022(k[0]), k[0], k[1]) in ref_owner}
        p22 = {k for k in g22_ref if k in plist(trigger_pd_2022(k[0]))}
        g23_both_ref = {k for k in g23 if ("Muon0",) + k in ref_owner and ("Muon1",) + k in ref_owner}
        p23_both = {k for k in g23_both_ref if k in plist("Muon0") and k in plist("Muon1")}
        p23_any = {k for k in g23_both_ref if k in plist("Muon0") or k in plist("Muon1")}
        totals = {
            "2022": {"golden_ls": len(g22), "golden_ls_in_trigger_pd_reference": len(g22_ref),
                     "present_ls": len(p22), "frac_present": round(len(p22) / len(g22_ref), 5),
                     "golden_fb_proxy_all": round(lumi(g22), 4), "golden_fb_proxy": round(lumi(g22_ref), 4),
                     "present_fb_proxy": round(lumi(p22), 4),
                     "frac_present_lumi_proxy": round(lumi(p22) / lumi(g22_ref), 5)},
            "2023": {"golden_ls": len(g23), "golden_ls_in_both_Muon0_Muon1_reference": len(g23_both_ref),
                     "present_in_both_ls": len(p23_both), "present_in_either_ls": len(p23_any),
                     "frac_present_both": round(len(p23_both) / len(g23_both_ref), 5),
                     "golden_fb_proxy_all": round(lumi(g23), 4), "golden_fb_proxy": round(lumi(g23_both_ref), 4),
                     "present_both_fb_proxy": round(lumi(p23_both), 4),
                     "frac_present_both_lumi_proxy": round(lumi(p23_both) / lumi(g23_both_ref), 5)},
        }
        cov[gname] = {"rows": rows, "totals": totals}
        missing_doc[gname] = miss

    # ---------- holes (task 4), golden only
    g22, g23 = gsets["golden"]
    holes = {}
    dm = {k for k in g22 if k[0] <= 356386}
    holes["DoubleMuon_2022_runs_le_356386_golden"] = {"n_ls": len(dm), "lumi_fb_proxy": round(lumi(dm), 4),
                                                      "present_in_private": sum(1 for k in dm if k in plist("DoubleMuon"))}
    mc = {k for k in g22 if 356426 <= k[0] <= 357482 and ("Muon",) + k in ref_owner}
    mcm = {k for k in mc if k not in plist("Muon")}
    holes["Muon_2022C_golden_missing"] = {"n_ls_golden": len(mc), "n_ls_missing": len(mcm),
                                          "lumi_fb_proxy_golden": round(lumi(mc), 4),
                                          "lumi_fb_proxy_missing": round(lumi(mcm), 4),
                                          "runs_missing_entirely": sorted({k[0] for k in mcm} - {k[0] for k in mc - mcm}),
                                          "runs_partly_missing": sorted({k[0] for k in mcm} & {k[0] for k in mc - mcm})}
    for pd in ("Muon0", "Muon1"):
        b = {k for k in g23 if 366403 <= k[0] <= 367079}
        holes[f"{pd}_2023B_golden"] = {"n_ls": len(b), "lumi_fb_proxy": round(lumi(b), 4),
                                       "in_reference_aod": sum(1 for k in b if (pd,) + k in ref_owner),
                                       "present_in_private": sum(1 for k in b if k in plist(pd))}

    # ---------- reference sanity
    refinfo = {}
    for ds, r in recs.items():
        if r["role"] == "ref":
            refinfo[ds] = {"status": r["status"], "n_files": len(r["files"]), "lumi_rows": len(r["lumis"]),
                           "distinct_ls": len(ref_ev[ds]), "events_sum_per_lumi": sum(ref_ev[ds].values()),
                           "events_sum_files": sum(f["events"] for f in r["files"]),
                           "lumi_rows_without_events": r["_lumi_rows_without_events"],
                           "runs": [min((x[1] for x in r["lumis"]), default=None),
                                    max((x[1] for x in r["lumis"]), default=None)]}
    out = {"private": pinfo, "reference": refinfo, "coverage": cov, "holes": holes,
           "pileup_json_total_fb_golden": {"2022": round(lumi(g22), 4), "2023": round(lumi(g23), 4)}}
    json.dump(out, open(os.path.join(a.out, "coverage.json"), "w"), indent=1)
    json.dump(dup_doc, open(os.path.join(a.out, "duplicates.json"), "w"), indent=1)
    json.dump(missing_doc, open(os.path.join(a.out, "missing_golden.json"), "w"), indent=1)
    print(json.dumps({"holes": holes, "totals": {g: c["totals"] for g, c in cov.items()},
                      "pileup_json_total_fb_golden": out["pileup_json_total_fb_golden"]}, indent=1))


if __name__ == "__main__":
    main()
