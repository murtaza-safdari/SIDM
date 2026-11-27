"""Is the private data unskimmed? File-level test. Per data file: the (run, lumi) pairs of its Events; for each pair
the input AOD file(s) holding it (DAS 'file dataset=<AOD> run=R lumi=L'; the AOD is read from the publication name,
as in the dataset inventory); for each such AOD file its full lumi list ('lumi file=F') and its event count ('file file=F').
An AOD file whose every lumi is in the ntuple file is "covered": its DBS event count is compared with the ntuple
events in its lumis (equal = no event dropped). Per-lumi DBS event counts are reported as
secondary information only (DAS 'lumi file=F' event_count; seen to differ from the file content by 1-2 events per
lumi with equal totals).
Usage: python3 -I skim_check.py OUT.json TAG=PATH=AOD [...]   (needs uproot and dasgoclient)"""
import json, subprocess, sys
from collections import Counter, defaultdict
import uproot

def das(q):
    r = subprocess.run(["dasgoclient", "-query=" + q, "-json"], capture_output=True, text=True)
    return json.loads(r.stdout or "[]")
def nums(x):
    return x if isinstance(x, list) else [x]

out = {}
for arg in sys.argv[2:]:
    tag, path, aod = arg.split("=", 2)
    a = uproot.open(path)["Events"].arrays(["run", "luminosityBlock"], library="np")
    nano = Counter(zip(a["run"].tolist(), a["luminosityBlock"].tolist()))
    lumi2files = {}
    for (run, lumi) in sorted(nano):
        lumi2files[(run, lumi)] = sorted({f["name"] for r in das("file dataset=%s run=%d lumi=%d" % (aod, run, lumi))
                                          for f in r.get("file", [])})
    files = sorted({f for fs in lumi2files.values() for f in fs})
    finfo = {}
    for f in files:
        lumis, perlumi = set(), {}
        for r in das("lumi file=%s" % f):          # one record per lumi: number, event_count, run_number
            for L in r.get("lumi", []):
                for l in nums(L.get("number", [])):
                    lumis.add(l); perlumi[l] = L.get("event_count")
        run_of = {l: r for (r, l) in lumi2files if f in lumi2files[(r, l)]}
        nev = [x.get("nevents") for r in das("file file=%s" % f) for x in r.get("file", []) if x.get("nevents") is not None]
        run = next(iter(run_of.values())) if run_of else None
        covered = all((run, l) in nano for l in lumis) if lumis else False
        finfo[f] = {"run": run, "n_lumis": len(lumis), "lumis_in_ntuple": sum((run, l) in nano for l in lumis),
                    "nevents_dbs": nev[0] if nev else None, "covered": covered,
                    "ntuple_events_in_its_lumis": int(sum(nano.get((run, l), 0) for l in lumis)),
                    "perlumi_dbs_sum": sum(v for v in perlumi.values() if v is not None)}
    cov = [f for f in files if finfo[f]["covered"]]
    rec = {"path": path, "aod": aod, "n_events": int(sum(nano.values())), "n_lumis": len(nano),
           "lumis_without_aod_file": [list(k) for k, v in lumi2files.items() if not v],
           "aod_files": len(files), "aod_files_covered": len(cov),
           "covered_dbs_events": int(sum(finfo[f]["nevents_dbs"] or 0 for f in cov)),
           "covered_ntuple_events": int(sum(finfo[f]["ntuple_events_in_its_lumis"] for f in cov)),
           "ntuple_events_in_uncovered_files_lumis": int(sum(finfo[f]["ntuple_events_in_its_lumis"] for f in files if f not in cov)),
           "files": finfo}
    out[tag] = rec
    print(tag, {k: v for k, v in rec.items() if k not in ("files", "path")}, flush=True)
    for f, i in finfo.items():
        print("   ", f.split("/")[-1], {k: v for k, v in i.items()}, flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
