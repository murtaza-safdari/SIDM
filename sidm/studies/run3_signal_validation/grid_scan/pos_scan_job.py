#!/usr/bin/env python3
"""One condor job of the position scan: per file, the lepton cuts and the bound-state rapidity of the LHE record by
the position of the event in its chunk.
usage: pos_scan_job.py PRODUCTION(v2|miniaod) ERA NAME[,NAME...] OUT.json COMMIT
Files are read over xrootd (three attempts; a file that cannot be read stops the job, and so does an event without four
outgoing leptons in the LHE record). The position of an event is its event number: every chunk numbers its events from
1, in the order of the gridpack's LHE file (README of the study, position test). One record per file:
  key, chan, mbs, mdp, ctau, file, j (chunk), n (events)
  ok      the event numbers are 1 to n, each once
  bins    per BIN positions (event numbers 1-20, 21-40, ...): [events, events whose four leptons pass the pT cut, the
          |eta| cut, both (kin), sum of |y| of the bound state, sum of y^2]; cuts and |y| as lhe_cuts.py takes them
"""
import json, os, re, sys, time
import awkward as ak, numpy as np, uproot

production, era, names, out, commit = sys.argv[1:6]
sys.argv = ["run3_lj_eff.py"]                       # its mode is read from the arguments at import
_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_DIR, ".."))
import run3_lj_eff as L  # pylint: disable=wrong-import-position
from lhe_cuts import ETA, PT  # pylint: disable=wrong-import-position

BIN = 20
BRANCHES = ["event", "LHEPart_pt", "LHEPart_eta", "LHEPart_pdgId", "LHEPart_status", "Generator_x1", "Generator_x2"]
stamp = open(os.path.join(_DIR, "TARBALL_COMMIT")).read().strip()
if stamp != commit:
    raise SystemExit(f"tarball built from {stamp}, submitted as {commit}")
if production not in ("v2", "miniaod"):
    raise SystemExit(f"production {production}")
L.PRODUCTION, L.ERA = production, era


def read(url):
    for attempt in range(3):
        try:
            return uproot.open(url)["Events"].arrays(BRANCHES)
        except Exception as e:  # pylint: disable=broad-except
            err = e
            time.sleep(20 * (attempt + 1))
    raise RuntimeError(f"{url}: {err}")


def scan(a, url):
    lep = (a.LHEPart_status == 1) & ((abs(a.LHEPart_pdgId) == 11) | (abs(a.LHEPart_pdgId) == 13))
    if not ak.all(ak.sum(lep, axis=1) == 4):
        raise SystemExit(f"{url}: an event without four outgoing leptons in the LHE record")
    pt = ak.to_numpy(ak.all(a.LHEPart_pt[lep] > PT, axis=1))
    eta = ak.to_numpy(ak.all(abs(a.LHEPart_eta[lep]) < ETA, axis=1))
    y = np.abs(np.log(ak.to_numpy(a.Generator_x1).astype(float) / ak.to_numpy(a.Generator_x2).astype(float))) / 2
    num = ak.to_numpy(a.event).astype(np.int64)
    n = len(num)
    ok = bool(np.array_equal(np.sort(num), np.arange(1, n + 1)))
    b = (num - 1) // BIN if ok else np.arange(n) // BIN          # a file with other event numbers is binned by its order and flagged
    nb = (n + BIN - 1) // BIN
    cols = [np.ones(n), pt, eta, pt & eta, y, y * y]
    sums = np.array([np.bincount(b, weights=np.asarray(c, float), minlength=nb) for c in cols]).T
    return dict(n=n, ok=ok, bins=[[int(r[0]), int(r[1]), int(r[2]), int(r[3]), round(float(r[4]), 6), round(float(r[5]), 6)] for r in sums])


rows = []
for name in names.split(","):
    t0 = time.time()
    m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
    urls = L.run3_files(name, 0)
    for u in urls:
        r = scan(read(u), u)
        r.update(production=production, era=era, key=L.r3_to_key(name)[0], name=name, chan=m[1], mbs=int(m[2]), mdp=float(m[3].replace("p", ".")),
                 ctau=float(m[4].replace("p", ".")), file=os.path.basename(u), j=int(re.search(r"_j(\d+)", u)[1]), code_commit=commit)
        rows.append(r)
    done = rows[-len(urls):]
    print(f"{name:52s} files {len(urls)} n {sum(r['n'] for r in done)} kin {sum(b[3] for r in done for b in r['bins'])} "
          f"other numbering {sum(not r['ok'] for r in done)} {time.time() - t0:.0f} s", flush=True)
json.dump(rows, open(out, "w"))
