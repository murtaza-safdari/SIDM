source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1; export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cat > /tmp/mclist_$$.txt <<'LIST'
/DYto2Mu_MLL-50to130_TuneCP5_13p6TeV_powhegMINNLO-pythia8-photos/Run3Summer22EEMiniAODv4-130X_mcRun3_2022_realistic_postEE_v6-v2/MINIAODSIM
/QCD_PT-80to120_MuEnrichedPt5_TuneCP5_13p6TeV_pythia8/Run3Summer22EEMiniAODv4-130X_mcRun3_2022_realistic_postEE_v6-v2/MINIAODSIM
/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v3/MINIAODSIM
/TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2_ext1-v2/MINIAODSIM
/Muon0/Run2024F-MINIv6NANOv15-v1/MINIAOD
/Muon/Run2022F-22Sep2023-v2/MINIAOD
LIST
python3 - /tmp/mclist_$$.txt <<'PY'
import json, subprocess, sys
def das(q):
    r = subprocess.run(["dasgoclient", "-query", q, "-json"], capture_output=True, text=True, timeout=180)
    return json.loads(r.stdout or "[]")
def pct(v):
    try: return float(str(v).rstrip("%"))
    except Exception: return 0.0
def summ(ds):
    for rec in das(f"summary dataset={ds}"):
        for s in rec.get("summary", []):
            return s.get("nevents"), s.get("file_size")
    return None, None
def sites(ds):
    disk, tape = [], []
    for rec in das(f"site dataset={ds}"):
        for st in rec.get("site", []):
            k = (st.get("kind") or "").upper()
            (disk if k == "DISK" else tape if k == "TAPE" else []).append(pct(st.get("replica_fraction")))
    return sum(f >= 99.995 for f in disk), max(disk, default=0.0), max(tape, default=0.0)
for child in [l.strip() for l in open(sys.argv[1]) if l.strip()]:
    par = [p["name"] for rec in das(f"parent dataset={child}") for p in rec.get("parent", [])]
    par = [p for p in par if p.endswith("AOD") or p.endswith("AODSIM")]
    if not par:
        print(child, "no AOD parent:", par); continue
    p = par[0]
    ne_c, sz_c = summ(child); ne_p, sz_p = summ(p)
    full, mx, tp = sites(p)
    ratio = (sz_p / ne_p) / (sz_c / ne_c) if all((ne_c, sz_c, ne_p, sz_p)) else float("nan")
    print(f"{p}\n    complete disk copies {full}, largest disk copy {mx:.1f}%, tape {tp:.1f}%;"
          f" kB/event AOD {sz_p/ne_p/1e3:.0f} vs MiniAOD {sz_c/ne_c/1e3:.0f} (x{ratio:.1f}); AOD size {sz_p/1e12:.1f} TB")
PY
rm -f /tmp/mclist_$$.txt
