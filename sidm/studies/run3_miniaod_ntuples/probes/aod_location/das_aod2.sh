source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1; export X509_USER_PROXY=/uscms_data/d3/murtazas/x509_proxy.pem
cat > /tmp/aodlist_$$.txt <<'LIST'
/Muon/Run2022C-27Jun2023-v1/AOD
/Muon/Run2022D-27Jun2023-v2/AOD
/Muon/Run2022E-27Jun2023-v1/AOD
/Muon/Run2022F-PromptReco-v1/AOD
/Muon/Run2022G-PromptReco-v1/AOD
/Muon0/Run2023B-PromptReco-v1/AOD
/Muon0/Run2023C-PromptReco-v1/AOD
/Muon0/Run2023C-PromptReco-v2/AOD
/Muon0/Run2023C-PromptReco-v3/AOD
/Muon0/Run2023C-PromptReco-v4/AOD
/Muon0/Run2023D-PromptReco-v1/AOD
/Muon0/Run2023D-PromptReco-v2/AOD
/Muon0/Run2024C-2024CDEReprocessing-v1/AOD
/Muon0/Run2024D-2024CDEReprocessing-v1/AOD
/Muon0/Run2024E-2024CDEReprocessing-v1/AOD
/Muon0/Run2024F-PromptReco-v1/AOD
/Muon0/Run2024G-PromptReco-v1/AOD
/Muon0/Run2024H-PromptReco-v1/AOD
/Muon0/Run2024I-PromptReco-v1/AOD
/Muon0/Run2024I-PromptReco-v2/AOD
LIST
python3 - /tmp/aodlist_$$.txt <<'PY'
import json, subprocess, sys
dss = [l.strip() for l in open(sys.argv[1]) if l.strip()]
for ds in dss:
    r = subprocess.run(["dasgoclient", "-query", f"site dataset={ds}", "-json"], capture_output=True, text=True, timeout=120)
    try:
        recs = json.loads(r.stdout)
    except Exception:
        print(ds, "PARSE-FAIL", r.stdout[:200], r.stderr[:200]); continue
    def pct(v):
        try: return float(str(v).rstrip("%"))
        except Exception: return 0.0
    disk, tape = [], []
    for rec in recs:
        for st in rec.get("site", []):
            k = (st.get("kind") or "").upper()
            (disk if k == "DISK" else tape if k == "TAPE" else []).append((st.get("name"), pct(st.get("replica_fraction"))))
    full = [n for n, f in disk if f >= 99.995]
    mx = max([f for n, f in disk], default=0.0)
    tp = max([f for n, f in tape], default=0.0)
    print(f"{ds:48s} disk sites {len(disk):2d}  complete disk copies {len(full)}  largest disk copy {mx:6.2f}%  tape copy {tp:6.2f}%")
PY
rm -f /tmp/aodlist_$$.txt
