#!/bin/bash
# Do the files DBS marks invalid (and the files of the INVALID dataset) still exist on storage?
# xrdfs stat through the global redirector on the first and last invalid LFN of each dataset, plus
# one valid LFN of the same dataset as positive control.  Usage: invalid_stat.sh OUT
export X509_USER_PROXY=${X509_USER_PROXY:-/uscms_data/d3/murtazas/x509_proxy.pem}
OUT=$1
python3 - "$OUT" <<'PY' > "$OUT/../logs/invalid_stat_lfns.txt"
import gzip, json, os, sys
out = sys.argv[1]
for it in json.load(open(os.path.join(out, "raw", "index.json"))):
    if it["role"] != "private":
        continue
    r = json.load(gzip.open(os.path.join(out, "raw", it["file"]), "rt"))
    inv = sorted(f["lfn"] for f in r["files"] if f["valid"] != 1 or r["status"] != "VALID")
    val = sorted(f["lfn"] for f in r["files"] if f["valid"] == 1 and r["status"] == "VALID")
    if inv:
        print("invalid", inv[0]); print("invalid", inv[-1])
        if val:
            print("valid_control", val[0])
PY
while read kind lfn; do
  res=$(timeout 60 xrdfs cms-xrd-global.cern.ch stat "$lfn" 2>&1 | grep -E "Size|Error|error|No such" | head -1 | tr -s ' ')
  echo "$kind $lfn :: $res"
done < "$OUT/../logs/invalid_stat_lfns.txt"
