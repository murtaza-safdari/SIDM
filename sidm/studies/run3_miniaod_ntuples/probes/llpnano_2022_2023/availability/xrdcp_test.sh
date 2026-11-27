#!/bin/bash
# Whole-file copies to /dev/null through the global redirector; one at a time.
# Usage: xrdcp_test.sh <bytes> <lfn> [<bytes> <lfn> ...]   prints lfn, bytes, seconds, MB/s (1 MB = 1e6 B)
export X509_USER_PROXY=${X509_USER_PROXY:-/uscms_data/d3/murtazas/x509_proxy.pem}
while [ $# -ge 2 ]; do
  b=$1; f=$2; shift 2
  loc=$(timeout 60 xrdfs cms-xrd-global.cern.ch locate -h "$f" 2>&1 | tr '\n' ' ')
  t0=$(date +%s.%N)
  timeout 1800 xrdcp -s -f "root://cms-xrd-global.cern.ch/$f" /dev/null; rc=$?
  t1=$(date +%s.%N)
  python3 -c "import sys; b=int('$b'); dt=$t1-$t0; print('$f', b, round(dt,2), round(b/1e6/dt,2), 'rc=$rc', 'locate: $loc')"
done
