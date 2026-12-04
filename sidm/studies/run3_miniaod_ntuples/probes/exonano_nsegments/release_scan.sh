#!/bin/bash
# release_scan.sh [OUTDIR]
# Which CMSSW releases carry DSAMuonTableProducer, and what the two counters of its getSegments count.
# Walks every release and patch-release directory of series 15 and later on cvmfs (cms/cmssw and cms/cmssw-patch),
# in every architecture, and reads cms-sw/cmssw master from raw.githubusercontent.com. For each release that has
# PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc it prints the md5 of the file, the two subdetector tests of
# DSAMuonTableProducer::getSegments (the condition and the counter it increments, parsed across line breaks) and the
# architectures. A control line applies fix/DSAMuonTableProducer_nCSCSegments.patch to the CMSSW_16_0_10 file and
# parses the result. Writes OUTDIR/results/release_scan.txt (OUTDIR defaults to $OUT, then to the probe output area).
OUTDIR=${1:-${OUT:-/uscms_data/d3/murtazas/miniaod_probe/probe_outputs/exonano_nsegments}}
HERE=$(cd $(dirname $0) && pwd)
mkdir -p $OUTDIR/results; F=$OUTDIR/results/release_scan.txt
SRC=PhysicsTools/NanoAOD/plugins/DSAMuonTableProducer.cc
CV=/cvmfs/cms.cern.ch
MASTER=https://raw.githubusercontent.com/cms-sw/cmssw/master/$SRC
# the "if (id.subdetId() == MuonSubdetId::X) counter++;" statements of getSegments, as "counter counts X; ..."
tests(){ awk '/DSAMuonTableProducer::getSegments/{f=1} f{print} f&&/^}/{exit}' "$1" | tr '\n' ' ' | tr -s ' ' |
  grep -oE 'if \(id\.subdetId\(\) == MuonSubdetId::[A-Za-z]+\) [A-Za-z]+\+\+;' |
  sed -E 's/^if \(id\.subdetId\(\) == MuonSubdetId::([A-Za-z]+)\) ([A-Za-z]+)\+\+;$/\2 counts \1/' |
  paste -sd';' - | sed 's/;/; /g'; }
verdict(){ case "$1" in "nHitsDT counts DT; nHitsCSC counts DT") echo BUG;;
  "nHitsDT counts DT; nHitsCSC counts CSC") echo OK;; *) echo UNPARSED;; esac; }
LIST=$(mktemp); TMP=$(mktemp); PATCHED=$(mktemp)
NDIRS=0
for d in $CV/*/cms/cmssw/CMSSW_1[5-9]_* $CV/*/cms/cmssw/CMSSW_[2-9][0-9]_* \
         $CV/*/cms/cmssw-patch/CMSSW_1[5-9]_* $CV/*/cms/cmssw-patch/CMSSW_[2-9][0-9]_*; do
  [ -d "$d" ] || continue; NDIRS=$((NDIRS + 1))
  f=$d/src/$SRC; [ -f "$f" ] || continue
  a=${d#$CV/}; t=$(tests "$f")
  echo "${d##*/}|$(md5sum < "$f" | cut -c1-12)|$t|$(verdict "$t")|${a%%/*}"
done > $LIST
{
echo "# DSAMuonTableProducer::getSegments: what its two counters count, in every CMSSW release on cvmfs that has"
echo "# $SRC, and on cms-sw/cmssw master; scanned $(date -u +%Y-%m-%dT%H:%MZ)"
echo "# walked: $CV/<every architecture>/cms/{cmssw,cmssw-patch}/CMSSW_<series 15 or later>_*,"
echo "# $NDIRS release directories, patch releases included;"
echo "# the file is in $(cut -d'|' -f1 $LIST | sort -u | wc -l) releases ($(wc -l < $LIST) architecture directories)"
echo "# columns: release | md5 of the file (first 12 characters) | the two counters | verdict | architectures"
echo "# (within a release, different md5s or counters across architectures would be joined with '/')"
echo
# one line per release
sort -t'|' -k1,1V -k5,5 $LIST | awk -F'|' -v OFS=' | ' '
  $1 != r { if (r != "") print r, m, t, v, a; r = $1; m = $2; t = $3; v = $4; a = $5; next }
  { a = a " " $5; if ($2 != m) m = m "/" $2; if ($3 != t) { t = t "/" $3; v = v "/" $4 } }
  END { if (r != "") print r, m, t, v, a }'
if curl -sfL "$MASTER" -o $TMP; then
  t=$(tests $TMP)
  echo "cms-sw/cmssw master $(git ls-remote https://github.com/cms-sw/cmssw refs/heads/master 2>/dev/null | cut -c1-12) (read $(date -u +%Y-%m-%dT%H:%MZ)) | $(md5sum < $TMP | cut -c1-12) | $t | $(verdict "$t") | -"
else echo "cms-sw/cmssw master: fetch failed ($MASTER)"; fi
R16=$CV/el8_amd64_gcc13/cms/cmssw/CMSSW_16_0_10/src/$SRC
if patch -s -o $PATCHED $R16 < $HERE/fix/DSAMuonTableProducer_nCSCSegments.patch > /dev/null 2>&1; then
  t=$(tests $PATCHED)
  echo "control: CMSSW_16_0_10 with fix/DSAMuonTableProducer_nCSCSegments.patch | $(md5sum < $PATCHED | cut -c1-12) | $t | $(verdict "$t") | -"
else echo "control: the patch did not apply to $R16"; fi
} > $F
rm -f $LIST $TMP $PATCHED
cat $F
