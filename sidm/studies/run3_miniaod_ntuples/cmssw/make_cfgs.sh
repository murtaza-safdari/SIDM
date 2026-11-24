#!/bin/bash
# Writes the two configurations (no execution), inside el8, after setup.sh:
#   aod_cfg.py   PAT,NANO:@EXO from AODSIM, central EXO tables and the MiniAOD-able tables side by side
#   mini_cfg.py  NANO:@EXO from MiniAODSIM, AOD-only EXO tables removed, the MiniAOD-able tables added
# usage: bash make_cfgs.sh <aod_input> <miniaod_input> <out_dir> [nevents]
set -e
AOD=$1; MINI=$2; OUT=$3; N=${4:--1}
W=${W:-/uscms_data/d3/murtazas/miniaod_proto}
export SCRAM_ARCH=el8_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $W/CMSSW_16_0_10/src && eval "$(scram runtime -sh)"
mkdir -p $OUT && cd $OUT
COMMON="--scenario pp --mc --era Run3_2024 --conditions 150X_mcRun3_2024_realistic_v2 --nThreads 4 -n $N --no_exec"
cmsDriver.py aod --step PAT,NANO:@EXO --datatier NANOAODSIM --eventcontent NANOAODSIM $COMMON \
  --filein file:$AOD --fileout file:aod_nano.root --python_filename aod_cfg.py
cmsDriver.py mini --step NANO:@EXO --datatier NANOAODSIM --eventcontent NANOAODSIM $COMMON \
  --filein file:$MINI --fileout file:mini_nano.root --python_filename mini_cfg.py
# inserted after the EXO customisation (cmsDriver puts --customise functions before it) and before the early-deletion
# setup, which must see the consumers of our tables
python3 - <<'PYEOF'
imp = "from SIDMNano.MiniAODDSA.miniaod_dsa_cff import add_miniaod_dsa_tables, remove_aod_only_tables\n"
for cfg, extra in (("aod_cfg.py", ""), ("mini_cfg.py", "process = remove_aod_only_tables(process)\n")):
    text = open(cfg).read()
    anchor = "# Add early deletion"
    assert text.count(anchor) == 1
    text = text.replace(anchor, imp + "process = add_miniaod_dsa_tables(process)\n" + extra + anchor)
    open(cfg, "w").write(text)
PYEOF
