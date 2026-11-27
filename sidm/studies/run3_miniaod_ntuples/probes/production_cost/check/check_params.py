#!/usr/bin/env python3
"""Check of the cost measurement: print the definition-G parameters of miniAODDSAMuonTable as configured in two job configs
(confirms the frozen-window cost job really ran with the frozen values). Run in the G5 cmsenv from G5/verify."""
import sys
sys.dont_write_bytecode = True
for j in ("v_d_lean", "v_d_lean_frozen"):
    g = {}
    exec(open("cfg/job_%s_cfg.py" % j).read(), g)
    p = g["process"].miniAODDSAMuonTable
    print(j, p.windowDTx.value(), p.windowDTy.value(), p.windowCSCx.value(), p.windowCSCy.value(),
          p.cscCount.value(), p.writeAux.value(), p.extension.value(), p.name.value())
