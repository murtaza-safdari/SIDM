# Print the path structure of a cmsDriver NANO configuration (G5 inspection only).
import sys
sys.argv = ["x"]
exec(open(sys.argv[0] if False else "mcstd_cfg.py").read())
p = process
print("paths", list(p.paths_().keys()), "endpaths", list(p.endpaths_().keys()))
print("nanoAOD_step:", str(p.nanoAOD_step)[:400])
for lab in ("genWeightsTable", "lheInfoTable", "genTable", "triggerObjectTable", "muonTable"):
    if hasattr(p, lab):
        print(lab, getattr(p, lab).type_())
# which modules sit directly on the path (scheduled) vs only in tasks
from FWCore.ParameterSet.Mixins import _Labelable
mods = set()
class V:
    def enter(self, m):
        if hasattr(m, "label_") and isinstance(m, (type(p.genWeightsTable).__mro__[1],)):
            pass
    def leave(self, m): pass
names = p.nanoAOD_step.moduleNames()
print("modules reachable from nanoAOD_step:", len(names))
sched = []
p.nanoAOD_step.visit(type("V", (), {"enter": lambda s, m: sched.append(m.label_()) if hasattr(m, "label_") and type(m).__name__ in ("EDProducer", "EDFilter", "EDAnalyzer") else None, "leave": lambda s, m: None})())
print("visited (incl. tasks):", len(sched))
