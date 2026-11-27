# Is the NANO path made of Tasks (on-demand modules) or scheduled modules? (G5 inspection only)
import sys
sys.argv = ["x"]
exec(open("mcstd_cfg.py").read())
p = process
d = p.nanoSequenceMC.dumpPython()
print(d[:300])
print("Task in path dump:", "cms.Task" in p.nanoAOD_step.dumpPython() or "Task" in d[:2000])
seq = p.nanoAOD_step._seq
print(type(seq).__name__)
tasks = []
p.nanoAOD_step.visit(type("V", (), {"enter": lambda s, m: tasks.append(type(m).__name__), "leave": lambda s, m: None})())
from collections import Counter
print(Counter(tasks))
