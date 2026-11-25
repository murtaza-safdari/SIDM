import sys, uproot, numpy as np
h1, h2, ev = sys.argv[1:4]
k = lambda f: [tuple(x) for x in zip(*[uproot.open(f)["Events"][b].array(library="np").tolist() for b in ("run", "luminosityBlock", "event")])]
a, b, e = k(h1), k(h2), k(ev)
print(f"half 1 {len(a)} events, half 2 {len(b)}, sum {len(a) + len(b)}; distinct in the union {len(set(a) | set(b))};"
      f" in both halves {len(set(a) & set(b))}; evaluator {len(e)} (distinct {len(set(e))});"
      f" union == evaluator set: {set(a) | set(b) == set(e)}")
