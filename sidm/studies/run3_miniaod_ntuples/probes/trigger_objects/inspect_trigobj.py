"""The events where an old TrigObj row is not found unchanged in the new table, or where the rows of a path are
fewer than its HLT objects in MiniAOD: their old and new rows. usage: inspect_trigobj.py OLD_DIR NEW_DIR JSON_DIR NAME"""
import sys, json, collections
import uproot, awkward as ak
from trigger_paths import PATHS, FIRST_BIT
od, nd, jd, name = sys.argv[1:5]
fo = uproot.open(f"{od}/{name}_production_ws20.root")["Events"]
fn = uproot.open(f"{nd}/{name}_production_ws20.root")["Events"]
cols = ["TrigObj_id", "TrigObj_pt", "TrigObj_eta", "TrigObj_phi", "TrigObj_filterBits"]
O = fo.arrays(cols); N = fn.arrays(cols); ev = fn.arrays(["run", "luminosityBlock", "event"], library="np")
counts = json.load(open(f"{jd}/{name}.json"))
for i in range(fo.num_entries):
    orows = list(zip(*[ak.to_list(O[c][i]) for c in cols])); nrows = list(zip(*[ak.to_list(N[c][i]) for c in cols]))
    rest = collections.Counter(nrows); lost = []
    for r in orows:
        if rest[r] > 0: rest[r] -= 1
        else: lost.append(r)
    key = "%d:%d:%d" % (ev["run"][i], ev["luminosityBlock"][i], ev["event"][i])
    short = [p for k, p in enumerate(PATHS)
             if sum(1 for r in nrows if r[0] == 13 and (r[4] >> (FIRST_BIT + k)) & 1) < counts[key][p][1]]
    if lost or short:
        print(f"event {key}: old rows changed {len(lost)}; paths with fewer rows than objects {short}")
        for r in lost: print("   old  ", r)
        for r in rest.elements(): print("   added", r, "bits>=32:", r[4] >> 32, "bits<32:", r[4] & 0xFFFFFFFF)
