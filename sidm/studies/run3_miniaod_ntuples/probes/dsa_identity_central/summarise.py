"""Flatten the compare_dsa.py JSON outputs into one CSV. Usage: python3 summarise.py results/c2_*.json > results_summary.csv"""
import sys, json, os
comps = ["aod_dsa", "mini_dsa", "mini_sdm_sa", "mini_sdm_p4", "mini_sdm_any"]
print("sample,variable,bin,n_rows," + ",".join(f"{c}_identity,{c}_frac,{c}_err_lo,{c}_err_hi,{c}_loose_only" for c in comps))
for fn in sys.argv[1:]:
    d = json.load(open(fn)); s = os.path.basename(fn).replace(".json", "").replace("c2_", "")
    for key in d["tally"]["mini_dsa"]:
        var, b = key.split("|", 1)
        row = [s, var.replace(",", ";"), b.replace(",", ";"), str(d["tally"]["mini_dsa"][key]["n"])]
        for c in comps:
            t = d["tally"][c].get(key)
            if t is None: row += [""] * 5; continue
            f, lo, hi = t["frac"]
            row += [str(t["identity"]), f"{f:.5f}", f"{lo:.5f}", f"{hi:.5f}", str(t["loose_only"])]
        print(",".join(row))
