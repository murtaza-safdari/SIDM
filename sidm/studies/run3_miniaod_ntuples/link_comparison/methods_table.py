#!/usr/bin/env python
"""Tables of the method comparison from the <TAG>_eval2.json files of methods_eval.py: per sample and method the agreement with the
hit-based reference, kept-near counts, generator truth (duplicates removed, distinct kept, surviving duplicates), the
2x2 overlaps with Ours, the identity check of the background pairs and the window controls.

usage: python -I methods_table.py EVAL_DIR pairs.json > results_r2.md      (exit 1 if a control fails)
"""
import glob, json, os, sys

SIGNAL = ["TP1", "TA1", "TB1", "TP2", "TA2"]
DEV = [("signal, five files", SIGNAL), ("TTALPto2Mu T1000", ["T1000"]), ("data 2024I", ["T24I"]), ("data 2022F", ["T22F"]),
       ("data 2023D", ["T23D"])]
BG = [("DY 2022", "DY22"), ("DY 2023", "DY23"), ("TTto2L2Nu 2022", "TT22"), ("QCD MuEnriched 50-80 2022", "QCD22")]
METHODS = ["ref", "Ours", "Wnoy", "Wcms", "D1", "D1dx", "D2_0.05", "D3", "D0"]
NAMES = {"ref": "hit-based (reference)", "Ours": "ours, scaled windows", "Wnoy": "ours, W-noy (development)",
         "Wcms": "ours, W-cms (development)", "D1": "arbitrated D1", "D1dx": "arbitrated D1-dx",
         "D2_0.05": "arbitrated D2(0.05)", "D3": "arbitrated D3", "D0": "stored matches D0 (rb3)"}


def summed(E, tags, v):
    s = {k: sum(E[t]["rows"][v][k] for t in tags) for k in ("same", "ref_rem_var_keeps", "ref_keeps_var_rem", "kept_near_var", "kept_near_ref")}
    s["n"] = sum(E[t]["n"] for t in tags)
    if all("truth" in E[t] for t in tags):
        for c in ("dup_n", "dup_removed", "dist_n", "dist_kept"):
            s["t_" + c] = sum(E[t]["truth"][v][c] for t in tags)
    return s


def pc(k, n):
    return f"{k:,} / {n:,} ({100.0 * k / n:.1f}%)" if n else f"{k} / 0"


def row(name, v, s):
    c = [name, NAMES[v], f"{s['n']:,}", f"{s['same']:,} ({100.0 * s['same'] / s['n']:.2f}%)" if s["n"] else "0",
         f"{s['ref_rem_var_keeps']:,}", f"{s['ref_keeps_var_rem']:,}", f"{s['kept_near_var']:,} / {s['kept_near_ref']:,}"]
    if "t_dup_n" in s:
        c += [pc(s["t_dup_removed"], s["t_dup_n"]), pc(s["t_dist_kept"], s["t_dist_n"]), f"{s['t_dup_n'] - s['t_dup_removed']:,}"]
    else:
        c += ["", "", ""]
    return "| " + " | ".join(c) + " |"


def main():
    d = sys.argv[1]
    E = {os.path.basename(f)[:-len("_eval2.json")]: json.load(open(f)) for f in glob.glob(os.path.join(d, "*_eval2.json"))}
    pairs = json.load(open(sys.argv[2]))
    ok = {t: e for t, e in E.items() if not e.get("dropped")}
    bgt = {s: sorted([t for t in ok if t.rsplit("_", 1)[0] == s], key=lambda x: int(x.rsplit("_", 1)[1])) for _, s in BG}
    fails = []
    hdr = ["sample", "method", "selected DSA muons", "same decision as the hit-based reference", "reference removes, method keeps",
           "reference keeps, method removes", "kept near a good PF muon: method / reference", "P(removed | duplicate)",
           "P(kept | distinct)", "surviving duplicates"]
    print("# Hit-based reference, our windows and the arbitrated-identity links\n")
    print("Object level, selected DSA muons (pt > 10 GeV, |eta| < 2.4, displaced ID, on both sides), cut all without the "
          "eta-phi veto; near = a good PF muon within dR < 0.4. Truth (truth_g3d.py conventions): duplicate = selected DSA "
          "muon matched (dR < 0.3, same charge) to the generated muon of a good PF muon; distinct = matched to a generated "
          "muon no good PF muon is matched to; surviving duplicates = duplicates the method keeps. The hit-based row gives "
          "the reference's own truth numbers.\n")
    for title, groups in (("## Test: Run 3 background simulation (not read with any of our definitions before)", [(n, bgt[s]) for n, s in BG] + [("background, four samples", sum(bgt.values(), []))]),
                          ("## Development: the frozen-test samples (studied before; W-noy and W-cms are development rows here)", DEV)):
        print(title + "\n")
        print("| " + " | ".join(hdr) + " |")
        print("|" + "---|" * len(hdr))
        for name, tags in groups:
            if not tags:
                print(f"| {name} | no pair evaluated |" + " |" * (len(hdr) - 2))
                continue
            for v in METHODS:
                print(row(name, v, summed(E, tags, v)))
        print()

    print("## Overlap of the removals with ours (scaled windows), selected DSA muons\n")
    print("| sample | method | both remove | only ours removes | only the method removes | neither |")
    print("|---|---|---|---|---|---|")
    for name, tags in [(n, bgt[s]) for n, s in BG] + DEV:
        for v in ["ref", "Wnoy", "Wcms", "D1", "D1dx", "D2_0.05", "D3"]:
            o = {k: sum(E[t]["overlap_with_Ours"][v][k] for t in tags) for k in ("both_remove", "only_Ours_removes", "only_variant_removes", "neither")}
            print(f"| {name} | {NAMES[v]} | {o['both_remove']:,} | {o['only_Ours_removes']:,} | {o['only_variant_removes']:,} | {o['neither']:,} |")

    print("\n## Background pairs: files and same-event identity check\n")
    print("| pair | LLPNanoAOD file | events | MiniAOD files | identity | events only in one file (job, LLPNanoAOD) | DSA rows | Muon rows | A12 selection differs |")
    print("|---|---|---|---|---|---|---|---|---|")
    for _, s in BG:
        for i, f in enumerate(pairs[s]["files"]):
            t = f"{s}_{i}"
            if t not in E:
                print(f"| {t} | {f['nano'].split('/')[-1]} | {f['nevents']:,} | {len(f['mini'])} | NOT EVALUATED | | | | |")
                fails.append(f"{t} not evaluated")
                continue
            I = E[t]["identity"]
            bad = [k for k, v in I.items() if k.startswith("A") and v and not k.startswith("A12")]
            if not I["pass"]:
                fails.append(f"{t} identity check failed ({', '.join(bad)}); pair dropped")
            print(f"| {t} | {f['nano'].split('/')[-1]} | {I['events']:,} | {len(f['mini'])} | {'pass' if I['pass'] else 'FAIL: ' + ', '.join(bad)} | "
                  f"{I['A2_events_only_job']}, {I['A2_events_only_nano']} | {I['dsa_rows']:,} | {I['muon_rows']:,} | {I['A12_dsa_selection_differs']} |")
        for sk in pairs[s]["skipped"]:
            print(f"| {s} skipped | {sk['nano'].split('/')[-1]} | | | {sk['why']} | | | | |")

    print("\n## Controls and links available, per pair\n")
    print("| pair | DSA rows | W-noy with y: slot values / decisions differing from ours | W-cms with y, no pull: differing from the fixed window | selected | without displaced PAT muon | nArb = 0 |")
    print("|---|---|---|---|---|---|---|")
    order = sum(bgt.values(), []) + [t for _, ts in DEV for t in ts]
    for t in order:
        i = E[t]["info"]
        c = (i["control_WnoyY_vs_Ours_slot_values_differ"], i["control_WnoyY_vs_Ours_decisions_differ"],
             i["control_WcmsY_vs_G_slot_values_differ"], i["control_WcmsY_vs_G_decisions_differ"])
        if any(c):
            fails.append(f"{t} window control {c}")
        print(f"| {t} | {i['dsa_rows']:,} | {c[0]} / {c[1]} | {c[2]} / {c[3]} | {E[t]['n']:,} | {E[t]['no_displaced_muon']:,} | {E[t]['nArb_zero_with_displaced']:,} |")
    if fails:
        print("\nCHECKS FAILED: " + "; ".join(fails))
        sys.exit(1)
    print("\nAll window controls hold (0 differences on every DSA row of every pair); every background pair passed the identity check.")


if __name__ == "__main__":
    main()
