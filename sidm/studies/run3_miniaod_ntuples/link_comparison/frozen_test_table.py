#!/usr/bin/env python
"""Tables of the arbitrated-identity link comparison from the <TAG>_eval.json files of frozen_test_eval.py, and the
oracle checks (D0 equal to the frozen diagnostic decision; notebook-08 numbers; the scaled-window rows of section 3
of the study README).

usage: python -I frozen_test_table.py EVAL_DIR > results.md
Exit status 1 if an oracle check fails.
"""
import json, os, sys

SIGNAL = ["TP1", "TA1", "TB1", "TP2", "TA2"]
SIM = SIGNAL + ["T1000"]
DATA = ["T24I", "T22F", "T23D"]
VARIANTS = ["Ours", "D0", "D1", "D1dx", "D2_0.05", "D2_0.1", "D2_0.2", "D2_0.3", "D2pp_0.1", "D3",
            "D2alt_0.05", "D2alt_0.1", "D2alt_0.2", "D2alt_0.3"]
NAMES = {"Ours": "Ours (scaled windows)", "D0": "D0 stored matches (rb3)", "D1": "D1 segment link", "D1dx": "D1-dx",
         "D2pp_0.1": "D1 or dR_pp < 0.1", "D3": "D3 (D1, our candidate set)"}
for x in ("0.05", "0.1", "0.2", "0.3"):
    NAMES[f"D2_{x}"] = f"D2({x})"
    NAMES[f"D2alt_{x}"] = f"D2({x}), alternative reference"
# section 3 of the study README (scaled windows): selected, same, ref removes/rebuilt keeps, ref keeps/rebuilt removes,
# kept near rebuilt, kept near ref
README_OURS = {"signal": (1547, 1537, 3, 7, 358, 362), "T1000": (3900, 3892, 7, 1, 279, 273),
               "T24I": (5101, 5092, 9, 0, 65, 62), "T22F": (28787, 28697, 76, 14, 386, 345),
               "T23D": (20405, 20361, 36, 8, 308, 292)}
README_TRUTH = {"signal": ((914, 911, 998), (488, 489, 524)), "T1000": ((2062, 2065, 2189), (1569, 1566, 1596))}


def load(d):
    return {t: json.load(open(os.path.join(d, f"{t}_eval.json"))) for t in SIM + DATA}


def summed(E, tags, v):
    keys = ["same", "ref_rem_var_keeps", "ref_keeps_var_rem", "kept_near_var", "kept_near_ref"]
    s = {k: sum(E[t]["rows"][v][k] for t in tags) for k in keys}
    s["n"] = sum(E[t]["n"] for t in tags)
    if all("truth" in E[t] for t in tags):
        for c in ("dup_n", "dup_removed", "dist_n", "dist_kept"):
            s["t_" + c] = sum(E[t]["truth"][v][c] for t in tags)
            s["tr_" + c] = sum(E[t]["truth"]["ref"][c] for t in tags)
    return s


def fmt(s):
    p = 100.0 * s["same"] / s["n"] if s["n"] else 0
    cells = [f"{s['n']:,}", f"{s['same']:,} ({p:.2f}%)", f"{s['ref_rem_var_keeps']:,}", f"{s['ref_keeps_var_rem']:,}",
             f"{s['kept_near_var']:,} / {s['kept_near_ref']:,}"]
    if "t_dup_n" in s:
        cells.append(f"{s['t_dup_removed']:,} / {s['t_dup_n']:,} (ref {s['tr_dup_removed']:,})")
        cells.append(f"{s['t_dist_kept']:,} / {s['t_dist_n']:,} (ref {s['tr_dist_kept']:,})")
    else:
        cells += ["", ""]
    return cells


def main():
    E = load(sys.argv[1])
    fails = []
    groups = [("signal, five files", SIGNAL)] + [(t, [t]) for t in SIGNAL] + [("T1000", ["T1000"])] + \
             [(t, [t]) for t in DATA] + [("data, three samples", DATA)]
    print("# Arbitrated-identity links against the rebuilt cross-cleaning, frozen-test samples\n")
    print("Object level, selected DSA muons (pt > 10 GeV, |eta| < 2.4, displaced ID, on both sides), cut all without "
          "the eta-phi veto; 'near' = a good PF muon within dR < 0.4. Truth (simulation): duplicates removed / "
          "duplicates, distinct kept / distinct, reference in brackets.\n")
    hdr = ["sample", "variant", "selected", "same decision as reference", "ref removes, variant keeps",
           "ref keeps, variant removes", "kept near a good PF muon: variant / ref", "P(removed | duplicate)",
           "P(kept | distinct)"]
    print("| " + " | ".join(hdr) + " |")
    print("|" + "---|" * len(hdr))
    for gname, tags in groups:
        for v in VARIANTS:
            print("| " + " | ".join([gname, NAMES[v]] + fmt(summed(E, tags, v))) + " |")

    # 2x2 overlaps with Ours
    print("\n## Overlap of the removals with Ours (selected DSA muons)\n")
    print("| sample | variant | both remove | only Ours removes | only the variant removes | neither |")
    print("|---|---|---|---|---|---|")
    for gname, tags in [(t, [t]) for t in SIM + DATA] + [("signal, five files", SIGNAL), ("data, three samples", DATA)]:
        for v in ["D0", "D1", "D1dx", "D2_0.05", "D2_0.1", "D2_0.2", "D2_0.3", "D2pp_0.1", "D3"]:
            o = {k: sum(E[t]["overlap_with_Ours"][v][k] for t in tags) for k in
                 ("both_remove", "only_Ours_removes", "only_variant_removes", "neither")}
            print(f"| {gname} | {NAMES[v]} | {o['both_remove']:,} | {o['only_Ours_removes']:,} | "
                  f"{o['only_variant_removes']:,} | {o['neither']:,} |")

    print("\n## Links available (selected DSA muons)\n")
    print("| sample | selected | no displaced PAT muon | with one, nArb = 0 | reference: innermost own hit | innermost "
          "arbitrated segment | none | alternative: stored standalone extra |")
    print("|---|---|---|---|---|---|---|---|")
    for t in SIM + DATA:
        r, ra = E[t]["ref_rung"], E[t]["ref_rung_alt"]
        print(f"| {t} | {E[t]['n']:,} | {E[t]['no_displaced_muon']:,} | {E[t]['nArb_zero_with_displaced']:,} | "
              f"{r['1']:,} | {r['2']:,} | {r['0']:,} | {ra['3']:,} |")

    # oracle
    print("\n## Oracle checks\n")
    for t in SIM + DATA:
        i = E[t]["info"]
        ok = (i["D0_keep_differs_all_rows"] == 0 and i["events_diag_not_in_job"] == 0 and i["events_dsa_count_differs"] == 0
              and i["dsa_rows_job_vs_diag_not_identical"] == 0 and not any(i["rb3_column_rows_differing"].values()))
        if not ok:
            fails.append(f"{t}: D0 or rb3 inputs differ from the frozen diag")
        print(f"- {t}: events {i['events_common']:,} joined (frozen diag {i['events_Gd']:,}, not in this job "
              f"{i['events_diag_not_in_job']}), DSA rows {i['dsa_rows']:,}, rb3 input rows differing "
              f"{sum(i['rb3_column_rows_differing'].values())}, D0 decisions differing {i['D0_keep_differs_all_rows']} "
              f"(all rows), {i['D0_keep_differs_selected']} (selected): {'OK' if ok else 'FAIL'}")
    s = summed(E, SIGNAL, "D0")
    d = summed(E, DATA, "D0")
    ok = (s["same"], s["n"]) == (1395, 1547) and (d["kept_near_var"], d["kept_near_ref"]) == (1589, 699)
    fails += [] if ok else ["notebook-08 numbers"]
    print(f"- D0, notebook 08: signal {s['same']:,} of {s['n']:,} (recorded 1,395 of 1,547); data kept near "
          f"{d['kept_near_var']:,} against {d['kept_near_ref']:,} (recorded 1,589 against 699): {'OK' if ok else 'FAIL'}")
    for g, tags in (("signal", SIGNAL), ("T1000", ["T1000"]), ("T24I", ["T24I"]), ("T22F", ["T22F"]), ("T23D", ["T23D"])):
        s = summed(E, tags, "Ours")
        got = (s["n"], s["same"], s["ref_rem_var_keeps"], s["ref_keeps_var_rem"], s["kept_near_var"], s["kept_near_ref"])
        ok = got == README_OURS[g]
        if g in README_TRUTH:
            gt = ((s["t_dup_removed"], s["tr_dup_removed"], s["t_dup_n"]), (s["t_dist_kept"], s["tr_dist_kept"], s["t_dist_n"]))
            ok = ok and gt == README_TRUTH[g]
            got = (got, gt)
        fails += [] if ok else [f"Ours {g}"]
        print(f"- Ours, README section 3, {g}: {got}: {'OK' if ok else 'FAIL'}")
    if fails:
        print("\nORACLE FAILED: " + "; ".join(fails))
        sys.exit(1)


if __name__ == "__main__":
    main()
