#!/usr/bin/env python
"""Tables of the event selection on the 18 background pairs with two sets of cross-cleaning columns (the reference's and
ours, scaled windows), from the runs of jobs/bg_selection/run_bg_selection.sh: raw events per channel and cutflow row,
lepton jets by content, and every event whose selection differs, with the DSA muons whose cross-cleaning decision
differs (cut 'all' of g_vs_ref.decide on the columns of the processed files) and their truth class from the per-muon
tables.

Checks (exit 1 if one fails): every log has RESULT: OK; the two runs of a sample read the same number of events, the
same columns apart from the alias sources, and printed the same warnings.

usage: python -I bg_selection_table.py --runs OUT --files FILES --muons MUONS_DIR --csv OUT.csv --md OUT.md
  --runs: OUT of run_bg_selection.sh; --files: the files of bg_selection_files.py; --muons: <pair>_muons_final.parquet.
Absolute paths in the printed command lines are replaced by <RUNS>, <FILES>, <RUNNER>.
"""
import argparse, glob, io, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frozen_test", "tools"))
import numpy as np, awkward as ak, pandas as pd
import g_vs_ref as gv

SAMPLES = ["DY22", "DY23", "TT22", "QCD22"]
PRESETS = {"ref_pix": "reference", "g_pix": "ours"}
CHANNELS = ["base", "4mu", "2mu2e", "base_sr", "4mu_sr", "2mu2e_sr"]
TRUTH = {0: "duplicate", 1: "distinct", -1: "unmatched"}
NOMATCH = {0: "all partners matched", 1: "no-match", 2: "mixed", 3: "partner beyond the first five"}
CSV = []


def out(item, sample, sel, bin_, quantity, num, den, value):
    CSV.append(dict(part="C", item=item, sample=sample, selection=sel, bin=str(bin_), quantity=quantity, numerator=num,
                    denominator=den, value=value, low=np.nan, high=np.nan, upper95=np.nan))


def cutflow(path):
    """{channel: [(row, raw)]}"""
    res, ch = {}, None
    for l in open(path):
        if l.startswith("== "):
            ch = l[3:].strip(); res[ch] = []
        elif l.strip():
            m = re.match(r"\s+(.*?)\s+raw (\d+)\s*$", l)
            res[ch].append((m.group(1), int(m.group(2))))
    return res


def lj_class(pf, dsa):
    return "PF only" if pf > 0 and dsa == 0 else "PF and DSA" if pf > 0 and dsa > 0 else "DSA only" if dsa > 0 else "no muon"


def main():
    ap = argparse.ArgumentParser()
    for x in ("--runs", "--files", "--muons", "--csv", "--md"):
        ap.add_argument(x, required=True)
    a = ap.parse_args()
    buf = io.StringIO(); so, sys.stdout = sys.stdout, buf
    print("# Event selection on the background pairs with two sets of cross-cleaning columns\n")
    print("The 18 background pairs (DY22, DY23, TT22, QCD22) through the SidmProcessor twice: once with the reference's "
          "cross-cleaning columns (the LLPNanoAOD file of the pair, matched to our DSA muons) and once with ours (the scaled "
          "windows). Both runs read our ntuple, the same events and objects; they differ in the 13 DSA cross-cleaning columns "
          "and the PF-muon outer directions only. Simulation only. Counts are raw events (no weights).\n")
    bi = json.load(open(os.path.join(a.files, "build_info.json")))["summary"]
    m_, t_ = bi["match"], bi["totals"]
    print(f"Files (bg_selection_files.py, its build_info.json): {bi['pairs']} pairs; of {m_['dsa_rows']:,} DSA muons of ours "
          f"{m_['dsa_unmatched']} have no reference DSA muon on run:lumi:event and pT, eta, phi ({m_['dsa_ambiguous']} with more "
          f"than one candidate), {m_['events_not_in_reference']} events are missing in the reference, and in "
          f"{m_['events_pf_rows_differ']} events the PF muons are not the same rows. Per-muon decisions computed from the files "
          f"equal those of the per-muon tables on all {t_['muons']:,} muons (differ: reference {t_['differ_ref']}, ours "
          f"{t_['differ_Ours']}); truth duplicates removed: ours {t_['dup_removed_Ours_file']:,}, reference "
          f"{t_['dup_removed_ref_file']:,} of {t_['duplicates']:,}.\n")
    for k in ("dsa_rows", "dsa_unmatched", "dsa_ambiguous", "events_not_in_reference", "events_pf_rows_differ"):
        out("files", "all", "", "", k, m_[k], "", m_[k])
    for k, v in t_.items():
        out("files", "all", "", "", k, v, "", v)
    # checks and commands
    logs, ent, cols, warn = {}, {}, {}, {}
    for s in SAMPLES:
        for p in PRESETS:
            f = os.path.join(a.runs, f"{s}_{p}")
            L = open(f + ".log").read()
            if "RESULT: OK" not in L:
                sys.exit(f"{s} {p}: no RESULT: OK")
            cj = json.load(open(f + "_columns.json"))
            ent[(s, p)], cols[(s, p)] = cj["entries"], set(cj["columns"]) - {src for _, src in cj["aliases"]}
            warn[(s, p)] = sorted({l for l in L.splitlines() if "Warning" in l})
        if ent[(s, "ref_pix")] != ent[(s, "g_pix")]:
            sys.exit(f"{s}: the two runs read {ent[(s, 'ref_pix')]} and {ent[(s, 'g_pix')]} events")
        if cols[(s, "ref_pix")] != cols[(s, "g_pix")]:
            sys.exit(f"{s}: the two runs read different columns apart from the alias sources")
        if warn[(s, "ref_pix")] != warn[(s, "g_pix")]:
            sys.exit(f"{s}: the two runs printed different warnings")
    nev = ", ".join(f"{s} {ent[(s, 'ref_pix')]:,}" for s in SAMPLES)
    print(f"Checks: all 8 logs end with RESULT: OK; per sample the two runs read the same number of events ({nev}), "
          "the same columns apart from the alias sources, and printed the same warnings:\n")
    for w in warn[("DY22", "ref_pix")]:
        print(f"- `{re.sub(r'/[^ ]*/site-packages/', '<site-packages>/', w.strip())[:200]}`")
    print()
    print("Command lines (`run_bg_selection.sh`; <RUNNER> is `jobs/bg_selection/audit_bg.py`, <FILES> the output of "
          "`bg_selection_files.py`, <RUNS> the output directory):\n")
    runner = os.path.join(HERE, "jobs", "bg_selection", "audit_bg.py")
    print("```")
    for l in open(os.path.join(a.runs, "commands.txt")):
        l = l.strip()
        for path, tag in ((os.path.abspath(a.runs), "<RUNS>"), (os.path.abspath(a.files), "<FILES>")):
            l = l.replace(path + "/", tag + "/")
        l = re.sub(r"\S*/audit_bg\.py", "<RUNNER>", l)
        print(l)
    print("```\n")

    # cutflows
    CF = {(s, p): cutflow(os.path.join(a.runs, f"{s}_{p}_cutflow.txt")) for s in SAMPLES for p in PRESETS}
    print("## Raw events per channel (last cutflow row), reference / ours\n")
    print("| channel | " + " | ".join(SAMPLES) + " | sum |")
    print("|---|" + "---|" * (len(SAMPLES) + 1))
    for ch in CHANNELS:
        cells, tot = [], [0, 0]
        for s in SAMPLES:
            r, g = CF[(s, "ref_pix")][ch][-1][1], CF[(s, "g_pix")][ch][-1][1]
            tot[0] += r; tot[1] += g
            cells.append(f"{r:,} / {g:,}")
            out("events", s, ch, "", "reference", r, ent[(s, "ref_pix")], r)
            out("events", s, ch, "", "ours", g, ent[(s, "g_pix")], g)
        out("events", "sum", ch, "", "reference", tot[0], "", tot[0]); out("events", "sum", ch, "", "ours", tot[1], "", tot[1])
        print(f"| {ch} | " + " | ".join(cells) + f" | {tot[0]:,} / {tot[1]:,} |")
    print()
    print("## Cutflows, summed over the four samples, reference / ours (rows where the two differ in bold)\n")
    for ch in CHANNELS:
        rows = [c for c, _ in CF[(SAMPLES[0], "ref_pix")][ch]]
        print(f"{ch}:\n")
        print("| row | reference | ours |")
        print("|---|---|---|")
        for i, row in enumerate(rows):
            r = sum(CF[(s, "ref_pix")][ch][i][1] for s in SAMPLES)
            g = sum(CF[(s, "g_pix")][ch][i][1] for s in SAMPLES)
            if any(CF[(s, p)][ch][i][0] != row for s in SAMPLES for p in PRESETS):
                sys.exit(f"{ch}: cutflow rows differ between runs")
            b = "**" if r != g else ""
            print(f"| {b}{row}{b} | {r:,} | {g:,} |")
            out("cutflow", "sum", ch, i, f"{row}|reference", r, "", r); out("cutflow", "sum", ch, i, f"{row}|ours", g, "", g)
        print()

    # events and lepton jets
    EV = {}
    for s in SAMPLES:
        for p in PRESETS:
            e = pd.read_parquet(os.path.join(a.runs, f"{s}_{p}_events.parquet"))
            e["sample"] = s
            EV[(s, p)] = e
    for s in SAMPLES:
        for p in PRESETS:
            for ch in CHANNELS:
                n = int((EV[(s, p)].channel == ch).sum())
                if n != CF[(s, p)][ch][-1][1]:
                    sys.exit(f"{s} {p} {ch}: {n} listed events against {CF[(s, p)][ch][-1][1]} in the cutflow")
    print("## Lepton jets of the selected events by content, reference / ours\n")
    print("Muon content of every lepton jet of the selected events (no muon: electrons or photons only). Summed over the "
          "four samples. The event lists agree with the last cutflow row of every run.\n")
    print("| channel | events | lepton jets | PF only | PF and DSA | DSA only | no muon |")
    print("|---|---|---|---|---|---|---|")
    for ch in CHANNELS:
        cells = {}
        for p in PRESETS:
            e = pd.concat([EV[(s, p)][EV[(s, p)].channel == ch] for s in SAMPLES])
            c = {k: 0 for k in ("PF only", "PF and DSA", "DSA only", "no muon")}
            for pf, ds in zip(e.lj_pfMu_n, e.lj_dsaMu_n):
                for x, y in zip(pf, ds):
                    c[lj_class(x, y)] += 1
            cells[p] = (len(e), sum(c.values()), c)
            for k, v in c.items():
                out("lepton_jets", "sum", ch, k, PRESETS[p], v, sum(c.values()), v)
        r, g = cells["ref_pix"], cells["g_pix"]
        print(f"| {ch} | {r[0]:,} / {g[0]:,} | {r[1]:,} / {g[1]:,} | " + " | ".join(f"{r[2][k]:,} / {g[2][k]:,}" for k in r[2]) + " |")
    print()

    # differing events
    print("## Events whose selection differs\n")
    rows = []
    for s in SAMPLES:
        key = lambda e: set(zip(e.run, e.lumi, e.event))
        for ch in CHANNELS:
            R = key(EV[(s, "ref_pix")][EV[(s, "ref_pix")].channel == ch]); G = key(EV[(s, "g_pix")][EV[(s, "g_pix")].channel == ch])
            for k in sorted(R ^ G):
                rows.append(dict(sample=s, channel=ch, run=k[0], lumi=k[1], event=k[2], move="reference only (ours loses it)" if k in R else "ours only (ours gains it)"))
    D = pd.DataFrame(rows)
    out("differing_events", "sum", "all channels", "", "event_channel_pairs", len(D), "", len(D))
    if len(D) == 0:
        print("None: in every channel the two runs select the same events.\n")
    else:
        # per-DSA decisions in the differing events
        files = sorted(glob.glob(os.path.join(a.files, "*.root")))
        dec = []
        for f in files:
            pair = os.path.basename(f)[:-5]
            if pair.rsplit("_", 1)[0] not in set(D["sample"]):
                continue
            r_ = gv.load([f], "DSAMuonMA", "ref_", "MuonMA", ("refOuterEta", "refOuterPhi"))
            g_ = gv.load([f], "DSAMuonMA", "G_", "MuonMA", ("gOuterEta", "gOuterPhi"))
            kr, kg = gv.decide(r_), gv.decide(g_)
            want = set(zip(D.run, D.lumi, D.event))
            for e in range(len(r_)):
                k = (int(r_.run[e]), int(r_.luminosityBlock[e]), int(r_.event[e]))
                if k not in want:
                    continue
                for i in range(len(r_.DSAMuon_pt[e])):
                    a1, a2 = bool(kr["keep_nv"][e][i]), bool(kg["keep_nv"][e][i])
                    if a1 != a2:
                        dec.append(dict(pair=pair, run=k[0], lumi=k[1], event=k[2], idx=i, pt=float(r_.DSAMuon_pt[e][i]), eta=float(r_.DSAMuon_eta[e][i]),
                                        selected=bool(kr["sel"][e][i]), keep_ref=a1, keep_ours=a2))
        X = pd.DataFrame(dec, columns=["pair", "run", "lumi", "event", "idx", "pt", "eta", "selected", "keep_ref", "keep_ours"])
        mt = pd.concat([pd.read_parquet(f) for f in glob.glob(os.path.join(a.muons, "*_muons_final.parquet"))
                        if os.path.basename(f).split("_")[0] in SAMPLES], ignore_index=True)
        X = X.merge(mt[["tag", "run", "lumi", "event", "idx", "truth", "nomatch_class"]].rename(columns={"tag": "pair"}),
                    on=["pair", "run", "lumi", "event", "idx"], how="left")
        lj = {}
        for (s, p), e in EV.items():
            for _, r in e.iterrows():
                lj[(s, p, r.channel, r.run, r.lumi, r.event)] = " ".join(f"({x},{y})" for x, y in zip(r.lj_pfMu_n, r.lj_dsaMu_n))
        print("Every (event, channel) whose selection differs. DSA muons whose decision differs: index, pT [GeV], eta, the "
              "decision of each (ref / ours: keep or remove), truth class of the per-muon tables (duplicate, distinct, unmatched; "
              "for a duplicate its no-match class). Lepton jets: (PF muons, DSA muons) per lepton jet in each run (— not "
              "selected).\n")
        print("| sample | channel | run:lumi:event | moves | DSA muons whose decision differs | lepton jets, reference | lepton jets, ours |")
        print("|---|---|---|---|---|---|---|")
        cause = {}
        for _, r in D.iterrows():
            x = X[(X.run == r.run) & (X.lumi == r.lumi) & (X.event == r.event)]
            ds = []
            for _, m in x.iterrows():
                t = "not in the per-muon tables" if pd.isna(m.truth) else TRUTH[int(m.truth)] + (f" ({NOMATCH[int(m.nomatch_class)]})" if int(m.truth) == 0 else "")
                ds.append(f"{m.idx}: {m.pt:.1f}, {m.eta:.2f}, {'keep' if m.keep_ref else 'remove'} / {'keep' if m.keep_ours else 'remove'}, {t}")
            c = "; ".join(ds) if ds else "none (no DSA decision differs)"
            key_c = ("no DSA decision differs" if not ds else
                     ", ".join(sorted({("ours removes" if not m.keep_ours else "ours keeps") + " a muon " +
                                       ("not in the per-muon tables" if pd.isna(m.truth) else "labelled " + TRUTH[int(m.truth)])
                                       for _, m in x.iterrows()})))
            cause[(r.channel, r.move, key_c)] = cause.get((r.channel, r.move, key_c), 0) + 1
            ljr = lj.get((r["sample"], "ref_pix", r.channel, r.run, r.lumi, r.event), "—")
            ljg = lj.get((r["sample"], "g_pix", r.channel, r.run, r.lumi, r.event), "—")
            print(f"| {r['sample']} | {r.channel} | {r.run}:{r.lumi}:{r.event} | {r.move} | {c} | {ljr} | {ljg} |")
        print()
        print("By cause:\n")
        print("| channel | moves | DSA muons whose decision differs | events |")
        print("|---|---|---|---|")
        for (ch, mv, kc), n in sorted(cause.items(), key=lambda z: (CHANNELS.index(z[0][0]), z[0][1], z[0][2])):
            print(f"| {ch} | {mv} | {kc} | {n} |")
            out("differing_events", "sum", ch, mv, kc, n, "", n)
        print()
    sys.stdout = so
    open(a.md, "w").write(buf.getvalue())
    pd.DataFrame(CSV).to_csv(a.csv, index=False)


if __name__ == "__main__":
    main()
