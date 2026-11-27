#!/usr/bin/env python3
"""Same-event comparison of displaced standalone muon (DSA) tracks: AOD vs EXONanoAOD vs MiniAOD.

Run inside a CMSSW environment with FWLite (CMSSW_16_0_10 was used):
  python3 compare_dsa.py --aod AOD.root --nano NANO.root --mini LABEL=MINI.root [--mini LABEL2=...] --out PREFIX

Track identity: same event (run, lumi, event), same charge, |dpT|/pT < 1e-4, |deta| < 1e-4, |dphi| < 1e-4.
Loose: dR(eta, phi) < 0.05 to a candidate that is not identical (counted separately, never as retrieved).
Generator match: final-state muon whose ancestry reaches the dark photon (pdgId 32), matched one-to-one
(greedy in dR) to AOD DSA tracks with dR(track eta/phi at its reference point, gen eta/phi at production) < 0.2.
Lxy = transverse distance between the dark-photon production vertex and its decay vertex (cm).
Uncertainties: Clopper-Pearson 68.3% intervals.
Outputs: PREFIX_tracks.csv (one row per AOD DSA track), PREFIX_gen.csv, PREFIX_summary.json, PREFIX_tables.md.
"""
import argparse, csv, json, math, collections
import ROOT
ROOT.gROOT.SetBatch(True)
from DataFormats.FWLite import Events, Handle

TOL = 1e-4
LOOSE_DR = 0.05
GEN_DR = 0.2
CL = 0.682689492

def dphi(a, b):
    d = a - b
    while d > math.pi: d -= 2 * math.pi
    while d <= -math.pi: d += 2 * math.pi
    return d

def dr(a, b):
    return math.hypot(a['eta'] - b['eta'], dphi(a['phi'], b['phi']))

def same(a, b):
    return (int(round(a['q'])) == int(round(b['q'])) and abs(a['pt'] - b['pt']) / max(a['pt'], 1e-9) < TOL
            and abs(a['eta'] - b['eta']) < TOL and abs(dphi(a['phi'], b['phi'])) < TOL)

def trk(t):
    return dict(pt=t.pt(), eta=t.eta(), phi=t.phi(), q=t.charge())

def key(e):
    a = e.eventAuxiliary()
    return (a.run(), a.luminosityBlock(), a.event())

def n_dtcsc_hits(t):
    """valid DT + CSC rechits on a standalone track (what DisplacedMuonFilterProducer counts as segments)."""
    n = 0
    try:
        for i in range(t.recHitsSize()):
            h = t.recHit(i)
            if not h.isValid(): continue
            d = h.geographicalId()
            if d.det() == 2 and d.subdetId() in (1, 2):  # DetId::Muon; MuonSubdetId DT=1, CSC=2
                n += 1
    except Exception:
        return -1
    return n

def read_aod(path):
    hdsa = Handle("std::vector<reco::Track>"); hdm = Handle("std::vector<reco::Muon>")
    hmu = Handle("std::vector<reco::Muon>"); hgen = Handle("std::vector<reco::GenParticle>")
    out = {}
    for e in Events(path):
        k = key(e)
        e.getByLabel("displacedStandAloneMuons", hdsa); e.getByLabel("displacedMuons", hdm)
        e.getByLabel("muons", hmu); e.getByLabel("genParticles", hgen)
        dsa = []
        for i, t in enumerate(hdsa.product()):
            d = trk(t); d['i'] = i; d['nhits_dtcsc'] = n_dtcsc_hits(t); dsa.append(d)
        dm = []
        for m in hdm.product():
            sa = m.standAloneMuon()
            r = dict(pt=m.pt(), eta=m.eta(), phi=m.phi(), q=m.charge(), glb=m.isGlobalMuon(), tk=m.isTrackerMuon(),
                     sta=m.isStandAloneMuon(), has_inner=m.innerTrack().isNonnull(),
                     inner_pt=(m.innerTrack().pt() if m.innerTrack().isNonnull() else -1.0),
                     sa=(trk(sa.get()) if sa.isNonnull() and sa.isAvailable() else None))
            dm.append(r)
        pm = [dict(pt=m.pt(), eta=m.eta(), phi=m.phi(), q=m.charge(), pf=m.isPFMuon()) for m in hmu.product()]
        gen = []
        for g in hgen.product():
            if abs(g.pdgId()) != 13 or g.status() != 1: continue
            first = g
            while first.numberOfMothers() > 0 and abs(first.mother(0).pdgId()) == 13:
                first = first.mother(0)
            if first.numberOfMothers() == 0 or first.mother(0).pdgId() != 32: continue
            zd = first.mother(0)
            lxy = math.hypot(first.vx() - zd.vx(), first.vy() - zd.vy())
            gen.append(dict(pt=g.pt(), eta=g.eta(), phi=g.phi(), q=g.charge(), lxy=lxy, lz=abs(first.vz() - zd.vz())))
        out[k] = dict(dsa=dsa, dm=dm, pm=pm, gen=gen)
    return out

def read_mini(path):
    hp = Handle("std::vector<pat::Muon>"); ht = Handle("std::vector<reco::Track>")
    out = {}; prods = None
    for e in Events(path):
        k = key(e)
        ok_t = e.getByLabel("displacedStandAloneMuons", ht)
        e.getByLabel("slimmedDisplacedMuons", hp)
        tracks = [trk(t) for t in ht.product()] if ok_t and ht.isValid() else None
        pm = []
        for m in hp.product():
            r = dict(pt=m.pt(), eta=m.eta(), phi=m.phi(), q=m.charge(), glb=m.isGlobalMuon(), tk=m.isTrackerMuon(),
                     sta=m.isStandAloneMuon(), sa=None, acc='none')
            for acc in ('standAloneMuon', 'outerTrack'):
                ref = getattr(m, acc)()
                if ref.isNonnull() and ref.isAvailable():
                    r['sa'] = trk(ref.get()); r['acc'] = acc; break
                elif ref.isNonnull():
                    r['acc'] = acc + '(nonnull,unavailable)'
            pm.append(r)
        out[k] = dict(tracks=tracks, pat=pm)
    return out

def read_nano(path):
    f = ROOT.TFile.Open(path); t = f.Get("Events"); out = {}
    cols = ['pt', 'eta', 'phi', 'charge', 'idx', 'muonMatch1', 'nDTSegments', 'nCSCSegments', 'nSegments', 'trkNumCSCHits']
    for ev in t:
        n = ev.nDSAMuon; rows = []
        arr = {c: getattr(ev, 'DSAMuon_' + c) for c in cols}
        for j in range(n):
            r = {c: float(arr[c][j]) for c in cols}; r['q'] = r['charge']; rows.append(r)
        out[(ev.run, ev.luminosityBlock, ev.event)] = rows
    return out

def cp(k, n):
    if n == 0: return (float('nan'), float('nan'), float('nan'))
    lo = ROOT.TEfficiency.ClopperPearson(n, k, CL, False); hi = ROOT.TEfficiency.ClopperPearson(n, k, CL, True)
    return (k / n, k / n - lo, hi - k / n)

def fmt(k, n):
    if n == 0: return "–"
    p, lo, hi = cp(k, n)
    return f"{k}/{n} = {p:.4f} (-{lo:.4f} +{hi:.4f})"

BINS = {
    'pt': [0, 5, 10, 20, 30, 50, 100, float('inf')],
    'abseta': [0, 0.9, 1.2, 2.4, float('inf')],
    'lxy': [0, 1, 5, 10, 20, 40, 70, 100, 200, 400, float('inf')],
}

def binlabel(edges, i):
    return f"[{edges[i]:g}, {edges[i+1]:g})"

def binned(rows, var, flag, edges):
    res = []
    for i in range(len(edges) - 1):
        sel = [r for r in rows if r.get(var) is not None and edges[i] <= r[var] < edges[i + 1]]
        res.append((binlabel(edges, i), sum(1 for r in sel if r[flag]), len(sel)))
    return res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--aod', required=True); ap.add_argument('--nano', required=True)
    ap.add_argument('--mini', action='append', default=[], help='LABEL=path')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    aod = read_aod(a.aod); nano = read_nano(a.nano)
    minis = {}
    for s in a.mini:
        lab, p = s.split('=', 1); minis[lab] = read_mini(p)
    keys = sorted(set(aod) & set(nano) & set.intersection(*[set(m) for m in minis.values()]) if minis else set(aod) & set(nano))
    S = dict(events=dict(aod=len(aod), nano=len(nano), **{f"mini_{l}": len(m) for l, m in minis.items()}, common=len(keys)))
    rows, genrows = [], []
    rev = {l: collections.Counter() for l in minis}
    c0_extra = collections.Counter()
    for k in keys:
        A = aod[k]; N = nano[k]
        # C0: AOD DSA <-> nano rows, identity, one-to-one
        used = set()
        for d in A['dsa']:
            d['nano'] = None
            for j, r in enumerate(N):
                if j not in used and same(d, r):
                    d['nano'] = r; used.add(j); break
        c0_extra['nano_rows_without_aod'] += len(N) - len(used)
        c0_extra['nano_rows'] += len(N)
        # gen match (one-to-one greedy)
        pairs = sorted((dr(g, d), gi, di) for gi, g in enumerate(A['gen']) for di, d in enumerate(A['dsa']) if dr(g, d) < GEN_DR)
        gused, dused = {}, {}
        for x, gi, di in pairs:
            if gi in gused or di in dused: continue
            gused[gi] = di; dused[di] = (gi, x)
        for di, d in enumerate(A['dsa']):
            n = d['nano']
            r = dict(run=k[0], lumi=k[1], event=k[2], aod_idx=d['i'], pt=d['pt'], eta=d['eta'], abseta=abs(d['eta']), phi=d['phi'], q=d['q'],
                     nhits_dtcsc=d['nhits_dtcsc'], in_nano=n is not None,
                     nano_idx_equal=(n is not None and int(n['idx']) == d['i']))
            if n is not None:
                r['muonMatch1'] = n['muonMatch1']; r['nDTSegments'] = n['nDTSegments']; r['trkNumCSCHits'] = n['trkNumCSCHits']
                nseg = n['nDTSegments'] + math.ceil(n['trkNumCSCHits'] / 6.0)
                r['nseg_corr'] = nseg
                r['share_cls'] = 'mm1=0' if n['muonMatch1'] == 0 else 'mm1>0'
                r['share_gt23'] = n['muonMatch1'] / max(nseg, 1) > 2.0 / 3.0
            else:
                r.update(muonMatch1=None, nDTSegments=None, trkNumCSCHits=None, nseg_corr=None, share_cls=None, share_gt23=None)
            # AOD displacedMuons that use this DSA as their standalone track
            owners = [m for m in A['dm'] if m['sa'] is not None and same(d, m['sa'])]
            r['in_aod_dispmu'] = len(owners) > 0
            r['aod_dispmu_type'] = ';'.join(sorted({('GL' if m['glb'] else '') + ('TK' if m['tk'] else '') + ('SA' if m['sta'] else '') + ('+inner' if m['has_inner'] else '') for m in owners}))
            # predicted decision of the PAT-level DisplacedMuonFilterProducer (CMSSW_15_0_20 logic) for the owners
            pred = []
            for m in owners:
                if m['has_inner']:
                    pred.append('drop:inner&SA_pt<3.5' if (m['inner_pt'] < 3.5 and m['sa']['pt'] < 3.5) else 'keep')
                elif m['sa']['pt'] < 3.5: pred.append('drop:SAonly_pt<3.5')
                elif d['nhits_dtcsc'] < 2: pred.append('drop:SAonly_nseg<2')
                else: pred.append('keep')
            r['pat_filter_pred'] = ('keep' if 'keep' in pred else (pred[0] if pred else 'no_owner'))
            # nearest prompt (AOD muons) muon
            r['dr_prompt'] = min([dr(d, m) for m in A['pm']], default=99.0)
            # gen
            if di in dused:
                gi, x = dused[di]; g = A['gen'][gi]
                r.update(gen_matched=True, gen_dr=x, lxy=g['lxy'], gen_pt=g['pt'])
            else:
                r.update(gen_matched=False, gen_dr=None, lxy=None, gen_pt=None)
            for l, M in minis.items():
                mm = M[k]
                r[f'{l}_trk_id'] = (mm['tracks'] is not None and any(same(d, t) for t in mm['tracks']))
                r[f'{l}_pat_id'] = any(p['sa'] is not None and same(d, p['sa']) for p in mm['pat'])
                r[f'{l}_pat_loose'] = (not r[f'{l}_pat_id']) and any(
                    dr(d, p['sa'] if p['sa'] is not None else p) < LOOSE_DR for p in mm['pat'])
                r[f'{l}_pat_acc'] = ';'.join(sorted({p['acc'] for p in mm['pat'] if p['sa'] is not None and same(d, p['sa'])}))
            rows.append(r)
        for gi, g in enumerate(A['gen']):
            gr = dict(run=k[0], event=k[2], gen_pt=g['pt'], gen_eta=g['eta'], lxy=g['lxy'], lz=g['lz'], has_dsa=gi in gused)
            for l in minis:
                gr[f'{l}_dsa_retrieved'] = None; gr[f'{l}_dsa_trk_retrieved'] = None
            if gi in gused:
                d = A['dsa'][gused[gi]]
                for l in minis:
                    rr = [x for x in rows if x['run'] == k[0] and x['event'] == k[2] and x['aod_idx'] == d['i']][0]
                    gr[f'{l}_dsa_retrieved'] = rr[f'{l}_pat_id']
                    gr[f'{l}_dsa_trk_retrieved'] = rr[f'{l}_trk_id']
            for l, M in minis.items():
                gr[f'{l}_any_patdm_dr02'] = any(dr(g, p) < GEN_DR for p in M[k]['pat'])
            genrows.append(gr)
        # reverse: MiniAOD objects with no AOD DSA identity
        for l, M in minis.items():
            mm = M[k]
            if mm['tracks'] is not None:
                for t in mm['tracks']:
                    if not any(same(t, d) for d in A['dsa']): rev[l]['mini_dsa_track_without_aod'] += 1
                rev[l]['mini_dsa_tracks'] += len(mm['tracks'])
            for p in mm['pat']:
                rev[l]['pat'] += 1
                typ = ('GL' if p['glb'] else '') + ('TK' if p['tk'] else '') + ('SA' if p['sta'] else '')
                if p['sa'] is None:
                    rev[l]['pat_no_outer_track:' + typ] += 1
                elif not any(same(p['sa'], d) for d in A['dsa']):
                    rev[l]['pat_outer_not_in_aod_dsa:' + typ + (':loose' if any(dr(p['sa'], d) < LOOSE_DR for d in A['dsa']) else '')] += 1
                else:
                    rev[l]['pat_outer_is_aod_dsa:' + typ + ':' + p['acc']] += 1
    # ---- summaries ----
    S['C0'] = dict(aod_dsa=len(rows), retrieved=sum(r['in_nano'] for r in rows), frac=cp(sum(r['in_nano'] for r in rows), len(rows)),
                   nano_idx_equal=sum(r['nano_idx_equal'] for r in rows), **c0_extra)
    S['aod_dispmu'] = dict(k=sum(r['in_aod_dispmu'] for r in rows), n=len(rows))
    S['pat_filter_pred'] = dict(collections.Counter(r['pat_filter_pred'] for r in rows))
    md = [f"# DSA comparison: {a.out}", "", f"events: {S['events']}", "",
          "## C0: AOD displacedStandAloneMuons -> EXONanoAOD DSAMuon (identity)", "",
          f"- retrieved: {fmt(S['C0']['retrieved'], len(rows))}; nano rows {c0_extra['nano_rows']}, nano rows with no AOD track {c0_extra['nano_rows_without_aod']}; DSAMuon_idx equal to AOD index: {S['C0']['nano_idx_equal']}",
          f"- AOD DSA tracks used as the standalone track of an AOD displacedMuons entry: {fmt(S['aod_dispmu']['k'], S['aod_dispmu']['n'])}",
          f"- predicted PAT-filter decision (CMSSW_15_0_20 DisplacedMuonFilterProducer logic): {S['pat_filter_pred']}", ""]
    for l in minis:
        sub = {}
        for flag, name in ((f'{l}_trk_id', 'MiniAOD recoTracks displacedStandAloneMuons'), (f'{l}_pat_id', 'MiniAOD slimmedDisplacedMuons outer track')):
            for den_name, den in (('AOD DSA', rows), ('nano DSAMuon rows', [r for r in rows if r['in_nano']])):
                k_ = sum(1 for r in den if r[flag]); sub[f'{name} | {den_name}'] = cp(k_, len(den)) + (k_, len(den))
                md.append(f"## {l}: {name}, denominator {den_name}: {fmt(k_, len(den))}")
            md.append(f"- loose-only (dR<{LOOSE_DR}, not identical) for pat: {sum(1 for r in rows if r[f'{l}_pat_loose'])}")
            md.append("")
            for var in ('pt', 'abseta', 'lxy'):
                md.append(f"| {var} bin | {name} retrieved |"); md.append("|---|---|")
                for lab, kk, nn in binned(rows, var, flag, BINS[var]): md.append(f"| {lab} | {fmt(kk, nn)} |")
                md.append("")
            md.append(f"| segment sharing with PF muon | {name} retrieved |"); md.append("|---|---|")
            for lab, sel in (('muonMatch1 == 0', lambda r: r['share_cls'] == 'mm1=0'), ('muonMatch1 > 0', lambda r: r['share_cls'] == 'mm1>0'),
                             ('muonMatch1/max(nDTSeg+ceil(CSChits/6),1) > 2/3', lambda r: r['share_gt23'] is True)):
                den = [r for r in rows if sel(r)]; md.append(f"| {lab} | {fmt(sum(1 for r in den if r[flag]), len(den))} |")
            md.append("")
        # classification of the AOD DSA tracks not retrieved in slimmedDisplacedMuons
        miss = [r for r in rows if not r[f'{l}_pat_id']]
        cls = collections.Counter()
        for r in miss:
            c = ('not_in_AOD_displacedMuons' if not r['in_aod_dispmu'] else 'in_AOD_displacedMuons:' + r['pat_filter_pred'])
            c += ':mm1>0' if r['share_cls'] == 'mm1>0' else (':mm1=0' if r['share_cls'] == 'mm1=0' else ':no_nano')
            c += ':loose' if r[f'{l}_pat_loose'] else ''
            cls[c] += 1
        keep_pred = [r for r in rows if r['pat_filter_pred'] == 'keep']
        md += [f"### {l}: AOD DSA tracks NOT retrieved in slimmedDisplacedMuons, by cause ({len(miss)})", ""] + \
              [f"- {c}: {n}" for c, n in cls.most_common()] + \
              ["", f"- check of the predicted filter: predicted keep {len(keep_pred)}, of which retrieved {sum(1 for r in keep_pred if r[f'{l}_pat_id'])}; predicted drop retrieved: {sum(1 for r in rows if r['pat_filter_pred'] != 'keep' and r[f'{l}_pat_id'])}",
               f"- pT of not-retrieved tracks (sorted, first 40): {sorted(round(r['pt'], 2) for r in miss)[:40]}",
               f"- min pT of retrieved tracks: {min([r['pt'] for r in rows if r[f'{l}_pat_id']], default=None)}", ""]
        md += [f"### {l}: reverse (MiniAOD objects without an identical AOD DSA track)", ""] + [f"- {c}: {n}" for c, n in sorted(rev[l].items())] + [""]
        # signal muons
        g_has = [g for g in genrows if g['has_dsa']]
        md += [f"### {l}: signal muons (gen muons from the dark photon)", "",
               f"- gen muons: {len(genrows)}; with a matched AOD DSA track (dR<{GEN_DR}): {fmt(len(g_has), len(genrows))}",
               f"- matched DSA track retrieved in slimmedDisplacedMuons (identity): {fmt(sum(1 for g in g_has if g[f'{l}_dsa_retrieved']), len(g_has))}",
               f"- matched DSA track retrieved in MiniAOD recoTracks displacedStandAloneMuons: {fmt(sum(1 for g in g_has if g[f'{l}_dsa_trk_retrieved']), len(g_has))}",
               f"- gen muons with any slimmedDisplacedMuons within dR<{GEN_DR}: {fmt(sum(1 for g in genrows if g[f'{l}_any_patdm_dr02']), len(genrows))}", "",
               "| gen Lxy [cm] | gen mu | with AOD DSA | DSA retrieved in slimmedDisplacedMuons | DSA retrieved in recoTracks DSA | any slimmedDisplacedMuon dR<0.2 |",
               "|---|---|---|---|---|---|"]
        e = BINS['lxy']
        for i in range(len(e) - 1):
            gb = [g for g in genrows if e[i] <= g['lxy'] < e[i + 1]]; hb = [g for g in gb if g['has_dsa']]
            md.append(f"| {binlabel(e, i)} | {len(gb)} | {fmt(len(hb), len(gb))} | {fmt(sum(1 for g in hb if g[f'{l}_dsa_retrieved']), len(hb))} | "
                      f"{fmt(sum(1 for g in hb if g[f'{l}_dsa_trk_retrieved']), len(hb))} | {fmt(sum(1 for g in gb if g[f'{l}_any_patdm_dr02']), len(gb))} |")
        md.append("")
        S[l] = dict(sub=sub, miss_classes=dict(cls), reverse=dict(rev[l]),
                    signal=dict(gen=len(genrows), with_dsa=len(g_has), dsa_retrieved_pat=sum(1 for g in g_has if g[f'{l}_dsa_retrieved']),
                                dsa_retrieved_trk=sum(1 for g in g_has if g[f'{l}_dsa_trk_retrieved'])))
    with open(a.out + '_tracks.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(a.out + '_gen.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(genrows[0].keys())); w.writeheader(); w.writerows(genrows)
    with open(a.out + '_summary.json', 'w') as f: json.dump(S, f, indent=1, default=str)
    with open(a.out + '_tables.md', 'w') as f: f.write('\n'.join(md) + '\n')
    print('\n'.join(md))

if __name__ == '__main__':
    main()
