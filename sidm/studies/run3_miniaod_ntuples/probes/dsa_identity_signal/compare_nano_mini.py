#!/usr/bin/env python3
"""EXONanoAOD DSAMuon rows vs MiniAOD of the same events, when no AOD is available
(the v2 test job wrote both from one cmsRun of PAT,NANO:@EXO in CMSSW_16_0_10).

  python3 compare_nano_mini.py --nano NANO.root --mini MINI.root --out PREFIX

Same identity criterion and intervals as compare_dsa.py. Without the AOD the cause of a loss is approximated
from the nano row: DSA pT < 3.5 GeV, or corrected segment count nDTSegments + ceil(trkNumCSCHits/6) < 2.
"""
import argparse, collections, json, math
from compare_dsa import read_nano, read_mini, same, dr, fmt, cp, binned, BINS, LOOSE_DR

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--nano', required=True); ap.add_argument('--mini', required=True); ap.add_argument('--out', required=True)
    a = ap.parse_args()
    nano = read_nano(a.nano); mini = read_mini(a.mini); keys = sorted(set(nano) & set(mini))
    rows = []; rev = collections.Counter()
    for k in keys:
        M = mini[k]
        for r in nano[k]:
            nseg = r['nDTSegments'] + math.ceil(r['trkNumCSCHits'] / 6.0)
            x = dict(pt=r['pt'], abseta=abs(r['eta']), share_cls=('mm1=0' if r['muonMatch1'] == 0 else 'mm1>0'),
                     share_gt23=r['muonMatch1'] / max(nseg, 1) > 2.0 / 3.0, nseg_corr=nseg,
                     trk_id=(M['tracks'] is not None and any(same(r, t) for t in M['tracks'])),
                     pat_id=any(p['sa'] is not None and same(r, p['sa']) for p in M['pat']))
            x['pat_loose'] = (not x['pat_id']) and any(dr(r, p['sa'] if p['sa'] is not None else p) < LOOSE_DR for p in M['pat'])
            rows.append(x)
        for p in M['pat']:
            rev['pat'] += 1
            if p['sa'] is None: rev['pat_no_outer_track'] += 1
            elif not any(same(p['sa'], r) for r in nano[k]): rev['pat_outer_not_in_nano'] += 1
    md = [f"# nano vs MiniAOD (no AOD): {a.out}", "", f"events common {len(keys)} (nano {len(nano)}, mini {len(mini)})", ""]
    S = {}
    for flag, name in (('trk_id', 'MiniAOD recoTracks displacedStandAloneMuons'), ('pat_id', 'MiniAOD slimmedDisplacedMuons outer track')):
        k_ = sum(r[flag] for r in rows); S[name] = cp(k_, len(rows)) + (k_, len(rows))
        md += [f"## {name}, denominator nano DSAMuon rows: {fmt(k_, len(rows))}", ""]
        for var in ('pt', 'abseta'):
            md += [f"| {var} bin | retrieved |", "|---|---|"] + [f"| {l} | {fmt(kk, nn)} |" for l, kk, nn in binned(rows, var, flag, BINS[var])] + [""]
        md += ["| segment sharing | retrieved |", "|---|---|"]
        for lab, sel in (('muonMatch1 == 0', lambda r: r['share_cls'] == 'mm1=0'), ('muonMatch1 > 0', lambda r: r['share_cls'] == 'mm1>0'),
                         ('muonMatch1/max(nseg_corr,1) > 2/3', lambda r: r['share_gt23'])):
            den = [r for r in rows if sel(r)]; md.append(f"| {lab} | {fmt(sum(r[flag] for r in den), len(den))} |")
        md.append("")
    miss = [r for r in rows if not r['pat_id']]
    cls = collections.Counter(('pt<3.5' if r['pt'] < 3.5 else ('nseg_corr<2' if r['nseg_corr'] < 2 else 'pt>=3.5,nseg_corr>=2')) + ':' + r['share_cls'] + (':loose' if r['pat_loose'] else '') for r in miss)
    md += [f"### not retrieved in slimmedDisplacedMuons ({len(miss)}), by nano-level proxy of the cause", ""] + [f"- {c}: {n}" for c, n in cls.most_common()]
    md += ["", "### reverse", ""] + [f"- {c}: {n}" for c, n in sorted(rev.items())] + [""]
    S['miss_classes'] = dict(cls); S['reverse'] = dict(rev)
    open(a.out + '_summary.json', 'w').write(json.dumps(S, indent=1)); open(a.out + '_tables.md', 'w').write('\n'.join(md) + '\n'); print('\n'.join(md))

if __name__ == '__main__':
    main()
