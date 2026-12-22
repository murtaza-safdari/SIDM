#!/usr/bin/env python3
"""One condor job of the generator scan over all 120 points: per file, the 2018 generator filter cut by cut, the
probability that the dark photons of each event decay inside the filter's volume, and sums of generator quantities.
usage: gen_scan_job.py PRODUCTION(v2|miniaod) ERA NAME[,NAME...] OUT.json COMMIT
Files are read over xrootd, generator branches only (three attempts; a file that cannot be read stops the job, and so
does an event without one bound state decaying to two dark photons with two daughters each). One record per file:
  key, chan, mbs, mdp, ctau, length (nominal decay length MBs / (2 MDp) ctau [cm]), file, n (events)
  cuts    events whose four filter leptons (gen_requirement.leptons) pass: pt, eta, vtx (each cut alone), kin (pT and
          |eta|), acc (the filter); n4: events with exactly four such leptons; e_*, mu_*: leptons of a flavour, all and
          passing each cut
  decay   zd_in: dark photons decaying inside the volume; both_in: events with both inside; ct: [sum, sum of squares] of
          the proper decay length d m / p [mm], d from the production vertex to the daughters' vertex
  model   P = 1 - exp(-s m / (p ctau)): the probability that a dark photon of momentum p and mass m decays before the
          wall of the volume, s being its path to the wall and ctau the value of the name. [sum, variance] of the
          expected counts: zd (dark photons inside), ev (events with both inside: P1 P2), acc (kin P1 P2)
  other   40 cm points only: {nominal decay length: [sum, sum of squares] of kin P1 P2} with the ctau that the same
          masses have at each nominal decay length: the acceptance expected there from these events
  init    events per initial state, "|id1|,|id2|" of the incoming partons
  sums    {quantity: [sum, sum of squares]} over events: bs_pt, bs_absy (bound state, last copy), zd_pt, zd_abseta (mean
          of the two dark photons), ll_dr (mean ΔR of the two daughter pairs), and over the events with exactly four
          filter leptons lep_pt (mean of the four), lep_ptmin, lep_absetamax
"""
import collections, json, os, re, sys, time
import awkward as ak, numpy as np, uproot

production, era, names, out, commit = sys.argv[1:6]
sys.argv = ["run3_lj_eff.py"]                       # its mode is read from the arguments at import
_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_DIR, ".."))
import gen_requirement as G, run3_lj_eff as L  # pylint: disable=wrong-import-position

LENGTHS = (0.4, 4.0, 40.0, 200.0, 400.0)
BRANCHES = sorted(set(G.BRANCHES + ["GenPart_phi", "GenPart_mass", "GenPart_genPartIdxMother", "Generator_id1", "Generator_id2"]))
stamp = open(os.path.join(_DIR, "TARBALL_COMMIT")).read().strip()
if stamp != commit:
    raise SystemExit(f"tarball built from {stamp}, submitted as {commit}")
if production not in ("v2", "miniaod"):
    raise SystemExit(f"production {production}")
L.PRODUCTION, L.ERA = production, era


def point(name):
    m = re.match(r"SIDM_BsTo2DpTo(\w+?)_MBs-(\d+)_MDp-([\dp]+)_ctau-([\dp]+)$", name)
    return m.group(1), int(m.group(2)), float(m.group(3).replace("p", ".")), float(m.group(4).replace("p", "."))


def length(mbs, mdp, ctau):
    x = mbs / (2 * mdp) * ctau / 10
    near = [v for v in LENGTHS if abs(x / v - 1) < 0.05]
    if len(near) != 1:
        raise ValueError(f"decay length {x} of {mbs} {mdp} {ctau}")
    return near[0]


def ctaus_of(chan, mbs, mdp):
    """{nominal decay length: ctau [mm]} of the five samples with these masses in the era's location file."""
    found = {}
    for key in L.yaml_block()["samples"]:
        c, m, d, t = key.split("_")
        if c == chan and int(m[:-3]) == mbs and float(d[:-3].replace("p", ".")) == mdp:
            ct = float(t[:-2].replace("p", "."))
            found[length(mbs, mdp, ct)] = ct
    if sorted(found) != list(LENGTHS):
        raise ValueError(f"decay lengths of {chan} {mbs} {mdp}: {sorted(found)}")
    return found


def read(url):
    err = None
    for i in range(3):
        try:
            with uproot.open(url) as f:
                return f["Events"].arrays(BRANCHES)
        except Exception as e:  # pylint: disable=broad-except
            err = e
            time.sleep(20 * (i + 1))
    raise RuntimeError(f"{url}: {err}")


def wall_path(x, y, z, ux, uy, uz):
    """distance from the point (x, y, z), inside the volume, along the unit vector u to its wall (rho = RHO, |z| = VZ)"""
    a, b, c = ux ** 2 + uy ** 2, 2 * (x * ux + y * uy), x ** 2 + y ** 2 - G.RHO ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        st = np.where(a > 0, (-b + np.sqrt(b ** 2 - 4 * a * c)) / (2 * a), np.inf)
        sz = np.where(uz > 0, (G.VZ - z) / uz, np.where(uz < 0, (-G.VZ - z) / uz, np.inf))
    return np.minimum(st, sz)


def pair(x):
    """[sum, sum of squares] of an array"""
    x = np.asarray(x, float)
    return [float(x.sum()), float((x * x).sum())]


def scan(a, ctau, others):
    n = len(a)
    pid, mom = a["GenPart_pdgId"], a["GenPart_genPartIdxMother"]
    pt, eta, phi, mass = (a["GenPart_" + x] for x in ("pt", "eta", "phi", "mass"))
    vx, vy, vz = (a["GenPart_" + x] for x in ("vx", "vy", "vz"))
    here = ak.local_index(pid)
    mpid = ak.where(mom >= 0, pid[ak.where(mom >= 0, mom, 0)], 0)
    zd = abs(pid) == 32
    if not (ak.all(ak.sum(zd, axis=1) == 2) and ak.all(abs(mpid[zd]) == 35)):
        raise ValueError("an event without two dark photons from the bound state")
    val = lambda x: ak.to_numpy(x[zd]).astype(float)                      # n x 2
    zpt, zeta, zphi, zm, x0, y0, z0 = (val(v) for v in (pt, eta, phi, mass, vx, vy, vz))
    idx, bsi = ak.to_numpy(here[zd]), ak.to_numpy(mom[zd])
    if not (bsi[:, 0] == bsi[:, 1]).all():
        raise ValueError("dark photons of two bound states")
    bs = here == bsi[:, 0]
    bpt, beta, bm = (ak.to_numpy(ak.flatten(x[bs])).astype(float) for x in (pt, eta, mass))
    bpz = bpt * np.sinh(beta); ben = np.sqrt((bpt * np.cosh(beta)) ** 2 + bm ** 2)
    # decay vertex and opening angle of each dark photon, from its two daughters
    dau = (mom >= 0) & (abs(mpid) == 32)
    dmom = mom[dau]
    dec, lldr = np.empty((n, 2, 3)), np.empty((n, 2))
    for k in (0, 1):
        s = dmom == idx[:, k]
        if not ak.all(ak.sum(s, axis=1) == 2):
            raise ValueError("a dark photon without two daughters")
        for j, v in enumerate((vx, vy, vz)):
            dec[:, k, j] = ak.to_numpy(v[dau][s][:, 0])
        e, f = ak.to_numpy(eta[dau][s]).astype(float), ak.to_numpy(phi[dau][s]).astype(float)
        lldr[:, k] = np.hypot(e[:, 0] - e[:, 1], (f[:, 0] - f[:, 1] + np.pi) % (2 * np.pi) - np.pi)
    inside = (np.hypot(dec[:, :, 0], dec[:, :, 1]) < G.RHO) & (abs(dec[:, :, 2]) < G.VZ)
    p = zpt * np.cosh(zeta)
    lam = wall_path(x0, y0, z0, zpt * np.cos(zphi) / p, zpt * np.sin(zphi) / p, zpt * np.sinh(zeta) / p) * zm / p   # cm
    flight = np.sqrt((dec[:, :, 0] - x0) ** 2 + (dec[:, :, 1] - y0) ** 2 + (dec[:, :, 2] - z0) ** 2)
    # the filter, cut by cut
    lep = G.leptons(a)
    cpt, ceta = pt > G.PT, abs(eta) < G.ETA
    cvtx = (np.hypot(vx, vy) < G.RHO) & (abs(vz) < G.VZ)
    four = lambda m: ak.to_numpy(ak.sum(lep & m, axis=1) >= G.NMIN)
    kin, acc = four(cpt & ceta), four(cpt & ceta & cvtx)
    if not (acc == G.passes(a)).all():
        raise ValueError("filter decision")
    nlep = ak.to_numpy(ak.sum(lep, axis=1))
    cuts = dict(pt=int(four(cpt).sum()), eta=int(four(ceta).sum()), vtx=int(four(cvtx).sum()), kin=int(kin.sum()),
                acc=int(acc.sum()), n4=int((nlep == 4).sum()))
    for flav, lab in ((11, "e"), (13, "mu")):
        sel = lep & (abs(pid) == flav)
        cuts.update({f"{lab}_n": int(ak.sum(sel)), f"{lab}_pt": int(ak.sum(sel & cpt)), f"{lab}_eta": int(ak.sum(sel & ceta)),
                     f"{lab}_vtx": int(ak.sum(sel & cvtx))})
    prob = lambda ct: 1 - np.exp(-lam / (ct / 10))                         # ct in mm
    p0 = prob(ctau); pe = p0[:, 0] * p0[:, 1]
    var = lambda q: [float(q.sum()), float((q * (1 - q)).sum())]
    model = dict(zd=var(p0), ev=var(pe), acc=[float((kin * pe).sum()), float((kin * pe * (1 - pe)).sum())])
    other = {f"{x:g}": pair(kin * prob(ct)[:, 0] * prob(ct)[:, 1]) for x, ct in (others or {}).items()}
    init = collections.Counter(f"{min(i, j)},{max(i, j)}" for i, j in zip(abs(ak.to_numpy(a["Generator_id1"])).tolist(),
                                                                         abs(ak.to_numpy(a["Generator_id2"])).tolist()))
    m4 = nlep == 4
    lp, le = ak.to_numpy(pt[lep][m4]).astype(float), abs(ak.to_numpy(eta[lep][m4]).astype(float))   # n4 x 4
    sums = dict(bs_pt=pair(bpt), bs_absy=pair(abs(0.5 * np.log((ben + bpz) / (ben - bpz)))), zd_pt=pair(zpt.mean(1)),
                zd_abseta=pair(abs(zeta).mean(1)), ll_dr=pair(lldr.mean(1)), lep_pt=pair(lp.mean(1)),
                lep_ptmin=pair(lp.min(1)), lep_absetamax=pair(le.max(1)))
    return dict(n=n, cuts=cuts, decay=dict(zd_in=int(inside.sum()), both_in=int(inside.all(axis=1).sum()),
                                           ct=pair(flight * zm / p * 10)), model=model, other=other, init=dict(init), sums=sums)


rows = []
for name in names.split(","):
    t0 = time.time()
    chan, mbs, mdp, ctau = point(name)
    x = length(mbs, mdp, ctau)
    others = ctaus_of(chan, mbs, mdp) if x == 40 else None
    urls = L.run3_files(name, 0)
    for u in urls:
        r = scan(read(u), ctau, others)
        r.update(production=production, era=era, key=L.r3_to_key(name)[0], chan=chan, mbs=mbs, mdp=mdp, ctau=ctau, length=x,
                 file=os.path.basename(u), code_commit=commit)
        rows.append(r)
    done = rows[-len(urls):]
    print(f"{name:52s} files {len(urls)} n {sum(r['n'] for r in done)} acc {sum(r['cuts']['acc'] for r in done)} "
          f"{time.time() - t0:.0f} s", flush=True)
json.dump(rows, open(out, "w"))
