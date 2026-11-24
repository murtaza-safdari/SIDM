"""Shared pieces of the round-2 validation: loading, the cut "all" on per-(DSA, PF muon) shared-segment counts,
definition G rebuilt from the auxiliary table for any window, and generator-level truth.

All per-DSA quantities are flat numpy arrays over the DSA muons of the file (event-major order); per-(DSA, PF muon)
counts are (n_dsa, 5) arrays for the first five PF muons, -1 where the event has fewer PF muons.
"""
import awkward as ak
import numpy as np
import uproot

LXY_EDGES = [0, 1, 10, 30, 60, 110, 300, np.inf]
PT_EDGES = [10, 20, 30, 50, 100, np.inf]
ETA_REGIONS = [("barrel", 0, 0.9), ("overlap", 0.9, 1.2), ("endcap", 1.2, 2.4)]
CLASSES = {1: "S", 2: "T", 0: "N"}


def load(path, dsa="DSAMuonMA", mu="MuonMA"):
    """Events with the branches the validation needs, from one file or a comma-separated list. dsa/mu: names of our DSA and PF muon tables (DSAMuonMA/MuonMA
    side by side with the central EXO tables; DSAMuon/Muon in the lean configuration)."""
    paths = path.split(",") if isinstance(path, str) else list(path)
    pats = ["run", "luminosityBlock", "event", "DSAMuon_*", "Muon_*", "GenPart_*", f"{dsa}_*", f"{dsa}Seg_*",
            f"n{dsa}Seg", f"{mu}_*", "nMuon", "nDSAMuon"]
    return uproot.concatenate([f"{p}:Events" for p in paths], filter_name=pats)


class Sample:
    """Flat per-DSA view of one file."""

    def __init__(self, path, dsa="DSAMuonMA", mu="MuonMA"):
        self.path, self.dsa, self.mu = path, dsa, mu
        self.ev = ev = load(path, dsa, mu)
        self.n_per_event = ak.num(ev.DSAMuon_pt).to_numpy()
        self.offsets = np.concatenate([[0], np.cumsum(self.n_per_event)])
        self.n = int(self.offsets[-1])
        self.n_mu = ak.num(ev.Muon_pt).to_numpy()
        self.evt_of_dsa = np.repeat(np.arange(len(ev)), self.n_per_event)
        f = lambda a: ak.flatten(a).to_numpy()
        self.pt, self.eta, self.phi = f(ev.DSAMuon_pt), f(ev.DSAMuon_eta), f(ev.DSAMuon_phi)
        self.charge = f(ev.DSAMuon_charge)
        self.sel = (self.pt > 10) & (np.abs(self.eta) < 2.4) & (f(ev.DSAMuon_displacedID) > 0)
        self.cls = f(ev[f"{dsa}_cls"])
        # PF muon quantities of the cut, padded to 5 per event
        good = (ev.Muon_looseId & (ev.Muon_pt > 5) & (abs(ev.Muon_eta) < 2.4)
                & ((ev[f"Muon_trkNumDTHits"] + ev[f"Muon_trkNumCSCHits"]) > 3))
        self.pf_good = self._pad5(good, False)
        self.is_mc = "GenPart_pdgId" in ev.fields

    def col(self, name):
        return ak.flatten(self.ev[f"{self.dsa}_{name}"]).to_numpy()

    def _pad5(self, jagged, fill):
        return ak.fill_none(ak.pad_none(jagged[:, :5], 5, clip=True), fill).to_numpy()

    def pf5(self, jagged, fill=-5):
        """(n_events, 5) array of a PF muon quantity."""
        return self._pad5(jagged, fill)

    def counts_from_columns(self, prefix):
        """(n_dsa, 5) shared counts from the sorted muonMatchK / muonMatchKidx columns of a set (ref_, ex_, rb3_, G_, or
        '' for the central algorithm)."""
        out = np.full((self.n, 5), -1.0)
        for k in range(1, 6):
            n = self.col(f"{prefix}muonMatch{k}")
            idx = self.col(f"{prefix}muonMatch{k}idx").astype(int)
            ok = idx >= 0
            out[np.nonzero(ok)[0], idx[ok]] = n[ok]
        return out

    def counts_from_aux(self, window, require_hit_station=True):
        """(n_dsa, 5) chamber counts of definition G rebuilt from the auxiliary table for a window
        (dtX, dtY, cscX, cscY in cm), like the producer does."""
        ev = self.ev
        s = self.dsa + "Seg_"
        nrow = ak.num(ev[s + "dsaIdx"]).to_numpy()
        evt = np.repeat(np.arange(len(ev)), nrow)
        g = lambda k: ak.flatten(ev[s + k]).to_numpy()
        dsa = self.offsets[evt] + g("dsaIdx")
        mu, raw, sub = g("muIdx"), g("rawId"), g("subdet")
        dx, dy, hp, hz = g("dx"), g("dy"), g("hasPhi"), g("hasZed")
        dtx, dty, cscx, cscy = window
        inside = np.where(sub == 1,
                          ((hp == 0) | (np.abs(dx) < dtx)) & ((hz == 0) | (np.abs(dy) < dty)),
                          (np.abs(dx) < cscx) & (np.abs(dy) < cscy))
        passed = (g("propOk") == 1) & inside
        if require_hit_station:
            passed &= g("hitStation") == 1
        out = np.zeros((self.n, 5))
        out[np.arange(5)[None, :] >= np.minimum(self.n_mu, 5)[self.evt_of_dsa][:, None]] = -1
        keys = np.unique(np.stack([dsa[passed], mu[passed], raw[passed]], axis=1), axis=0)
        np.add.at(out, (keys[:, 0], keys[:, 1]), 1)
        return out

    def decision(self, counts, nseg, dsa_outer, pf_outer):
        """Cut "all" per DSA muon. counts: (n_dsa, 5); nseg: (n_dsa,); dsa_outer: (eta, phi) flat; pf_outer: (eta, phi)
        jagged PF muon arrays. A PF muon slot takes part when it exists and passes the PF object cuts."""
        pf_eta = self.pf5(pf_outer[0])[self.evt_of_dsa]
        pf_phi = self.pf5(pf_outer[1])[self.evt_of_dsa]
        good = self.pf_good[self.evt_of_dsa]
        d_eta, d_phi = dsa_outer[0][:, None], dsa_outer[1][:, None]
        missing = ((d_eta == -5) & (d_phi == -5)) | ((pf_eta == -5) & (pf_phi == -5))
        dphi = (d_phi - pf_phi + np.pi) % (2 * np.pi) - np.pi
        dr = np.where(missing, np.inf, np.hypot(d_eta - pf_eta, dphi))
        with np.errstate(divide="ignore", invalid="ignore"):
            frac = counts / nseg[:, None]
            ok = (counts < 1) | (((dr > 0.1) | (frac < 0.34)) & (frac < 1))
        return np.all(np.where((counts >= 0) & good, ok, True), axis=1)

    # ---- the decisions used in the tables ----
    def decision_ref(self):
        return self.decision(self.counts_from_columns("ref_"), self.col("ref_nSegments"),
                             (self.col("ref_outerEta"), self.col("ref_outerPhi")),
                             (self.ev.Muon_outerEta, self.ev.Muon_outerPhi))

    def decision_g(self, counts=None, nseg=None):
        counts = self.counts_from_columns("G_") if counts is None else counts
        nseg = self.col("G_nSegments") if nseg is None else nseg
        return self.decision(counts, nseg, (self.col("G_outerEta"), self.col("G_outerPhi")),
                             (self.ev[f"{self.mu}_gOuterEta"], self.ev[f"{self.mu}_gOuterPhi"]))

    def decision_rb3(self):
        return self.decision(self.counts_from_columns("rb3_"), self.col("rb3_nSegments"),
                             (self.col("rb_outerEta"), self.col("rb_outerPhi")),
                             (self.ev[f"{self.mu}_rbOuterEta"], self.ev[f"{self.mu}_rbOuterPhi"]))

    # ---- generator level ----
    def gen_match(self):
        """Per DSA muon: index of the generated final-state muon matched by direction (dR < 0.3) and charge, -1 if none;
        Lxy (cm) of its production vertex relative to its mother's production vertex if the mother is not a muon
        (decay length of the ALP / dark photon; ~0 for prompt muons)."""
        ev = self.ev
        pdg, mom = ev.GenPart_pdgId, ev.GenPart_genPartIdxMother
        status_flags = ev.GenPart_statusFlags
        is_last = (status_flags & (1 << 13)) > 0
        mu_mask = (abs(pdg) == 13) & is_last
        return self._match(ev, mu_mask, self.eta, self.phi, self.charge)

    def _match(self, ev, mu_mask, eta, phi, charge):
        gen_idx = np.full(self.n, -1)
        lxy = np.full(self.n, -1.0)
        pdg = ak.to_numpy(ak.flatten(ev.GenPart_pdgId))
        mom = ak.to_numpy(ak.flatten(ev.GenPart_genPartIdxMother))
        geta = ak.to_numpy(ak.flatten(ev.GenPart_eta))
        gphi = ak.to_numpy(ak.flatten(ev.GenPart_phi))
        gvx = ak.to_numpy(ak.flatten(ev.GenPart_vx))
        gvy = ak.to_numpy(ak.flatten(ev.GenPart_vy))
        gmask = ak.to_numpy(ak.flatten(mu_mask))
        goff = np.concatenate([[0], np.cumsum(ak.num(ev.GenPart_pdgId).to_numpy())])
        for e in range(len(ev)):
            lo, hi = goff[e], goff[e + 1]
            cand = np.nonzero(gmask[lo:hi])[0]
            if len(cand) == 0:
                continue
            for i in range(self.offsets[e], self.offsets[e + 1]):
                dphi = (phi[i] - gphi[lo + cand] + np.pi) % (2 * np.pi) - np.pi
                dr = np.hypot(eta[i] - geta[lo + cand], dphi)
                qok = (-np.sign(pdg[lo + cand])) == charge[i]
                dr = np.where(qok, dr, np.inf)
                b = np.argmin(dr)
                if dr[b] < 0.3:
                    g = cand[b]
                    gen_idx[i] = g
                    # walk up through muon copies to the first copy, then take the decay vertex of its mother
                    first = g
                    while mom[lo + first] >= 0 and abs(pdg[lo + mom[lo + first]]) == 13:
                        first = mom[lo + first]
                    m = mom[lo + first]
                    if m >= 0:
                        lxy[i] = np.hypot(gvx[lo + first] - gvx[lo + m], gvy[lo + first] - gvy[lo + m])
                    else:
                        lxy[i] = np.hypot(gvx[lo + first], gvy[lo + first])
        return gen_idx, lxy

    def pf_gen_match(self):
        """(n_events, n_pf) generated-muon index of every PF muon passing the PF object cuts (same rule), -1 otherwise."""
        ev = self.ev
        pdg = ak.to_numpy(ak.flatten(ev.GenPart_pdgId))
        geta = ak.to_numpy(ak.flatten(ev.GenPart_eta))
        gphi = ak.to_numpy(ak.flatten(ev.GenPart_phi))
        sflag = ak.to_numpy(ak.flatten(ev.GenPart_statusFlags))
        gmask = (np.abs(pdg) == 13) & ((sflag & (1 << 13)) > 0)
        goff = np.concatenate([[0], np.cumsum(ak.num(ev.GenPart_pdgId).to_numpy())])
        good = (ev.Muon_looseId & (ev.Muon_pt > 5) & (abs(ev.Muon_eta) < 2.4)
                & ((ev.Muon_trkNumDTHits + ev.Muon_trkNumCSCHits) > 3))
        meta, mphi, mq, mgood = (ak.to_list(ev.Muon_eta), ak.to_list(ev.Muon_phi), ak.to_list(ev.Muon_charge),
                                 ak.to_list(good))
        out = []
        for e in range(len(ev)):
            lo, hi = goff[e], goff[e + 1]
            cand = np.nonzero(gmask[lo:hi])[0]
            row = []
            for eta, phi, q, ok in zip(meta[e], mphi[e], mq[e], mgood[e]):
                if not ok or len(cand) == 0:
                    row.append(-1)
                    continue
                dphi = (phi - gphi[lo + cand] + np.pi) % (2 * np.pi) - np.pi
                dr = np.hypot(eta - geta[lo + cand], dphi)
                dr = np.where((-np.sign(pdg[lo + cand])) == q, dr, np.inf)
                b = np.argmin(dr)
                row.append(int(cand[b]) if dr[b] < 0.3 else -1)
            out.append(row)
        return out

    def duplicate(self):
        """Per DSA muon: 1 if a PF muon passing the PF object cuts is matched to the same generated muon, 0 if the DSA
        muon is matched to a generated muon and no such PF muon exists, -1 if the DSA muon has no generated match."""
        gen_idx, _ = self.gen_match()
        pf = self.pf_gen_match()
        out = np.full(self.n, -1)
        for i in range(self.n):
            if gen_idx[i] < 0:
                continue
            out[i] = int(gen_idx[i] in pf[self.evt_of_dsa[i]])
        return out


def table_2x2(ref, alt):
    pp = int(np.sum(ref & alt)); pf = int(np.sum(ref & ~alt)); fp = int(np.sum(~ref & alt)); ff = int(np.sum(~ref & ~alt))
    n = pp + pf + fp + ff
    agree = (pp + ff) / n if n else float("nan")
    return f"N={n:6d}  pass/pass={pp:6d}  pass/fail={pf:5d}  fail/pass={fp:5d}  fail/fail={ff:6d}  agree={agree:7.2%}"


def clopper_pearson(k, n, cl=0.6827):
    from scipy.stats import beta
    if n == 0:
        return float("nan"), float("nan")
    a = (1 - cl) / 2
    lo = beta.ppf(a, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(1 - a, k + 1, n - k) if k < n else 1.0
    return lo, hi
