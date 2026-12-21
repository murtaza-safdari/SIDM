"""Helpers for the Run 3 signal validation notebook.

Gen-level lifetime + kinematics on the produced Run 3 LLPNanoAOD, read straight from the
GenPart branches (schema-robust; no reco-object dependence). Proper cτ for a dark photon
(pdgId 32) = |decay vertex - production vertex| / (p/m), where the decay vertex is its lepton
daughter's production vertex. This is the same quantity the analysis's lifetime study measures.
"""
import subprocess
import tempfile
import os
import re
import numpy as np
import awkward as ak
import uproot
from sidm.tools import utilities

BR = ["GenPart_pdgId", "GenPart_vx", "GenPart_vy", "GenPart_vz",
      "GenPart_pt", "GenPart_eta", "GenPart_phi", "GenPart_mass", "GenPart_genPartIdxMother"]


def code_commit():
    """Short hash of the checkout that produced an output, '-dirty' if the study directory's code
    (*.py, *.sh, *.sub) has uncommitted changes; stored with every result file."""
    d = os.path.dirname(os.path.abspath(__file__))
    h = subprocess.run(["git", "-C", d, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    # only code counts: result files rewritten earlier in the same pass must not mark later outputs dirty
    dirty = subprocess.run(["git", "-C", d, "status", "--porcelain", "--", "*.py", "*.sh", "*.sub"],
                           capture_output=True, text=True).stdout.strip()
    return (h or "unknown") + ("-dirty" if dirty else "")


def nominal_mm(sample):
    """Nominal proper cτ in mm parsed from the sample name (e.g. '..._0p48mm' -> 0.48)."""
    return float(sample.split("_")[-1].replace("mm", "").replace("p", "."))


# Run 3 productions: v1 = LLPNanoAOD, four eras (outputs/<era>/, one location YAML per channel, keyed
# by era); v2 = EXONanoAOD, five eras (outputs_v2/<era>/, one location YAML per era, key exoNanoAOD_v2);
# miniaod = the SIDM ntuples made from MINIAODSIM in the same jobs, five eras (run3_signal_miniaod/<era>/,
# one location YAML per era, key sidmNano_miniaod, written by miniaod_census/report_miniaod.py)
PRODUCTIONS = ("v1", "v2", "miniaod")
ERAS_BY_PRODUCTION = {"v1": ["2022", "2022EE", "2023", "2023BPix"],
                      "v2": ["2022", "2022EE", "2023", "2023BPix", "2024"],
                      "miniaod": ["2022", "2022EE", "2023", "2023BPix", "2024"]}
# the production each one is compared with (its era quantities, regions and per-point numbers)
REFERENCE_PRODUCTION = {"v2": "v1", "miniaod": "v2"}


def run3_location(chan, era, production):
    """(ntuple key, location YAML) of the Run 3 samples of one channel and era, for _fileset_files."""
    if production == "v1":
        return era, f"signal_{chan.lower()}_run3.yaml"
    if production == "v2":
        return "exoNanoAOD_v2", f"signal_run3_v2_{era}.yaml"
    if production == "miniaod":
        return "sidmNano_miniaod", f"signal_run3_miniaod_{era}.yaml"
    raise ValueError(f"unknown production {production!r}")


def output_tag(production):
    """Infix of a production's result files: '' for v1 (the files committed before v2), '_<production>'
    for the others ('_v2', '_miniaod')."""
    return "" if production == "v1" else f"_{production}"


def _fileset_files(sample, era, location_cfg, nfiles):
    """File URLs for one sample, read straight from the location YAML. Unlike
    utilities.make_fileset this tolerates entries without a per-sample 'path' key
    (the v10 signal configs), so the same helper reads Run 3 and 2018 v10 samples."""
    blk = utilities.load_yaml(f"{utilities.BASE_DIR}/configs/ntuples/{location_cfg}")[era]
    entry = blk["samples"][sample]
    urls = [blk["path"] + entry.get("path", "") + f for f in entry["files"]]
    urls = [u.replace("root://xcache//", "root://cmseos.fnal.gov//") for u in urls]
    return urls[:nfiles] if nfiles and nfiles > 0 else urls


def analyze(sample, era, location_cfg, nfiles=4, lep_abseta_max=None, lep_pt_min=None):
    """Return gen-level quantities for one sample:
    proper_mm and dR (ONE entry per dark photon), plus dpmass / lep_pt / lep_abseta (per lepton).
    lep_abseta_max / lep_pt_min: optional lepton acceptance cuts (used to emulate the gen-level
    acceptance the 2018 v10 production applied); per-lepton for the flat spectra, both-leptons for
    dR. proper_mm and dpmass are never cut."""
    proper, dR, dpmass, lpt, leta = [], [], [], [], []
    nmu = nel = 0
    for f in _fileset_files(sample, era, location_cfg, nfiles):
        a = uproot.open(f)["Events"].arrays(BR)
        pid, vx, vy, vz = a["GenPart_pdgId"], a["GenPart_vx"], a["GenPart_vy"], a["GenPart_vz"]
        pt, eta, phi, mass, mom = (a["GenPart_pt"], a["GenPart_eta"], a["GenPart_phi"],
                                   a["GenPart_mass"], a["GenPart_genPartIdxMother"])
        mom_pid = pid[ak.where(mom >= 0, mom, 0)]
        sel = ((abs(pid) == 11) | (abs(pid) == 13)) & (mom >= 0) & (abs(mom_pid) == 32)  # leptons from a dark photon
        # per-lepton kinematics (correct as per-lepton)
        dpmass.append(ak.to_numpy(ak.flatten(mass[abs(pid) == 32])))
        lsel = sel
        if lep_abseta_max is not None:
            lsel = lsel & (abs(eta) < lep_abseta_max)
        if lep_pt_min is not None:
            lsel = lsel & (pt > lep_pt_min)
        lpt.append(ak.to_numpy(ak.flatten(pt[lsel]))); leta.append(ak.to_numpy(ak.flatten(abs(eta[lsel]))))
        nmu += int(ak.sum(sel & (abs(pid) == 13))); nel += int(ak.sum(sel & (abs(pid) == 11)))
        # per-dark-photon quantities: pair the two lepton daughters by their common mother index
        for ev_lpt, ev_eta, ev_phi, ev_mom, ev_vx, ev_vy, ev_vz, ev_apt, ev_aeta, ev_am, ev_avx, ev_avy, ev_avz in zip(
                pt[sel], eta[sel], phi[sel], mom[sel], vx[sel], vy[sel], vz[sel],
                pt, eta, mass, vx, vy, vz):
            ev_lpt = ak.to_numpy(ev_lpt)
            ev_eta = ak.to_numpy(ev_eta); ev_phi = ak.to_numpy(ev_phi); ev_mom = ak.to_numpy(ev_mom)
            ev_vx = ak.to_numpy(ev_vx); ev_vy = ak.to_numpy(ev_vy); ev_vz = ak.to_numpy(ev_vz)
            ev_apt = ak.to_numpy(ev_apt); ev_aeta = ak.to_numpy(ev_aeta); ev_am = ak.to_numpy(ev_am)
            ev_avx = ak.to_numpy(ev_avx); ev_avy = ak.to_numpy(ev_avy); ev_avz = ak.to_numpy(ev_avz)
            for m in np.unique(ev_mom):                       # one iteration per dark photon
                idx = np.where(ev_mom == m)[0]
                if len(idx) < 1:
                    continue
                # decay vertex = a daughter's production vertex; displacement from the dark photon's vertex
                dl = np.sqrt((ev_vx[idx[0]] - ev_avx[m])**2 + (ev_vy[idx[0]] - ev_avy[m])**2
                             + (ev_vz[idx[0]] - ev_avz[m])**2)  # cm
                bg = ev_apt[m] * np.cosh(ev_aeta[m]) / ev_am[m]
                if bg > 0:
                    proper.append(dl / bg * 10.0)             # cm -> mm
                if len(idx) == 2:
                    if lep_abseta_max is not None and (abs(ev_eta[idx[0]]) >= lep_abseta_max
                                                       or abs(ev_eta[idx[1]]) >= lep_abseta_max):
                        continue
                    if lep_pt_min is not None and (ev_lpt[idx[0]] <= lep_pt_min
                                                   or ev_lpt[idx[1]] <= lep_pt_min):
                        continue
                    d_phi = np.arctan2(np.sin(ev_phi[idx[0]] - ev_phi[idx[1]]),
                                       np.cos(ev_phi[idx[0]] - ev_phi[idx[1]]))
                    dR.append(np.hypot(ev_eta[idx[0]] - ev_eta[idx[1]], d_phi))
    proper = np.array(proper); proper = proper[np.isfinite(proper)]
    return dict(sample=sample, era=era, proper_mm=proper, dpmass=np.concatenate(dpmass),
                lep_pt=np.concatenate(lpt), lep_abseta=np.concatenate(leta), dR=np.array(dR),
                nmu=nmu, nel=nel, meas=proper.mean(), nom=nominal_mm(sample))


def load_grid_scan(eos_dir="/store/group/lpcmetx/SIDM/run3_samplegen/validation", expected=180):
    """Load the full GEN-level scan RESULT lines from EOS into a list of dicts. Raises on an
    xrdcp failure or a short read, so a partial/failed copy cannot masquerade as the full grid."""
    with tempfile.TemporaryDirectory() as tmp:
        r = subprocess.run(["xrdcp", "-r", "-f", f"root://cmseos.fnal.gov/{eos_dir}", tmp],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"xrdcp of {eos_dir} failed (valid proxy/kerberos?): {r.stderr.strip()}")
        root = os.path.join(tmp, os.path.basename(eos_dir))
        rows = []
        for fn in sorted(os.listdir(root)) if os.path.isdir(root) else []:
            m = re.search(r"RESULT (\S+) .*dpMass=([\d.-]+) psMass=([\d.-]+) .*nDP=(\d+) .*meas/nom=([\d.-]+)",
                          open(os.path.join(root, fn)).read())
            if not m:
                continue
            name = m.group(1); p = name.split("_")
            rows.append(dict(chan=p[1].replace("BsTo2DpTo", ""), mbs=int(float(p[2][4:])),
                             mdp=float(p[3][4:].replace("p", ".")), ctau=float(p[4][5:].replace("p", ".")),
                             dpmass=float(m.group(2)), psmass=float(m.group(3)), n_decays=int(m.group(4)),
                             meas_over_nom=float(m.group(5)), name=name))
    if len({r["name"] for r in rows}) != len(rows):
        raise RuntimeError("grid scan: duplicate point names")
    if len(rows) < expected:
        raise RuntimeError(f"grid scan returned {len(rows)} points, expected {expected} "
                           f"-- partial copy or missing validation/ files on EOS")
    return rows
