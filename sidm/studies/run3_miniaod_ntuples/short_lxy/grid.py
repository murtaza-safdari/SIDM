"""The Run 3 signal grid of the MiniAOD chain on EOS: listing, parsing of the point names, the three files of a job.

Each job j of a point <NAME> wrote, in /store/user/murtazas/SIDM/run3_signal_miniaod/<ERA>/<NAME>/,
  <NAME>_<ERA>_<j>.root             EXONanoAOD (the AOD-level reference)
  <NAME>_<ERA>_<j>_MINIAODSIM.root  the MiniAOD of the job
  <NAME>_<ERA>_<j>_SIDMNANO.root    our ntuple, made from that MiniAOD
"""
import re

from XRootD import client

REDIRECTOR = "root://cmseos.fnal.gov"
BASE = "/store/user/murtazas/SIDM/run3_signal_miniaod"
NAME_RE = re.compile(r"^SIDM_BsTo2DpTo(?P<ch>4Mu|2Mu2E)_MBs-(?P<mbs>\d+)_MDp-(?P<mzd>[\dp]+)_ctau-(?P<ctau>[\dp]+)$")


def num(s):
    return float(s.replace("p", "."))


def parse(name):
    m = NAME_RE.match(name)
    if not m:
        raise ValueError(f"not a grid point name: {name}")
    return {"name": name, "channel": "4mu" if m["ch"] == "4Mu" else "2mu2e", "mbs": int(m["mbs"]),
            "mzd": num(m["mzd"]), "ctau_label": num(m["ctau"])}


def _ls(path):
    st, lst = client.FileSystem(REDIRECTOR).dirlist(path)
    if not st.ok:
        raise RuntimeError(f"cannot list {path}: {st.message}")
    return sorted(e.name for e in lst)


def points(era):
    return [parse(n) for n in _ls(f"{BASE}/{era}") if NAME_RE.match(n)]


def jobs(era, name):
    """Job labels found in the point's directory, with the tiers present for each: {j: set of 'ref', 'mini', 'sidm'}."""
    out = {}
    pre = f"{name}_{era}_"
    for f in _ls(f"{BASE}/{era}/{name}"):
        if not f.startswith(pre) or not f.endswith(".root"):
            continue
        rest = f[len(pre):-len(".root")]
        if rest.endswith("_MINIAODSIM"):
            j, tier = rest[: -len("_MINIAODSIM")], "mini"
        elif rest.endswith("_SIDMNANO"):
            j, tier = rest[: -len("_SIDMNANO")], "sidm"
        else:
            j, tier = rest, "ref"
        out.setdefault(j, set()).add(tier)
    return out


def url(era, name, j, tier):
    suffix = {"ref": "", "mini": "_MINIAODSIM", "sidm": "_SIDMNANO"}[tier]
    return f"{REDIRECTOR}/{BASE}/{era}/{name}/{name}_{era}_{j}{suffix}.root"
