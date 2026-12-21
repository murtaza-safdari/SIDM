#!/usr/bin/env python3
"""Expected files of the MiniAOD-route production and the job lists of the identity pass.

From the production's job list (production/rows.txt: MBs MDp CHAN CTAU NEV JOBIDX NAME, one line per job; the
five eras' submission folders hold byte-identical copies) writes, per era, the expected SIDM ntuple of every job,
root://cmseos.fnal.gov/<base>/<era>/<NAME>/<NAME>_<era>_<JOBIDX>_SIDMNANO.root, with its NEV:
  <out>/expected.csv           era, sample, chunk, nev, url
  <out>/joblists/job_<era>_<k>.txt   up to --files-per-job URLs each
  <out>/jobs.txt               the job names (<era>_<k>), for ../v2_census/condor/identity.sub and condor/census.sub
Usage: make_joblists.py --out W [--eras 2022,2022EE,2023,2023BPix,2024] [--rows production/rows.txt] [--files-per-job 250]
Standard library only.
"""
import argparse, csv, os

_DIR = os.path.dirname(os.path.abspath(__file__))
XRD = "root://cmseos.fnal.gov/"
# output base of each era's jobs (the 2023BPix grid writes to the group area)
BASE = {"2022": "/store/user/murtazas/SIDM/run3_signal_miniaod",
        "2022EE": "/store/user/murtazas/SIDM/run3_signal_miniaod",
        "2023": "/store/user/murtazas/SIDM/run3_signal_miniaod",
        "2023BPix": "/store/group/lpcmetx/SIDM/run3_signal_miniaod",
        "2024": "/store/user/murtazas/SIDM/run3_signal_miniaod"}
ERAS = list(BASE)


def read_rows(path):
    rows = []
    for line in open(path):
        p = line.split()
        if p and not p[0].startswith("#"):
            mbs, mdp, chan, ctau, nev, jobidx, name = p
            rows.append(dict(mbs=mbs, mdp=mdp, chan=chan, ctau=ctau, nev=int(nev), chunk=jobidx, sample=name))
    return rows


def url(era, sample, chunk):
    return f"{XRD}{BASE[era]}/{era}/{sample}/{sample}_{era}_{chunk}_SIDMNANO.root"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eras", default=",".join(ERAS))
    ap.add_argument("--rows", default=os.path.join(_DIR, "production", "rows.txt"))
    ap.add_argument("--files-per-job", type=int, default=250)
    a = ap.parse_args()
    rows = read_rows(a.rows)
    os.makedirs(os.path.join(a.out, "joblists"), exist_ok=True)
    exp, jobs = [], []
    for era in a.eras.split(","):
        urls = []
        for r in rows:
            u = url(era, r["sample"], r["chunk"])
            exp.append(dict(era=era, sample=r["sample"], chunk=r["chunk"], nev=r["nev"], url=u)); urls.append(u)
        for k in range(0, len(urls), a.files_per_job):
            job = f"{era}_{k // a.files_per_job:03d}"
            open(os.path.join(a.out, "joblists", f"job_{job}.txt"), "w").write("\n".join(urls[k:k + a.files_per_job]) + "\n")
            jobs.append(job)
    with open(os.path.join(a.out, "expected.csv"), "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=["era", "sample", "chunk", "nev", "url"], lineterminator="\n")
        w.writeheader(); w.writerows(exp)
    open(os.path.join(a.out, "jobs.txt"), "w").write("\n".join(jobs) + "\n")
    print(f"{len(exp)} files expected ({len(rows)} per era), {len(jobs)} job lists in {a.out}")


if __name__ == "__main__":
    main()
