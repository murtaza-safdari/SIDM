"""Read the DSAMuon segment columns from one file of every central EXONanoAOD dataset.

For each dataset of das/inventory.csv (das_inventory.sh), read the first 5,000 events of its first file (or all, if
fewer) over xrootd and write
  OUTDIR/central/<tag>.parquet      one row per DSA muon (COLUMNS below)
  OUTDIR/results/central_summary.csv one row per dataset: the symptom counts, or the read error
A file that cannot be read is retried once with the dataset's second file; the row then names the file read and
keeps the first file's error in first_file_error.

--retry-errors reads an existing central_summary.csv and repeats only its rows with an error (same files, same
rule), counting the pass in the column `pass`.

usage: python read_central.py [--inventory das/inventory.csv] [--outdir OUTDIR] [--nevents 5000] [--retry-errors]
OUTDIR defaults to $OUT, then to the probe output area.
"""

import argparse
import csv
import os
import re
import sys

import awkward as ak
import numpy as np
import pandas as pd
import uproot

REDIRECTOR = "root://cms-xrd-global.cern.ch/"
DEFAULT_OUT = "/uscms_data/d3/murtazas/miniaod_probe/probe_outputs/exonano_nsegments"
EVENT_COLUMNS = ["run", "luminosityBlock", "event"]
DSA_COLUMNS = ["pt", "eta", "phi", "nSegments", "nDTSegments", "nCSCSegments", "trkNumDTHits", "trkNumCSCHits",
               "muonMatch1", "muonDTMatch1", "muonCSCMatch1", "displacedID"]
# DSAMuon columns stored as float that hold integers; written as integers after a check that they are integral
INT_COLUMNS = ["nSegments", "nDTSegments", "nCSCSegments", "trkNumDTHits", "trkNumCSCHits",
               "muonMatch1", "muonDTMatch1", "muonCSCMatch1", "displacedID"]
COLUMNS = EVENT_COLUMNS + ["idx"] + DSA_COLUMNS

CAMPAIGNS = [("RunIII2024Summer24", "2024"), ("Run3Summer23BPix", "2023BPix"), ("Run3Summer23", "2023"),
             ("Run3Summer22EE", "2022EE"), ("Run3Summer22", "2022"), ("RunIISummer20UL18", "UL18")]


def tag_of(dataset):
    """Short name: campaign, production (EXONano, EXONano pilot, or the first 2024 pilot), ctau and ALP mass."""
    primary, processed, _ = dataset.strip("/").split("/")
    camp = next(short for long, short in CAMPAIGNS if processed.startswith(long))
    if "EXONanoV" in processed:
        prod = "exopilot" if "_pilot_" in processed else "exo"
    else:
        prod = "pilot"
    ctau = re.search(r"ctau-([0-9a-z-]+?)mm", primary).group(1)
    malp = re.search(r"MALP-([0-9p]+)", primary).group(1)
    return f"{camp}_{prod}_ctau-{ctau}mm_MALP-{malp}"


def dsa_table(tree, entry_stop=None, extra=()):
    """One row per DSA muon of the tree: event columns, idx (position in the event) and the DSAMuon columns."""
    dsa = list(DSA_COLUMNS) + [c for c in extra if c not in DSA_COLUMNS]
    arrays = tree.arrays(EVENT_COLUMNS + ["nDSAMuon"] + ["DSAMuon_" + c for c in dsa], entry_stop=entry_stop)
    n = ak.to_numpy(arrays["nDSAMuon"])
    data = {c: np.repeat(ak.to_numpy(arrays[c]), n) for c in EVENT_COLUMNS}
    data["idx"] = ak.to_numpy(ak.flatten(ak.local_index(arrays["DSAMuon_pt"]))).astype(np.int32)
    for c in dsa:
        v = ak.to_numpy(ak.flatten(arrays["DSAMuon_" + c]))
        if c in INT_COLUMNS:
            if not np.all(v == np.round(v)):
                raise ValueError(f"DSAMuon_{c} holds non-integer values")
            v = v.astype(np.int32)
        data[c] = v
    return pd.DataFrame(data), len(n)


def symptom_counts(df):
    return {
        "csc_eq_dt": int((df.nCSCSegments == df.nDTSegments).sum()),
        "nseg_eq_2dt": int((df.nSegments == 2 * df.nDTSegments).sum()),
        "trk_csc_hits_gt0": int((df.trkNumCSCHits > 0).sum()),
        "trk_csc_hits_gt0_and_ncsc_eq0": int(((df.trkNumCSCHits > 0) & (df.nCSCSegments == 0)).sum()),
        "csc_match_gt_ncsc": int((df.muonCSCMatch1 > df.nCSCSegments).sum()),
        "match_gt_nseg": int((df.muonMatch1 > df.nSegments).sum()),
        "dt_match_gt_ndt": int((df.muonDTMatch1 > df.nDTSegments).sum()),
    }


SUMMARY_FIELDS = ["tag", "dataset", "release", "file", "events_read", "dsa_muons", "csc_eq_dt", "nseg_eq_2dt",
                  "trk_csc_hits_gt0", "trk_csc_hits_gt0_and_ncsc_eq0", "csc_match_gt_ncsc", "match_gt_nseg",
                  "dt_match_gt_ndt", "error", "first_file_error", "pass"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inventory", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                         "das", "inventory.csv"))
    ap.add_argument("--outdir", default=os.environ.get("OUT", DEFAULT_OUT))
    ap.add_argument("--nevents", type=int, default=5000)
    ap.add_argument("--retry-errors", action="store_true")
    args = ap.parse_args()
    out = os.path.join(args.outdir, "results", "central_summary.csv")
    os.makedirs(os.path.join(args.outdir, "central"), exist_ok=True)
    os.makedirs(os.path.join(args.outdir, "results"), exist_ok=True)

    rows = []
    with open(args.inventory) as f:
        inventory = list(csv.DictReader(f))
    previous = {}
    if args.retry_errors:
        previous = {r["dataset"]: r for r in pd.read_csv(out, keep_default_na=False).to_dict("records")}
    for ds in inventory:
        if ds["dataset"] in previous and not previous[ds["dataset"]]["error"]:
            rows.append({"pass": 1, **previous[ds["dataset"]]})
            continue
        tag = tag_of(ds["dataset"])
        first_error = ""
        for lfn in [ds["file1"], ds["file2"]]:
            if not lfn:
                continue
            row = {"tag": tag, "dataset": ds["dataset"], "release": ds["release"], "file": lfn}
            try:
                with uproot.open(REDIRECTOR + lfn, timeout=300) as rf:
                    df, nev = dsa_table(rf["Events"], entry_stop=args.nevents)
                df.to_parquet(os.path.join(args.outdir, "central", tag + ".parquet"), index=False)
                row.update(events_read=nev, dsa_muons=len(df), **symptom_counts(df), error="")
            except Exception as e:  # recorded in the summary; the next file is tried once
                row.update(error=f"{type(e).__name__}: {e}".replace("\n", " ")[:300])
            print(tag, row.get("events_read"), row.get("dsa_muons"), row["error"], flush=True)
            if not row["error"] or not ds["file2"] or lfn == ds["file2"]:
                break
            first_error = f"{lfn}: {row['error']}"
        row["first_file_error"] = first_error
        row["pass"] = int(previous[ds["dataset"]].get("pass") or 1) + 1 if ds["dataset"] in previous else 1
        rows.append(row)  # one row per dataset: the file read, or the last error
    summary = pd.DataFrame(rows, columns=SUMMARY_FIELDS)
    for c in SUMMARY_FIELDS[4:13] + ["pass"]:
        summary[c] = pd.to_numeric(summary[c], errors="coerce").astype("Int64")
    summary.to_csv(out, index=False)
    print("->", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
