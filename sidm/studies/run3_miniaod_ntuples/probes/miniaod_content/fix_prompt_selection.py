#!/usr/bin/env python3
"""The first 2024 PromptReco pick (smallest file, run 383033) turned out to be an atypical run (11 kB/event, no
displacedGlobalMuons or displacedTracks in any event). Keep it under the tag data_prompt_run383033 and use as
2024 PromptReco the file that holds the same run and lumi section (383173:457) as the MINIv6NANOv15 file;
that one is read over xrootd, not copied (3.9 GB)."""
lines = [l.split() for l in open("files_selected.txt") if l.strip()]
out = []
for f in lines:
    if f[0] == "2024" and f[1] == "data_prompt":
        old = list(f); old[1] = "data_prompt_run383033"
        new = [f[0], "data_prompt", f[2],
               "/store/data/Run2024F/Muon0/MINIAOD/PromptReco-v1/000/383/173/00000/406f00b2-db38-4a1b-a741-fc074bba5446.root",
               "3892341591", "60711", f[6], "xrootd"]
        out += [new, old]
    else:
        out.append(f)
open("files_selected.txt", "w").write("\n".join(" ".join(f) for f in out) + "\n")
