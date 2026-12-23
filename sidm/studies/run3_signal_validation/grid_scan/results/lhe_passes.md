# Passes of the MadEvent runs behind the chunks of the 40 cm points

Written by `lhe_passes.py report` from `lhe_passes.json.gz` (the run records; code commit 853c4ea1), `lhe_passes_events.json.gz` (the LHE record of the events of the same chunks, from their ntuples; code commit b5d2c338) and `gen_scan.json.gz`: this production, the 14,400 chunks of the 24 points at 40 cm in the five eras. No criterion; added after the generator scan was read, to follow the difference between the chunks of 500 and of 1,000 events (finding 6 of the README). v2 kept no MINIAODSIM, so the passes of its chunks are not known one by one; the weight of its events, read from `lhe_passes_weights.json.gz`, gives the cross section of each of its runs (section on v2 below). The rows of the event scan equal those of `lhe_cuts.json.gz` in the 12 samples that both scans read.

A gridpack serves a request with a MadEvent job (*job* on this page, as distinct from the condor job that makes a chunk), which makes passes over the phase space of its main channel (c c̄, 98% of the cross section): 4,000 points in pass 1, and, if the events that pass 1 leaves are fewer than the request needs, 8,000 and 16,000 points in passes 2 and 3; the events of the last pass are the ones kept. This was read from the gridpack's `gen_ximprove.py` and from the channel logs of 12 runs of one gridpack made by hand (2Mu2E, MBs-500, MDp-1p2; six seeds, requests of 500 and of 1,000 events). Pass 1 keeps a point with the probability of its weight over a target weight, ten times the `twgt` stored in the gridpack; 0 to 4 of its events per run had a weight above the target (at most 0.08% of the cross section). After a failed pass 1 the target was 2.4 times higher, and no event of passes 2 and 3 lay above it. The number needed is the request times the cross section that the job has estimated for the channel so far, over the total cross section stored in the gridpack. Pass 1 does not depend on the request: with one seed it left the same number of events for both request sizes, 958 to 983. That met the six requests of 500 events. Of the six requests of 1,000 events, five needed 980 to 996 events and took three passes; in the sixth, pass 1 left 973 events against 970.56 needed, and the job stopped.

A job that has stopped is checked once more by the driver (`check_events` in `gen_ximprove.py`), against the number of events that the cross section stored for the channel gives for the request, 984.8 here. If the job wrote fewer, the driver runs the channel again with other random numbers and puts the events of the first job behind those of the second in the channel's file. This happened in the sixth run. Its second job, which by the code asks again for the number of events that the first one wrote, left 981 events in pass 1, less than one event short of its need, and took three passes. A run of 1,000 events therefore delivers from pass 1 alone only if pass 1 leaves at least both numbers; none of the 12 runs did. In the seven jobs of the six runs of 1,000 events pass 1 left 0.962 to 1.003 of the number needed.

The events that a run delivers are drawn from those that its jobs left in the main channel and in the minor channels (`unweight` in the gridpack's `lhe_parser.py`). The weights in a channel's file are scaled to the cross section of the channel. The next event is taken from a channel picked at random and, within a channel, in the order of its file; it is kept with the probability of its weight over the largest weight of all; and the first N kept are written, all with one weight. Only if fewer than N are kept is the largest weight lowered, which cuts the weights above it, by up to 1% of the cross section. The 12 runs were repeated with a copy of the gridpack that prints the summary of this step. No weight was cut in any of them: 737 to 974 events were kept of 1,191 to 1,498 for the requests of 500 events, and 1,646 to 1,699 of 1,943 to 3,068 for the requests of 1,000. The events that pass 1 leaves above its target weight reach this step with their full weight (the largest weight was up to 1.34 times the target), so a request of 500 events loses nothing of them. In a run of 500 events, and in a run of 1,000 events whose channel ran once and took several passes, this step therefore takes an unweighted sample of the events that the passes left. Those events are themselves not an exact unweighted sample of the phase space. A MadEvent job keeps a point of a pass if its weight exceeds the target weight times a number between 0 and 1, and it takes these numbers from a generator of their own (`xran1`, called by `unwgt` in the gridpack's `unwgt.f`) that starts from the same state in every run, while the seed of the run moves only the points. By the code, every run of a gridpack therefore tests its points against the same sequence of numbers, and the events kept against one stretch of the sequence have another spectrum of weights than an exact sample has (`unwgt_sequence.py` reproduces the sequence; `pos_scan.md` tests it on the stored events). In the run whose channel ran twice, the channel's file held the 1,629 events of the second job's last pass and behind them the 973 of the first job, each set with about half of the cross section, and 167 of the 1,000 events delivered are events of the first job, a job that the stopping rule had selected. In a run that delivers 1,000 events from pass 1 alone, the events of pass 1 barely cover the request, so where one of them lies above the target weight the largest weight is lowered, by the code, and the weights above it are cut; in the runs seen the weight above the target was at most 0.08% of the cross section. If the events kept still fall short of the request, the run delivers fewer.

The run record of a chunk's LHE file, kept in its MINIAODSIM, holds the cross section that the run estimated and its error. *Error ratio*: the relative error of the chunk's record over the median relative error of the 40 chunks of 500 events of its sample. In the six runs of three passes the error of the record was that of the three passes together, 0.38 of the error of one pass, times the square root of the χ² per degree of freedom of the three passes where that was above 1 (ratios 0.376 to 0.453). The error ratio of a run of several passes therefore starts at 0.38 and has a tail to larger values.

*One pass*: a chunk of 1,000 events with an error ratio of at least 0.92. *Several passes*: below 0.92. The record is that of the last job of the main channel. A chunk of one pass is therefore a run whose last job stopped after pass 1, and a chunk of several passes can also hold events of a first job that stopped after pass 1, as in the run made by hand; the record does not tell such a chunk from the others of its class. *Two runs merged*: the header of the LHE file counts more than 1,000 events; `runcmsgrid.sh` of the gridpack runs MadEvent again for the missing events when a run delivers fewer than requested, and `merge.pl` joins the two files and writes the sum of the two requests into the header, while the chunk holds 1,000 events. The first of the two runs is a run that delivered from pass 1 alone; these chunks are a class of their own.

## Classes of chunks

| channel | chunks | number | error ratio: smallest | 5% | median | 95% | largest | events in the header |
|---|---|---|---|---|---|---|---|---|
| 4Mu | 500 events | 2,400 | 0.939 | 0.974 | 1.000 | 1.028 | 1.064 | 500 |
| 4Mu | 1,000 events, one pass | 920 | 0.920 | 0.974 | 1.003 | 1.031 | 1.062 | 1,000 |
| 4Mu | 1,000 events, several passes | 3,807 | 0.371 | 0.377 | 0.382 | 0.618 | 0.906 | 1,000 |
| 4Mu | 1,000 events, two runs merged | 73 | 0.959 | 0.968 | 0.999 | 1.024 | 1.048 | 1,001 to 1,008 |
| 2Mu2E | 500 events | 2,400 | 0.932 | 0.974 | 1.000 | 1.025 | 1.061 | 500 |
| 2Mu2E | 1,000 events, one pass | 1,206 | 0.942 | 0.973 | 0.999 | 1.029 | 1.084 | 1,000 |
| 2Mu2E | 1,000 events, several passes | 3,524 | 0.371 | 0.376 | 0.382 | 0.603 | 0.892 | 1,000 |
| 2Mu2E | 1,000 events, two runs merged | 70 | 0.954 | 0.970 | 1.001 | 1.022 | 1.025 | 1,001 to 1,013 |

Of the 9,600 chunks of 1,000 events, 2,126 (22.1%) are one pass, 143 (1.5%) are two runs merged and 7,331 (76.4%) are several passes. Pass 1 was kept in 23.6% of them; per mass point of a channel this share lies between 11.8% and 44.5%.

The chunks of 500 events are one pass and none of the 4,800 has an error ratio below 0.932, which places the edge at 0.92. Error ratio of the 7,331 chunks of several passes: 5,309 from 0.37 to 0.4, 783 from 0.4 to 0.47, 582 from 0.47 to 0.55, 404 from 0.55 to 0.65, 219 from 0.65 to 0.8, 22 from 0.8 to 0.85, 12 from 0.85 to 0.92. The smallest is 0.371; four passes would give 0.26. The tail of the several-pass chunks does not end at 0.92: from the numbers in its last two intervals, a few chunks of several passes lie above the edge and are counted as one pass.

The 14,400 seeds in the headers are all distinct (smallest 469,620, largest 899,947,108).

## Cross section of the run record

The cross section of a chunk's record over the mean of the 40 chunks of 500 events of its sample, minus 1; the mean over the chunks of a class, in %. *Error*: from the scatter of the chunks of the class. *Of the reference*: the error of the sample means that the class is compared with, which the chunks of a sample share. *Error in the record*: the median relative error that the record itself gives for one chunk.

| chunks | number | mean [%] | error [%] | of the reference [%] | n σ | scatter of the chunks [%] | error in the record [%] |
|---|---|---|---|---|---|---|---|
| 500 events | 4,800 | 0 (the reference) | - | - | - | 0.71 | 0.80 |
| 1,000 events, one pass | 2,126 | +0.131 | 0.014 | 0.011 | +7.4 | 0.64 | 0.79 |
| 1,000 events, several passes | 7,331 | +0.011 | 0.003 | 0.011 | +1.0 | 0.30 | 0.31 |
| 1,000 events, two runs merged | 143 | -0.151 | 0.038 | 0.014 | -3.7 | 0.46 | 0.70 |

## Lepton acceptance by class of chunk

From the generator scan: the four leptons after the parton shower pass pT > 4 GeV (*pT cut*), \|η\| < 2.4 (*\|η\| cut*), both (*kin*). Difference of the fractions of two classes of chunks, taken within each mass point and era (60 strata per channel) and averaged with the weights n1 n0 / (n1 + n0); percentage points, in brackets n σ. A stratum without chunks of one of the two classes is left out: the merged chunks are present in 41 of the 60 strata of the 4Mu channel and in 37 of the 2Mu2E channel, the other classes in all. The classes of chunks of 1,000 events are compared within the same samples and the same range of chunk numbers. The events of a job of several passes are those of its last pass and a request of 500 events is always met by pass 1, so the rule that stops a job does not select on the events of either class. The exception are the chunks of several passes that also hold events of a first job (introduction), which the record does not show.

| channel | chunks | against | events | events | kin | \|η\| cut | pT cut |
|---|---|---|---|---|---|---|---|
| 4Mu | 1,000 events, one pass | 1,000 events, several passes | 920,000 | 3,807,000 | -0.059 ± 0.047 (-1.3) | +0.029 ± 0.043 (+0.7) | -0.112 ± 0.031 (-3.7) |
| 4Mu | 500 events | 1,000 events, several passes | 1,200,000 | 3,807,000 | -0.086 ± 0.042 (-2.1) | -0.056 ± 0.039 (-1.5) | -0.051 ± 0.028 (-1.8) |
| 4Mu | 500 events | 1,000 events, one pass | 1,200,000 | 920,000 | -0.011 ± 0.056 (-0.2) | -0.065 ± 0.051 (-1.3) | +0.060 ± 0.037 (+1.6) |
| 4Mu | 500 events | 1,000 events, all | 1,200,000 | 4,800,000 | -0.075 ± 0.041 (-1.8) | -0.061 ± 0.038 (-1.6) | -0.030 ± 0.027 (-1.1) |
| 4Mu | 1,000 events, two runs merged | 1,000 events, several passes | 73,000 | 2,570,000 | +0.110 ± 0.144 (+0.8) | +0.091 ± 0.136 (+0.7) | -0.003 ± 0.078 (-0.0) |
| 2Mu2E | 1,000 events, one pass | 1,000 events, several passes | 1,206,000 | 3,524,000 | -0.032 ± 0.045 (-0.7) | +0.074 ± 0.040 (+1.9) | -0.126 ± 0.033 (-3.8) |
| 2Mu2E | 500 events | 1,000 events, several passes | 1,200,000 | 3,524,000 | -0.113 ± 0.045 (-2.5) | -0.093 ± 0.039 (-2.4) | -0.021 ± 0.034 (-0.6) |
| 2Mu2E | 500 events | 1,000 events, one pass | 1,200,000 | 1,206,000 | -0.071 ± 0.055 (-1.3) | -0.170 ± 0.048 (-3.5) | +0.121 ± 0.040 (+3.0) |
| 2Mu2E | 500 events | 1,000 events, all | 1,200,000 | 4,800,000 | -0.107 ± 0.043 (-2.5) | -0.115 ± 0.038 (-3.0) | +0.010 ± 0.032 (+0.3) |
| 2Mu2E | 1,000 events, two runs merged | 1,000 events, several passes | 70,000 | 2,038,000 | +0.047 ± 0.156 (+0.3) | +0.145 ± 0.139 (+1.0) | -0.009 ± 0.108 (-0.1) |
| both | 1,000 events, one pass | 1,000 events, several passes | 2,126,000 | 7,331,000 | -0.044 ± 0.032 (-1.4) | +0.053 ± 0.029 (+1.8) | -0.119 ± 0.023 (-5.2) |
| both | 500 events | 1,000 events, several passes | 2,400,000 | 7,331,000 | -0.100 ± 0.031 (-3.2) | -0.074 ± 0.027 (-2.7) | -0.036 ± 0.022 (-1.7) |
| both | 500 events | 1,000 events, one pass | 2,400,000 | 2,126,000 | -0.043 ± 0.039 (-1.1) | -0.121 ± 0.035 (-3.4) | +0.093 ± 0.027 (+3.4) |
| both | 500 events | 1,000 events, all | 2,400,000 | 9,600,000 | -0.091 ± 0.030 (-3.1) | -0.088 ± 0.027 (-3.3) | -0.010 ± 0.021 (-0.5) |
| both | 1,000 events, two runs merged | 1,000 events, several passes | 143,000 | 4,608,000 | +0.079 ± 0.106 (+0.7) | +0.117 ± 0.097 (+1.2) | -0.006 ± 0.066 (-0.1) |

### The same cuts on the LHE record

The four leptons of the LHE record, before the parton shower, from the event scan; classes, strata and weights as above.

| channel | chunks | against | events | events | kin | \|η\| cut | pT cut |
|---|---|---|---|---|---|---|---|
| 4Mu | 1,000 events, one pass | 1,000 events, several passes | 920,000 | 3,807,000 | -0.083 ± 0.047 (-1.8) | +0.010 ± 0.043 (+0.2) | -0.118 ± 0.030 (-3.9) |
| 4Mu | 500 events | 1,000 events, several passes | 1,200,000 | 3,807,000 | -0.114 ± 0.042 (-2.7) | -0.059 ± 0.039 (-1.5) | -0.070 ± 0.027 (-2.5) |
| 4Mu | 500 events | 1,000 events, one pass | 1,200,000 | 920,000 | -0.005 ± 0.056 (-0.1) | -0.042 ± 0.052 (-0.8) | +0.050 ± 0.036 (+1.4) |
| 4Mu | 500 events | 1,000 events, all | 1,200,000 | 4,800,000 | -0.096 ± 0.041 (-2.3) | -0.059 ± 0.038 (-1.6) | -0.047 ± 0.027 (-1.8) |
| 4Mu | 1,000 events, two runs merged | 1,000 events, several passes | 73,000 | 2,570,000 | +0.070 ± 0.145 (+0.5) | +0.048 ± 0.137 (+0.4) | -0.014 ± 0.077 (-0.2) |
| 2Mu2E | 1,000 events, one pass | 1,000 events, several passes | 1,206,000 | 3,524,000 | -0.026 ± 0.045 (-0.6) | +0.075 ± 0.040 (+1.9) | -0.101 ± 0.033 (-3.1) |
| 2Mu2E | 500 events | 1,000 events, several passes | 1,200,000 | 3,524,000 | -0.104 ± 0.045 (-2.3) | -0.088 ± 0.039 (-2.2) | +0.005 ± 0.033 (+0.2) |
| 2Mu2E | 500 events | 1,000 events, one pass | 1,200,000 | 1,206,000 | -0.073 ± 0.055 (-1.3) | -0.168 ± 0.049 (-3.5) | +0.118 ± 0.040 (+3.0) |
| 2Mu2E | 500 events | 1,000 events, all | 1,200,000 | 4,800,000 | -0.098 ± 0.043 (-2.3) | -0.108 ± 0.038 (-2.9) | +0.030 ± 0.032 (+0.9) |
| 2Mu2E | 1,000 events, two runs merged | 1,000 events, several passes | 70,000 | 2,038,000 | -0.061 ± 0.156 (-0.4) | +0.073 ± 0.140 (+0.5) | -0.027 ± 0.106 (-0.3) |
| both | 1,000 events, one pass | 1,000 events, several passes | 2,126,000 | 7,331,000 | -0.052 ± 0.033 (-1.6) | +0.045 ± 0.029 (+1.5) | -0.109 ± 0.022 (-4.8) |
| both | 500 events | 1,000 events, several passes | 2,400,000 | 7,331,000 | -0.109 ± 0.031 (-3.5) | -0.073 ± 0.028 (-2.6) | -0.033 ± 0.021 (-1.5) |
| both | 500 events | 1,000 events, one pass | 2,400,000 | 2,126,000 | -0.041 ± 0.039 (-1.0) | -0.109 ± 0.035 (-3.1) | +0.086 ± 0.027 (+3.2) |
| both | 500 events | 1,000 events, all | 2,400,000 | 9,600,000 | -0.097 ± 0.030 (-3.3) | -0.084 ± 0.027 (-3.1) | -0.009 ± 0.021 (-0.4) |
| both | 1,000 events, two runs merged | 1,000 events, several passes | 143,000 | 4,608,000 | +0.006 ± 0.106 (+0.1) | +0.060 ± 0.098 (+0.6) | -0.021 ± 0.065 (-0.3) |

### The pT cut, one pass against several passes, by mass

Both channels. *Fail the cut*: the share of all events of the mass in which a lepton has pT < 4 GeV.

| mass | fail the cut [%] | one pass - several passes [percentage points] | n σ |
|---|---|---|---|
| bound state 200 GeV | 22.45 | -0.360 ± 0.071 | -5.1 |
| bound state 500 GeV | 9.34 | -0.088 ± 0.046 | -1.9 |
| bound state 800 GeV | 5.60 | -0.038 ± 0.035 | -1.1 |
| bound state 1000 GeV | 4.28 | -0.035 ± 0.030 | -1.2 |
| dark photon 0.25 GeV | 4.42 | -0.071 ± 0.027 | -2.6 |
| dark photon 1.2 GeV | 11.87 | -0.108 ± 0.043 | -2.5 |
| dark photon 5 GeV | 14.96 | -0.188 ± 0.049 | -3.8 |

The chunks of one pass are 22.1% of the chunks of 1,000 events, so the pT-cut fraction of all chunks of 1,000 events is shifted by about -0.026 percentage points against that of the several-pass chunks.

## Rapidity of the bound state by class of chunk

Mean \|y\| of the bound state on the LHE record, from the event scan. Difference of the means of two classes of chunks within each mass point and era, averaged with the weights n1 n0 / (n1 + n0); errors from the spread over events.

| channel | chunks | against | events | events | difference of the mean \|y\| | n σ |
|---|---|---|---|---|---|---|
| 4Mu | 1,000 events, one pass | 1,000 events, several passes | 920,000 | 3,807,000 | -0.0005 ± 0.0007 | -0.7 |
| 4Mu | 500 events | 1,000 events, several passes | 1,200,000 | 3,807,000 | +0.0008 ± 0.0007 | +1.2 |
| 4Mu | 500 events | 1,000 events, one pass | 1,200,000 | 920,000 | +0.0011 ± 0.0009 | +1.2 |
| 4Mu | 500 events | 1,000 events, all | 1,200,000 | 4,800,000 | +0.0009 ± 0.0007 | +1.3 |
| 4Mu | 1,000 events, two runs merged | 1,000 events, several passes | 73,000 | 2,570,000 | +0.0010 ± 0.0024 | +0.4 |
| 2Mu2E | 1,000 events, one pass | 1,000 events, several passes | 1,206,000 | 3,524,000 | -0.0031 ± 0.0007 | -4.6 |
| 2Mu2E | 500 events | 1,000 events, several passes | 1,200,000 | 3,524,000 | +0.0016 ± 0.0007 | +2.3 |
| 2Mu2E | 500 events | 1,000 events, one pass | 1,200,000 | 1,206,000 | +0.0048 ± 0.0008 | +5.7 |
| 2Mu2E | 500 events | 1,000 events, all | 1,200,000 | 4,800,000 | +0.0024 ± 0.0007 | +3.6 |
| 2Mu2E | 1,000 events, two runs merged | 1,000 events, several passes | 70,000 | 2,038,000 | +0.0019 ± 0.0024 | +0.8 |
| both | 1,000 events, one pass | 1,000 events, several passes | 2,126,000 | 7,331,000 | -0.0019 ± 0.0005 | -3.8 |
| both | 500 events | 1,000 events, several passes | 2,400,000 | 7,331,000 | +0.0012 ± 0.0005 | +2.5 |
| both | 500 events | 1,000 events, one pass | 2,400,000 | 2,126,000 | +0.0030 ± 0.0006 | +5.0 |
| both | 500 events | 1,000 events, all | 2,400,000 | 9,600,000 | +0.0016 ± 0.0005 | +3.5 |
| both | 1,000 events, two runs merged | 1,000 events, several passes | 143,000 | 4,608,000 | +0.0014 ± 0.0017 | +0.9 |

With 22.1% of the chunks of 1,000 events one pass, the mean \|y\| of all chunks of 1,000 events is shifted by about -0.0004 against that of the several-pass chunks.

## The chunks of 500 events against the chunks of several passes

The rule that stops a job selects on neither class, and the step that draws the delivered events cut no weight in the 12 runs made by hand. The two classes are still not expected to agree exactly, because their events were kept against different stretches of the fixed sequence of numbers (above): those of a chunk of 500 events against about the first 2,000 to 2,500 of the 4,000 values of pass 1, those of a chunk of several passes against the values of its last pass, which start about 15,600 values into the sequence in a job of three passes. With the weights of the gridpack run by hand, `unwgt_sequence.py` gives the events of the two classes mean weights that differ by a few tenths of a percent at most (first table of `pos_scan.md`); what that does to kin and \|y\| the code does not say. `pos_scan.md` tests it between stretches whose mean weights differ by 8 to 24 times as much: the events depend on the stretch that accepted them, and the part of the dependence that is linear in the weight makes 5 to 28% of the difference between the two classes in kin, with the opposite sign. A further exception are the chunks of several passes that also hold events of a first job that stopped after pass 1: one of the six runs of 1,000 events made by hand, with 167 of its 1,000 events. How many of the chunks are of this kind is not known. For scale: if every chunk of several passes held that share of events of a first job, and those events were like the events of the one-pass chunks, the difference (chunks of 500 events - chunks of several passes) would be shifted by +0.009 percentage points in kin after the shower, where -0.100 ± 0.031 is seen, and by +0.0006 in \|y\| of the 2Mu2E channel, where +0.0016 ± 0.0007 is seen. The points of both classes are drawn with the same grid: a gridpack run keeps the grid stored in the gridpack fixed (`gen_ximprove.py` starts each MadEvent job without grid adjustment, and each of the 32 channel logs of the 12 runs made by hand says that the grid is kept fixed), and the last pass of a longer run has 16,000 points where pass 1 has 4,000. The rows of the tables above, per era: n σ of the difference (chunks of 500 events - chunks of several passes) within the mass points.

| channel | quantity | 2022 | 2022EE | 2023 | 2023BPix | 2024 | five eras |
|---|---|---|---|---|---|---|---|
| 4Mu | kin, after the shower | -1.8 | -1.2 | -1.1 | -0.6 | +0.0 | -2.1 |
| 4Mu | kin, LHE record | -0.9 | -1.9 | -1.3 | -1.9 | -0.0 | -2.7 |
| 4Mu | bound state \|y\| | +0.1 | -1.3 | +1.0 | +1.8 | +1.0 | +1.2 |
| 2Mu2E | kin, after the shower | +0.3 | -0.1 | -2.6 | -1.5 | -1.8 | -2.5 |
| 2Mu2E | kin, LHE record | +0.2 | +0.4 | -2.3 | -1.6 | -1.9 | -2.3 |
| 2Mu2E | bound state \|y\| | +0.2 | +0.7 | +1.3 | +2.4 | +0.6 | +2.3 |
| both | kin, after the shower | -1.0 | -0.9 | -2.6 | -1.5 | -1.3 | -3.2 |
| both | kin, LHE record | -0.5 | -1.1 | -2.5 | -2.4 | -1.4 | -3.5 |
| both | bound state \|y\| | +0.2 | -0.4 | +1.7 | +3.0 | +1.1 | +2.5 |

The same per mass point (MBs / MDp [GeV]), five eras:

| channel | quantity | 200 / 0.25 | 200 / 1.2 | 200 / 5 | 500 / 0.25 | 500 / 1.2 | 500 / 5 | 800 / 0.25 | 800 / 1.2 | 800 / 5 | 1000 / 0.25 | 1000 / 1.2 | 1000 / 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4Mu | kin, after the shower | -1.2 | -0.7 | -0.8 | +1.9 | -0.6 | -0.9 | -1.0 | -0.4 | -2.0 | -0.8 | -0.1 | -0.1 |
| 4Mu | bound state \|y\| | +1.6 | +1.8 | +0.8 | -1.6 | -2.1 | -1.6 | +1.2 | +0.7 | +1.2 | +1.3 | +0.4 | +0.0 |
| 2Mu2E | kin, after the shower | -0.3 | -2.0 | -0.3 | -0.5 | -1.3 | +0.1 | -0.6 | +0.2 | -0.6 | -1.7 | -0.4 | -1.2 |
| 2Mu2E | bound state \|y\| | +2.2 | +0.7 | -0.7 | -0.2 | +1.8 | -0.3 | +1.1 | -0.4 | +1.3 | +0.5 | +1.3 | +1.0 |

## The seed of a run

The condor job of a chunk draws the seed of its MadEvent run at random. The 14,400 seeds of the run records are distinct and lie between 469,620 and 899,947,108. If the events of a run depended on the size of its seed, the two halves of that range would differ. Chunks with a seed above the median minus chunks with a seed below, each chunk taken against the chunks of its sample and request size: the lepton cuts on the LHE record in percentage points, the mean \|y\| of the bound state, and the cross section of the record in percent; in brackets n σ, the error from the scatter of the chunks. No criterion; added after the tables above were read.

| channel | events per chunk | chunks | kin | pT cut | bound state \|y\| | cross section of the record |
|---|---|---|---|---|---|---|
| 4Mu | 500 | 2,400 | -0.058 ± 0.074 (-0.8) | -0.051 ± 0.046 (-1.1) | +0.0004 ± 0.0012 (+0.3) | -0.074 ± 0.029 (-2.6) |
| 4Mu | 1,000 | 4,800 | +0.043 ± 0.036 (+1.2) | +0.022 ± 0.023 (+0.9) | -0.0003 ± 0.0006 (-0.6) | +0.001 ± 0.010 (+0.1) |
| 2Mu2E | 500 | 2,400 | -0.036 ± 0.074 (-0.5) | -0.057 ± 0.055 (-1.0) | -0.0018 ± 0.0011 (-1.6) | -0.047 ± 0.029 (-1.6) |
| 2Mu2E | 1,000 | 4,800 | -0.034 ± 0.038 (-0.9) | +0.015 ± 0.028 (+0.5) | -0.0000 ± 0.0006 (-0.0) | +0.003 ± 0.012 (+0.3) |

The 16 values have χ² = 18.8 / 16; the largest is 2.6σ. The values of a row come from the same events (kin contains the pT cut), so they are not independent and the χ² is a rough measure. The errors of the rows of 500 events are of the size of the differences between the request sizes in the tables above: a dependence on the seed of that size would show at about 1σ here, so the test is sensitive only to a dependence about twice as large.

## v2: the cross section of each run, from the weight of its events

v2 kept no run record. Its ntuples keep the weight of each event on the LHE record, and MadEvent gives every event of a file the weight (cross section of the run) / (events in the file). `lhe_passes.py weights` read this weight and the LHE record of the events in v2's 14,400 chunks of the 40 cm points and, as a control, in this production's 2,880 chunks of 2024 (`lhe_passes_weights.json.gz`, code commit af4782c1). No criterion; added after the classes of this production's chunks were read. This weight is twice as large in a chunk of 500 events as in a chunk of 1,000 of the same sample. The generator weight that the analysis reads, `genWeight`, is 1 for every event of the four chunks looked at by hand, one of each request size in each production, so the request size does not enter the weight of an event there.

Control, this production's chunks of 2024: all events of a chunk carry one weight, in the merged chunks as well; the weight times the events in the header equals the cross section of the run record within 7e-06, the digits of the weight in the LHE file; and the counts and sums of the LHE record equal those of the event scan. *Cross section of a chunk* below: the weight times the request, 500 events for chunks 0 to 39 and 1,000 for chunks 40 to 119; for this production, the cross section of the record times the request over the events in the header, which is the same number. For a merged chunk it is lower than the cross section of the record by the 0.1% to 1.3% that the header counts above 1,000; v2's merged chunks cannot be told apart.

| production | channel | chunks | number | mean against the chunks of 500 events of the sample [%] | error [%] | scatter of the chunks [%] |
|---|---|---|---|---|---|---|
| this production | 4Mu | 500 events | 2,400 | 0 (the reference) | - | 0.704 |
| this production | 4Mu | 1,000 events | 4,800 | +0.013 | 0.016 | 0.378 |
| this production | 2Mu2E | 500 events | 2,400 | 0 (the reference) | - | 0.718 |
| this production | 2Mu2E | 1,000 events | 4,800 | +0.050 | 0.016 | 0.439 |
| this production | both | 500 events | 4,800 | 0 (the reference) | - | 0.711 |
| this production | both | 1,000 events | 9,600 | +0.031 | 0.011 | 0.410 |
| v2 | 4Mu | 500 events | 2,400 | 0 (the reference) | - | 0.680 |
| v2 | 4Mu | 1,000 events | 4,800 | +0.008 | 0.015 | 0.386 |
| v2 | 2Mu2E | 500 events | 2,400 | 0 (the reference) | - | 0.739 |
| v2 | 2Mu2E | 1,000 events | 4,800 | +0.031 | 0.016 | 0.423 |
| v2 | both | 500 events | 4,800 | 0 (the reference) | - | 0.710 |
| v2 | both | 1,000 events | 9,600 | +0.020 | 0.011 | 0.405 |

A request other than 500 or 1,000 events in a range of v2's chunks would move the cross sections of that range by the ratio of the two numbers. Cross section of v2 over that of this production, from the chunks of 500 events of each sample, the mean over the samples and χ² of the samples against no difference: 4Mu: +0.008 ± 0.019%, χ² = 48.0 / 60; 2Mu2E: +0.020 ± 0.021%, χ² = 62.3 / 60; both: +0.014 ± 0.014%, χ² = 110.3 / 120. The chunks that kept pass 1 have a higher cross section (class table above). In this production the mean of all chunks of 1,000 events lies +0.031 ± 0.011% above the chunks of 500 events, the two channels together: +0.023% from the chunks that kept pass 1 and +0.008% from the chunks of several passes. v2 shows +0.020 ± 0.011%.

### Share of the runs of 1,000 events that kept pass 1

A run of several passes estimates its cross section from seven times the points of pass 1, so the cross sections of the chunks of several passes scatter less (0.30%) than those of the chunks that kept pass 1 (0.64%). *Far*: a chunk of 1,000 events whose cross section lies more than 0.8 relative errors of one pass from the mean of the chunks of 500 events of its sample; the relative error of one pass is the median of the run records of this production's chunks of 500 events of the mass point, and the cut was chosen on this production's chunks, before v2's cross sections were read. In this production 35.3% of the chunks that kept pass 1 are far and 4.0% of the chunks of several passes, so the share of far chunks follows the share of runs that kept pass 1: a difference of the far shares, divided by 0.313, is a difference of the shares of pass 1. The share of pass 1 is a property of the gridpack of a mass point and of the request; it is the same in the two productions if they ran the same gridpacks with the same requests.

| channel | MBs / MDp [GeV] | this production: pass 1 kept, from the classes [%] | this production: far [%] | v2: far [%] | v2 - this production, n σ (binomial errors) |
|---|---|---|---|---|---|
| 4Mu | 200 / 0.25 | 11.8 | 7.0 | 7.0 | +0.0 |
| 4Mu | 200 / 1.2 | 18.8 | 8.5 | 10.5 | +1.0 |
| 4Mu | 200 / 5 | 18.5 | 10.2 | 10.5 | +0.1 |
| 4Mu | 500 / 0.25 | 22.2 | 7.8 | 10.0 | +1.1 |
| 4Mu | 500 / 1.2 | 14.5 | 8.8 | 5.5 | -1.8 |
| 4Mu | 500 / 5 | 22.8 | 9.5 | 9.0 | -0.2 |
| 4Mu | 800 / 0.25 | 26.8 | 14.5 | 12.5 | -0.8 |
| 4Mu | 800 / 1.2 | 21.5 | 11.0 | 9.8 | -0.6 |
| 4Mu | 800 / 5 | 19.8 | 7.2 | 12.8 | +2.6 |
| 4Mu | 1000 / 0.25 | 25.8 | 10.5 | 9.8 | -0.4 |
| 4Mu | 1000 / 1.2 | 30.0 | 10.0 | 13.0 | +1.3 |
| 4Mu | 1000 / 5 | 16.0 | 9.8 | 7.2 | -1.3 |
| 2Mu2E | 200 / 0.25 | 31.5 | 15.2 | 13.5 | -0.7 |
| 2Mu2E | 200 / 1.2 | 15.5 | 11.0 | 11.8 | +0.3 |
| 2Mu2E | 200 / 5 | 18.5 | 9.8 | 10.2 | +0.2 |
| 2Mu2E | 500 / 0.25 | 39.2 | 17.0 | 16.0 | -0.4 |
| 2Mu2E | 500 / 1.2 | 12.2 | 9.0 | 5.2 | -2.1 |
| 2Mu2E | 500 / 5 | 25.0 | 15.2 | 9.0 | -2.7 |
| 2Mu2E | 800 / 0.25 | 39.8 | 14.8 | 15.0 | +0.1 |
| 2Mu2E | 800 / 1.2 | 22.8 | 13.0 | 11.2 | -0.8 |
| 2Mu2E | 800 / 5 | 20.8 | 10.0 | 9.0 | -0.5 |
| 2Mu2E | 1000 / 0.25 | 44.5 | 19.2 | 15.8 | -1.3 |
| 2Mu2E | 1000 / 1.2 | 29.0 | 14.2 | 12.2 | -0.8 |
| 2Mu2E | 1000 / 5 | 20.2 | 9.8 | 9.8 | +0.0 |
| both | all | 23.6 | 11.4 | 10.7 | -1.5 |

Over the 24 mass points, with the binomial errors of the table: χ² = 32.3 / 24 for v2's far shares against this production's. The far shares of this production range from 7.0% to 19.2% between the mass points, and v2's follow them with a correlation coefficient of 0.69. All mass points together, v2 - this production: -0.70 ± 0.45 points of far share. The chunks of a sample share the mean of its chunks of 500 events, so they are not independent and the binomial errors are too small: the scatter of the 120 samples gives 0.56 points for all mass points together, 1.24 times the binomial error. With that factor on every error, the last column shrinks to -1.2 for all mass points together and to at most 2.2 in a mass point, and χ² = 20.9 / 24. The difference is then -2.2 ± 1.8 points of the share of pass 1, which is 23.6% in this production.

### The LHE record of v2's chunks against this production's

This production - v2 within a request size, on the LHE record: the lepton cuts as in the tables above and the mean \|y\| of the bound state, the difference taken within each mass point and era; fractions in percentage points, in brackets n σ. The generator scan gives the same comparison after the parton shower, for all decay lengths (`gen_scan.md`).

| channel | events per chunk | kin | \|η\| cut | pT cut | bound state \|y\| |
|---|---|---|---|---|---|
| 4Mu | 500 | -0.026 ± 0.052 (-0.5) | -0.021 ± 0.048 (-0.4) | -0.017 ± 0.034 (-0.5) | -0.0003 ± 0.0008 (-0.3) |
| 4Mu | 1,000 | +0.046 ± 0.026 (+1.8) | +0.039 ± 0.024 (+1.6) | +0.029 ± 0.017 (+1.7) | -0.0002 ± 0.0004 (-0.4) |
| 2Mu2E | 500 | -0.080 ± 0.054 (-1.5) | -0.078 ± 0.048 (-1.6) | +0.025 ± 0.040 (+0.6) | +0.0028 ± 0.0008 (+3.4) |
| 2Mu2E | 1,000 | +0.031 ± 0.027 (+1.2) | +0.043 ± 0.024 (+1.8) | -0.001 ± 0.020 (-0.0) | +0.0001 ± 0.0004 (+0.1) |
| both | 500 | -0.053 ± 0.038 (-1.4) | -0.050 ± 0.034 (-1.5) | +0.004 ± 0.026 (+0.1) | +0.0013 ± 0.0006 (+2.2) |
| both | 1,000 | +0.039 ± 0.019 (+2.1) | +0.041 ± 0.017 (+2.4) | +0.014 ± 0.013 (+1.1) | -0.0001 ± 0.0003 (-0.2) |

Two chunks with the same LHE events have the same counts and the same sums of \|y\| and y² on the LHE record. Among the 28,800 chunks of the two productions at 40 cm, 0 have the counts and sums of another chunk, so none of them is a copy of another; chunks that share single events would not be seen this way.

## The difference between the chunk sizes in two parts

In each sample, (chunks of 500 events - all chunks of 1,000 events) = (several passes - all chunks of 1,000 events) + (chunks of 500 events - several passes). The first part is what the one-pass chunks do to the chunks of 1,000 events: it vanishes if they are like the others. It belongs to the gridpack, so any production that requests 1,000 events has it. The second part vanishes for exact unweighted samples; the two classes were accepted against different stretches of the generator's sequence (above), so it need not vanish here. The three differences have one weight per sample, n1 n0 / (n1 + n0) of the first, so that the parts add up; their values differ slightly from the tables above, where each pair of classes has its own weights. Last columns: the first difference in v2, after the shower from the generator scan and on the LHE record from the weight scan (v2's chunks cannot be split into the parts); the first difference of this production minus that of v2, which vanishes on average if the two productions differ in their seeds only; and the mean of the two productions, which in that case estimates what the request size does and is to be compared with the column 'several passes - all of 1,000 events'. The error of the mean is multiplied by the n σ of the difference of the two productions where that is above 1. Fractions in percentage points, in brackets n σ.

| channel | quantity | 500 events - all of 1,000 events | several passes - all of 1,000 events | 500 events - several passes | v2: 500 events - all of 1,000 events | this production - v2 | mean of the two productions |
|---|---|---|---|---|---|---|---|
| 4Mu | kin, after the shower | -0.075 ± 0.041 (-1.8) | +0.010 ± 0.009 (+1.0) | -0.085 ± 0.042 (-2.0) | -0.023 ± 0.041 (-0.6) | -0.052 ± 0.058 (-0.9) | -0.049 ± 0.029 (-1.7) |
| 4Mu | \|η\| cut, after the shower | -0.061 ± 0.038 (-1.6) | -0.007 ± 0.009 (-0.8) | -0.054 ± 0.039 (-1.4) | -0.016 ± 0.038 (-0.4) | -0.045 ± 0.053 (-0.9) | -0.038 ± 0.027 (-1.4) |
| 4Mu | pT cut, after the shower | -0.030 ± 0.027 (-1.1) | +0.021 ± 0.006 (+3.6) | -0.051 ± 0.028 (-1.9) | +0.011 ± 0.027 (+0.4) | -0.041 ± 0.038 (-1.1) | -0.010 ± 0.020 (-0.5) |
| 4Mu | kin, LHE record | -0.096 ± 0.041 (-2.3) | +0.015 ± 0.009 (+1.6) | -0.111 ± 0.042 (-2.6) | -0.023 ± 0.041 (-0.6) | -0.073 ± 0.058 (-1.2) | -0.060 ± 0.036 (-1.6) |
| 4Mu | \|η\| cut, LHE record | -0.059 ± 0.038 (-1.6) | -0.003 ± 0.009 (-0.3) | -0.056 ± 0.039 (-1.5) | +0.001 ± 0.038 (+0.0) | -0.060 ± 0.054 (-1.1) | -0.029 ± 0.030 (-1.0) |
| 4Mu | pT cut, LHE record | -0.047 ± 0.027 (-1.7) | +0.023 ± 0.006 (+3.9) | -0.069 ± 0.027 (-2.5) | -0.001 ± 0.027 (-0.0) | -0.046 ± 0.038 (-1.2) | -0.024 ± 0.023 (-1.0) |
| 4Mu | bound state \|y\|, LHE record | +0.0009 ± 0.0007 (+1.3) | +0.0001 ± 0.0001 (+0.5) | +0.0008 ± 0.0007 (+1.2) | +0.0010 ± 0.0007 (+1.5) | -0.0001 ± 0.0009 (-0.1) | +0.0009 ± 0.0005 (+2.0) |
| 2Mu2E | kin, after the shower | -0.107 ± 0.043 (-2.5) | +0.005 ± 0.012 (+0.4) | -0.112 ± 0.044 (-2.5) | -0.004 ± 0.043 (-0.1) | -0.104 ± 0.061 (-1.7) | -0.055 ± 0.052 (-1.1) |
| 2Mu2E | \|η\| cut, after the shower | -0.115 ± 0.038 (-3.0) | -0.020 ± 0.010 (-2.0) | -0.094 ± 0.039 (-2.4) | -0.006 ± 0.038 (-0.2) | -0.109 ± 0.053 (-2.0) | -0.060 ± 0.054 (-1.1) |
| 2Mu2E | pT cut, after the shower | +0.010 ± 0.032 (+0.3) | +0.029 ± 0.008 (+3.5) | -0.019 ± 0.033 (-0.6) | +0.004 ± 0.032 (+0.1) | +0.006 ± 0.046 (+0.1) | +0.007 ± 0.023 (+0.3) |
| 2Mu2E | kin, LHE record | -0.098 ± 0.043 (-2.3) | +0.006 ± 0.012 (+0.5) | -0.104 ± 0.044 (-2.3) | +0.013 ± 0.043 (+0.3) | -0.111 ± 0.061 (-1.8) | -0.042 ± 0.056 (-0.8) |
| 2Mu2E | \|η\| cut, LHE record | -0.108 ± 0.038 (-2.9) | -0.020 ± 0.010 (-1.9) | -0.089 ± 0.039 (-2.2) | +0.013 ± 0.038 (+0.3) | -0.121 ± 0.054 (-2.3) | -0.048 ± 0.061 (-0.8) |
| 2Mu2E | pT cut, LHE record | +0.030 ± 0.032 (+0.9) | +0.023 ± 0.008 (+2.8) | +0.007 ± 0.033 (+0.2) | +0.004 ± 0.032 (+0.1) | +0.025 ± 0.045 (+0.6) | +0.017 ± 0.022 (+0.8) |
| 2Mu2E | bound state \|y\|, LHE record | +0.0024 ± 0.0007 (+3.6) | +0.0008 ± 0.0002 (+4.2) | +0.0016 ± 0.0007 (+2.4) | -0.0004 ± 0.0007 (-0.6) | +0.0028 ± 0.0009 (+3.0) | +0.0010 ± 0.0014 (+0.7) |
| both | kin, after the shower | -0.091 ± 0.030 (-3.1) | +0.007 ± 0.007 (+1.0) | -0.099 ± 0.031 (-3.2) | -0.013 ± 0.030 (-0.4) | -0.078 ± 0.042 (-1.9) | -0.052 ± 0.039 (-1.3) |
| both | \|η\| cut, after the shower | -0.088 ± 0.027 (-3.3) | -0.014 ± 0.007 (-2.0) | -0.074 ± 0.027 (-2.7) | -0.011 ± 0.027 (-0.4) | -0.077 ± 0.038 (-2.0) | -0.049 ± 0.039 (-1.3) |
| both | pT cut, after the shower | -0.010 ± 0.021 (-0.5) | +0.025 ± 0.005 (+4.9) | -0.035 ± 0.022 (-1.6) | +0.007 ± 0.021 (+0.4) | -0.018 ± 0.030 (-0.6) | -0.001 ± 0.015 (-0.1) |
| both | kin, LHE record | -0.097 ± 0.030 (-3.3) | +0.010 ± 0.007 (+1.4) | -0.107 ± 0.031 (-3.5) | -0.005 ± 0.030 (-0.2) | -0.092 ± 0.042 (-2.2) | -0.051 ± 0.046 (-1.1) |
| both | \|η\| cut, LHE record | -0.084 ± 0.027 (-3.1) | -0.011 ± 0.007 (-1.6) | -0.072 ± 0.028 (-2.6) | +0.007 ± 0.027 (+0.3) | -0.091 ± 0.038 (-2.4) | -0.038 ± 0.045 (-0.8) |
| both | pT cut, LHE record | -0.009 ± 0.021 (-0.4) | +0.023 ± 0.005 (+4.5) | -0.031 ± 0.021 (-1.5) | +0.002 ± 0.021 (+0.1) | -0.010 ± 0.029 (-0.4) | -0.003 ± 0.015 (-0.2) |
| both | bound state \|y\|, LHE record | +0.0016 ± 0.0005 (+3.5) | +0.0004 ± 0.0001 (+3.6) | +0.0012 ± 0.0005 (+2.5) | +0.0003 ± 0.0005 (+0.6) | +0.0013 ± 0.0007 (+2.0) | +0.0009 ± 0.0007 (+1.4) |
