# The four trigger paths over the Run 3 golden JSONs: prescales and L1 seeds

Question: were the four trigger paths of the analysis (`HLT_DoubleL2Mu23NoVtx_2Cha`,
`HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed`, `HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4`,
`HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4`) unprescaled in 2022, 2023 and 2024, and which of their L1 seeds
were enabled when. Read on 2026-12-11 from the luminosity database with `brilcalc`, per lumisection of the golden
JSONs `Cert_Collisions2022_355100_362760_Golden.json`, `Cert_Collisions2023_366442_370790_Golden.json` and
`Cert_Collisions2024_378981_386951_Golden.json`, and for three runs from the trigger bits in data. No efficiency is
measured here.

## Result

| year | runs | recorded luminosity (fb⁻¹) | four paths live at total prescale 1 (fb⁻¹) | share |
|---|---|---|---|---|
| 2022 | 362 | 34.761 | 34.750 | 99.969% |
| 2023 | 189 | 28.281 | 28.255 | 99.907% |
| 2024 | 475 | 109.947 | 109.289 by the database, 109.943 with the three runs below | 99.401%, 99.996% |

"Live" means HLT prescale 1 and at least one L1 seed at prescale 1. The four paths have the same numbers in each
year. The luminosity is the one of `normtag_PHYSICS.json` (see "Which normtag"). Where the paths were not live:

- 2022: HLT prescale 0 for 0.007 fb⁻¹ (in 7 runs), every L1 seed at 0 for 0.004 fb⁻¹ (in 9 runs).
- 2023: HLT prescale 0 for 0.015 fb⁻¹ (in 8 runs), a total prescale of 4 to 20 for 0.010 fb⁻¹ (runs 367062,
  367064 and 367070), every L1 seed at 0 for 0.001 fb⁻¹.
- 2024: the database has no prescale row for the paths in three runs, 380126, 380127 and 380128 (fill 9574,
  2024-04-29 and 30; 0.654 fb⁻¹, 0.595% of the year). It has none for any other path of these runs either
  (`HLT_IsoMu24` checked), so it does not say whether the paths ran. They did: see "The three runs". A further
  0.004 fb⁻¹ in 15 runs lies in lumisections before the first row of a run's table.

The per-lumisection sum reproduces what `brilcalc lumi --hltpath` returns for each path and year (34.750, 28.256
and 109.289 fb⁻¹).

### L1 seeds

Share of the live luminosity in which each seed of the paths was at prescale 1. No seed was at a prescale other
than 0 or 1 while the paths were live.

| seed | 2022 | 2023 | 2024 |
|---|---|---|---|
| `L1_DoubleMu_15_5_SQ` | 100% | 100% | 100% |
| `L1_DoubleMu_15_7` | 100% | 100% | 100% |
| `L1_TripleMu_5_3_3` | 100% | 100% | 100% |
| `L1_DoubleMu4p5_SQ_OS_dR_Max1p2` | 100% | 100% | 100% |
| `L1_DoubleMu0er1p5_SQ_OS_dR_Max1p4` | 100% | 100% | 34.715% |
| `L1_DoubleMu0er1p4_SQ_OS_dR_Max1p4` | not a seed | not a seed | 100% |
| `L1_DoubleMu0_Upt15_Upt7` | 100% | 85.551% | 100% |
| `L1_DoubleMu0_Upt6_IP_Min1_Upt4` | 100% | 85.551% | 100% |
| `L1_DoubleMu0_Upt{6,7,8}_SQ_er2p0` | not a seed | not a seed | 92.144% |
| `L1_DoubleMu{6_Upt6,7_Upt7,8_Upt8}_SQ_er2p0` | not a seed | not a seed | 0% (never enabled) |

- 2022: the two `Mu25_Eta2p4` paths had the four seeds of 2018 in their first nine runs (355443 to 355769, 0.256%
  of the live luminosity), with `L1_DoubleMu_12_5` at prescale 0; from run 355862 on they have the seven seeds of
  the two `Mu23` paths.
- 2023: the two seeds on the muon pT measured without the vertex constraint were at 0 in 57 runs between 366801
  and 367416 (14.449% of the live luminosity).
- 2024: the three loose seeds `L1_DoubleMu0_Upt{6,7,8}_SQ_er2p0` were at 0 up to run 380360 (7.856%) and at 1
  from run 380377 on. `L1_DoubleMu0er1p5_SQ_OS_dR_Max1p4` is on or off with the prescale column inside the same
  runs; its `er1p4` twin is always on.

So the L1 acceptance of the paths is not the same over a year: 2023 has two periods and 2024 has two. A trigger
efficiency for Run 3 is measured per period, or weighted with these shares. The simulation applies no prescales:
a seed in the seed list of the simulated menu is on for every simulated event, also for the share of the luminosity
in which the data had it at 0.

### How much the signal depends on the seeds that change

`l1_seed_dependence_signal.py` reads the HLT and L1 bits of 23 simulated 2024 signal samples (2,000 to 4,000 events
each; 4mu and 2mu2e, bound-state masses of 200, 500 and 1,000 GeV, dark-photon masses of 0.25, 1.2 and 5 GeV,
lifetimes from 0.004 to 80 mm) and counts, among the events that pass the OR of the four paths, those whose L1
decision holds with fewer seeds (`l1_seed_dependence_signal.txt`):

| seeds kept | share of the events passing the paths, lowest and highest sample |
|---|---|
| the ten that were on from run 380377 | 99.75% (1,603 of 1,607) to 100% |
| the seven that were on all of 2024 | 99.32% (1,596 of 1,607) to 100% |
| the seven of the 2022 and 2023 list | 99.32% (1,596 of 1,607) to 100% |
| the same without the two `Upt` seeds that were off for 14.4% of 2023 | 98.94% (1,590 of 1,607) to 100% |
| `L1_DoubleMu_15_5_SQ`, `L1_DoubleMu_15_7`, `L1_TripleMu_5_3_3`, the three shared with 2018 | 98.17% (429 of 437) to 100% |

So in the 2024 simulation the seeds that were switched on or off during a year carry little of the accepted signal:
at most 0.7% is lost with the list of 2024 up to run 380360, at most 1.1% with the 2023 list without its two `Upt`
seeds, and the three seeds shared with 2018 alone accept more than 98%. In the other direction, up to 0.25% of the
simulated events that pass the paths (4 of 1,607) do so only through seeds that the data had off for most or all of
2024. This is the simulated L1 response of one year to close and displaced muon pairs; it is not checked against
data here, and no 2022 or 2023 simulation was read.

### The three runs

`trigger_bits_in_data.py` reads the trigger bits of runs 380126, 380127 and 380128 and of two neighbours (380115
before, 380195 after) from the central NanoAOD of `Muon0` (PromptReco), in the golden lumisections
(`trigger_bits_in_data.txt`; the luminosity per run is at the end of `summary.txt`):

| run | golden lumisections (with events) | recorded luminosity (pb⁻¹) | `HLT_IsoMu24` events | events passing the OR of the four paths | OR / `HLT_IsoMu24` | `HLT_IsoMu24` per pb⁻¹ | OR per pb⁻¹ |
|---|---|---|---|---|---|---|---|
| 380115 | 1,792 (1,792) | 611.71 | 3,960,960 | 423,516 | 0.1069 | 6,475 | 692 |
| 380126 | 952 (948) | 382.44 | 2,483,303 | 274,678 | 0.1106 | 6,493 | 718 |
| 380127 | 535 (533) | 170.66 | 1,109,844 | 115,174 | 0.1038 | 6,503 | 675 |
| 380128 | 387 (386) | 100.62 | 657,033 | 65,717 | 0.1000 | 6,530 | 653 |
| 380195 | 7 (7) | 2.95 | 19,034 | 2,122 | 0.1115 | 6,452 | 719 |

`Muon0` holds every second event of the muon stream, in all five runs alike. The seven golden lumisections without
events (433, 434, 798 and 799 of run 380126, 534 and 535 of 380127, 1 of 380128) have a recorded luminosity of
0.0001 pb⁻¹ or less in the database. No lumisection with events lacks an event passing the OR, and per lumisection
the ratio to `HLT_IsoMu24` stays between 0.077 and 0.135 in the three runs (0.070 to 0.132 in run 380115). The
paths therefore ran at prescale 1 through the three runs, as `HLT_IsoMu24` did: both yields per pb⁻¹ are those of
the neighbours. The three runs follow each other in one fill, and the ratio falls with the pileup along it (0.111,
0.104, 0.100).

The L1 bits of the same events (NanoAOD stores the final L1 decision, after prescales) give the seed configuration
of the three runs: the eight seeds that the database lists at prescale 1 for the neighbouring runs fire, and the
three `L1_DoubleMu0_Upt{6,7,8}_SQ_er2p0` and the three `L1_DoubleMu{6_Upt6,7_Upt7,8_Upt8}_SQ_er2p0` seeds have no
event in any of the five runs. For 380115 and 380195 that is what the database says, which checks the reading of
the bits.

### Which normtag

The luminosities above are those of `normtag_PHYSICS.json`, the file of the calibrations approved for physics
according to the README of the normtag repository (on cvmfs, dated 2025-12-19; tags `avg23v01` for 2023 and
`avgLumi24_v1` for 2024). The 2024 figure used in the group, 109.29 fb⁻¹ in 472 runs with 0.654 fb⁻¹ outside, is
this one: 109.289 fb⁻¹ live, 109.294 in the 472 runs that have a prescale table, 0.654 in the three that do not.

`normtag_BRIL.json`, the file of the best available luminometer, is not a substitute for 2024: it gives 111
lumisections of the golden JSON a negative luminosity (all from the `PLTZERO` source, -4.258 fb⁻¹ in total), so
104.635 fb⁻¹ for the year as returned and 108.893 without them. In 2022 the two files give the same numbers, in
2023 they differ by 0.07% (28.301 against 28.281 fb⁻¹). Without a normtag (the online luminosity) the three years
have 34.310, 28.029 and 109.914 fb⁻¹.

## Not covered

- The efficiency of the paths, and whether the definitions of the seeds themselves changed between years.
- 2022 before run 355100 and anything outside the golden JSONs.
- The recommendation page of the luminosity group. The choice of `normtag_PHYSICS.json` follows the README of the
  normtag repository; which luminosity and uncertainty the analysis quotes for Run 3 follows that page.
- `Muon1`, the other half of the stream, for the three runs.

## Reproduce

On lxplus (the scripts use the `brilws` container from cvmfs and write next to themselves; about five minutes):

    ./run_lumi.sh          # per run, per lumisection (three normalisations) and per path
    ./run_prescales.sh     # the prescale table of each of the 1,026 runs
    python3 summarise.py . 380115 380126 380127 380128 380195 > summary.txt

On cmslpc, in a CMSSW environment with a grid proxy, for the trigger bits in the data of given runs:

    python3 trigger_bits_in_data.py Cert_Collisions2024_378981_386951_Golden.json 380115 380126 380127 380128 380195 > trigger_bits_in_data.txt

With the analysis environment, on signal ntuples of the Run 3 production:

    python l1_seed_dependence_signal.py <signal files> > l1_seed_dependence_signal.txt

`summary.txt`, `trigger_bits_in_data.txt` and `l1_seed_dependence_signal.txt` are the outputs quoted above.
