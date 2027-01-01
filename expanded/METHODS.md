# Bank comparison and reproduction

[Report](README.md) · [Pre-evaluation plan](PLAN.md) · [Frozen cuts and hashes](results/frozen.json) · [Earlier pipeline](../followup/METHODS.md)

## Data and timing of decisions

I used [GWOSC O3a 4 kHz R1 data](https://gwosc.org/O3/O3a/), the [GWTC-2.1 confident catalog](https://gwosc.org/GWTC-2.1/) and [Gravity Spy machine classifications](https://zenodo.org/records/5649212). Each start specifies a public 4,096-second file at both Hanford and Livingston.

| Purpose | GPS starts |
|---|---|
| Earlier calibration | 1240944640, 1241718784, 1242456064 |
| Design event only | 1246486528 |
| Fresh evaluation | 1242312704, 1242439680, 1243533312, 1246523392, 1248329728, 1253322752 |

The six new starts are disjoint from all nine earlier files. They are interleaved in calendar time. I selected them by catalog and metadata to include higher and lower masses. No inference about the relative prevalence of those groups follows. All six were used. The existing calibration and event files were cached. The 12 new file sizes were checked against metadata and their [SHA-256 hashes](inputs.json) recorded.

The target informed both the grid extension and the conservative veto. The plan and score functions were fixed and hashed with calibration outputs before the test. The additional checksum file called pretest.sha256 covers the final assembly inputs. It was generated as the last download finished, after processing of earlier pairs had begun. These are local integrity checks, without an independent preregistration timestamp. The alternate noise estimates, neighboring tile replay and optical timing study are diagnostics.

## Shared search

The [unchanged filtering module](../followup/detector.py) provides data quality masks, resampling, adjacent 64-second PSD estimates, event exclusions, log templates and central injections. Require valid DATA, CBC and BURST CAT1 and CAT2 at both sites and exclude hardware injections other than continuous waves. Remove the catalog second and eight seconds on either side from background and PSD estimation. The stored strain is resampled to 1,024 Hz. Process four central seconds of each tapered eight-second buffer, retaining one maximum per one-second tile. Match 32–400 Hz, with ±1 Hz excluded around 60 Hz harmonics, separate complex responses, common shape and ±5 samples of lag at 512 Hz. Each PSD uses the partner half of the same 128-second interval. Seven circular time slides of Livingston by 2 through 8 four-second strides stay inside each 64-second interval.

The log family has the original 30 shapes with phase 2πa log(time to endpoint / 0.05 s). The expanded [grid](results/bank.csv) uses the IMRPhenomD approximant from LALSimulation. All 26 detector-frame masses are crossed with mass ratios 1, 0.6 and 0.3 and common aligned spins −0.70, −0.35, 0, 0.35 and 0.70. The grid contains the original ten geometric masses from 32 to 105 solar masses and sixteen masses from 110 to 260 in steps of 10. IMRPhenomXAS binary injections have continuous parameters and independent generation from the fitted waveform model. The search omits precession and higher modes.

Write L for the maximum weaker-site log power, B for the original binary maximum, M for the maximum among the 48 added mass-only templates and E for the maximum among all 360 added templates. The ordinary contrast threshold c = 1.2008304595947266 comes from the earlier study. The following gates each also require L to exceed the method's own calibrated power floor.

| Method | Gate |
|---|---|
| base | L − B > c |
| mass | L − max(B,M) > c |
| direct | L − max(B,E) > c |
| guard | base, unless E > L and the summed power difference exceeds 2 ln(360) |

The summed difference uses the sum at the new binary weaker-site winner minus the largest sum over all allowed log shapes, times and delays. Among identical weaker-site scores the new binary fit takes the first maximum in shape and Hanford sample order after maximizing Livingston locally. The guard threshold 11.7722 is a heuristic. Correlated templates, free timing, non-Gaussian noise and different maximizations prevent assigning a likelihood significance to it.

For background only, the extra bank can be skipped below L = 10 on calibration and L = 12.5 on fresh data. Columns for skipped new shapes use −1. These seconds remain in the denominator. The cutoff is checked below all decision floors, including bootstrap replicates, and never applied to injections or events. The sparse search translates already tapered buffers by whole seconds via their Fourier phases. Regression tests compare the results with evaluating unshifted buffers at the original times.

## Calibration, evaluation and uncertainty

On the early time slides each floor is the next descending score after the allowed exceedances, with strict comparison and vetoed tiles counted in total exposure. The target of 6/h permits 120 exceedances in 72,500 seconds, or 5.96/h. The four floors were 15.52852, 15.50920, 15.10009 and 15.52852. Real catalog events use the centered window defined in the previous study. The additional replay reuses the same target under eight PSD choices and two tile placements, including the nominal ones. Gravity Spy associations deduplicate retained seconds at either detector with confidence at least 0.90 and peak frequency 32–400 Hz, excluding Chirp, No_Glitch and None_of_the_Above.

The second comparison uses fresh slides to match all four empirical slide counts at 202. This is supplementary. The count 202 equals the integer part of 121,272 × 6/3,600. The results files use fixed and matched to distinguish the two analyses. SNR 0 denotes all SNRs pooled. The paired uncertainty calculation enumerates all 46,656 ordered whole-file bootstrap samples of the six dates, compacted to 462 multiplicity vectors. Each sample keeps methods, paired injections and slides together. Fixed floors remain unchanged. Matched floors are recalculated within every replicate, retaining strict ties. Percentile intervals reflect file variation, with only six files and no resampling of earlier calibration data. When no paired decisions differ, a bootstrap of paired losses cannot estimate unseen losses.

Each clean buffer yields one trial in each family using the earlier shared detector response and network SNR (8, 12 or 20). Injection phases are independent by detector, the amplitude ratio is log-uniform from exp(−0.7) to exp(0.7), and lag uniform within ±9.5 ms. This produces a response test, without sampling a physical sky population. Injections share the same noise placements.

- **log** follows the earlier continuous shape and taper distribution with a in [1.5,10], β in [−0.5,0.5], taper fraction 0.08–0.18 and band edges 32–42 and 300–390 Hz. The epoch is 0.35–0.65 s into the tile.
- **uniform** moves that same chirp to an epoch distributed over the entire tile.
- **binary** draws total mass 35–100, ratio 0.5–1 and common aligned spin −0.3 to 0.3.
- **heavy** draws total mass 105–260, ratio 0.25–1 and common aligned spin −0.6 to 0.6.

The waveform stress test reuses valid noise with a separate seed. Its amplitude and detector time scale are illustrative. See [the clock study](CLOCKS.md).

## Reproduce from the project root

This package includes numerical results, individual trials, figures and the upstream pilot. It omits raw strain, downloaded catalogs, the Python environment and derived caches. Python 3.12 and the [pinned packages](../followup/requirements.txt) were used. Offline verification and replotting work from a clean extraction.

```sh
uv venv --python 3.12 .venv
uv pip install -r followup/requirements.txt
.venv/bin/python expanded/check.py -v
.venv/bin/python expanded/plots.py
```

To recompute, work in a separate clean extraction. The calibration refuses to overwrite an existing lock. Move the packaged products aside first. These commands use the original and new GWOSC manifests and need several GB of space, curl and network access. The earlier followup results are the input to the clock replay and to regression checks.

```sh
mv expanded/results expanded/archived-results
mkdir expanded/results
.venv/bin/python followup/fetch.py
.venv/bin/python expanded/fresh.py
.venv/bin/python expanded/scoring.py cal
.venv/bin/python expanded/run_fresh.py
.venv/bin/python expanded/evaluate.py
.venv/bin/python expanded/target_check.py
.venv/bin/python expanded/edge.py
.venv/bin/python expanded/clocks.py
.venv/bin/python expanded/transfer.py
.venv/bin/python expanded/plots.py
.venv/bin/python expanded/check.py -v
```

Check the distributed archive against its manifest before regeneration. Compression timestamps and backend-dependent floating-point details may differ on rerun. The fresh-data driver uses a file cache keyed by input hashes, calibrated configuration and driver hash. The default serial command reproduces the combined run.

This analysis uses public data from the Gravitational Wave Open Science Center, a service of the LIGO Laboratory, the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA, and public Gravity Spy classifications. The interpretations are the responsibility of this analysis.
