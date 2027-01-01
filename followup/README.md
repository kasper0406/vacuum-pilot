# Can the frequency split distinguish a log chirp from a binary merger?

**Weakly at high signal strength, unreliably at moderate strength.** In the fresh O3a comparison, both searches produced 5.01 false log-like tiles per hour on time-shifted background. At network signal-to-noise ratio (SNR) 12, the split method passed 190 log chirps and 186 binaries in 676 paired trials. Requiring a strong full-band log fit that also beat the full-band binary fit passed **585 log chirps and 32 binaries**. This improvement holds for the simulated population. Real mergers and glitches still fooled the searches.

[Methods and reproduction](METHODS.md) · [Paper III simulation results](NUMERICS.md) · [External reviews](../reviews/README.md) · [Trial files](results/)

## A fresh comparison with the same measured slide rate

I chose a target of **6 false one-second tiles per hour** because the public strain sample here covers only hours. A tile is called log-like if it exceeds the fixed cutoff. I used three earlier Hanford–Livingston data pairs for calibration, three for the original evaluation, then three more to check an additional full-band rule. Each pair spans 4,096 seconds of [GWOSC O3a data](https://gwosc.org/O3/o3_details/) before cuts. None overlaps the O1/O2 pilot.

The split search fits arrival time, waveform and amplitudes in 32–100 Hz and predicts 100–400 Hz. It rewards a good log fit and penalizes successful binary prediction. I developed the alternative after inspecting the first evaluation. It requires a strong log fit over 32–400 Hz **and** an advantage over the best binary over the same band. I used only the early calibration data to set its two thresholds. Neither search needs the true SNR. The [cutoffs](confirm.py) were fixed before scoring the additional periods.

| Fresh data | Number of pairs | Split, logs passed | Split, binaries passed | Full + contrast, logs passed | Full + contrast, binaries passed |
|---|---:|---:|---:|---:|---:|
| SNR 8 | 685 | 11.5% | 8.8% | 65.5% | 5.8% |
| SNR 12 | 676 | 28.1% | 27.5% | 86.5% | 4.7% |
| SNR 20 | 618 | 43.0% | 31.7% | 96.3% | 0.6% |

At SNR 12 the paired advantage for logs over binaries was **0.6 percentage points** for the split (95% block interval −3.7 to 5.1) and **81.8 points** for the full comparison (78.6 to 84.8). At SNR 20 the split advantage grew to 11.3 points (6.3 to 16.4). A full-band log score **alone** passed 98.5% of logs and 95.9% of binaries at SNR 12, at 5.27 slide triggers per hour. The binary comparison is important.

Both searches happened to pass 75 out of 53,924 shifted tile-seconds. They passed different tiles. Their 95% block intervals in triggers/hour were 3.98–6.16 for split and 3.68–6.73 for full + contrast. **Actual coincident data** yielded 10 and 14 triggers in 7,916 seconds, or 4.55/h and 6.37/h. The slides reuse 2.20 hours of physical data. Equal slide counts do not guarantee equal future rates. All intervals condition on the fixed calibration.

![Results on the fresh evaluation and spectrograms of three real glitch windows](results/confirmation.png)

[Figure PDF](results/confirmation.pdf) · [Counts and intervals](results/confirm_trials.csv) · [Paired gaps](results/confirm_family_gap_pp.csv) · [Background](results/confirm_rates.csv)

## Real glitches and mergers

I retained real instrumental transients in the background. The independent cross-check uses high-confidence [Gravity Spy catalog](https://zenodo.org/records/5649212) labels. A glitch hit means the method passed a one-second tile that contains a label. It cannot establish that the specific glitch caused the trigger.

| Evaluation | Retained catalog rows | Unique glitch tiles | Split passes | Full + contrast passes | Real mergers passed, split | Real mergers passed, full + contrast |
|---|---:|---:|---:|---:|---:|---:|
| First | 44 of 56 | 41 | 1 | 0 | 2 of 4 | 1 of 4 |
| Additional | 55 of 86 | 38 | 0 | 2 | 0 of 2 | 0 of 2 |

The split passed the Livingston Tomte at GPS 1246488647.7168. The joint rule passed a Hanford Koi Fish at 1248243412.53076 and a Livingston low-frequency blip at 1253753329.05859. Two IDs referred to the same blip time. The spectrograms above use recorded single-site strain, a 27 Hz high-pass filter, 96-sample Hann windows at 1,024 Hz, and a 64-second adjacent median at each frequency. That processing is for display only. Counts this small cannot establish which search handles glitches better.

For the [GWTC-2.1 confident catalog](https://gwosc.org/GWTC-2.1/), the split passed GW190706_222641 and GW190915_235702. The joint rule also misidentified GW190706_222641. Its log-minus-binary advantage of 9.56 exceeds every SNR-specific candidate cutoff. Its catalog median total source mass of 112.6 solar masses already exceeds the 105-solar-mass upper bound of the detector-frame template grid. Template mismatch is a plausible contributor. The two GW190828 events, GW190727_060333 and GW190929_012149 failed both searches. The simpler log-only search passed all six. GW190814 lacked usable Hanford strain at its epoch, and GW190503_185404 failed the quality window in calibration. Neither entered those event denominators.

[First glitches](results/test_glitches.csv) · [Additional glitches](results/confirm_glitches.csv) · [First event scores](results/mergers.csv) · [Joint event decisions](results/joint_mergers.csv) · [Additional event scores](results/confirm_events.csv)

## Original evaluation and the 5% binary benchmark

Both initial time searches passed 120 of 72,500 early slide seconds, 5.96/h. On the first evaluation, the split gave **6.17/h** (132/77,028, 95% interval 5.16–7.31) and **7.37/h** on the unshifted background (23/11,240, 4.45–10.64). The simple full-band log search gave 3.46/h and 3.52/h respectively. The later joint rule gave 3.69/h and 4.16/h on this same set. Its results here are exploratory.

| SNR | Pairs | Split logs / binaries | Log-only logs / binaries | Joint logs / binaries |
|---|---:|---:|---:|---:|
| 8 | 919 | 15.6% / 10.9% | 79.0% / 61.0% | 64.2% / 5.2% |
| 12 | 951 | 32.7% / 27.7% | 99.4% / 97.0% | 89.4% / 4.0% |
| 20 | 940 | 47.1% / 35.6% | 100% / 100% | 97.0% / 0.7% |

I also tested the original prediction idea in a **known-candidate** setting. This asks how well a classifier rejects injected binaries when a signal has already been placed in a particular second. I set separate cutoffs on early binaries at each true injected SNR to target 5% misidentification. The real search lacks this information. Each cell below gives the log recovery followed by the measured binary misidentification fraction.

| SNR | Binary prediction alone | Split log vs. binary | Full log vs. binary |
|---|---:|---:|---:|
| 8 | 3.8% / 3.0% | 4.0% / 4.6% | 61.8% / 3.5% |
| 12 | 3.8% / 4.8% | 6.4% / 3.2% | 91.0% / 6.1% |
| 20 | 11.9% / 4.7% | 22.8% / 5.4% | 99.8% / 5.5% |

The split comparison's areas under the ROC curve were 0.470, 0.527 and 0.610, with 0.5 indicating chance ranking. The full comparison gave 0.901, 0.984 and 0.999. The full method can exploit the high band when choosing time and shape. A low-band choice can extrapolate poorly for either family, especially with a coarse bank and timing grid.

[Original evaluation figure](results/detector.pdf) · [Candidate statistics](results/candidate.csv) · [Time recoveries](results/sensitivity.csv) · [Background](results/rates.csv) · [By file](results/file_rates.csv) · [Paired differences between families](results/family_gap_pp.csv)

## What these results support

For these injections, use a direct full-band comparison as the baseline for further work. The sample covers **5.32 hours of actual evaluation livetime** across both tests, with 4,789 paired placements. It cannot measure rare astrophysical false alarms. The binary bank is small, injection parameters are restricted, and the log chirps share a functional form with the log templates. Scores and thresholds here do not establish the presence of real log chirps.

The [separate physics study](NUMERICS.md) traces light rays through the spherical Einstein–Vlasov construction in [Paper III §9](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf) and integrates the exact vacuum plane wave in §1.2. Neither provides an observed strain prediction. Four external Claude CLI reviews informed the design, implementation and interpretation. Their [scope, comments and changes](../reviews/README.md) are included.
