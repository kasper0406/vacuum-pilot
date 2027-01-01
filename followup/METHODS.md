# O3a study design and reproduction

[Report](README.md) · [Initial plan](PROTOCOL.md) · [Calibration record](results/thresholds.json) · [Additional test](confirm.py) · [External review responses](../reviews/README.md)

## Data and separation

I used the 4,096 Hz R1 release of [GWOSC O3a Hanford and Livingston strain](https://gwosc.org/O3/o3_details/), the [GWTC-2.1 confident catalog](https://gwosc.org/GWTC-2.1/) and the [Gravity Spy O3a machine classifications](https://zenodo.org/records/5649212). Each GPS start below denotes a 4,096-second file at both sites. There is no shared strain or estimated noise spectrum across the groups. The earlier pilot used O1 and O2.

| Role | GPS file starts | What was chosen before evaluation |
|---|---|---|
| Calibration | 1240944640, 1241718784, 1242456064 | Banks, trial design and targets |
| First evaluation | 1246486528, 1251008512, 1252626432 | Original search and candidate thresholds on early data |
| Additional evaluation | 1248239616, 1249849344, 1253752832 | Original search plus a joint full-band rule, all cutoffs fixed |

Periods were selected for event and glitch coverage. The first six also favored high duty. The additional periods fall in July, August and September, interleaved with the first evaluation. They were scored after the original results were known. Selection used catalogs before scoring, including Gravity Spy counts. No file was replaced for poor duty or difficult results. The sample is conditional on these choices.

- Require DATA and CBC and BURST CAT1 and CAT2 in both detectors, finite strain, and no CBC, burst, detector-characterization or stochastic hardware injection. The masks are 55 and 23. Continuous-wave hardware signals may remain. Real glitches remain unless excluded by quality or window cuts. Mark each catalog event's GPS second and eight seconds on each side as unavailable for injections, background and noise estimation. Use valid eight-second event buffers centered to the nearest sample for the separate real-event check.
- Resample to 1,024 Hz. Each 64-second interval contains 15 overlapping eight-second buffers with stride four seconds. Only the four central seconds of each buffer are searched, one maximum per one-second tile. All eight seconds must pass the cuts. Apply a Tukey taper with fraction 0.25. For the noise spectrum use the other half of the same 128-second pair. Require at least 12 valid four-second Hann windows at two-second spacing. Use the median periodogram divided by log 2, zero-padded to eight seconds, then take a five-bin running maximum. This conservative weighting changes the numerical SNR convention. Exclude ±1 Hz about multiples of 60 Hz.
- Slide Livingston circularly by 2 through 8 buffer steps within each 64-second interval, excluding pairs with either member invalid. The offsets are integral multiples of four seconds with minimum absolute offset eight seconds. Count only retained tile-seconds. Slides break short coincidences and reuse the same data. The real unshifted background supplies the check on that approximation.
- For glitch attribution require a Gravity Spy label with confidence ≥0.90 and peak frequency 32–400 Hz. Omit Chirp, No_Glitch and None_of_the_Above. Match its GPS second to an unshifted tile at either site and deduplicate by tile. These are associations with cataloged instrumental transients. The tile maximum may occur at a different instant, and unlabeled glitches can also be present. The glitch rate uses tiles as its denominator, with no conversion to triggers per hour.

## Signals and ranking

Each injection pair shares one clean buffer, time, phase response, intersite delay, amplitude ratio, nominal SNR and detector noise. One injection per family per buffer is scored in the second from 3 to 4. Set the epoch uniformly between 3.35 and 3.65 s. Separate phases are uniform on the circle, relative amplitude is exp(U[−0.7,0.7]), lag is uniform within ±9.5 ms. This is a response stress test without a sky population. The concentration in the middle of a tile misses boundary losses. Seed = 3902027 + file start + block offset in seconds.

- **Log chirps.** In time to endpoint τ the waveform has envelope (τ/0.05)^β and phase 2πa log(τ/0.05), with instantaneous frequency magnitude a/τ. Use a sine-squared edge taper in log frequency. The 30 fitted shapes use a = 1.5, 2, 3, …, 10 and β = −0.5, 0, 0.5 on 35–350 Hz with taper fraction 0.12. Injection parameters are independent uniforms on [1.5,10], [−0.5,0.5], [32,42] Hz for the lower edge, [300,390] Hz for the upper edge and [0.08,0.18] for taper. This is a specific phenomenological family.
- **Binary black holes.** LALSimulation IMRPhenomD templates use ten logarithmically spaced equal-mass totals spanning 32–105 solar masses and common aligned spins −0.35, 0 and 0.35. IMRPhenomXAS injections have uniform detector-frame total mass 35–100, mass ratio 0.5–1, and common aligned spin −0.3 to 0.3. The models omit precession and higher modes. This small bank cannot describe the entire real population.
- **Normalization.** Set the weighted network norm of each injection to 8, 12 or 20 with equal prior probability. The quadrature weights are 4 Δf / PSD. The norm uses both sites over 32–400 Hz with the exclusions above. A catalog SNR need not equal this number.

For each family and trial, maximize the smaller site improvement in residual power over a common shape and coincident time, allowing free complex site responses. Permit ±5 samples of lag at 512 Hz. Resolve ties by the larger sum. The discrete timing grid can degrade high-frequency extrapolation. For a low-band template h, use the complex amplitude c = ⟨h,x⟩low/⟨h,h⟩low. Its predicted high-band improvement at one site is

    Δsite = 2 Re[c* ⟨h,x⟩high] − |c|² ⟨h,h⟩high.

The bands are [32,100) and [100,400] Hz. Sum Δsite over sites to get Δ. Negative Δ means the extrapolation worsened the fit. There is no reoptimization on the high band.

| Saved score | Meaning |
|---|---|
| binary_only | −Δbinary divided by the network power of the predicted binary on both bands. This adapts the pilot to unknown amplitude and shape. |
| split_contrast | Δlog − Δbinary using the two low-band selections |
| full_contrast | Best weaker-site full-band log improvement minus its binary counterpart, both refitted |
| search | Smaller site value of low log improvement plus its own predicted high improvement, minus half the positive part of Δbinary |
| full_log | Best weaker-site full-band log improvement alone |
| joint | Require full_contrast > 1.20083046 and full_log > 15.52852249. See confirm.py for full precision. |

Larger scores favor log chirps. The first three are known-candidate tests. Thresholds for each were set to allow at most 5% of calibration binaries in each **true injected** SNR bin. A real trigger does not supply that information. The time searches use the same maximizations on each one-second tile with no SNR conditioning. Calibrate strict cutoffs from early slides for at most 6 exceedances per hour. This high pilot target allows 120 early exceedances. Adjacent passing tiles remain separate.

The joint rule was proposed after inspecting the first results. Use the pooled 95th percentile of early binary full_contrast and then calibrate the full_log threshold among passing slides, charging the full early slide exposure. The first evaluation of this rule is exploratory. The additional GPS set checks it with no further fitting. Scores in the initial sets are archived with [checksums](../reviews/pre-confirm.sha256). The checksum list is local. It does not time-certify a preregistration.

Intervals are 2.5% and 97.5% percentiles of 2,000 resamples of the 128-second GPS pairs, retaining all relevant shifts, noise and paired injections together. The paired log-minus-binary pass difference is reported in percentage points in family_gap_pp.csv. In contrast, paired_difference.csv compares the two initial time methods within each family. Intervals condition on the calibrated thresholds and observed dates. They omit selection, day-to-day and calibration uncertainty. Zero-width intervals at 0% or 100% reflect this resampling method and do not imply certainty.

## Reproduce from the project root

Use a fresh extraction when regenerating. The analysis scripts overwrite their corresponding output files, including thresholds.json on a new calibration. The distributed thresholds, individual scores, tuning traces and tests work offline. Full detector reproduction needs curl and roughly 2.4 GB of public input. Hash manifests are [initial](inputs.json) and [additional](confirm_inputs.json). Compressed output timestamps may differ on regeneration.

```sh
uv venv --python 3.12 .venv
uv pip install -r followup/requirements.txt
.venv/bin/python followup/check.py -v
.venv/bin/python followup/plots.py
```

Regenerate the detector runs in this order on the tested platform. The confirmation code checks the frozen source hashes. Floating-point details can vary between platforms.

```sh
.venv/bin/python followup/fetch.py
.venv/bin/python followup/detector.py cal
.venv/bin/python followup/metrics.py cal
.venv/bin/python followup/detector.py test
.venv/bin/python followup/metrics.py test
.venv/bin/python followup/extra.py
.venv/bin/python followup/confirm.py get
.venv/bin/python followup/confirm.py run
.venv/bin/python followup/confirm.py evaluate
.venv/bin/python followup/glitch_panels.py
```

The physics runs need no strain data.

```sh
.venv/bin/python followup/profile.py
.venv/bin/python followup/rays.py
.venv/bin/python followup/rosen.py
.venv/bin/python followup/plots.py
.venv/bin/python followup/check.py -v
```

The study uses data from the Gravitational Wave Open Science Center, a service of the LIGO Laboratory, the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA, and classifications from Gravity Spy. Any interpretation or error here is the responsibility of this analysis.
