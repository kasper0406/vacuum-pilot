# Searching LIGO O3b for accelerating waves

[Methods and reproduction](METHODS.md) · [Frozen search design](PLAN.md) · [External method critiques](reviews/README.md)

**No convincing candidate stood out in 95.15 hours of coincident strain.** The primary search covers 47.53 hours and measures recovery and rate limits. A separate 47.62-hour sample tests a possible excess of weak matches. [The excess did not repeat](#did-the-excess-repeat). Both samples use the same search with 174 accelerating waveforms.

The [simulations](#which-signals-could-this-detect) show good sensitivity to sufficiently strong, smooth sweeps. They reveal blind spots for pulses and for long signals. A [separate test of longer templates](#does-the-larger-template-set-help-in-detector-noise) addresses one of those gaps.

![Maximum scores from 45 time shifts and the fraction of simulated waves recovered](results/overview.png)

[Figure PDF](results/overview.pdf) · [Real peaks](results/real.csv) · [All shifts](results/shifts.csv) · [Recovery and limits](results/limits.csv)

## What was in the primary sample?

The primary sample comprises 48 pairs of public [O3b files](https://gwosc.org/O3/O3b/) from Hanford and Livingston, with eight pairs from each of six equal time intervals across the observing run. We selected sustained periods of high data quality and excluded times around 35 confident and seven marginal [GWTC-3 events](https://gwosc.org/GWTC-3/). Each file pair contributes up to 64 blocks of 60 searchable seconds. The usable total is **171,120 seconds**. The [search design](PLAN.md) fixes the time shifts, templates, thresholds and follow-up checks.

One real second exceeded the fixed score threshold of 25 used to set rate bounds. The 45 shifted searches produced 62 such seconds, an average of 1.38 per search. The loudest shifted peak scored 174.98. The whole-search rank fraction for the real maximum is 23/46 = 0.50. The shifts reuse recordings, so this rank gives a rough comparison with chance coincidences. It cannot give the probability that a particular peak is noise.

### Five strongest real coincidences

| Hanford GPS time | Score | Best exponent p | Livingston delay | Shifted maxima ≥ score | Stable replays |
|---:|---:|---:|---:|---:|---:|
| 1259499673.9023 | 29.46 | 1.6 | +7.81 ms | 22 / 45 | 38 / 38 |
| 1259694775.5859 | 24.21 | 1.0 | +9.77 ms | 38 / 45 | 38 / 38 |
| 1258808213.4785 | 22.36 | 1.3 | −5.86 ms | 39 / 45 | 36 / 38 |
| 1259696106.2871 | 21.93 | 1.0 | −5.86 ms | 41 / 45 | 38 / 38 |
| 1259694798.7773 | 20.86 | 1.0 | +7.81 ms | 45 / 45 | 29 / 38 |

A stable replay finds a peak above the storage floor within 50 ms when we vary the noise estimate and window alignment. **Both the strongest real match and the strongest accidental match passed all 38 replays.** These repeats test stability and share the same underlying noise.

![Matched-filter magnitude at both sites for the highest real and shifted matches](results/peaks.png)

The leading real peak had several warning signs.

- The Hanford response was uneven across six frequency bands and much stronger on its own. The glitch checks halved the raw score of 58.93.
- The [Gravity Spy catalog](https://zenodo.org/records/5649212) lists a power-line transient 50.8 ms before the Livingston peak and an extremely loud disturbance 657 ms after the Hanford peak. Proximity does not establish a cause.
- Within the same three seconds, the best falling-frequency template scored 62.30 before penalties, slightly above the best rising template at 58.93. The two fits can pick different shapes and times.

We count this peak in full when setting rate bounds.

[Live blocks](results/live.csv) · [File counts](results/files.csv) · [Loudest scores](results/loudest.csv) · [Peak checks](results/peaks.csv) · [Replays](results/replays.csv) · [Nearby records](results/labels.csv) · [Matched filters](results/trace.csv) · [Reused seconds](results/reuse.csv)

### Are there more weak coincidences than expected?

Above the storage floor of 15.83, we counted 414 real seconds versus 369.87 per shifted search. The gap was 0.93 per hour, with a descriptive 95% interval of +0.07 to +1.85 per hour from resampling file pairs. The counts depend on the score threshold.

| Score above | Real seconds | Mean per time shift |
|---:|---:|---:|
| 15.83 (rounded) | 414 | 369.87 |
| 19 | 34 | 19.11 |
| 20 | 15 | 8.80 |
| 21 | 4 | 4.60 |
| 25 | 1 | 1.38 |

**The threshold of 19 was selected after inspecting these counts.** The unshifted data had the largest standardized excess of any alignment across eleven thresholds. These 34 seconds came from 21 file pairs. A Gravity Spy record appeared within one second at either site for ten. Of the 24 without a nearby record, all favored rising frequency, compared with a shifted average of 12.53 such seconds. None of the 34 had a rising response twice the falling response. Even the shifted data often favor rising templates because the search selects them with rising templates.

[Rate variation](results/variation.csv) · [Threshold scan](results/count_scan.csv) · [Individual checks](results/midrange.csv) · [Directional and label counts](results/midrange_counts.csv)

### Did the excess repeat?

**No.** We fixed the threshold at 19 in a [single count test](COUNT_PLAN.md) and searched 48 disjoint pairs covering **171,420 seconds**. The criterion required a positive difference and a rank fraction no greater than 0.05. Only seven real seconds passed, compared with a shifted average of 15.13. In 42 of 45 shifts the count was at least seven. The rank fraction was 43/46 = 0.935.

![The real count lies above all shifts in the exploratory sample and below most shifts in the independent test](results/counts.png)

| Diagnostic above 19 | Primary sample | Independent sample |
|---|---:|---:|
| Real seconds | 34 | 7 |
| Mean seconds per shift | 19.11 | 15.13 |
| Real runs after merging adjacent seconds | 33 | 7 |
| Real minus shifted mean per hour | +0.31 | −0.17 |
| Range after dropping any one file pair, per hour | +0.25 to +0.33 | −0.21 to −0.14 |

The rate difference fell by 0.48 per hour, with a descriptive 95% resampling interval for the change of −0.74 to −0.23 per hour. This interval omits the effect of selecting the threshold in the primary sample. The sign reversal and the small counts warrant caution. These observations give no reproducible evidence for a population of weak signals.

In the independent sample the maximum score was 22.53 at Hanford GPS 1260411298.8770. Its peak was stable in 38 of 38 replays and had no nearby Gravity Spy record, yet **25 of 45** shifted maxima were at least as high. No real second passed 25. At the storage floor 344 seconds passed, compared with a shifted mean of 350.62. This sample contributes no time to the rate bounds because the primary injection study covers only the primary sample.

[Independent blocks](results/repl_live.csv) · [All 46 alignments](results/repl_counts.csv) · [Peak checks](results/repl_peaks.csv) · [Per-file counts](results/count_files.csv) · [Cluster checks](results/count_summary.csv) · [Difference between samples](results/count_difference.csv)

## Which signals could this detect?

The waveforms share a clock calculated in a spherical model of light propagation. Their amplitudes and frequencies in hertz are supplied by the experiment. These tests answer a conditional question about what we could observe if a source emitted a wave like one of the examples.

![Three strain models built from a simulated clock](results/signals.png)

Each example is normalized to the same received strain. A **clock sweep** follows the transported phase directly. A **quadrupole** follows the second derivative of an assumed rotating source moment. A **pulse train** groups the same oscillations into separated bursts. The [source-clock assumptions](METHODS.md#observable-and-physical-assumptions) are essential to interpreting any limit.

### Recovery and conditional rate bounds

The [O3a capability check](results/pilot.csv) recovered 256 of 288 clock sweeps and 263 of 288 quadrupole signals at a received strain of 2 × 10⁻²² Hz⁻¹ᐟ². Both exceeded the required 50%. The primary O3b search uses a separate test of 1,536 placements for each combination of waveform and strength, including two reversed controls. The 30,720 trials share noise and source parameters across models.

At **h_rss = 2 × 10⁻²² Hz⁻¹ᐟ²**, the total strain in the two polarizations before projection onto the detectors, we find the following. Recovery requires a score above 25 and timing within 50 ms of the upper frequency crossing. Percentages weight the files by usable time.

| Injected wave | Recovered | Recovery | 90% upper rate per day |
|---|---:|---:|---:|
| Clock sweep | 1,426 / 1,536 | 92.8% | 2.67 |
| Quadrupole | 1,458 / 1,536 | 94.9% | 2.61 |
| Pulse train | 718 / 1,536 | 46.8% | 5.49 |

The [rate calculation](METHODS.md#pointwise-arrival-rates) counts the one real passing second without subtracting any background. It accounts for uncertainty in efficiency and the small event count. Each bound applies separately to the stated strength, waveform and simulated population, assuming independent rare arrivals at a constant rate. A population producing one event per 30 days would have a 94% chance of producing zero in this exposure even with perfect detection. The data cannot exclude rare events or set a general rate for vacuum collapse.

**Why are the pulses hard to find?** Even at 5 × 10⁻²² Hz⁻¹ᐟ², only 845 of 1,536 pulse trains passed. Of the 691 losses, 661 failed a binary comparison first. The same checks help reject ordinary mergers. Dropping them would change the false-alarm rate. At the lowest tested strength the lower efficiency bound for pulses is zero, so there is no finite rate limit there.

[Placements](results/placements.csv) · [All injection trials](results/injections.csv.gz) · [Four strengths](results/limits.csv) · [Reasons for missed signals](results/losses.csv)

### Can we tell whether the waves speed up?

Playing a signal backwards keeps the same power spectrum and reverses the frequency evolution. A high score alone can be misleading. At 2 × 10⁻²² Hz⁻¹ᐟ² about 76.5% of the reversed quadrupoles passed when the peak could fall anywhere in the signal, with a 50 ms margin on either side. This wider window gives both directions a fair test.

![How many forward and reversed injections pass and also favor rising frequency](results/direction.png)

We compared the strongest rising and falling responses in the same three-second window. The rising response won for **all 2,884 recovered smooth forward signals** and **none of 1,474 recovered reversed signals**. It won for 663 of 722 recovered pulse trains. This comparison can recognize the direction of these artificial waves. The strongest shifted coincidence also favored rising frequency by more than four to one. The diagnostic has no role in the search rankings or limits. It needs testing against detector noise and binaries at a matched false-alarm rate before use as a veto.

[Direction tests](results/reversal.csv) · [Individual trials](results/direction.csv.gz) · [Figure PDF](results/direction.pdf)

## What does the five-month trigger catalog show?

The [Gravity Spy O3b files](https://zenodo.org/records/5649212) contain 99,568 Hanford and 192,693 Livingston records. The coincident quality masks leave 78.00 days of central search windows across the observing run. Four GPS days at the end have no records from either site, accounting for 2.19 days of these windows. Even on days with entries, only transients above the Omicron selection threshold make the lists.

After quality, frequency and clustering cuts, 11,970 Hanford and 37,743 Livingston peaks were eligible. **Only two pairs** met the 50 ms timing and factor-of-two frequency tests. In 44 of 45 shifted searches at least one accidental pair scored as highly as the stronger of these two. The plan allowed up to eight strain checks. We examined both available pairs.

| Hanford GPS peak | Livingston delay | Weaker trigger SNR | Machine labels at H1 and L1 | Raw chirp score |
|---:|---:|---:|---|---:|
| 1258854412.9375 | −35.16 ms | 8.90 | Scattered Light and Tomte | 14.18 |
| 1262205750.6875 | −3.91 ms | 7.53 | Scattered Light and low-frequency blip | 13.24 |

The raw chirp score is the largest unpenalized response in a second centered on the Hanford peak. Neither reached the search floor of 15.83. Machine labels describe appearances and do not establish an instrumental cause.

As a check of what the lists can miss, we temporarily removed the catalog-time veto for the 35 confident [GWTC-3 events](https://gwosc.org/GWTC-3/). Of 22 in otherwise eligible windows, only GW200224_222234 and GW200311_115853 had listed peaks within half a second at both sites. This check illustrates the selection effect. The lists cannot support a signal-rate limit here. **Only the directly searched strain contributes to the rate bounds.**

[Day coverage](results/catalog_days.csv) · [Peak counts](results/catalog_inputs.csv) · [Real pairs](results/catalog_real.csv) · [Shifts](results/catalog_shifts.csv) · [Strain checks](results/catalog_followup.csv) · [Known merger controls](results/merger_controls.csv)

## Could we detect the rhythm in the paper’s illustration?

[Paper V, Figure 1](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/paper.pdf) illustrates local curvature oscillating with phase −10 ln ρ as the remaining proper time ρ decreases. The proof allows other profiles. We borrowed only the timing of this illustration. We varied where the simulated clock starts and let propagation determine the number of cycles in 35–350 Hz. Each row uses the same 192 noise placements and received strain of 2 × 10⁻²² Hz⁻¹ᐟ².

| Clock start label | Cycles in band | Direct sweep recovered | Quadrupole recovered |
|---:|---:|---:|---:|
| 1.5 | 7.36–7.40 | 181 / 192 | 185 / 192 |
| 6 | 17.45–18.11 | 181 / 192 | 185 / 192 |
| 13 | 33.12–39.20 | 21 / 192 | 170 / 192 |

**A fixed source rhythm can move outside the search’s range.** The smooth templates span at most about 23 cycles across this frequency decade. The long direct sweeps put power across many more cycles. The quadrupole emphasizes the end of the sweep, where a shorter shape can still give a high score.

In an exploratory noiseless test on four geometries, the best normalized match to the long direct waves was 0.427–0.499. Adding shapes with more cycles raised the match to 0.974–0.978. The extra shapes are 128 power laws that extend the range to about 41 cycles per frequency decade.

[Fixed-phase experiment](results/phase.csv) · [Paired injections](results/phase_trials.csv.gz) · [Noiseless matches](results/coverage.csv) · [Timing assumptions](METHODS.md#fixed-source-phase-diagnostic)

### Does the larger template set help in detector noise?

Yes, especially for the longest clock sweeps. We tested the same artificial waves at 2 × 10⁻²² Hz⁻¹ᐟ² with two sets of templates. To make the comparison fair, we adjusted each threshold to admit **532 accidental matches in 532.5 hours of shifted data**. Those shifts reuse 11.83 hours of actual strain. This is a sensitivity benchmark at about one accidental match per hour. The score threshold of 25 used to set rate bounds is more restrictive.

![Clock sweeps with 33 to 39 cycles are much easier to recognize with the added templates](results/cycles.png)

Of 192 long direct sweeps, **24 passed with 174 templates and 184 with 302 templates**. The added shapes gained 160 recoveries with no losses in this group. A descriptive interval from resampling file pairs puts the gain at 80.2 to 85.9 percentage points. At 17–18 cycles the larger bank lost two recoveries. For the strongest part of a quadrupole sweep the shorter templates usually suffice. These are exploratory tests on the same simulated examples that revealed the sensitivity gap.

**How well does the noise calibration transfer?** On a separate set of 12 file pairs both banks admitted 539 matches in 539.25 shifted hours. Keeping the resulting thresholds fixed gave 1.18 and 1.27 accidental matches per hour on the evaluation data. The long direct sweep recovery counts were 25 and 184. A threshold chosen on one set of recordings cannot guarantee the same rate on another.

**Could these shapes pick up ordinary mergers?** At the matched evaluation thresholds, 12 of 2,304 binary trials passed with 174 templates and 9 with 302. These totals count all passes after injection, including cases with a preexisting background match. We used two mass ranges and three network signal-to-noise ratios at the same 384 noise placements. The counts are too small to establish an improvement in binary rejection. Both banks can mistake a binary for a chirp.

[Matched cuts](results/paired_cuts.csv) · [Paired recoveries and losses](results/paired.csv) · [Calibration and evaluation](results/long_rates.csv) · [Binary checks](results/binary.csv) · [Methods](METHODS.md#longer-templates-in-noise)

### Did a longer sweep stand out in the observations?

We searched the 24 primary pairs outside the two sets used for the longer-template tests, covering 23.72 hours. This is a [separate exploratory check](LONG_PLAN.md) on a subset of the 47.53 hours. With all 302 shapes the highest score was 29.46 at the same time as the primary peak. In this smaller sample, 19 of 45 shifted searches reached that score.

The strongest of the 232 seconds won by an added template had **score 25.75 at Hanford GPS 1258374927.3535**, with Livingston 7.81 ms later. The fitted template has p = 1.6 and a = 13.5, or about 31 cycles across 35–350 Hz. We cannot infer from this fit that the data contain 31 coherent cycles.

- The peak survived all 38 noise and alignment checks. The best rising response was 1.67 times the best falling response in the same three seconds.
- A Livingston record classified as a Tomte glitch at 39.8 Hz lies 232 ms before the upper crossing, inside the template's 296 ms duration. Its contribution is uncertain.
- **Eight of 45 shifted searches** had an equally high or higher score among the added shapes. The strongest such accidental peak scored 51.26 and also survived all 38 checks.

The observed match is compatible with accidental coincidences. This result leaves the primary rate bounds unchanged.

[Long-template maxima](results/long_maxima.csv) · [All passing seconds](results/long_scan.csv.gz) · [Peak checks](results/long_peaks.csv) · [Noise estimates](results/long_replays.csv) · [Nearby records](results/long_labels.csv)
