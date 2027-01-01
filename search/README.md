# Did anything stand out in 20.22 hours of LIGO data?

**No convincing candidate emerged.** The strongest real coincidence scored 24.16. In 18 of 45 searches with the detectors deliberately shifted apart, the best coincidence scored at least that high. The data also give a conditional upper limit on the rate of strong bursts. Rare signals remain entirely plausible.

[Plan on GitHub before scoring](https://github.com/kasper0406/vacuum-pilot/tree/b0ac92aad0b491970186f84379a028c9b29037fd/search) · [Methods and reproduction](METHODS.md) · [Radiation experiment](PHYSICS.md) · [External method critiques](reviews/README.md)

![Highest accidental coincidences compared with the real peak and recovery of four injected signal families](results/search.png)

[Figure PDF](results/search.pdf) · [All 45 shifts and the real search](results/shifts.csv) · [Sensitivity and limits](results/limits.csv)

## The search

We chose 24 previously unused pairs of Hanford and Livingston files from the public [O3a release](https://gwosc.org/O3/O3a/). All 48 matched the [published file checksums](https://gwosc.org/archive/md5/O3a_4KHZ_R1/strain-hdf.txt). The 27.31 hours of recordings yielded **72,780 seconds** of usable two-detector exposure after cuts and window margins.

We kept the earlier 102 chirps, 390 binary templates and soft veto. Above the original ranking floor there were 111 real seconds, or 5.49 per hour. The 45 shifted searches produced 5,264 passing seconds, or 5.79 per hour. The real rate minus the shifted rate was −0.30 per hour. An exploratory 95% interval from resampling the 24 file pairs was −1.46 to +1.08 per hour. We saw no clear excess.

For the strongest event, the whole-search rank fraction is (18 + 1) / 46 = **0.413**. It compares with the best score anywhere in each shifted search, including all templates and times. It does not give the probability that this particular peak is noise. The shifts reuse each detector's data and cannot reproduce correlated noise at the sites.

[Live blocks](results/live.csv) · [By file](results/files.csv) · [All real triggers](results/unshifted.csv) · [All passing seconds](results/noise.csv.gz) · [Label and reuse checks](results/diagnostics.csv)

## The five strongest real coincidences

| Hanford GPS time | Score | Best shape p | Livingston delay | Shifted maxima ≥ score | Stable replays |
|---:|---:|---:|---:|---:|---:|
| 1240600674.6875 | 24.16 | 1.0 | −5.86 ms | 18 / 45 | 34 / 38 |
| 1240600684.6328 | 23.05 | 1.0 | +3.91 ms | 24 / 45 | 28 / 38 |
| 1240600655.5195 | 21.91 | 1.9 | +7.81 ms | 37 / 45 | 6 / 38 |
| 1240600782.4824 | 20.67 | 1.6 | −1.95 ms | 44 / 45 | 34 / 38 |
| 1240349902.0781 | 20.50 | 1.6 | 0 ms | 44 / 45 | 38 / 38 |

The best template for the highest peak was a log chirp. Livingston led Hanford by 5.86 ms. No [Gravity Spy](https://zenodo.org/records/5649212) label was present within one second of either peak. It survived both disjoint half-pools and all eight leave-one-out noise estimates in its native window. **The highest shifted coincidence also survived 34 of 38 replays.** Stability and a missing glitch label are insufficient evidence of an astronomical source.

The top four real scores all came from a span of 127 seconds. In a follow-up check, the first four retained blocks in that file had 14 real passes in 240 live seconds. The shifted searches had 470 passes there, an average of 10.44 per search. Those blocks alone produced 17 of the 24 shifted seconds that equaled or beat the real maximum. The highest-scoring block had a median 32–100 Hz noise power at Livingston about 18% above its pooled reference. The data show elevated local background. They do not identify a particular instrumental cause. We kept the entire interval in the results.

![Matched-filter traces around the loudest real and accidental coincidences](results/trace.png)

These curves measure how strongly a selected template matches the data as we move it in time. The right-hand panel pairs data recorded approximately 19 seconds apart. Large responses are possible by chance. Only one of all 111 real triggers was within 100 ms of a qualifying high-confidence glitch label. Absence of such a label does not exclude an instrumental transient.

[Top five details](results/loudest.csv) · [Noise replays](results/replays.csv) · [Shifted controls](results/stability.csv) · [Nearby labels](results/associations.csv) · [Block diagnostics](results/cluster.csv) · [Trace data](results/trace.csv)

## What can a null result rule out?

We fixed a separate high threshold of **score >25** before scoring the data. Zero real seconds and 16 shifted seconds crossed it. We subtracted no background. We then measured recovery of signals added to the real noise with random sky directions, phases, inclinations, polarizations and arrival times. Each cell below uses 2,400 trials. Recovery is weighted by usable exposure.

| Received strain h_rss in 10⁻²² Hz⁻¹ᐟ² | Log recovery | Log upper rate per day | Quadrupole recovery | Quadrupole upper rate per day |
|---:|---:|---:|---:|---:|
| 0.5 | 29.6% | 13.14 | 33.8% | 11.38 |
| 1 | 77.1% | 4.77 | 76.4% | 4.81 |
| 2 | 91.8% | 3.99 | 91.6% | 3.99 |
| 5 | 98.1% | 3.72 | 98.2% | 3.72 |
| 10 | 99.4% | 3.67 | 99.5% | 3.67 |

For example, if log chirps of exactly 2 × 10⁻²² Hz⁻¹ᐟ² arrived independently at a constant rate, the **90% upper limit is about four arrivals per day** under this model. The same scale applies to the illustrative quadrupole population at that strength. This is a weak limit. With only 0.842 days of exposure, even a perfectly efficient search would have over a 97% chance to see no arrivals from a population averaging one every 30 days.

These are pointwise limits at the specified received strengths, with an allowance for finite injection statistics. They assume the tested waveforms, rare independent arrivals, the observed noise and the nominal strain calibration. The strength is the time-integrated root-sum-square of both polarizations at Earth, before detector projection. We cannot infer how many collapses occur, their distances or the chance of a vacuum singularity. A source could emit a different signal, radiate too weakly or be rare.

[All four families and all 20 limits](results/limits.csv) · [48,000 injection decisions](results/injections.csv.gz) · [Coverage assumptions](METHODS.md#conditional-rate-calculation)

## What we learned from the simulations

The [numerical experiment](PHYSICS.md) separated the timing of the sweep from how much strain arrives at each frequency. The earlier timing approximation stayed accurate when we differentiated a prescribed rotating moment twice. The original template bank lost sensitivity because more power moved toward the end of the sweep. We tested 72 additional templates that account for this change in a [separate comparison](CHALLENGE.md).

At a common background of **2,729 shifted seconds per bank**, or 3.00 per hour, the weakest differentiated signals improved by 12.27 percentage points. An exploratory paired 95% interval was +10.87 to +13.42 points, from 2,000 file-pair resamples with the thresholds matched again in each. We recovered 291 additional signals and lost two of the previous successes. For the weakest logs we gained two and lost 11. This is a real trade-off in these tests.

| At h_rss = 5 × 10⁻²³ Hz⁻¹ᐟ² | Original 102 | Extended 174 |
|---|---:|---:|
| Log chirps | 43.84% | 43.51% |
| Direct power law | 47.81% | 47.30% |
| Frequency-squared weighting | 54.72% | 66.58% |
| Twice-differentiated quadrupole | 53.62% | 65.89% |

In separate tests 19 versus 20 of 2,400 lighter mergers passed and 17 versus 16 of 2,400 heavier mergers passed. This is too little evidence to infer a change in binary contamination. The synthetic population shares an envelope with the new templates. A [different taper](PHYSICS.md) substantially reduced the noiseless match.

![Comparison at matched shifted rate of the original and extended banks, with recovery and merger control results](results/comparison.png)

The 174-template bank was used only on time shifts and artificial injections. It has no role in the candidate list or the limits above. The next independent test should vary the waveform envelope, freeze the larger bank and compare both methods over a much longer stretch of fresh data. For rare populations the biggest gain will come from genuinely new observing time.

[Comparison table](results/challenge.csv) · [Paired intervals](results/paired.csv) · [Extended recovery](results/extended.csv.gz) · [Merger controls](results/binaries.csv.gz) · [Extended shifted background](results/shifted.csv.gz)
