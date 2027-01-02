# A search for accelerating waves in 62.36 days of LIGO data

**No individual coincidence makes a convincing case for an astrophysical signal.** Eighteen seconds passed the fixed score threshold of 25, close to the 18.53 expected from accidental coincidences. Eight favored rising frequency and passed the additional checks, compared with 4.60 on average after shifting the detector recordings. That smaller group is the most interesting feature of the data.

[Physical motivation](../README.md) · [Independent validation](VALIDATION.md) · [Study plan](PLAN.md) · [Methods and reproduction](METHODS.md) · [External reviews](reviews/README.md)

## What would chance produce?

We searched 1,592 pairs of public [O3b](https://gwosc.org/O3/O3b/) Hanford and Livingston recordings. Quality flags, catalog exclusions, noise estimates and window margins leave **5,388,120 simultaneous seconds** spread over the run. A separate 34.02 hours of strain established that the search could recognize simulated waves lasting 33–39 cycles at a matched accidental count. Those hours contribute no candidates or exposure here.

We repeated the 302-template search with 45 offsets of Livingston relative to Hanford. Each offset retains the same observing time and prevents an arriving wave from lining up at both sites. The primary comparison is the strongest coincidence anywhere in the real search against the strongest anywhere in each shifted search.

![Real count and maximum compared with 45 searches at artificial time offsets](results/survey.png)

Three shifted searches matched or exceeded the strongest real score of 1,383.35. The loudest shifted score was 7,021.11. Including the real alignment gives a rank of 4 out of 46. This is a coarse comparison. The shifts reuse detector disturbances and cannot capture coincident environmental noise. The rank gives no precise discovery probability.

| Count over 62.36 days | Observed | Shifted mean | Shifted range | Shifts at least as high |
|---|---:|---:|---:|---:|
| Seconds above 25 | 18 | 18.53 | 12–27 | 26 of 45 |
| Also unpenalized and favoring a rise | 8 | 4.60 | 0–8 | 1 of 45 |
| Of those eight, near a catalog record | 6 | 2.89 | 0–6 | 2 of 45 |
| Of those eight, without a nearby record | 2 | 1.71 | 0–5 | 24 of 45 |

The direction check was planned. The catalog split is exploratory. The 18 passing seconds occur in 18 different file pairs. The 834 shifted matches reuse 725 distinct Hanford seconds and 732 Livingston seconds. The shifted searches share many of the same disturbances.

[Each alignment](results/shifts.csv) · [Counts per file](results/file_counts.csv) · [Catalog comparisons](results/label_counts.csv) · [All 18 matches](results/tail_real.csv)

## Why did one coincidence score so highly?

At **08:20:20.068 UTC on 6 March 2020**, the best fit was a short quadrupole waveform with frequency inversely proportional to the time remaining. Its fitted delay of +9.77 milliseconds is at the edge of the search grid. A strong response at both sites produced a raw score of 2,766.69. Hanford's power across six frequency bands disagreed sharply with the waveform, triggering a penalty that halved the score.

![Power around the loudest match in Hanford and Livingston with detector catalog times annotated](results/strongest.png)

The records show several bursts. [Gravity Spy](https://zenodo.org/records/5649212) lists a Repeating Blips transient 3.17 ms before the fitted Livingston peak and a Koi Fish transient 551 ms after the Hanford peak. Proximity alone cannot establish the cause. The fit persisted under all 38 noise and alignment checks, illustrating why stability by itself is insufficient. Virgo offered little support. In the same file, 3,582 of 3,840 eligible seconds had an equal or larger response to that template.

| Hanford GPS time | Score | Shifted maxima at least as high | Stable replays | Nearest record at each site, H / L |
|---|---:|---:|---:|---|
| 1267518038.0684 | 1,383.35 | 3 of 45 | 38 of 38 | Koi Fish / Repeating Blips |
| 1262021972.6289 | 73.06 | 35 of 45 | 26 of 38 | Koi Fish / Tomte |
| 1260803731.4297 | 38.84 | 44 of 45 | 16 of 38 | Koi Fish / Blip Low Frequency |
| 1260825547.1699 | 35.76 | 45 of 45 | 17 of 38 | Koi Fish / none |
| 1263017168.8750 | 32.10 | 45 of 45 | 38 of 38 | none / Tomte |

A stable replay requires a peak within 50 ms above the recording floor of 15.83, which is lower than the counting threshold of 25. Catalog matches use a one-second radius around each detector's own peak.

[Real and shifted peaks](results/peaks.csv) · [Stability and timing](results/diagnostics.csv) · [Nearby records](results/labels.csv) · [Spectrogram values](results/spectra.csv.gz)

## Which matches favored rising waves?

We required a score above 25, no penalty, and a raw rising response at least 1.5 times the best time-reversed response in the same three-second interval. Only one shifted search equaled the real count of eight. Yet 13 of 45 reached the best score in this group, 29.57 at Hanford GPS 1259067878.5469. A Livingston Tomte record lies 203 ms earlier. Virgo data were unavailable for this match.

Six of the eight have a nearby Gravity Spy entry. We checked the two without entries against shifted matches subject to the same conditions.

| Hanford GPS time | Score | L minus H | Rising / reversed | Shifted maxima at least as high | Virgo |
|---|---:|---:|---:|---:|---|
| 1266511508.7012 | 26.36 | −5.86 ms | 2.10 | 19 of 45 | Quality cuts failed |
| 1267721940.2695 | 25.12 | +7.81 ms | 1.67 | 38 of 45 | 83.5% of comparison seconds as high |

Both persisted in 38 of 38 replays. Their individual scores and their count are common in the shifted searches. The difference between eight and 4.60 is concentrated near catalog records. An absent entry cannot certify quiet data, and an entry does not rule out a signal. A useful independent test would repeat the direction count with the same thresholds in a different observing run.

[Directional peaks](results/selected_peaks.csv) · [Matches without nearby records](results/unlisted.csv) · [All replays](results/tail_replays.csv) · [Shifted and real records](results/tail.csv)

### What did Virgo see?

We checked the winning LIGO waveform at Virgo for every one of the 18 times. Three lacked a released file and two failed quality cuts. Of the 13 usable times, including five of the eight directional matches, none reached the top percentile of same-file responses. The strongest Virgo rank was 162 out of 3,840, or 4.22%. The check used a broad time window and a single waveform. Detector orientation and sensitivity can make a genuine wave hard to see in Virgo. These checks do not change the LIGO ranking or exposure.

[Follow-up procedure](FOLLOWUP.md) · [Virgo results](results/virgo.csv) · [Comparison seconds](results/virgo_controls.csv.gz)

## How often could such waves arrive?

We added synthetic waves at 6,368 random placements in the survey strain. Each placement tested 18 variants, giving 114,624 trials. The table shows live-time-weighted recovery at a received two-polarization root-sum-square strain of **2 × 10⁻²² Hz⁻¹ᐟ²** and the fixed threshold of 25. Every limit counts all 18 passing seconds as possible arrivals, with no background subtraction or direction requirement.

| Model at Earth | Recovery | 90% upper limit per day |
|---|---:|---:|
| 33–39 cycle clock sweep | 93.3% | 0.466 |
| 33–39 cycle quadrupole | 90.8% | 0.479 |
| Random clock sweep | 91.7% | 0.475 |
| Random quadrupole | 93.9% | 0.463 |
| Pulse train | 49.1% | 0.901 |

![Recovery and upper arrival rates at two fixed strain strengths](results/limits.png)

For example, one strong long clock sweep per day on average would yield about 58 recoveries in the surveyed time. Even assigning every passing second to this model, the upper limit is fewer than one arrival every two days on average. A rate of one per month remains compatible with these data.

Each bound applies separately to its modeled population at the stated strength during the surveyed time. It assumes independent, rare Poisson arrivals and accounts for sampling uncertainty in the injections. Calibration and waveform systematics are outside the calculation. The mathematical construction supplies no unique strain signal at Earth, so these numbers cannot establish the frequency of vacuum collapse or settle cosmic censorship.

[All strengths and families](results/limits.csv) · [Placements](results/placements.csv) · [Individual trials](results/trials.csv.gz) · [Rate calculation](METHODS.md#arrival-rate-calculation)
