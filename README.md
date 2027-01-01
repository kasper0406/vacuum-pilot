# Could we recognize a signal from visible gravitational collapse?

Light escaping from a region of extreme curvature raises an observational question. If a source there produced a succession of faster and faster oscillations, could we recognize them in LIGO data?

**We found no convincing candidate in 95.15 hours of simultaneous Hanford and Livingston observations.** We could detect strong, smooth examples of the waves we simulated. The most interesting pattern in the recordings was an excess of weaker matches. It disappeared in an independent sample.

[Search results](broad/README.md) · [Waveform experiment](broad/METHODS.md) · [Numerical model](expanded/CLOCKS.md) · [Reproduction](broad/METHODS.md#reproduction)

## What would we expect to see?

[OpenAI’s vacuum collapse construction](https://github.com/openai/math/tree/main/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026) describes spacetimes in which light from regions of arbitrarily high curvature can reach distant observers. The mathematical result leaves open what gravitational radiation would reach Earth, how strong it would be and whether such collapses occur naturally.

We investigate a specific possibility. Imagine a clock that ticks once each time the remaining time to collapse halves. Its ticks accelerate. A wave following that clock would be a **log chirp**, with frequency inversely proportional to the time remaining. We also search for sweeps with frequency proportional to `(t_end − t)^(-p)`, where p controls how rapidly the frequency rises. The log chirp has p = 1.

## From clocks to waves

We use a spherical model of massless particles from [Paper III, §9](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf) to calculate when pulses emitted at the center reach a receiver at a fixed radius. Propagation changes the timing. A steady central clock looks slower to this receiver, while an imposed logarithmic oscillation can still speed up.

For [512 simulated sweeps](robust/WAVEFORMS.md), power laws with the same duration, cycle count, frequency band and envelope had a median normalized match of 0.99989. This close agreement explains why power laws are useful search templates. Several source geometries can give almost identical sweeps, so a good match alone would tell us little about the geometry.

Spherical symmetry alone produces no gravitational waves. To test what LIGO might see, we supply a radiation model. One signal follows the received clock directly. Another treats it as the phase of a rotating distortion of the source. In the weak-field quadrupole approximation the strain follows the second time derivative of that distortion. This puts more power near the fast end of the sweep. A third signal groups the oscillations into separated pulses.

![Clock sweep, quadrupole wave and pulse train generated from the same clock](broad/results/signals.png)

The source behavior, scale in seconds and strain strength are assumptions. Extracting outgoing radiation from a nonspherical spacetime remains an open problem for this investigation.

## How we look for a signal

- **Compare both observatories.** Search Hanford and Livingston strain from 32 to 400 Hz for a common waveform with compatible arrival times. Use 174 accelerating shapes and compare them with 390 binary-merger waveforms.
- **Measure chance coincidences.** Shift the recordings apart so that a single wave cannot line up between sites. Repeat the search at 45 offsets. Compare the strongest real match with the strongest match anywhere in each shifted search.
- **Measure what we could miss.** Add artificial waves to real detector noise with random sky directions, phases, orientations and arrival times. Measure how often they pass the same cuts. Also test signals played backwards to see how much the search depends on the direction of the sweep.

### Can ordinary mergers fool the search?

Yes. A binary fit can absorb much of a chirp, so we compare the two explanations across the full frequency band. We estimate noise at each frequency by combining eight nearby stretches of data. A stronger binary fit can reject a match, while an ambiguous fit or an uneven response across frequency bands can halve its score.

In a [controlled O3a test of the binary and glitch checks](power/README.md), 102 chirp shapes were tested at six accidental matches per hour. Of 2,236 injections per family, 87.1% of log chirps and 89.1% of simulated clock sweeps passed. So did 0.72% of lighter binaries and 0.98% of heavier binaries. These numbers describe that benchmark. Glitches remain a concern, especially when they overlap a real signal.

## What did the search tell us?

We searched two disjoint samples spread across [LIGO’s O3b observing run](https://gwosc.org/O3/O3b/). The strongest match in the 47.53-hour primary sample scored 29.46. Accidental matches reached that score in 22 of 45 shifted searches. In the 47.62-hour independent sample, 25 of 45 shifted searches reached the strongest real score of 22.53.

**The weaker matches did not repeat.** The primary sample contained 34 seconds above score 19, compared with 19.1 on average after shifting. We chose that threshold after inspecting the counts, so we fixed it for a [separate test](broad/README.md#did-the-excess-repeat). The independent sample had only 7 such seconds against a shifted average of 15.1.

![Maximum real and time-shifted scores alongside recovery of artificial signals in LIGO O3b](broad/results/overview.png)

**We can recognize some of the proposed waves.** In the primary sample, at a received root-sum-square strain of 2 × 10⁻²² Hz⁻¹ᐟ², the search recovered 92.8% of smooth clock sweeps, 94.9% of quadrupole waves and 46.8% of pulse trains. A [time-reversal test](broad/README.md#can-we-tell-whether-the-waves-speed-up) separated the recovered smooth waves from their reversed controls at this strength. Accidental matches can also favor rising frequency.

**The number of oscillations matters.** We tried a source rhythm inspired by an illustration in the collapse paper. For some starting times, the simulated wave completed 33–39 cycles between 35 and 350 Hz. At the same strain, a [test with longer templates](broad/README.md#does-the-larger-template-set-help-in-detector-noise) recovered 184 of 192 such clock sweeps, compared with 24 at the same measured accidental count using shorter templates. In a separate [search of 23.72 hours within the main sample](broad/README.md#did-a-longer-sweep-stand-out-in-the-observations), 8 of 45 shifted searches equaled or beat the strongest match to a longer template.

**The observations constrain frequent, strong signals.** Only the 47.53-hour primary sample has a full sensitivity study. In that sample one second exceeded the fixed score threshold of 25, compared with 1.38 per shifted search. Counting that second as a possible signal gives [90% upper limits](broad/README.md#recovery-and-conditional-rate-bounds) of 2.67 clock sweeps, 2.61 quadrupole waves or 5.49 pulse trains per day at the stated strength. Even with perfect sensitivity, a population producing one event a month would have about a 94% chance of producing none in this sample.

These limits apply to the artificial waveforms reaching Earth. Determining how often the proposed collapse occurs in nature would require a prediction of its outgoing radiation and much longer observations.

## Explore the data

The repository includes scored coincidences, injection trials, figures and reproducible analysis code. Raw strain stays outside Git. The [methods](broad/METHODS.md) explain the assumptions, checks and public downloads. The [external reviews](broad/reviews/README.md) discuss limitations of the design. Use Python 3.12 from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r followup/requirements.txt
python broad/check.py
```

This independent analysis uses the [Gravitational Wave Open Science Center](https://gwosc.org/O3/O3b/), the [GWTC-3 event catalog](https://gwosc.org/GWTC-3/) and [Gravity Spy](https://zenodo.org/records/5649212). For the collaboration’s all-sky search for short signals, see the [LIGO–Virgo–KAGRA O3 burst analysis](https://arxiv.org/abs/2107.03701).
