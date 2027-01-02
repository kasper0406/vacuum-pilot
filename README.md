# Could we recognize a signal from visible gravitational collapse?

Light escaping from a region of extreme curvature raises an observational question. If a source there produced a succession of faster and faster oscillations, could we recognize them in LIGO data?

**We found no convincing candidate in 62.36 days of simultaneous Hanford and Livingston observations.** Eighteen seconds passed our fixed threshold. When we shifted one recording in time to measure chance coincidences, we found 18.53 on average.

The search is sensitive enough to constrain one specific possibility. If strong, smooth waves like the long sweeps we simulated reached Earth once a day on average, we would expect to see far more matches. We cannot yet say how often the collapse itself happens.

[Survey and candidate checks](months/README.md) · [Independent validation](months/VALIDATION.md) · [Numerical model](expanded/CLOCKS.md) · [Reproduction](months/METHODS.md#reproduction)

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

- **Compare both observatories.** Search 32–400 Hz for a common waveform arriving within about 10 milliseconds at the two sites. Compare 302 accelerating shapes against 390 binary-merger waveforms. Estimate the noise at each frequency from eight nearby stretches of data.
- **Measure chance coincidences.** Shift the Livingston recording far enough that a single wave cannot line up between sites. Repeat the entire search at 45 offsets. A loud coincidence matters only if it stands out against the loudest coincidences in these searches.
- **Measure what we could miss.** Add artificial waves to real detector noise with random sky directions, phases, orientations and arrival times. Check whether the search finds them at the right time. Compare rising and time-reversed waveforms to test whether a match really favors rising frequency.

## What did the simulations teach us?

**The number of oscillations matters.** A rhythm inspired by an illustration in [Paper V](https://github.com/openai/math/tree/main/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026) can produce 33–39 cycles between 35 and 350 Hz in the timing model. We tested the effect of including long waveforms on [34.02 hours of independent LIGO noise](months/VALIDATION.md). At the same measured accidental count, the search recovered **810 of 864** strong long sweeps with those waveforms and **97 of 864** without them. The improvement persisted at half the strain.

**Ordinary mergers and glitches can still fool the search.** We reject some stronger binary fits and halve the score for ambiguous matches or an uneven response across frequency bands. Even with those checks, 18 of 5,184 simulated mergers passed at the validation benchmark. The loudest coincidence in the survey occurred near short detector disturbances.

## What did the observations tell us?

We searched 1,496.7 hours spread across [LIGO’s O3b observing run](https://gwosc.org/O3/O3b/), separate from validation. Three of the 45 shifted searches produced a louder coincidence than the strongest real match. None of the 13 matches with usable Virgo data had an unusually strong response there by our follow-up criterion.

![Number and strength of LIGO matches compared with 45 searches of time-shifted recordings](months/results/survey.png)

**Eight matches favored rising waves** and passed the additional checks, compared with 4.60 on average after shifting. That excess deserves attention. Six were close to entries in the Gravity Spy detector catalog. Among matches without a nearby entry, we saw two against a shifted average of 1.71. [Neither stood out on its own](months/README.md#which-matches-favored-rising-waves). Missing catalog entries cannot establish that the instruments were quiet.

**We can constrain the arrival rate of specific waves.** At a received root-sum-square strain of 2 × 10⁻²² Hz⁻¹ᐟ² the survey recovered 93.3% of simulated 33–39 cycle clock sweeps and 49.1% of pulse trains. Counting all 18 passing seconds as possible signals gives separate [90% upper limits](months/README.md#how-often-could-such-waves-arrive) of 0.466 long sweeps or 0.901 pulse trains per day under the modeled conditions. Rarer or weaker signals could easily escape these constraints.

The most useful missing piece is a prediction of the outgoing radiation from a nonspherical collapse. Without it, a search can test proposed signals at Earth but cannot settle whether cosmic censorship fails in nature.

## Explore the data

The repository includes scored coincidences, injection trials, figures and analysis code. Raw strain stays outside Git. The [methods](months/METHODS.md) explain the assumptions and public downloads. The [external reviews](months/reviews/README.md) cover the statistical design. Use Python 3.12 from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r followup/requirements.txt
python months/check.py
```

This independent analysis uses the [Gravitational Wave Open Science Center](https://gwosc.org/O3/O3b/), the [GWTC-3 event catalog](https://gwosc.org/GWTC-3/) and [Gravity Spy](https://zenodo.org/records/5649212). For the collaboration’s all-sky search for short signals, see the [LIGO–Virgo–KAGRA O3 burst analysis](https://arxiv.org/abs/2107.03701).
