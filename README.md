# Could we recognize an accelerating gravitational wave?

This is a numerical experiment and a small search of public LIGO data. We ask whether an unusual, rapidly accelerating sweep could survive the checks used to reject ordinary binary mergers and detector glitches.

**No convincing candidate emerged in 20.22 hours of fresh Hanford and Livingston data.** The strongest real coincidence scored 24.16. In 18 of 45 searches with the detectors deliberately shifted apart, an accidental coincidence scored at least that high.

We also learned something practical from the simulations. Modeling how strongly the end of the wave is emphasized improved recovery of the weakest simulated quadrupole bursts from **53.6% to 65.9%** at the same measured accidental coincidence rate. The extra templates were tested separately on injections and shifted data.

[New results](search/README.md) · [Search plan](search/PLAN.md) · [Radiation model](search/PHYSICS.md) · [Detector validation](power/README.md) · [Numerical experiments](followup/NUMERICS.md) · [Original pilot](PILOT.md)

## Why look for this shape?

[OpenAI’s vacuum collapse papers](https://github.com/openai/math/tree/main/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026) describe a mathematical construction in which light can escape from regions of arbitrarily high curvature. That raises an observational question. If a sequence of features repeats on shorter and shorter time scales, what might reach a distant detector?

A simple possibility is a phase that advances by the same amount every time the remaining time halves. Its frequency rises like the inverse of the remaining time. We call this a **log chirp**. We also try a broader family with frequency proportional to `(t_end − t)^(-p)`. Setting `p = 1` gives the log case. Every test signal has a finite frequency band and duration.

The papers do not supply a LIGO strain template, a signal strength, or an event rate for this experiment. [Our feasibility assessment](FAMILY390.md) describes the gap between the construction and a simulation of an emitting spacetime.

## What the simulations taught us

We simulated light rays and beam focusing, then used a spherical model of massless particles from [Paper III, §9](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf) to compare a clock near the center with one at a fixed radius. We supplied a sequence of pulses and calculated when they arrived. Propagation can change the apparent sweep. The choice of what ticks at the source matters.

In 512 synthetic examples a power law with the same duration, cycle count and band edges reproduced the received shape with a median normalized match of **0.99989**. Fitted exponents ranged from **1.41 to 1.90**. Those values describe our examples. Spherical symmetry alone produces no gravitational radiation. The simulation helped choose shapes to test, while the actual radiation from a nonspherical collapse remains unknown.

[Clock transport](expanded/CLOCKS.md) · [Waveform fits and generator](robust/WAVEFORMS.md) · [Simulation checks](followup/NUMERICS.md)

![A power law follows the simulated sweep over the tested band](robust/results/surrogate.png)

## How we tested the search

1. **Start with a known merger.** A binary fit removed 89.5% of the power of one artificial log chirp even with no noise present. Subtracting a merger and seeing the signal disappear can be misleading.
2. **Compare the explanations directly.** We put artificial signals into real Hanford and Livingston noise. At network signal-to-noise ratio 12, predicting the high frequencies from the low ones accepted 190 log chirps and 186 binaries in 676 trials per family. Comparing both explanations across the full band accepted 585 logs and 32 binaries at the same measured accidental coincidence rate. [Frequency-split test](followup/README.md)
3. **Test against a wider range of mergers and noise.** We now look for a common shape and compatible arrival times at both sites. We use 102 chirps, 390 binary templates and eight nearby stretches to estimate the noise. A stronger qualifying binary can veto a candidate. Ambiguous fits and several glitch warnings halve the score. [Expanded bank](expanded/README.md) · [Noise estimates](robust/README.md) · [Soft veto](power/README.md)

### What held up on independent data?

On six fresh pairs of files from [O3a](https://gwosc.org/O3/O3a/), each search was set to pass 246 of 147,600 artificially time-shifted seconds, or six per hour. This was a benchmark for comparing methods. A discovery requires much stronger evidence. There were 2,236 paired injections per row.

| Artificial signal | Earlier pooled search | Power laws and soft veto |
|---|---:|---:|
| Log chirps recovered | 86.05% | 87.12% |
| Power laws recovered | 86.99% | 89.58% |
| Clock sweeps recovered | 86.85% | 89.13% |
| Lighter binaries mistaken for chirps | 4.34% | 0.72% |
| Heavier binaries mistaken for chirps | 10.29% | 0.98% |

The new method recovered 68 logs the earlier search missed and lost 44 others. On labeled glitches, log recovery fell from 108 to 105 of 126. The evidence for rejecting real glitches is still limited. Two difficult known mergers, GW190706_222641 and GW190805_211137, failed all 38 replays each. Both informed the design, so these replays measure stability. [Detailed counts, uncertainties and failures](power/README.md)

## Looking for events in nature

We fixed the rules before scoring 24 new pairs of O3a files. The strongest four real coincidences fell within 127 seconds of each other. That interval also produced many strong coincidences after we shifted the detectors apart. The loudest real peak survived 34 of 38 changes to timing and noise estimates. So did the loudest accidental one.

![How the highest real score compares with accidental coincidences and how often the search recovers signals of different strengths](search/results/search.png)

**What does seeing nothing tell us?** No real score crossed the separate, preselected threshold of 25. We injected 48,000 artificial signals into the observed noise. At a received root-sum-square strain of 2 × 10⁻²² Hz⁻¹ᐟ² the search recovered about 92% of the log chirps. Under the tested arrival and signal model, the 90% upper limit is about four such arrivals per day at that strength. Even an event every month could easily escape this short observation.

This constrains a specific class of bursts reaching Earth. We still lack the physical waveform and strength needed to convert the result into a rate of vacuum collapse. [Five strongest coincidences, limits and caveats](search/README.md) · [Reproduction](search/METHODS.md) · [External reviews](search/reviews/README.md)

## How to explore the project

Run these commands from the repository root with Python 3.12. The archived tables and plots are included. Download instructions for the large public data files are in the individual studies.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r followup/requirements.txt
python robust/power_bank.py > example_sweeps.csv
python power/check.py
python search/check.py
shasum -c SEARCH.sha256
```

[Original methods](METHODS.md) · [Detector reproduction](power/METHODS.md) · [External method critiques](power/reviews/README.md)

This independent project uses data from the [Gravitational Wave Open Science Center](https://gwosc.org/), the [GWTC-2.1 catalog](https://gwosc.org/GWTC-2.1/) and [Gravity Spy](https://zenodo.org/records/5649212). The interpretations are our own. For a much larger search for short signals, see the [LIGO–Virgo–KAGRA O3 burst analysis](https://arxiv.org/abs/2107.03701).
