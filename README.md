# Could we recognize an accelerating gravitational wave?

This is a numerical experiment and a small search of public LIGO data. We ask whether an unusual, rapidly accelerating sweep could survive the checks used to reject ordinary binary mergers and detector glitches.

**We found a better way to distinguish simulated sweeps from mergers. We have no evidence so far that vacuum collapse produces these signals in nature.** A detection would require independent evidence for the source, even if a sweep were unmistakable.

[Search plan](search/PLAN.md) · [Detector validation](power/README.md) · [Numerical experiments](followup/NUMERICS.md) · [Original pilot](PILOT.md)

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

The next test searches previously unused observing times with the rules fixed in advance. We compare the strongest real coincidence with the strongest accidental one in each shifted search. We also measure how often artificial waves of specified strength and orientation survive the entire selection. This lets a null result constrain the frequency of those signals reaching Earth. Translating that into a rate of vacuum collapse would require a reliable prediction of the emitted waveform and strength.

## How to explore the project

Run these commands from the repository root with Python 3.12. The archived tables and plots are included. Download instructions for the large public data files are in the individual studies.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r followup/requirements.txt
python robust/power_bank.py > example_sweeps.csv
python power/check.py
shasum -c POWER.sha256
```

[Original methods](METHODS.md) · [Detector reproduction](power/METHODS.md) · [External method critiques](power/reviews/README.md)

This independent project uses data from the [Gravitational Wave Open Science Center](https://gwosc.org/), the [GWTC-2.1 catalog](https://gwosc.org/GWTC-2.1/) and [Gravity Spy](https://zenodo.org/records/5649212). The interpretations are our own. For a much larger search for short signals, see the [LIGO–Virgo–KAGRA O3 burst analysis](https://arxiv.org/abs/2107.03701).
