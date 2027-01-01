# Do long sweeps survive the search?

**Yes, in an independent injection experiment.** Of 864 strong artificial clock sweeps lasting 33–39 cycles, the search found 810 with long templates and 97 without them. The two sets of templates admitted exactly the same number of accidental matches. The full search also accepted some ordinary mergers and missed some real injected signals.

[Plan](PLAN.md) · [Decision](results/decision.json) · [Individual trials](results/validation_trials.csv.gz) · [Paired recoveries](results/validation_pairs.csv) · [External assessments](reviews/README.md)

## A test on separate strain

We reserved 36 Hanford–Livingston pairs before scoring, six from each of six intervals across [O3b](https://gwosc.org/O3/O3b/). After quality cuts and margins the files provided **34.02 hours of coincident strain**. No real-time candidate search was performed in this sample. Its time contributes only to validation.

For each of 864 random placements we added 18 artificial signal variants and six merger controls. Both template sets saw the same source parameters, sky, noise and placement for each comparison. A recovery required a peak within 50 ms of the upper frequency crossing in the same one-second trial and no preexisting pass. For the merger controls we counted every passing second after injection. Each bank used the same binary and glitch checks.

## Measured accidental counts

Each of 45 offsets of Livingston relative to Hanford contributes the same time. The 1,530.75 shifted hours reuse the 34.02 recording hours. The benchmark is one accidental passing second per hour. This high rate is useful for comparisons and is unsuitable for a discovery claim.

| Threshold choice | 174 shapes | 302 shapes |
|---|---:|---:|
| Fixed calibration score | 17.829 | 18.576 |
| Passing seconds at fixed score | 1,479 | 1,428 |
| Measured rate per shifted hour | 0.966 | 0.933 |
| Score for equal counts in validation | 17.796 | 18.512 |
| Passing seconds after matching | 1,531 | 1,531 |

The fixed scores come from [independent calibration](../broad/results/long_rates.csv). Matching on the validation sample itself allows a comparison at the same measured accidental count. The choice cannot guarantee that rate on new data. The real survey uses a separate threshold of 25 for rate bounds.

[Thresholds and rates](results/validation_rates.csv) · [Shifted scores](results/validation_noise.csv.gz) · [Live blocks](results/validation_live.csv)

## Where do longer templates help?

The [clock experiment](../broad/METHODS.md#fixed-source-phase-diagnostic) prescribes a logarithmic phase in emission time, with an angular coefficient of 10 inspired by an illustration in [Paper V](https://github.com/openai/math/tree/main/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026). The timing changes as pulses travel out to a receiver. The received strain and the placement of the sweep between 35 and 350 Hz are assumptions. We explore this timing with direct strain and with the second derivative of an imposed quadrupole moment.

![Waveform recovery at matched accidental counts](results/validation.png)

At received two-polarization root-sum-square strain of 2 × 10⁻²² Hz⁻¹ᐟ², the results for 864 trials per row were as follows.

| Artificial signal | 174 shapes | 302 shapes | Gained | Lost |
|---|---:|---:|---:|---:|
| Clock, about 7 cycles | 791 | 791 | 1 | 1 |
| Clock, 17–18 cycles | 807 | 809 | 2 | 0 |
| Clock, 33–39 cycles | 97 | 810 | 713 | 0 |
| Quadrupole, 33–39 cycles | 783 | 803 | 26 | 6 |
| Random clock sweep | 797 | 799 | 2 | 0 |
| Random quadrupole | 812 | 814 | 2 | 0 |
| Pulse train | 428 | 434 | 7 | 1 |

**The advantage survives at half the strain.** For the long clock sweeps at 1 × 10⁻²² Hz⁻¹ᐟ² the two banks recovered 47 and 746. That represents 700 gains and one loss. The long-sweep counts at both strengths were identical with the fixed calibration scores and the matched scores. Resampling paired files gives descriptive 95% intervals of +78.9 to +82.8 percentage points at the lower strength and +80.7 to +84.5 at the higher one. These intervals condition on the chosen thresholds.

Could the 50 ms timing requirement explain this effect? With that requirement removed, 151 and 811 of the stronger long sweeps produced a pass in the same second at matched counts. The larger bank helps both recognition and timing.

**Some controls still pass.** At matched accidental counts, 24 of 5,184 binary trials passed with 174 shapes and 18 with 302. These tests span two mass ranges and three network signal-to-noise ratios at shared placements. Small counts and repeated placements limit comparisons. Pulse trains also remain hard to recover.

All 23 prespecified engineering checks passed, including retention of the stronger smooth signals, long-wave improvement at both strengths and both threshold choices, and limits on binary leakage and shifted background. This validates the decision to use 302 templates under these conditions. It does not show how often natural sources emit such waves.

[Placements](results/validation_placements.csv) · [Hashes](results/validation_hashes.json) · [Implementation](validate_bank.py)
