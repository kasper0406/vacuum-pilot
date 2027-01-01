# O4a short-burst evidence and search design

**Finding.** The published O4a results contain no statistically significant excess after excising known compact-binary candidates. The two loudest remaining triggers in the low and high bands have no published time-frequency track in this paper. Their summary statistics cannot establish whether the frequency accelerated. This analysis uses published experimental summaries only.

## Data

[Abac et al., Physical Review D 112, 102005 (2025)](https://doi.org/10.1103/wjdz-jdby) · [Full article](https://orca.cardiff.ac.uk/id/eprint/182940/1/wjdz-jdby.pdf)

- Section II supplies 126.4 days of coincident Hanford and Livingston observing time.
- Section IV supplies the two residual triggers in `candidates.csv`. The two August rows describe the same event. SNR and central frequency for August refer to the candidate described by the authors. Only its inverse false-alarm rate (IFAR) comes separately from each pipeline. XP+XGB missed it.
- Table I supplies the Q = 9 elliptical sine-Gaussian rows in `o4a.csv`. Entries are root-sum-squared strain at 50% recovery in units of 10⁻²² Hz⁻¹ᐟ² at IFAR ≥ 100 years. Blank means untested or unreported. The 2477 Hz value comes from the high-frequency analysis.

## Reproduce

From this directory, compile and run with stable Rust. No packages or network access required.

```sh
rustc analysis.rs -o /tmp/o4a_screen
/tmp/o4a_screen | diff -u results.txt -
```

For each quoted IFAR the Poisson probability of at least one background event at that rank or higher over the coincident time T is approximately 1 − exp(−T / IFAR). This gives 18% for the most favorable low-band trigger and 94% for the high-band trigger. These are illustrative single-analysis comparisons using the full coincident time. Pipeline-specific livetime, trigger selection, nonstationarity and trials matter. Never multiply probabilities across pipelines sharing the same strain.

The 2G+XGB 50%-recovery amplitude for Q = 9 sine-Gaussians at 1615 Hz is 3.5 times the value at 235 Hz. This illustrates the cost of pushing to higher frequencies for those injections alone. The code reports the lowest published value across pipelines in each row separately. This minimum does not represent a calibrated combined search.

## Conditional signal model

Let s be observer time remaining until a proposed endpoint. For a test waveform h(s) = A (s/s₀)^β cos(2π log(s/s₀)/log r + φ), with r > 1, the instantaneous frequency is 1/(s log r). On an untapered portion, each complete cycle repeats at frequency multiplied by r. Its duration falls by 1/r and its root-sum-squared strain falls by r^(−β−1/2). The integral of squared strain rate per cycle scales as r^(1−2β), so continuing indefinitely to zero remaining time with finite integrated squared strain rate requires β > 1/2. For finite, smoothly tapered segments this restriction need not apply.

For r = 2 and β = 1, a sweep from 36 to 1615 Hz spans 5.49 cycles in 39 ms. Each cycle has 35% of the preceding cycle's root-sum-squared strain. The waveform can thus become harder to track as it speeds up. This calculation is a proposed detector template, independent of Paper V's local scalar curvature exponent. No detector strain prediction follows directly from that exponent.

## What to measure next

Use the August and December epochs only for exploratory follow-up. At 3146 Hz the December feature requires 16 kHz sampled data. Start with off-source H1 and L1 data, data-quality flags and known injection exclusions. Inject tapered chirps spanning frequency ratios, angular responses, envelope exponents and relative detector delays. Compare with binary chirps, sine-Gaussians, time-reversed templates and glitch backgrounds at a common false-alarm threshold. Repeat the entire search over templates and sky delays in every time slide. Freeze the statistic and thresholds before evaluating held-out data. Only a measured injection-recovery function and appropriate exposure can yield a rate limit on this proposed signal family.
