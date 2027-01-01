# Search methods and reproduction

[Primary plan](PLAN.md) · [Secondary comparison](CHALLENGE.md) · [Results](README.md) · [Prior ranking equations](../power/METHODS.md)

## Data and independence

The [primary plan and dates](https://github.com/kasper0406/vacuum-pilot/tree/b0ac92aad0b491970186f84379a028c9b29037fd/search) were pushed before scoring these files. The [secondary comparison](https://github.com/kasper0406/vacuum-pilot/tree/357125b/search/CHALLENGE.md) was specified after inspecting noiseless simulations, during the primary computation and before viewing the measured search outcomes. The two rankings have separate roles.

The [O3a release](https://gwosc.org/O3/O3a/) contains Hanford and Livingston strain at 4,096 Hz. We drew a shuffled sequence of whole, GPS-aligned 4,096 s intervals and applied the [selection function](select_data.py). The starting exclusion list covers 80 GPS starts in the earlier O3a cache including previously inspected metadata. At both detectors each of quality bits 0, 1, 2, 4 and 5 and injection bits 0, 1, 2 and 4 had to be set for at least 4,000 seconds per bit. A different set of seconds can fail each condition. The selection favors periods of high observing duty. None of the 24 selected intervals contains a [GWTC-2.1 confident catalog](https://gwosc.org/GWTC-2.1/) event. These records are a small sample of O3a, with no O4 exposure.

The detector code rescales strain by 10²¹ and downsamples to 1,024 Hz. Each retained block requires 64 fully valid seconds at both sites and eight off-block estimates under the [previous rule](../robust/fit.py). The search weights use a median of broadened power spectra across those references. Fifteen 8 s Tukey windows spaced 4 s apart each supply their central 4 s, for 60 unique seconds per block. The [live table](results/live.csv) lists every retained block. Boundary losses and unusable blocks do not contribute to exposure.

## What counts as an event?

We apply the earlier soft veto in 32–400 Hz, excluding ±1 Hz about multiples of 60 Hz. At an allowed common shape and relative arrival time the normalized squared complex matched-filter magnitudes are H and L. The basic statistic maximizes the smaller of 1.35 min(H,L) and 2HL/(H+L). The allowed delay is ±5 samples at 512 Hz. Site phases and amplitudes are fitted independently. The [binary and glitch checks](../power/METHODS.md) either keep this score, halve it, or reject the second. There is no physical sky-coherence requirement in the ranking.

[Scoring](survey.py) uses the bound score ≤ 1.35 min(H,L) at the winning sample. Screen Hanford samples first, look up eligible Livingston partners, and retain every potentially qualifying second with a 0.01 score cushion for numerical rounding. Recenter both Fourier windows independently for exact rescoring. Store every second above the strict 15.82838249206543 floor, including the time-shifted searches. The floor is inherited from the earlier validation. These are one-second trials, without clustering across seconds. The winning time references the template epoch, which need not be the same physical feature across waveforms.

The score and winning times in [unshifted.csv](results/unshifted.csv) can be reconstructed from [noise.csv.gz](results/noise.csv.gz). Integer GPS is in `second`. Add `sample/512` for Hanford and `(sample + delay)/512` to `other` for Livingston. [Shape lookup](analysis.py) gives the nominal exponent, cycle parameter and amplitude slope. These are discrete best matches in noise. No source parameters are inferred. A missing binary gap means no qualifying binary for that diagnostic. The binary and chirp summed maxima can occur at different times.

## Chance coincidences

Shift the Livingston seconds cyclically by 8 through 52 seconds within each 60 s segment, keeping original window margins. Every shift searches the same number of seconds with all templates and gates. A background count per hour is an empirical rate of passing shifted seconds. For the strongest real coincidence, compare with the 45 full-search maxima, counting ties against the real score and including the original search in the denominator. This accounts for looking across all searched seconds and shapes. For lower-ranked seconds that fraction is descriptive, not a rank-specific probability.

These shifts are correlated and only approximately exchangeable. A loud transient can occur repeatedly and common environmental disturbances may be absent from shifts. The diagnostic has minimum resolution 1/46 and is not a calibrated discovery probability. See [Wąs et al. on time slides](https://arxiv.org/abs/0906.2120). All 45 shifts are background reuse. Only unshifted time enters the rate bound.

[Follow-up](inspect_peaks.py) repeats the five highest real seconds and five highest shifted controls with the full pool, eight single spectra, eight leave-one-out pools and two disjoint half-pools. Where the centered windows fit in the clean block, repeat with the peak centered. A repeat must exceed the original floor within 50 ms of the selected Hanford time. Replays use correlated data. We list [Gravity Spy](https://zenodo.org/records/5649212) associations within one second and count labels within 100 ms with confidence ≥0.9 and peak frequency 32–400 Hz, excluding Chirp, No_Glitch and None_of_the_Above. Label absence cannot establish clean strain. No follow-up result changes the search.

## From timing to a toy radiation model

Use the [earlier cycle convention](../robust/WAVEFORMS.md) with 35–350 Hz and a ln(10) cycles. Here a is drawn uniformly on [3,10]. Frequency increases as (1 − t/τ)⁻ᵖ from the lower crossing, with τ chosen to give that cycle count. For the log control p = 1. Otherwise draw p uniformly on [1.41,1.90]. This interval approximates the range from earlier simulated clock examples. Neither it nor the prior on a is predicted by the construction.

Write the complex rotating moment as Q = w exp(iΦ), with Φ the integrated angular frequency plus a random initial phase. For x = log₁₀(f/35 Hz) the taper w is the regularized incomplete beta function Iᵤ(6,6), evaluated at u = min(x,1−x)/0.24 clipped to [0,1]. It joins the plateau with five continuous derivatives. The four test signals use the following complex quadratures.

| Family | Quadrature |
|---|---|
| Log | Q at p = 1 |
| Power | Q at the drawn p |
| Frequency squared | −(f / 100 Hz)² Q at the drawn p |
| Derivative | Q″ / (2π × 100 Hz)² at the drawn p |

The last row borrows the second time derivative from weak-field quadrupole radiation. The source moment, orientation law, envelope and phase are imposed. This is a kinematic test of possible dependence on amplitude. There is no evolution of a nonspherical spacetime or extraction at infinity. Changing Q changes the radiation. Exact Fourier differentiation includes derivatives of the taper and frequency. The frequency-squared row isolates the leading oscillatory term.

Use [(1+c²)/2] times the real quadrature and c times the imaginary quadrature as plus and cross, with c uniform on [−1,1]. Generate at 8,192 Hz, retain frequencies below 512 Hz, and normalize the two polarizations together so that h_rss² = ∫(h₊² + h×²)dt. This is the **received** root-sum-square strain before antenna projection. Normalization after inclination weighting fixes the total received strength and varies the polarization mixture. It cannot represent a population at one intrinsic energy or distance.

Draw right ascension and initial phase uniformly over 2π, sine of declination uniformly on [−1,1] and polarization uniformly over π. [LALSuite](https://git.ligo.org/lscsoft/lalsuite) supplies antenna patterns and geocentric delays at the Hanford epoch. Apply their difference with fractional Fourier delays. Use the same placement and geometry across families and levels. Add the signals to the Fourier representation of the conditioned noise in the central, flat portion of the window. Recompute the entire ranking and vetoes with the fixed off-source weights. This measures sensitivity conditional on calibration, conditioning, data quality and the archived background. It omits calibration errors, changes to quality flags, signal contamination of neighboring noise estimates and detector saturation.

### Numerical cross-check

[clock_check.py](clock_check.py) evaluates 128 independent parameter draws across the four earlier held-out numerical profiles. It prescribes the phase on those clocks and compares the positive-frequency plus component with its analytic approximation, using the earlier calibration weights and a time and phase maximization. Each analytic fit knows the true duration, cycles and band. The bank searches a discrete grid without that knowledge. The comparison also changes taper width from 0.24 to 0.36, doubles the synthesis sample rate and records discarded high-frequency power. These are tests of a prescribed source.

## Conditional rate calculation

Each file supplies 100 draws uniformly with replacement over all its accepted seconds and fractional epochs. For each of 20 family and strain combinations, a recovery requires a score >25 in the injected second, an arrival within 50 ms of the Hanford upper crossing, and no existing pass above 25. This can miss a genuine recovery in an adjacent second. Counting all unshifted seconds above 25, including possible background, avoids subtracting an uncertain noise estimate.

For live time Tᵢ in file i and T = Σ Tᵢ, each injection in that file has weight wᵢ = Tᵢ/(100 T). Sum the weights of successes to obtain ε. The one-sided weighted Hoeffding lower bound is

    ε_low = max(0, ε − sqrt(ln(20) × Σᵢ 100 wᵢ² / 2)).

For n passing real seconds the one-sided Poisson upper mean is half the 95th percentile of χ² with 2(n+1) degrees of freedom. Divide by T ε_low for the reported upper rate. Zero lower efficiency gives no finite limit. At zero counts the numerator is 2.996. Combining the two 5% error budgets by the union bound gives at least 90% pointwise coverage under the assumptions. This is conditional on the observed noise, the exact population and the specified strain. It assumes independent rare Poisson arrivals, a constant rate and negligible interference between signals. Overlaps that merge detections or change vetoes invalidate that approximation. The bounds are separate for each row, with no simultaneous guarantee or extrapolation between or beyond strain levels.

## Reproduction

Run from the root using the [environment in the README](../README.md). Offline summary and test commands use only the repository.

```sh
python search/analysis.py
python search/challenge.py
python search/paired.py
python search/clock_check.py
python search/transfer_test.py
python search/survey_plots.py
python search/trace.py
python search/check.py
```

For the full replay start from a clean checkout. The three auxiliary files require about 233 MB and the 48 public strain files about 6.2 GB. Downloads are verified against the committed digests. The selection can be checked separately with `python search/select_data.py --select`, which depends on current metadata availability. The frozen manifest suffices for reproduction.

```sh
python search/auxiliary.py
python search/select_data.py --fetch
curl -fsSL -o .inputs/strain-hdf.txt https://gwosc.org/archive/md5/O3a_4KHZ_R1/strain-hdf.txt
python search/verify_data.py
python search/survey.py noise
python search/survey.py injections
python search/analysis.py
python search/inspect_peaks.py
python search/diagnostics.py
python search/cluster.py
python search/trace.py --extract
python search/challenge.py --run
python search/challenge.py
python search/paired.py
python search/clock_check.py
python search/transfer_test.py
python search/survey_plots.py
python search/check.py
```

The drivers resume per-file outputs in `.inputs/survey/`. Use a clean workspace when changing the analysis to avoid reusing earlier results. The summaries can vary slightly with numerical libraries. File digests identify the actual release analyzed.
