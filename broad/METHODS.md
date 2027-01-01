# How the O3b search works

[Results](README.md) · [Frozen choices](PLAN.md) · [Sample](sample.json) · [External method critiques](reviews/README.md)

## Observable and physical assumptions

[Paper V, Theorem A and Figure 1](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/paper.pdf) describes an oscillating curvature scalar along special infalling observers. In leading order its form is a power of remaining proper time ρ multiplied by a periodic function of log ρ. Theorem B concerns visibility. The discussion following Proposition 1.1 and Corollaries 4.9 and 5.8 distinguish the emission clock from first arrivals at infinity. Measuring a curvature label at emission would require a way to transmit it. A terrestrial interferometer measures strain. The paper's local curvature exponent is not the frequency exponent in these templates.

We impose oscillations in an emitter clock and ask what a search could recover under particular choices of waveform. We use numerical clock maps from a spherical Einstein–massless-Vlasov model in [Paper III, §9](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf). The [geometry and timing calculation](../expanded/CLOCKS.md) and [input tables](../robust/results/clocks.csv) describe test flashes received at fixed area radius. The spherical calculation cannot radiate gravitational waves. It supplies a timing model only. Combining it with a source phase inspired by a different spacetime is a sensitivity experiment. It does not evolve or extract radiation from the vacuum solutions.

### Simulated waves

[forward.py](forward.py) uses four numerical profiles with indices 3–6. On each independent placement draw a profile uniformly, a start label s₀ uniformly in [1.5,13], a lower frequency in [32,45] Hz and an upper frequency in [275,390] Hz. The phase advances uniformly with s, the negative logarithm of remaining central emission time. Solve for the end label s₁ at which the receiver frequency has increased by the desired band ratio. Set the number of cycles to a ln(f₁/f₀) with a uniform on [2,11]. Scale geometric time to seconds to set the lower frequency. These choices constrain what reaches the observing band.

Let x = ln(f/f₀)/ln(f₁/f₀). The complex oscillation is

    Q = (f / 100 Hz)^(−b) Iᵤ(6,6) exp(i Φ)
    u = clip(min(x,1−x) / w, 0, 1)
    Φ = Φ₀ + 2π a ln(f₁/f₀) (s−s₀)/(s₁−s₀).

Iᵤ is the regularized incomplete beta function. Draw the envelope slope b in [−0.5,0.5] and transition width w in [0.18,0.40]. Draw phase Φ₀ and pulse offset δ independently on the circle. The three source assumptions are

| Signal | Model |
|---|---|
| Clock sweep | Q interpreted directly as strain quadratures |
| Quadrupole | Q″/(2π × 100 Hz)², including derivatives of the smooth envelope |
| Pulse train | Q multiplied by exp[5(cos(2π n/k + δ) − 1)], with n the cycles elapsed and k uniform on [2,5] |

Quadrupole differentiation borrows a weak-field radiation formula. No source dynamics, energy loss or backreaction are computed. Pulse modulation tests intermittent emission. Some realizations include very few pulses. The two negative controls reverse the clock and quadrupole waveforms within the original time support. Their spectra have the same magnitudes as the forward signals.

We sample at 8,192 Hz in an 8 s buffer, differentiate in Fourier space, retain frequencies below 512 Hz and normalize each signal to its specified two-polarization root-sum-square strain

    h_rss² = ∫ (h₊² + h×²) dt.

The plus and cross components use the real and imaginary quadratures weighted by (1+c²)/2 and c, with c uniform on [−1,1]. Normalization is after these weights and before antenna projection. This controls the total strain received at Earth. Inclination changes the polarization mixture. It is not a fixed-distance or fixed-energy study. Direction is isotropic, polarization uniform over π. [LALSuite](https://git.ligo.org/lscsoft/lalsuite) supplies antenna responses and timing delays. Inject by adding the projected wave to the Fourier representation of conditioned data, at the central flat part of the window, using the same neighboring noise estimates. Detector calibration uncertainty, saturation and possible changes to data quality are omitted.

The [O3a capability check](results/pilot.csv) uses 48 draws per pair on six files. The [O3b test](results/placements.csv) uses 32 draws per file pair. Each time is independently uniform over the file's included Hanford seconds and fractional epochs, with replacement. Signal families and strengths share placements, phases, source parameters and noise. Random seeds are keyed to the file GPS. The O3a exercise does not enter the O3b counts or rate calculation.

### Fixed source phase diagnostic

The [phase probe](phase_probe.py) removes the prescribed number of receiver cycles. Figure 1 of Paper V uses an illustrative angular coefficient of 10 in the logarithm of remaining time. We try that phase only, and a slower coefficient of 1. The proof requires neither a sinusoidal profile nor either coefficient. We do not map the illustrated curvature amplitude to strain.

For each choice, fix Φ = Φ₀ + ω(s−s₀) at s₀ = 1.5, 6 or 13. Select the same 35–350 Hz band and choose the seconds per model unit to place it there. The receiver cycle count is now ω(s₁−s₀)/(2π). Each clock profile sets s₁. Use b = 0, w = 0.24, the direct and quadrupole assumptions and h_rss of 1 or 2 × 10⁻²² Hz⁻¹ᐟ². Use the first 16 placements in every fourth sampled pair, starting at index zero. These paired tests share noise with the primary injections. They are exploratory and change no detection rule.

The [cycle coverage diagnostic](cycles.py) compares direct, zero-phase plus polarizations at ω = 10 on four numerical profiles. Compute noise-weighted overlaps maximized over arrival time and phase with [fixed calibration weights](../robust/results/overlap_weights.csv). A noiseless alternative adds 128 direct shapes with the same power-law prescription at p = 1, 1.3, 1.6 and 1.9 and cycle parameter a from 10.25 to 18 in steps of 0.25. This calculates the best match to a waveform in the absence of noise.

### Longer templates in noise

[long_sweeps.py](long_sweeps.py) tests the 128 extra shapes using time shifts and the paired artificial signals at ω = 10. The 174-shape search supplies the primary candidate rankings. Use the same binary and glitch checks for both banks. Take pairs at zero-based indices 1, 5, …, 45 for calibration, and 0, 4, …, 44 for evaluation. Each set contains two file pairs per time stratum. Calibration uses a target of one accidental second per hour. For each bank sort all shifted scores and put the threshold midway between ranks n and n+1, where n is the total number of shifted calibration hours rounded to the nearest integer. Verify that both retain n seconds above their respective thresholds.

Keep those cuts on the evaluation set. Count shifted noise and score the same artificial signals at the same placements for each bank. Require a peak within 50 ms of the upper crossing and no preexisting score over that bank's cut. Rates in calibration match by design. Evaluation rates are measured separately. Both sets use subsets of the primary strain sample. The test addresses a weakness identified using the same injected examples, so it is exploratory. The sensitivity experiment does not rank observed candidates.

[paired.py](paired.py) also matches the measured shifted count directly on the evaluation data at one per hour, using the same midpoint rule. This retrospective comparison reports gains and losses at exactly equal noise counts. Both comparisons use a stratified paired file bootstrap over 12 evaluation pairs, with two draws per time stratum in each of 20,000 resamples. Intervals describe sensitivity to file selection conditional on fixed thresholds, templates and source assumptions. They omit uncertainty from estimating cuts and from the choice of waveform.

[binary_check.py](binary_check.py) tests the two sets of templates at these retrospective cuts. Use all 32 placements in each of the 12 evaluation pairs, retaining the sky, polarization, inclination, time in integer seconds and random phase. Place the reference time at the center of the second. Draw total mass, mass ratio and equal aligned dimensionless spin uniformly and independently in each range. The lighter group uses 35–100 solar masses, 0.5–1 and −0.3 to 0.6. The heavier group uses 105–260 solar masses, 0.25–1 and −0.6 to 0.6. The seed is 390202718 keyed to the file start.

Generate both polarizations with IMRPhenomXAS, project with the same antenna functions and time delays as in the artificial-wave experiment, and scale to noise-weighted network signal-to-noise ratios of 8, 12 and 20. Both banks use IMRPhenomD for the binary comparison. Report every second passing after injection regardless of peak time, plus the number already passing before injection. These are binary controls at fixed network amplitude. They cannot establish the fraction of all astrophysical mergers that would be misclassified.

### Exploratory search with longer templates

[long_search.py](long_search.py) follows the [long-sweep plan](LONG_PLAN.md) on 24 pairs from the primary sample outside the calibration and evaluation sets. It uses the 302 shapes and the same 45 time shifts, lag tolerance, frequency cuts, vetoes and ranking rule. A separate statistic restricts the maxima to seconds whose winning template is one of the 128 extra power laws. In the stored array, shape indices 0–29 identify logs, 30–65 are reserved for unused size controls, 66–137 are direct sweeps, 138–209 are differentiated sweeps and 210–337 are the extra shapes. Each shifted maximum uses precisely the same restriction. The forward and reverse checks for the leading extra-shape winners use all 302 shapes. This study reuses the primary strain and adds no exposure. Neither ranking supplies an additional rate bound.

## Observations

The primary [selection](inputs.py) uses the [GWOSC O3b release](https://gwosc.org/O3/O3b/) from GPS 1256655618 to 1269363618. Require DATA, CBC_CAT1, CBC_CAT2, BURST_CAT1 and BURST_CAT2, plus flags excluding binary, burst, detector-characterization and stochastic hardware injections at both sites. Mask the integer GPS second of every [GWTC-3 confident and marginal event](https://gwosc.org/GWTC-3/) and 16 seconds to either side. Use both the public timeline and embedded quality bits with finite samples. The 48 high-duty file pairs are stratified across six equal time intervals. Selection uses only masks and file availability. The sample favors sustained high-quality observing periods. All public strain is checked against the [published release checksums](https://gwosc.org/archive/md5/O3b_4KHZ_R1/strain-hdf.txt).

[run_search.py](run_search.py) downsamples the 4,096 Hz records to 1,024 Hz. Each retained block spans 64 fully valid seconds and has eight off-block reference spectra available. Median pooling of these neighboring spectra gives the local noise estimate. Fifteen overlapping 8 s windows supply the central 4 s each for 60 unique seconds per block. The [live table](results/live.csv) specifies each included block, relative to its file start.

## Scoring and accidental coincidences

The bank contains 30 log chirps, 72 analytic power-law sweeps and 72 differentiated sweeps. It uses 32–400 Hz, excluding ±1 Hz about multiples of 60 Hz. At each template and arrival time, H and L denote the squared magnitudes of normalized complex matched filters. Allow a lag of ±5 samples at 512 Hz. At a shared template the statistic maximizes

    min(1.35 min(H,L), 2HL/(H+L)).

The [feature calculation](../power/ranking.py) compares chirp and binary support using 390 IMRPhenomD templates. The [soft rule](../power/soft.py) rejects stronger qualifying binaries and halves the score once for ambiguous or glitch-like features. Detector complex amplitudes are fitted independently. The [screening bound](../search/survey.py) uses the minimum-power term to avoid irrelevant pairs. The search stores every second above 15.82838249206543. A high score can occur on a glitch, a merger or a short burst of another shape.

Shift Livingston cyclically by every integer from 8 through 52 seconds within the 60 s of each block, with equal exposure and full reranking. We compare the real maximum over all times and templates with each of 45 shifted maxima. The rank fraction is (1 + number of shifted maxima at least that high)/46. It is a coarse diagnostic under approximate exchangeability. The searches share detector transients, and shifts cannot reproduce coincident environmental noise. [Time-slide dependence](https://arxiv.org/abs/0906.2120) limits what can be inferred. There is no tail extrapolation or claim of discovery significance. [File variation](stability.py) uses 20,000 paired file resamples to form a descriptive 95% percentile interval for the difference between real and shifted trigger rates. It keeps all shifts of a sampled file together.

[peak_checks.py](peak_checks.py) checks five real and five shifted peaks. Each gets the pooled spectrum, eight individual estimates, eight leave-one-out pools and two half-pools. Repeat in a centered alignment when both 8 s windows fit the block. A repeat passes at the original floor within 50 ms of the selected Hanford time. Nearby labels are descriptive. Neither timing nor spectral checks alter exposure or ranking.

[direction.py](direction.py) maximizes the unpenalized harmonic statistic over both the rising bank and its time reversals using the same three-second interval. The two maxima can occur at different times and shapes. For the artificial signals at 2 × 10⁻²² Hz⁻¹ᐟ² we first require a pass over 25 with the peak anywhere in the injected waveform's support plus 50 ms at either end. Require no preexisting score over 25. This gives falling signals a fair chance even if their best response lies early in the sweep. The extra condition that the forward maximum exceed the reverse maximum tests sensitivity to direction. It is a diagnostic only, never a veto or a calibration of significance.

[losses.py](losses.py) replays the strongest signals at 5 × 10⁻²² Hz⁻¹ᐟ² and checks every decision against its stored score. It assigns one reason to each loss, using the first applicable check from preexisting noise, minimum site power, binary contrast, binary summed power, a score penalty or low raw score, and the 50 ms timing window. Conditions can overlap. These are counts of how decisions were made, not causal estimates of what changing one veto would do.

### Exploratory counts

We inspected the number of passing seconds after seeing the search results. [excess.py](excess.py) compares the storage floor and every integer threshold from 16 to 25. At each cut, center and scale the counts using the mean and sample standard deviation over all 46 alignments. Take the largest standardized count for each alignment across cuts. The rank describes this scan only. The choice of scan and further checks were made with the data in view. The nonzero shifts are dependent and do not form a complete permutation group.

For every real and shifted second scoring above 19, we compare the two unpenalized maxima and check for a Gravity Spy record of any label within 100 ms and one second of either site's peak in the original recordings. We report the counts for all inspected selections. A missing label cannot establish clean strain. None of these checks change the primary search or rate bounds.

### Independent count test

The [count plan](COUNT_PLAN.md) specifies one threshold, strictly above 19, for the [replication sample](replication.json). [replicate.py](replicate.py) uses the primary selection rules, excluding the 48 primary pairs and both trigger follow-ups. All conditioning and noise references remain inside each 4,096 s file. We use 45 shifts per file at the same offsets and report the fraction of all 46 alignments with counts at least as large as the real count, including ties. The criterion requires a positive rate difference and a rank fraction ≤ 0.05. We also inspect the highest real and shifted matches using the same peak diagnostics as in the main sample, solely for context. The artificial-signal experiments and exposure for the rate bounds remain confined to the primary sample.

[count_checks.py](count_checks.py) also compares the real count minus the average shifted count per hour between samples. We independently resample eight file pairs with replacement in each of six time strata 20,000 times, preserving all shifts and the usable duration of each selected file. Percentiles of the rate differences describe file variation conditional on this selection. These intervals ignore the threshold selection in the primary sample. We also merge consecutive passing Hanford seconds within each file and alignment into runs, and compute the range of unmerged rate differences after leaving out each file in turn. These descriptive checks do not enter the replication criterion.

## Pointwise arrival rates

For the primary rate limit, keep the fixed score threshold >25 and count every unshifted passing second. Make no background subtraction. Recovery requires the same second as the injected upper crossing, a match within 50 ms of it and a score ≤25 before injection. Missed boundary cases and preexisting triggers stay in the denominator. The exposure T is the sum of included times Tᵢ. Each simulated draw in file i has weight wᵢ = Tᵢ/(32 T).

    ε_low = max(0, ε − sqrt(ln(20) × Σᵢ 32 wᵢ² / 2))
    μ_high = χ² quantile(0.95, 2n+2) / 2
    rate upper bound = μ_high / (T ε_low)

Here ε sums the weights of recoveries and n is the real count. The one-sided weighted Hoeffding bound and one-sided Poisson bound each have a 5% error allowance. A union bound gives at least 90% coverage pointwise under independent injection draws conditional on noise, independent rare Poisson arrivals at a constant rate and negligible interference between detections. If ε_low is zero the limit is infinite. This procedure assumes detected arrivals give distinct passing seconds. It gives no joint guarantee across strengths or waveform choices, and no extrapolation to all louder signals, all dates, a distance, a volume or a population of collapses.

## Catalog screen

[transients.py](transients.py) uses the O3b [Gravity Spy machine classifications](https://zenodo.org/records/5649212). These are thresholded Omicron events. For each detector select listed peaks in the central 60 s of every clean 64 s block across O3b. Use integer nanoseconds, SNR above 7.5 and frequency 32–400 Hz. Keep all labels. Within a site and block retain the strongest remaining peak and suppress neighbors within 100 ms. Require intersite peak separation ≤50 ms and a frequency ratio within a factor of two. This loose window allows differences in which part of a transient is loudest. The stricter strain lag rule applies to the actual template fits.

Rank by the weaker listed SNR and repeat the same shifts as in the strain search. The [day table](results/catalog_days.csv) counts records by floor(GPS/86400). Even on days with entries, completeness is unknown. The mask duration is the span available for looking up pairs. It is not exposure to arbitrary signals. We inspect up to eight real pairs by centering a one-second strain search on each Hanford trigger. The [known-merger check](catalog_checks.py) removes the event-time veto, keeps all other quality requirements and looks within half a second of each of the 35 confident catalog times. It illustrates the limitations of these lists, with no inference about the detection probability of a collapse. The two searches overlap, so their times and ranks are never combined.

## Reproduction

Use the [root environment](../README.md) with Python 3.12. Run from the repository root. The following commands are offline.

```sh
python broad/tables.py
python broad/stability.py
python broad/excess.py
python broad/replicate.py
python broad/count_checks.py
python broad/phase_probe.py
python broad/long_sweeps.py
python broad/paired.py
python broad/binary_check.py
python broad/long_search.py
python broad/losses.py
python broad/cycles.py
python broad/plots.py
python broad/check.py
```

For a full O3b replay use a clean checkout with curl and roughly 28 GB of free space. The input driver checks the committed hashes. These commands do not require O3a strain.

```sh
python broad/inputs.py --metadata --labels --select --strain
python broad/run_search.py
python broad/direction.py
python broad/tables.py
python broad/stability.py
python broad/peak_checks.py
python broad/excess.py --run
python broad/replicate.py --select --fetch --run
python broad/peak_checks.py --replication
python broad/count_checks.py
python broad/phase_probe.py --run
python broad/long_sweeps.py --run
python broad/paired.py
python broad/binary_check.py
python broad/long_search.py
python broad/losses.py --run
python broad/transients.py
python broad/transients.py --fetch
python broad/catalog_checks.py
python broad/cycles.py
python broad/plots.py
python broad/check.py
```

To repeat the O3a capability calculation separately, run `python search/auxiliary.py`, `python search/select_data.py --fetch` and `python broad/forward.py`. Per-file O3b work is cached under `.inputs/o3b/scored/`. Use an empty cache when changing code, masks or settings. The input file digests identify the public releases used in the analysis. Code and archived tables are in the repository. Raw HDF5 files, third-party papers and the Python environment are excluded.
