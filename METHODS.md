# Methods and audit trail

## Detector controls

The [tutorial event table](https://github.com/gwosc-tutorial/LOSC_Event_tutorial/blob/557a873b7306836faea1a321f1cd9d12745e9692/BBH_events_v3.json) provides file names, reference times and SEOBNRv2 waveform metadata. The Hanford and Livingston series each have 131,072 samples at 4096 Hz. All 32 one-second DQ mask values in each record were 127. [Input hashes](strain/inputs.sha256) cover the complete HDF5 files. The [original pilot log](results/strain_reference.txt) additionally identifies the two extracted GW150914 strain arrays. We did not independently vet individual glitches.

### Fit and residual

[comparator.py](strain/comparator.py) reuses the [pilot](strain/pilot.py) taper, PSD estimator, frequency mask, log chirps and coincidence rule. In each detector the model is a real linear combination of the two supplied template rows, tapered at the record edges, with a common shift for both rows. For fixed lag, solve the two-by-two real normal equations for the coefficients. Select the pair of lags that maximizes the sum of removed weighted powers, allowing the template amplitude maximum within ±50 ms of the catalog time and the sites within 40 samples of each other. The detector coefficients can differ freely. This is a deliberately flexible comparator with no sky or inclination fit.

For the Fourier-domain vector x, define weighted power W_B(x) as the sum of w |x|² over detectors and frequency bins in B. The weights w are the pilot's inverse periodogram estimates. This quantity is proportional to a noise-weighted squared norm. There is no conversion to emitted energy or calibrated SNR. The normalization of the template rows is arbitrary and common to both polarizations.

The score is the largest coincident log-template response in [16,17) s from the file start. The earlier analysis specifies [the bank and cuts](strain/README.md). Each template's off-source quadrature scale comes from the original record for the scored band, and stays fixed when scoring residuals. The original maximum, its time, the residual at that time, the independently maximized residual and both off-source maxima are in [binary.csv](results/binary.csv). The [time series](results/binary_trace.csv) stores maxima in 1/64 s bins. The GW150914 full-band series matches every original bin to the precision of the supplied CSV.

### Frequency prediction

I chose 100 Hz as an exploratory split. The full-band fit uses 32–400 Hz. A second fit uses 32 ≤ f < 100 Hz for both time and coefficient selection, then predicts 100 ≤ f ≤ 400 Hz with those parameters fixed. Scores for that test use only the latter band. The supplied waveform and event time already encode information from the observed merger. These bins give a diagnostic of extrapolation within one record, with no independent validation set.

For predicted waveform m in test band B and data x, use the change in weighted power

    Δ_B = W_B(x) − W_B(x − m).

Positive values mean the prediction reduced residual power. For event rows, divide Δ_B by either W_B(m) (`power_gain_over_model`) or the full-band fit's total weighted power (`gain_over_full_fit`). The first ratio is one for an in-band least-squares projection. For injections use the known injected full-band weighted power as denominator, including for weak high-frequency tails. These ratios need not lie in [0,1] out of band.

### Specificity and noise sensitivity

[injections.py](strain/injections.py) sets every input's full-band weighted power equal to that of the GW150914 fitted binary. It compares a shifted copy of that fit, all 30 finite log templates, and Q = 9 sine-Gaussians at 70, 150 and 300 Hz. For log signals and paired pulses Livingston is inverted and 28 samples early. Each sine-Gaussian is also tested in Hanford alone. The pulse envelope is exp(−(2πft)²/(2Q²)). These are synthetic glitch proxies.

The [37 controls](results/injections.csv) include two distinct calculations. The columns beginning with `noiseless` measure the power change by fitting the generated signal alone. The score columns use the signal added to the same real record at 22.5 s, with the original off-source normalization frozen and a ±0.25 s scoring window. The binary lag search remains ±50 ms around each trial's nominal epoch. The paired 150 Hz pulse gives 10.52 before and 7.47 after subtraction. The single-detector version gives 3.36 and 3.60.

For the finite a = 2, β = 0 chirp, a full-band binary fit removed 89.53% of the noiseless weighted power. The injected score fell from 15.52 to 3.29. The low-frequency fit changed the high-band power by −0.013 of the known input power without noise and +0.545 with noise. This reversal motivated a sensitivity test.

[placements.py](strain/placements.py) rotates positive-frequency phase by 0°, 90°, 180° and 270° and varies amplitude by factors of 0.5, 1 and 2. At each phase the test uses the same 20 centers, spaced one second apart at 4.5–13.5 s and 19.5–28.5 s. Rolling the tapered data keeps a common lag grid. There are 480 fits in [placements.csv](results/placements.csv).

| Relative amplitude | Binary median change | Log median change | Binary positive | Log positive |
|---:|---:|---:|---:|---:|
| 0.5 | 0.169 | −0.161 | 51/80 | 28/80 |
| 1 | 0.479 | −0.075 | 75/80 | 30/80 |
| 2 | 0.562 | −0.040 | 80/80 | 33/80 |

The phases and times reuse detector data, weights, a fixed delay pattern and event-specific templates. Independent longer records, real glitches, time slides, source geometry, and variation of taper and bandwidth remain necessary for efficiency at fixed false-alarm rate. No thresholds were selected for a blind search.

## Optical test

[pulse.py](vacuum/pulse.py) integrates the two-by-two Jacobi matrix D in a parallel screen. The initial conditions are D(0) = 0 and D′(0) = I. The forcing is

    D″ = ω f(u) cos(ωu) Q(u) D
    Q = [[cos(2θ), sin(2θ)], [sin(2θ), −cos(2θ)]]
    θ = 0.37 + 0.6 u.

The smooth envelope f rises from zero to one on [0,1], stays one to u = 6 and falls to zero by u = 7. The switch is logistic(1/(1−z) − 1/z) for 0 < z < 1 with constant extensions. Q is trace-free, Q² = I and its axes change with u. The leading rapid correction is −f cos(ωu) Q D₀ / ω. Multiplying by the forcing and averaging cos² gives D₀″ = −f² D₀/2. For isotropic D₀ the leading shear is f sin(ωu) Q. Its squared Frobenius norm therefore averages to f².

We integrate through the focus with RK4 on [0,8]. The [three meshes](results/pulse.csv) give the maximum Frobenius displacement error and the defect in DᵀD′ − D′ᵀD. Near the averaged focus we track both eigenvalues of D(D′)⁻¹, checking conditioning and symmetry. At ω = 512 the separation of the roots is smaller than one grid step. [roots.py](vacuum/roots.py) independently integrates with adaptive DOP853 and locates roots by dense interpolation and Brent's method. The determinant is negative between the roots and positive on either side. Both roots agree with the finest RK4 estimates to within 10⁻⁹.

The shear calculation uses only [0.25,3.75] and [5.25,7.75]. It checks the minimum singular value of D before forming the symmetric trace-free part of D′D⁻¹. For each interval we report the integral of squared shear, its f² target and the maximum absolute difference of their running integrals. At ω = 512, the two integrals are 3.15487 and 1.15509 against 3.15560 and 1.15571. The local error is the largest difference between a forward average over length ω^(−1/2) and f² at its start, restricted to windows contained in one interval. This illustrative exponent need not satisfy the small-δ condition in Paper III. Even the shortest window contains only about 3.6 cycles on the finest frequency run.

## Curvature test

[curvature.py](vacuum/curvature.py) assembles the metric in (u,v,x,y) coordinates at 19 × 19 points from 5% to 95% of each domain side. Fourth-order centered first, second and mixed differences of the metric supply the Christoffel symbols and all covariant Riemann components. The x and y derivatives vanish by symmetry. We raise each of four indices with the inverse metric, contract, and also compute the Ricci tensor. The [comparison table](results/curvature.csv) divides the largest absolute K discrepancy by the largest absolute full-contraction K on the same point set. This avoids pointwise division near zeros.

Against the analytically specified Khan–Penrose metric, JAX differentiation provides reference derivatives independent of the stencil. The scaled error falls from 1.30 × 10⁻⁵ to 1.49 × 10⁻⁷. A separate Kasner test checks K = 64/(27t⁴) and vanishing Ricci for exponents (−1/3, 2/3, 2/3). On the smooth packets the underlying evolution remains second order. The quoted extrapolations use (4 K₁₂₈₀ − K₆₄₀)/3. Agreement of the two estimates is a consistency check, with no implied uncertainty bound.
