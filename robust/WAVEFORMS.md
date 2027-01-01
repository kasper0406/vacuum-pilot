# From the numerical clocks to a usable template family

**The numerical experiment supplies a range of sweep shapes. A power law reproduces most of their useful timing structure.** This makes it possible to generate comparable test signals using only NumPy. It also limits the physical interpretation of any match.

![Comparison of simulated frequency and power-law approximations, and distribution of normalized overlaps](results/surrogate.png)

[Figure PDF](results/surrogate.pdf) · [NumPy generator](power_bank.py) · [Numerical construction](family.py) · [Main results](README.md)

## Generate sweeps

From the project root, run the following command to write one column of seconds and 36 template columns sampled at 4,096 Hz. The waveforms start at the 35 Hz crossing. Amplitudes are arbitrary.

```sh
python3 robust/power_bank.py > example_sweeps.csv
```

For another band or slope, call the generator directly. The pure log control uses p = 1. The bank's six exponents come from the numerical solutions, each crossed with six cycle parameters.

```python
import numpy as np
from robust.power_bank import sweep

t = np.arange(1024) / 4096
frequency, signal = sweep(t, p=1.75, a=5, low=35, high=350)
_, control = sweep(t, p=1, a=5, low=35, high=350)
```

## What came from the simulation

I solved the spherical Einstein–massless-Vlasov model in [OpenAI's Paper III, §9](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf) at seven chosen ratios of outer to inner shift magnitude. This matter model supplies the null geometry used in the clock experiment. The [earlier numerical note](../followup/NUMERICS.md) describes the equations, initial data and shooting procedure. The [observer calculation](../expanded/CLOCKS.md) defines the clock comparison.

| Use | χ/κ₀ targets | Secondary energy scale ρ |
|---|---|---|
| Search templates | 0.007, 0.10, 1 | 0.10 |
| Injection only | 0.015, 0.22 | 0.065 |
| Injection only | 0.045, 0.55 | 0.135 |

The primary band starts at √3, has width 0.01 and amplitude 0.030811633294444737. For each profile retune the secondary strength. The ratios are numerical inputs. The intermediate values explore interpolation and do not claim new existence results. Doubling the primary quadrature from 64 to 128 nodes, increasing the secondary quadrature from 20 to 32 and tightening integration tolerances changed remaining receiver time by at most 5.3 × 10⁻⁷ relatively. The corresponding change in the dimensionless frequency product was below 9.1 × 10⁻⁸. The largest relative change of a bank waveform in the unweighted Fourier norm was below 5.4 × 10⁻⁷. The normalized constraint residual stayed below 2.3 × 10⁻¹². These are numerical consistency checks.

The central emitter sends outgoing radial test flashes with clock u = −exp(−s). The receiver holds fixed area radius r = 1 and measures proper time τ. On that worldline s = −ln R. In the numerical integration variable w, ds/dw = 1−P and dτ/dw = √(2qP(1−P)), with q = −V/2 and P = 1−q(−R′/R). Integrate the positive remaining receiver time T backward, including a leading exponential tail. Store T and T ds/dτ on 1,301 samples from s = 0 to 65, and use cubic Hermite interpolation in both directions. The derivative of T with respect to s is −1/(ds/dτ).

**The phase is prescribed.** For starting label s₀, solve for s₁ such that ds/dτ increases by the band ratio. Set the phase in cycles to a ln(f₁/f₀) (s−s₀)/(s₁−s₀). Choose seconds per geometric unit so the lower frequency is f₀. Apply a frequency envelope proportional to (f/100 Hz)⁻ᵝ with a sine-squared taper at both edges in log frequency. The amplitude law, seconds, frequencies, number of cycles and statistical distribution are choices made for the experiment.

The search uses s₀ = 2 or 12 and a = 1.75, 2.5, 3.5, 5, 7 or 9.5 at 35–350 Hz, β = 0 and taper fraction 0.12. All 36 templates are added to the 30 original logs. The corresponding size control adds 36 exact logs with a geometrically spaced from 1.55 to 9.95, with the same edges, envelope, phase convention and endpoint. Both additions are timed at the upper crossing. The original 30 logs instead align on the extrapolated endpoint. Independent injection profiles use randomized parameters detailed in [Methods](METHODS.md).

[Profile convergence](results/profiles.csv) · [Receiver clock samples](results/clocks.csv) · [Template parameters](results/templates.csv)

## How distinct are the shapes?

A separate exploratory experiment generated 512 noise-free sweeps, 128 per unbanked geometry. Normalize the positive-frequency inner product with the mean of the two detector inverse-noise weights from the first calibration file's first eight-reference pool. Maximize its magnitude over relative time on a 2,048 Hz grid and over the templates in the bank. This is a match calculation without detector noise, coincidence cuts or a binary veto.

| Fit | 5th percentile match | Median | Count ≥0.97 |
|---|---:|---:|---:|
| Original 30 logs | 0.872 | 0.925 | 20 |
| Original + 36 logs | 0.879 | 0.934 | 40 |
| Original + 36 clock templates | 0.893 | 0.955 | 152 |
| Exact band, cycles and envelope, pure log | 0.864 | 0.941 | 49 |
| Same parameters plus true duration, power law | 0.997 | 0.99989 | 512 |

The last two fits use known signal parameters. An actual search must infer them. At identical band and cycle count, pairs of numerical geometries within the bank have matches from 0.9956 to 1 at s₀ = 2 and from 0.9234 to 1 at s₀ = 12. Different geometries can yield nearly identical observable sweeps. Higher recovery alone supplies little evidence for one geometry over another.

[Overlap trials](results/overlaps.csv) · [Weights](results/overlap_weights.csv) · [Geometry pairs](results/degeneracy.csv) · [Match code](overlaps.py)

## An analytic approximation

Use f(t) = f₀ (1−t/τ₀)⁻ᵖ, with time measured from the lower crossing. For band ratio r = f₁/f₀ and total cycles C = a ln r,

    I(p) = [r^((p−1)/p) − 1] / (p−1)       for p ≠ 1
    I(1) = ln r
    τ₀ = C / [f₀ I(p)]
    duration = τ₀ [1 − r^(−1/p)].

Numerically solve the last equation for p with the measured simulated duration. The exponent ranged from 1.413 to 1.899 on the 512 random sweeps, with median 1.753. Even the worst match exceeded 0.991. These are finite-band fits under the imposed choices. They provide no universal power-law index.

For a real search one cannot plug in the unknown duration. I therefore fitted the 36 **bank** shapes only and substituted the resulting 36 analytic templates for the simulated ones, retaining the 30 logs and the same veto. The fixed exponents were approximately 1.507, 1.894, 1.506, 1.877, 1.474 and 1.295. This extra comparison was designed after examining the simulations and reuses the same dates. It is exploratory.

| At 234 shifted passes | Simulated bank | Analytic substitute |
|---|---:|---:|
| Log chirps recovered | 1,975 | 1,972 |
| Clock sweeps recovered | 1,991 | 1,989 |
| Lighter binaries passing | 101 | 100 |
| Heavier binaries passing | 201 | 203 |

The analytic bank lost three recovered clock sweeps and gained one. Its net difference was −0.087 percentage points with a paired file bootstrap 95% interval of −0.217 to +0.130. Using calibration data alone to set its floor, it recovered 1,986 versus 1,988 clock sweeps and produced 185 versus 189 shifted passes. The analytic substitute reproduced nearly all of the observed benefit on this sample. Its value is easy synthesis and interpretation. It uses the same number of filters and offers no demonstrated reduction in search cost.

[Power-law fits](results/surrogate.csv) · [Derivation in code](surrogate.py) · [Search replay](analytic_test.py) · [Matched and calibrated results](results/analytic_summary.csv)

## Physical limits

This calculation propagates a chosen phase on radial test light. A steady central clock would redshift, as shown in the [original clock experiment](../expanded/CLOCKS.md). The upward sweep here depends on the prescribed emission law. Spherical symmetry supplies no gravitational-wave strain. Predicting a waveform from vacuum collapse requires nonspherical dynamics, propagation, radiation extraction and a physical source scale. A match with this flexible family cannot identify that process in LIGO.
