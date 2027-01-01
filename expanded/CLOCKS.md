# What can the simulations tell us about a measured signal?

**In this spherical model a steady central clock looks slower and slower to a receiver held at a fixed area radius.** A logarithmic chirp at the source still sweeps upward at the receiver. The geometry alters its timing. These results motivated a direct test of the search with signals whose phase deviates from an exact log chirp.

![Frequency received from a steady clock and from a source with logarithmic phase](results/clocks.png)

[Clock figure PDF](results/clocks.pdf) · [Earlier geometry and convergence](../followup/NUMERICS.md) · [Clock transfer calculation](clocks.py)

## Replace coordinate speed with a clock comparison

The earlier ray diagram uses rescaled radius. Its angle and its approach to a horizon depend on the coordinates and segment. For a quantity two specified observers could compare, I used the spherical Einstein–massless-Vlasov metric in [Paper III §9, equations (9.1)–(9.3)](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf). The following observers and light-pulse experiment are my choices.

An inertial emitter at the center sends radial test flashes. The receiver actively holds area radius r = 1. This sets the length and time units, with the speed of light one. The receiver need not be freely falling. Each outgoing wavefront has constant s. At the center the emission clock is u = −exp(−s). At the receiver r = exp(−s)/R = 1, so s = −log R. Writing l = −R′/R, q = −V/2 and P = 1 − ql gives

    ds/dy = l
    dτ/ds = √(V + 2/l) = √(2P/l)
    f_received / f_emitted = du/dτ = R √(l / (2P)).

This compares local frequencies of neighboring wavefronts. For widely spaced flashes integrate the proper-time interval. In the flat core R = −y and V = y² + 2y give ratio one. At the first similarity horizon the numerical ratio is 0.3990. Throughout the computed exterior q > 0 and 0 < P < 1 keep the receiver timelike.

| Central time remaining −u | Equal shifts, frequency ratio | Asymmetric, frequency ratio |
|---:|---:|---:|
| 1 | 0.32723 | 0.32723 |
| 0.1 | 0.13712 | 0.13695 |
| 0.01 | 0.04566 | 0.04527 |
| 0.001 | 0.01070 | 0.01045 |

A steady emitter therefore has a **falling** observed frequency on this interval. In particular the large coordinate shift between the two profiles does not imply a correspondingly large early difference in the observed frequency.

## When does a log chirp stay logarithmic?

Now prescribe a central phase of one cycle per unit of s, or one cycle per e-fold decrease of −u. For this choice the instantaneous receiver frequency is ds/dτ. Integrate the remaining receiver time T backward from the outer end, using

    dτ/dw = √(2qP(1−P)),     ds/dw = 1−P.

For a pure receiver log chirp, T times frequency would be constant. In the equal-shift run that product rises from 1.83 at −u = 1 to 4.59 at −u = 0.001. In the asymmetric run the corresponding values are 1.88 and 5.96. A single fixed log slope misses this evolution.

Near the outer end q falls as exp(−χw) and P/q settles to a positive constant in these solutions. Then dτ/dw falls like q and ds/dw approaches one. Thus T ds/dτ approaches 1/χ. The last evaluated products are 9.45 and about 1,350. This is a late asymptotic relation for a **prescribed phase**. In the asymmetric case, even after 12 decades of shrinking emission time, the product is only about 25. Extrapolating the limiting slope into an observable band can be seriously misleading.

I repeated the original spherical shots with 128/32 and 256/48 quadrature nodes and retained the integrator's dense interpolant. The positive remaining-time integral uses 16-point Gauss–Legendre quadrature per solver segment with a leading exponential tail. Repeating at 8 points passes the relative tolerance of 5 × 10⁻⁹. Through s = 40 the two resolutions differ by less than 6 × 10⁻⁸ in relative remaining time and log coefficient. At the last asymmetric sample the relative change in the remaining time rises to about 4.3 × 10⁻⁵. These are consistency checks on the numerical profiles.

[Equal shifts](results/clock_matched_256.csv) · [Asymmetric](results/clock_asymmetric_256.csv) · [Clock script](clocks.py)

## Use the clock to stress the detector

I turned the two transfer curves into four synthetic phase sweeps. For each profile I started at s = 2 or 12 and followed the receiver frequency until it increased tenfold. I chose a separate time scale for each sweep to put it in 35–350 Hz, applied a log-frequency taper, and normalized to nominal network SNR 12. Each control was an exact log chirp with the same cycle count and the same taper. A paired test placed them in one valid buffer per available 64-second block, 348 placements per shape across the six new files. It reuses the benchmark noise and its frozen thresholds.

| Profile and starting s | Cycles | Duration | Received timing recovered | Pure log control |
|---|---:|---:|---:|---:|
| Equal, 2 | 5.09 | 49.7 ms | 173/348 | 175/348 |
| Asymmetric, 2 | 5.17 | 50.2 ms | 170/348 | 159/348 |
| Equal, 12 | 15.77 | 160.2 ms | 332/348 | 337/348 |
| Asymmetric, 12 | 22.67 | 207.3 ms | 332/348 | 340/348 |

![Received phase versus control and the recovery percentages](results/timing.png)

The guarded veto kept every baseline recovery for these four sweeps. Direct expansion reduced the 1,007 recovered sweeps to 930. The strongest difference is between the short and long examples. Their pure log controls behave similarly. Four hand-selected shapes do not separate the effects of length, phase, taper, noise and the coarse template grid. The check demonstrates a use for the simulation without attributing source physics to the fitted chirps.

[Timing figure PDF](results/timing.pdf) · [Shape parameters](results/waveforms.csv) · [Waveform samples](results/timing_shapes.csv) · [Recovery counts](results/timing_recovery.csv) · [Injection code](transfer.py)

## A separate lesson about numerical resolution

For the exact vacuum plane wave in Paper III §1.2, I compared the first beam axis with the averaged solution. At N = 512 the RMS instantaneous opening-speed difference is 0.656. Estimating both speeds from differences of widths over windows of 0.005 and 0.2 affine units reduces the RMS differences to 0.491 and 0.0103 respectively. This shows how coarse sampling can hide rapid motion. These dimensionless affine windows are not detector integration times. [Resolution study](results/resolution.csv)

## Limits

The clock experiment concerns radial test light in a spherical matter geometry. Its timing depends on the specified observers. Spherical symmetry supplies no gravitational-wave strain. The envelopes, intrinsic source phase, seconds per geometric unit and detector amplitudes in the stress test were chosen for the experiment. A real prediction would require the nonspherical vacuum construction, emission physics, propagation through the exterior and radiation extraction. See the [earlier feasibility note](../FAMILY390.md).
