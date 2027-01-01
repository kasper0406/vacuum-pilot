# Two simulations from Vacuum gravitational collapse III

The calculations use [OpenAI, Paper III, §§1.2 and 9](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf) at the [recorded PDF hash](../results/papers.sha256). The units are dimensionless. The examples describe different spacetimes. Neither generates the log chirps used in the detector benchmark.

![Turning ray, radial approach and the width and speed of a beam](results/optics.png)

[Vector figure](results/optics.pdf) · [Radial solver](sphere.py) · [Shooting study](profile.py) · [Ray tracing](rays.py) · [Vacuum beam](rosen.py)

## How to read the ray

The upper left panel shows an equatorial light ray in a self-similar gas of massless particles. Its radius on the plot is the rescaled area radius exp(s) r = 1/R. The physical area radius contains a further factor exp(−s). The angle is measured about the spherical center. Points on the path have different cone labels s, so this is a coordinate diagram. It cannot tell us what a distant telescope would see.

For angular momentum one, the Hamiltonian in equations (9.1)–(9.2) gives dφ/ds = z and dz/ds = −kz. The signed variable u = z − e runs smoothly through the turn. Use V = z(2e − z) to interpolate y, log R and k, and integrate dφ/du = −1/k and ds/du = −1/(kz). The turn sets the zero of s and φ. I chose e = √3 + 0.005 in the occupied band and drew the segment from z = 0.02 to 2e − 10⁻⁸. It sweeps through **374.7°**, with rescaled radius **0.720 → 0.333 → 0.764**. The first similarity horizon is approached on the outgoing branch. The sweep depends on the selected starting point. It is not a winding number, a fixed prediction of the paper or a count of echoes.

Doubling the primary quadrature from 128 to 256 nodes and tightening the tolerances changed the angle by at most 2.7 × 10⁻⁶ radians and the rescaled radius by less than 10⁻⁷ along the same grid in u. The [501 samples](results/ray.csv) are equally spaced in angle. A player that advances one sample at a time has nonuniform speed in s and in affine time.

## Two similarity horizons

I solved the spherical Einstein–massless-Vlasov system from §9, the matter model used to design the null geometry. The two adjustable populations control the magnitudes κ₀ and χ of the shifts at the inner and outer horizons. They have opposite signs in the convention k = V′/2, with k(c) = −κ₀ and k(Y) = χ.

| Target χ/κ₀ | Inner c | κ₀ | Outer Y | χ | Achieved χ/κ₀ |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.36132368 | 0.10584554 | 10.09080360 | 0.10584554 | 1.00000000 |
| 0.007 | 1.36132368 | 0.10584554 | 10.30392077 | 0.000740918 | 0.006999988 |

The ratios are **shooting targets**. Theorem 9.6 motivates the equal case and the interval 0.005–0.009 on an asymptotic path. These two finite calculations do not establish that path or its regularity. Only the strength of the second population changes between the rows.

Panel B follows different, radial rays between the horizons. Starting at w = 30 in each profile, dy/ds = q = dy/dw, with q = −V/2. At Δs = 100 the gaps Y − y are about 0.0000262 and 0.0436. The smaller outer shift makes the final approach much slower in this coordinate. These are coordinate gaps, with no assigned distance or time in SI units. The gap uses a backward integral of q, interpolating log q with slope −k. The final exponential tail contributes q/χ to leading order. Integration with 12 and 24 Gauss points per segment agrees within a relative 10⁻¹⁰. Reconstructing y from this interpolated trace gives a maximum absolute discrepancy of about 2.1 × 10⁻⁶ at solver nodes. The horizon table uses the direct integration.

### Numerical details and controls

1. **Primary band.** The energy is √3 + δu. I chose a smooth probability density proportional to exp(8 − 2/[u(1 − u)]) on (0,1). A scalar root solve for κ₀ = 0.1 in the atomic limit gives amplitude 0.03081163329444. Holding this amplitude fixed at δ = 0.01 gives the values above. With no gas the horizon is at y = −2, R = 2, l = 1/2, κ₀ = 1. The implementation verifies this flat limit and approaches the atomic result as the width shrinks.
2. **Turning points.** Starting at the first occupied turn on the flat solution, integrate (9.3), (9.10)–(9.13) using d = √(e²−V) on successive pieces to cancel the integrable singularity at each new quadrature node. Propagate both log brightness factors from the turn. Switch to an exponential parameter near V = 0 and retain the transverse plus branch across c. The finite-width quadrature converges algebraically near the moving endpoint.
3. **Secondary band.** I chose ξ = 1.1 + 0.8u with the same probability density, ρ = 0.1 and negative energy −ξ/ρ. Transport the secondary multiplier from c with initial value one. On the first short interval of length dx, neglect its backreaction. Set w = 0 at the cut. For dx = 0.1 the secondary stress term there is about 2 × 10⁻³¹. Halving and quartering dx while retuning changed Y by less than 2 × 10⁻⁹. The fitted log strength depends on this origin for w.
4. **Outer end.** Integrate (9.17)–(9.21) using log q, P/q and log(exp(w)R) with DOP853. Check the primary continuation reaches χ = 1 without added gas. Shoot for the target ratio and verify the residual, positivity, decay, and the constraint derived from (9.10) divided by q. Across all trials the largest reported constraint residual was below 2 × 10⁻¹¹. The last change from 128/32 to 256/48 nodes, also tightening tolerance and extending the interior tail, changed both Y values by less than 7 × 10⁻⁸. The plots use 128/32 nodes. The table uses 256/48. These diagnostics measure numerical consistency, without providing rigorous error bounds.

[Primary refinement](results/primary_refinement.csv) · [Horizon refinement](results/horizons.csv) · [Matched profile](results/matched.csv) · [Asymmetric profile](results/asymmetric.csv)

## An exact vacuum plane wave

Panels C and D follow the example in equations (1.4)–(1.6). With w = sin(Nu)/N, integrate a″ = −cos²(Nu) a from a = 1, a′ = 0. For the two axes R± = a exp(±w), the point-source beam widths are J± = R± times the integral of R±⁻² from zero to u. As a cross-check I also integrated J±″ = (R±″/R±) J± with unit initial speed. The two tidal coefficients sum to zero. Both computations use the same numerical scale factor. Their maximum width disagreement was below 2 × 10⁻¹¹.

| Frequency N | Maximum width error | Maximum speed error | Mean squared shear |
|---:|---:|---:|---:|
| 8 | 0.19022 | 1.302 | 0.93844 |
| 32 | 0.04377 | 1.344 | 0.99917 |
| 128 | 0.01061 | 1.349 | 0.99964 |
| 512 | 0.00264 | 1.351 | 0.99989 |

Errors compare both axes to √2 sin(u/√2) and its derivative on 7,201 samples over [0,1.8]. Squared shear is half the squared difference of the logarithmic derivatives, averaged here over [0.4,1.8]. As frequency rises the beam approaches a round cross section, yet its two axes continue to open at different instantaneous rates. The mean approaches the unit Ricci term of the limiting geometry.

[All seven frequencies](results/beam_convergence.csv) · [N = 32 trajectory](results/beam32.csv)

## What is missing from the full vacuum collapse

The plane example is an exact vacuum spacetime. The spherical calculation contains matter. To obtain the paper’s nonspherical self-similar vacuum solution would require building the high-frequency vacuum replacement, satisfying the constraints, and evolving the echo geometry at widely separated scales. Neither example supplies the asymptotically flat exterior or radiation extraction needed for a strain prediction. See the [earlier feasibility calculation](../FAMILY390.md) for the initial-data and resolution limits.
