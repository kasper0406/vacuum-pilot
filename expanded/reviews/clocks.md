**The ratio holds, but it is not a waveform at infinity.** I checked it from the metric you gave, not against the paper.

**Derivation**
- **Center:** dτ_c = du = e^{-s} ds.
- **Receiver:** dr/r = -ds + l dy = 0, so dy = ds/l. Then
 dτ_r² = r²(V ds² + 2 ds dy) = (V + 2/l) ds² = (2P/l) ds² at r=1, using V = -2q.
- **Same wavefronts:** these have equal ds, and e^{-s} = R at r=1, so

**ν_r/ν_c = dτ_c/dτ_r = R √(l/(2P))**

**Checks**
- **Flat core:** l = -1/y and P = -y/2, so l/(2P) = 1/y² and the ratio is (-y)/|y| = 1.
- **Invariant form:** |∇r|² = 2l + Vl² = 2lP = 1 - 2m/r, where m is the Misner-Sharp mass. So the ratio is Rl/√(1-2m/r).

**Limitations**
- It requires l>0 and P>0. As P→0 with R and l finite and nonzero, holding r fixed needs unbounded acceleration, and the ratio diverges. That blueshift is relative to this receiver, not to a distant observer.
- The ratio generally varies with s. It compares infinitesimal intervals, so finite flash separations must be integrated.
- It assumes radial test light in the geometric-optics limit, with no backreaction, scattering or amplitude information. The rays must also reach r=1 through a regular region where this metric applies.
- Since dy/dw = q, d(log R)/dw = -ql = P-1. Here w tracks ingoing null rays, not receiver proper time.

**At infinity?** No. This is a finite-radius clock comparison. An infinity signal needs an asymptotically flat exterior, continued rays and normalized Bondi time. A gravitational waveform also needs the shear or news, which vanishes in exact spherical symmetry. If the metric is only an effective or leading-order description of the vacuum solution, its corrections must be controlled too.
