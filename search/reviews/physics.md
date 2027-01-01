**Verdict:** this is a useful kinematic injection, not a source model. Define

Q(t) = A w(t)e^{iΦ(t)}, with Φ = Φ₀ + K(t_c−t)^p over a window ending before t_c.

Then

Q̈ = A[ẅ + 2iẇΦ̇ + w(iΦ̈ − Φ̇²)]e^{iΦ}.

Up to sign and phase conventions, h₊ ∝ (1+cos²ι)/2 · Re Q̈/D and h× ∝ cosι · Im Q̈/D, giving h = F₊h₊ + F×h×. This assumes a slow-motion, weak-field source. Add detector delays, and time-dependent patterns for long signals.

**Weaknesses:** constant A, the phase law and the taper are all imposed. Energy and angular-momentum loss do not drive the evolution, and relativistic speeds invalidate the leading quadrupole formula.

**Artifacts**
- The ẇ and ẅ terms are taper-generated radiation, not astrophysics. Use a C⁴ or smoother taper lasting many local cycles.
- Differentiate analytically; finite differences amplify high-frequency noise.
- Keep the maximum instantaneous frequency and spectral sidebands below Nyquist. Oversample, then anti-alias and downsample.
- Vary taper length, sampling rate and cutoff, requiring stable SNR and recovered parameters.
- Compact Q forces the zeroth and first time moments of strain to vanish, excluding net memory.

**Defensible comparison:** the direct template is h_d ∝ w e^{iΦ}. Use identical phase, window, sky position, inclination and noise PSD, and normalize both to equal optimal SNR. Report the noise-weighted match, maximized over time and phase, plus recovery bias and detection efficiency. Also include −wΦ̇²e^{iΦ}: this separates the expected ω² amplitude weighting from taper and Φ̈ corrections. The latter are small only when |Φ̈|/Φ̇² ≪ 1 and the taper is slow. Differences measure sensitivity to amplitude modelling, not evidence for a source.

**Self-similar collapse:** essentially nothing directly. Discrete self-similarity suggests log-periodic phase, Φ ∝ ln(t_c−t), not a generic power law, and exactly spherical collapse emits no gravitational waves. A log-phase variant could test search sensitivity to such morphology, but not critical exponents, horizon formation or echoing physics. Those claims require nonspherical numerical-relativity simulations with extracted waveforms and convergence tests.
