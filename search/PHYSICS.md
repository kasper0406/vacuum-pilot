# What changes if we model radiation?

The spherical model in [Paper III](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf) helped us calculate how the timing of successive pulses can change as they travel outward. The next question is what the pulse timing tells us about a gravitational wave. The answer depends strongly on **where we put the phase** in the model.

Try assigning a rising phase directly to the measured strain. Then take the same phase and use it to describe a rotating distortion of a hypothetical source. In the leading weak-field description the strain is proportional to the second derivative of that quadrupole moment. Each time derivative gives more weight to faster changes. At equal overall strength, much more of the second signal arrives near the end.

![Waves with a common clock and different amplitude assumptions, and the template matches for 128 examples](results/clocks.png)

[Figure PDF](results/clocks.pdf) · [Waveform equations](METHODS.md#from-timing-to-a-toy-radiation-model) · [Simulation code](clock_check.py) · [Numerical table](results/clock_comparison.csv)

## Timing survives the approximation

We sampled 128 new combinations of start time, phase and cycle count on the four earlier held-out numerical geometries. For each we compared the actual transported clock with an analytic sweep having the same band, duration and number of cycles. The reported matches compare normalized, noise-weighted shapes and allow a time and phase adjustment. A perfect match is 1.

| Comparison | Median match |
|---|---:|
| Direct strain from numerical clock vs fitted power law | 0.99984 |
| Twice-differentiated numerical moment vs twice-differentiated fit | 0.99977 |
| Direct vs differentiated analytic signal with identical timing law | 0.760 |
| Frequency-squared approximation vs full derivative | 0.991 |

The simple power law is an excellent way to reproduce the timing in this example. The main loss comes from using the wrong amplitude evolution. Multiplying by frequency squared accounts for much of the difference. Even this agreement depends on the phase and amplitude law we put into the model.

## Can a search with unknown parameters use it?

A real search has to choose from a finite bank without knowing the correct duration or cycle count. For direct strain, the 102-template bank got a median match of 0.975 to the numerical examples. When the signal was a differentiated quadrupole its match fell to 0.853. We added 72 differentiated templates to see whether the loss was recoverable.

| Differentiated clock waves | 102 shapes | 174 shapes | Extended matches ≥0.97 |
|---|---:|---:|---:|
| Same taper as the added templates | 0.853 | 0.998 | 128 / 128 |
| Slower turn-on and turn-off | 0.881 | 0.953 | 0 / 128 |

The numbers in the two middle columns are medians. Changing the smooth edge width from 24% to 36% of the log-frequency interval reduced performance. Doubling the synthesis rate from 8,192 to 16,384 Hz changed the normalized differentiated analytic waveforms in the analysis band by less than 1.1 × 10⁻¹² in weighted norm. At most 0.13% of squared strain lay at or above 512 Hz in those examples. The choice of envelope matters more here than sampling resolution.

[Noiseless comparison](transfer_test.py) · [Per-example matches](results/transfer_test.csv) · [Test in measured noise](README.md)

## Interpretation

This is an experiment with a prescribed rotating moment. We have not simulated a nonspherical solution of the field equations. We assumed the phase, window, rotation, orientation distribution, frequency scale and received amplitude. We neglected backreaction and any additional propagation between a finite-radius clock and Earth. A real self-similar collapse could give a very different waveform, or no measurable burst in this band.

A physically informative next step would be to extract radiation from independently specified nonspherical initial data, vary the perturbation and check convergence of the outgoing waveform. The [simulation feasibility note](../FAMILY390.md) explains why resolving the full vacuum construction remains challenging. Until such a calculation exists, the useful product of these experiments is a tested search for a particular family of waves.
