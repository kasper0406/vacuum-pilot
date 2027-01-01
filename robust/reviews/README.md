# External method reviews

I used the Claude CLI in three separate sessions with tools disabled and generic scientific questions. Each link below opens the unedited response. The reviews covered reasoning and experimental design. The reviewer did not receive project code, the archive, strain files or results, and did not rerun or certify the analysis.

## [Study design](design.md)

The reviewer flagged correlated noise estimates, slide reuse, fixed-amplitude replays and template counts. The main comparison uses the same injected strain, a 36-template log control, a locked analysis, matched empirical slide counts as a separate exercise, paired uncertainty estimates by file, and checks of actual glitch times. I also compared disjoint pools. Nearest-neighbor noise can share drifts even in disjoint blocks.

The review's “log loss” can also mean a probabilistic scoring rule. Here the loss is the change in the fraction of detected log chirps. This search does not output calibrated class probabilities. The off-source periodograms retain the previous asymptotic median correction. The additional median across blocks has no finite-sample correction. Separate floors absorb some normalization differences. They do not address bias in the estimated spectral shape. The measured shifted rate undershot its target, and accuracy on glitch tiles remains poor. I have not established robustness to precession, higher modes, eccentricity or detector calibration error.

## [Veto logic](veto.md)

For a fixed template and Hanford sample, increasing the Livingston power can only help each of the three strict inequalities. This justifies retaining the maximum over its allowed lags. The old rule selected a single binary by its weaker power and inspected only that fit's sum. The reviewer's counterexample motivated a regression test with the actual threshold. The [checks](../check.py) also compare every allowed lag with the optimized calculation. Detector validity is enforced before matching.

A scale error at one detector does affect the summed *difference* in general. It multiplies that site's contribution to the difference and can change the maximizing template. I therefore tested both common and differential errors, and spectral tilts, without relying on cancellation.

## [Physical interpretation](clocks.md)

The reviewer emphasized the freedom to choose the phase and scale, alternative sweep families and the absence of gravitational radiation in spherical symmetry. I compared the numerical clocks with equal-cycle logs, held out four backgrounds, and derived an analytic power-law approximation. I did not assume a linear relation between emitter and receiver time. Its failure is the point of the clock calculation. The flexible approximation makes a unique geometric interpretation especially doubtful. A physical prediction would need a nonspherical model, radiation extraction and a source scale.

[Main results](../README.md) · [Methods](../METHODS.md)
