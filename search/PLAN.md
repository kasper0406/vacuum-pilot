# Frozen O3a search plan

Commit before scoring the new sample. The main question is whether the loudest real coincidence is unusual for a search of this length. A separate question is how often bursts of specified strain could arrive and escape detection.

## Observations

Use the [first 24 eligible pairs](selection.json) in a shuffled list of complete 4,096 s O3a intervals, seed 390202701. [Exclude](excluded.json) all starts already present in prior strain and metadata caches. Both sites must have ≥4,000 s on each required quality and injection bit separately. Missing files are ineligible. [Selection code](select_data.py) uses no strain or glitch labels. Do not extend or shorten the set based on results.

Keep the previous masks and ±8 integer seconds around catalog events. Use only 64 s blocks with 64 clean seconds and the previous eight off-block noise estimates available. Use the middle four seconds of each 8 s window at 4 s strides, 60 distinct seconds per retained block. For each of 45 background searches, circularly shift the Livingston seconds by an integer 8 through 52 in every block. Carry their own original window and lag margins. Each shift has the same exposure. No data are removed based on labels.

## Ranking and inference

Use the existing [ranking](../power/ranking.py), [soft rule](../power/soft.py), and strict [soft floor](../power/results/confirmation.json) of 15.82838249206543. A fast screen may discard only seconds unable to reach the floor. Report all above-floor seconds. Rank by soft score, break ties by earlier Hanford time. Compare the loudest real score with the maximum in each full background search. Report (1 + number at least as high) / 46. This diagnostic assumes exchangeable noise, has coarse resolution and cannot establish discovery. Shared transients limit the effective background. Follow up the five highest real seconds with timing, waveform, alternative noise estimates, and [Gravity Spy labels](https://zenodo.org/records/5649212). Follow-up does not change the ranking, cuts or exposure.

Use the separately fixed strict score **>25** for a pointwise rate bound. Count all passing real seconds without subtracting background. Use the one-sided 95% Poisson upper mean and a one-sided 95% lower bound on efficiency, giving at least 90% joint coverage under the stated model. Assume rare independent Poisson arrivals, a stationary rate over these live seconds and negligible overlap or disturbance to off-source noise estimates. Require a recovery in the injected Hanford second within 50 ms of its reference time, and no existing pass in that second above the rate cut. This deliberately undercounts recoveries. No conversion to a rate per cosmic volume or per collapse.

## Efficiency

Draw 100 independent trials per pair uniformly with replacement over live Hanford time. Weight by live exposure. Use a weighted Hoeffding lower bound for these stratified draws. Share placements across all strain and shape choices. Use isotropic directions, uniform polarization and phase and uniform cosine of inclination. Project both polarizations and relative arrival times onto H1 and L1. Fix the root-sum-square strain at Earth before projection, in units of 10⁻²² Hz⁻¹ᐟ², to 0.5, 1, 2, 5 and 10. Do not assume efficiency is monotonic.

Test a logarithmic phase, and accelerating sweeps with p uniform over 1.41–1.90. Use 35–350 Hz, cycle parameter a uniform from 3 to 10 and a common smooth envelope. Compare assigning the sweep directly to strain, weighting it by frequency squared, and taking the second derivative of an imposed rotating quadrupole for the accelerating case. These are exploratory waveform assumptions. Test sensitivity to taper and sampling. No radiation has been extracted from the vacuum construction.

Two [external](reviews/statistics.md) [method reviews](reviews/physics.md) informed this plan. Both used the Claude CLI with tools disabled and generic prompts. Neither reviewed the actual code or data.
