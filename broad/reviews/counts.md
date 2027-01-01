**Critique**

- **Resolution:** with 45 shifts, the smallest add-one p-value is 1/46 ≈ 0.022. Shifts reuse the same data, so they are correlated, and the effective resolution may be worse. A top rank is modest evidence, not a discovery.
- **Clustering:** seconds above threshold are not independent trials. One glitch or a long template response can fill several. Decluster into events, and report block-bootstrap intervals and leave-one-block-out results.
- **Null validity:** shifts preserve each detector's marginal behaviour within a block, but assume approximate stationarity over 60 s. They break genuinely correlated noise (lines, magnetic or timing artefacts), so an excess need not be astrophysical. Wraparound seams, filter ringing and signal leakage into shifted data also matter.
- **Disjointness:** separate samples by more than the filter and PSD-estimation memory. Identical quality cuts do not guarantee identical noise, so compare PSDs, single-detector trigger rates and livetime.

**If positive:** check time-slide calibration on other data, off-source or unphysical-lag controls, environmental channels, waveform consistency, and dependence on a few blocks. Count every pre-freeze choice as a trial for the original result.

**If negative:** it is informative only with adequate power. Expect the original excess to be inflated by selection. Inject the plausible effect, report an upper limit on excess rate per hour, and test compatibility between samples directly, since "significant versus not" is not a comparison.

**Before unblinding:** fix the alpha, one-sided statistic, tie handling, exposure and stopping rule. If a stronger claim is intended, increase independent background.
