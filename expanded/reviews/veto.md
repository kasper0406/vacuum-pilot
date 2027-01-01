**Not as significance.** 2 ln(360) ≈ 11.8 is a heuristic complexity penalty. It approximates a trials offset only for about 360 independent, Gaussian-noise, 2-dof powers. Here, templates correlate, two-site sums have about 4 dof, selection uses the weaker site, time and lag are maximized, and glitches are non-Gaussian. The veto also compares sums from differently selected maxima. Significance must come from slides with the entire pipeline rerun, veto included.

**Comparison**
- Both variants can only lower contrast or remove events at a fixed floor, so gains arise solely from recalibrated lower floors. Include the original rule as a third arm.
- Matching calibration counts doesn't guarantee matching false-alarm rates. Report the floor interval giving the same count, and held-out slide counts.
- Freeze everything before opening the six files. Report gained (g), lost (l), net/N and an exact McNemar test, by family and amplitude. Bootstrap by file; six blocks give weak intervals.

**Reporting**
- **Motivating target:** label it post hoc, exclude it from validation, and claim no discovery significance from it.
- **Sensitivity:** give binomial intervals, injection distribution, and threshold uncertainty.
- **Zero counts:** report 0 in T, with a 95% Poisson upper limit of about 3/T, never "zero FAR". Reused slides aren't fully independent, so state the effective livetime.
- **Real coincidences:** slides miss correlated disturbances and can be contaminated by signals. List zero-lag survivors separately with auxiliary-channel checks; don't call them signals or silently remove them.

Prefer the penalty only if held-out net gain persists at comparable background, including across a predeclared penalty scan.
