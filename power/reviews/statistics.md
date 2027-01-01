**Statistic.** For powers a, b ≥ 0, H = 2ab/(a+b) satisfies min ≤ H ≤ 2min, and the maxima obey the same bounds. H rewards excess power in the louder detector, while max-min ignores it, so their winners can differ. Neither is generally optimal; compare them at fixed false-alarm rate (FAR).

**Inner maximization.** It is exact for the score if the template and detector-1 time are fixed, all allowed lags are searched, and the cap is nondecreasing in b (e.g. per-power clipping or min(H, c·min)). Define H(0,0)=0. Saturation creates ties, so the winning lag may be arbitrary. Exactness fails if later cuts or weights depend on lag.

**Winner-only residual.** This is valid as a defined pipeline, but not equivalent to maximizing a consistency-weighted score. Selection biases peak power upward and distorts residuals, so nominal χ² thresholds fail. A binary-bank near-tie veto can reject real signals through template degeneracy. Time slides must repeat every maximization, tie-break and veto, with frozen thresholds and trials accounting. Beware signal contamination and limited independent slides.

**Essential tests**
1. Compare against brute force over all template/time/lag triples, including edges, zeros, caps and ties.
2. Run the identical end-to-end path on zero-lag and slid noise, checking FAR uniformity, plus injections.

**Glitches versus sensitivity.** Report background rejection and injection efficiency separately, before and after each veto, binned by SNR, mass and detector ratio. Then compare sensitive volume at fixed FAR, using held-out data. Fewer triggers alone proves nothing.
