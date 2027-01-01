# Critique: O3a H1/L1 low-fit / high-band "log vs binary" test

## Most serious statistical pitfalls

1. **The binary bank is too small.** Three SEOBNRv2 templates will mismatch most real binaries. That mismatch leaves residual 100–400 Hz power, which scores as "log-like."
   - Real events such as GW190412 and GW190814 have higher modes, precession or unequal masses, so they will look log-like.
   - If the binary injections come from those same three models, operating point (1) will be optimistic.
   - *Fix:* inject a different approximant (IMRPhenomXPHM or SEOBNRv4PHM) over a broad prior. Report false-positive rate against template mismatch. Alternatively, use a bank with ≥0.97 effectualness.

2. **The two hypotheses may have unequal freedom.** If log templates have more free parameters or timing freedom in the 32–100 Hz fit, they gain high-band "improvement" by chance.
   - *Fix:* match the number of maximized parameters, or penalize the extra ones (for example with a BIC-style term).
   - Also run a null-template control: time-reversed or phase-scrambled log templates. These should score no better than the binary templates.

3. **Splitting by GPS file can still leak information.** Adjacent files share PSD windows, nonstationarity and glitch clusters.
   - *Fix:* split by whole days or weeks with guard gaps.
   - Estimate each PSD from off-source data on the same side of the split.
   - Freeze all thresholds and cuts before unblinding the evaluation set.

4. **A single pooled threshold hides SNR dependence.** The 5% false-positive threshold from pooled injections depends on the SNR mix you chose.
   - *Fix:* calibrate the threshold as a function of network SNR, or per SNR bin.
   - Report Clopper–Pearson intervals. You need roughly 2,000 or more injections per bin to pin down a 5% tail.

5. **The FAR uncertainty will be underestimated.** Contiguous intervals are autocorrelated. Zero-lag livetime alone also limits how low a FAR you can measure.
   - *Fix:* use a block bootstrap for uncertainties. Use time slides longer than the light-travel time to extend the background.
   - Apply the log trigger gate identically to noise, injections and events.

6. **Instrumental lines and calibration error sit in the analysis band.** Mains harmonics at 120, 180, 240, 300 and 360 Hz fall inside 100–400 Hz. Calibration error there is a few percent.
   - *Fix:* notch the lines identically for all classes. Use C01 frames. Marginalize over, or at least perturb, calibration amplitude and phase.

7. **Subgroup analysis invites forking paths.** This affects Gravity Spy classes, the real-merger checks and having two operating points.
   - *Fix:* pre-register the classes and their confidence cutoffs. Require coincident or per-detector labels consistently.
   - Treat the roughly 40 O3a mergers as a descriptive check only, never for tuning.
   - Exclude the full duration of each known event, plus PSD padding.

## Fair baselines

- **Band-power ratio:** high-to-low whitened power with no templates. If the proposed statistic doesn't beat this, the templates add nothing.
- **Adequate binary bank:** the same statistic with a properly dense binary bank. This is the real competitor to three templates.
- **Oracle likelihood ratio:** a likelihood ratio using the true injection parameters, giving an upper bound on achievable performance.
- **Glitch-only baselines:** chance-level scoring on blips and other short glitches, plus standard χ² or residual consistency tests.

## Practical improvements

- Report full ROC and AUC curves and efficiency-versus-SNR curves with confidence intervals, not just the two operating points.
- Report sensitive volume, or distance at 50% efficiency, at the chosen FAR.
- Publish the split manifest, gating rules and random seeds so the analysis can be reproduced.
- Run the pipeline on a shuffled-label dataset, with log and binary injections swapped, to confirm there is no leakage.
- State plainly that a high "log-like" score means "not explained by this three-template binary bank," not evidence for log signals.
