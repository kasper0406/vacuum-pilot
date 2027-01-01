The design is sound, but it tests robustness to the noise and mismatches you sample, not astrophysical reality.

**Main weaknesses**
- **PSD:** Neighboring blocks share drift and lines, so the median isn't independent evidence. Correct finite-sample median bias and check whitened residuals.
- **Veto:** Binary power in both sites also rejects log sweeps that overlap mergers. Report sweep loss against overlap, and include glitches, since a two-class test ignores them.
- **Augmented search:** Extra phases add trials and flexibility. Compare at equal false-alarm rate, with a control bank of equal size using random smooth phases. Otherwise, gains may not reflect clock-transfer physics.
- **Slides:** They reuse noise, so effective background is smaller than the slide count. They also miss correlated noise. Freeze the bank, veto, PSD recipe and probability calibration too, not just thresholds.
- **Replays:** Fix strain, not SNR; recomputing amplitude per PSD hides sensitivity loss.
- **Log loss:** Pair by injection and noise segment, then bootstrap by date. Report detection efficiency separately, since log loss depends on calibration and class priors.

**Robustness is falsified if, on untouched dates:**
1. The false-alarm rate's confidence interval excludes the frozen target.
2. Dropping any one PSD block reverses the method ranking or moves fixed-strain efficiency beyond a preset tolerance.
3. The paired log-loss advantage's date-block interval includes zero or favors the baseline (no demonstrated advantage).
4. Plausible mismatch (calibration error, precession, eccentricity, higher modes) pushes merger-to-sweep misclassification above its preset limit.
5. Random-phase controls match the clock-transfer bank, falsifying its specific claim.

Preregister tolerances, and include enough dates to detect violations; a wide interval is inconclusive, not a pass.
