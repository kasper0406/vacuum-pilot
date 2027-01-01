**Verdict:** The arithmetic is sound and I see no threshold leakage in the supplied code. The results don't support the split-band methods: the ordinary full-band statistics win clearly. I couldn't check `detector.py` or the paired-difference table, as neither was included.

**Arithmetic**
- Cutoffs correctly allow 120 slide exceedances and 46/45/44 binary exceedances.
- Hourly rates and recovery fractions match their counts.

**Leakage and code**
- `evaluate()` reuses the early thresholds unchanged. However, hashes omit score files and input data, and `calibrate()` can silently overwrite the lock. Hash the inputs and archive a timestamped lock.
- Candidate cutoffs use **true injected SNR**, which is unknown for real triggers. Call this an oracle-SNR test. The full-contrast cutoff moves from 2.41 to −6.23, so this matters.

**Caveats**
- "Fixed rate" means fixed *target*. On late slides, search gave 6.17/h and full-log 3.46/h (CI 2.58–4.42, excluding 6).
- Late zero-lag covers only 3.12 h: 23 and 11 exceedances, consistent with the slides. The 21.4 h of slides reuse that data and are not independent exposure.
- Intervals omit threshold uncertainty and may understate dependence between slides. Three files per period poorly sample date-to-date variation. Confirm the units of `block//128`.
- Bootstrap intervals of [0,0] or [1,1] are degenerate. For 0/51, an exact binomial upper limit is about 7%, assuming independence.
- Glitch counts (1/41 vs 2/41) cannot rank the methods.
- Full-log is a detector, not a log classifier: it passes 61%, 97% and 100% of late binaries, and all six mergers. Search passes two mergers, both late.
- Split contrast has late AUCs of 0.47, 0.53 and 0.61. Full contrast has 0.90, 0.98 and 0.999, with binary misidentification of 3.5%, 6.1% and 5.5%.
- GW190706_222641 scores 9.56 in full contrast, above every candidate cutoff. Disclose this real-binary failure.

**Recommended wording**

> "Thresholds were set on early time slides to target 6 false triggers/hour and applied unchanged to later data. Achieved late-slide rates were 6.17/h (split-band search) and 3.46/h (full-band log). Recovery of simulated log chirps at SNR 8, 12 and 20 was 15.6%, 32.7% and 47.1% versus 79.0%, 99.4% and 100%. The full-band statistic therefore recovered more signals at a lower achieved background rate, but also accepted most binaries. Results are conditional on these injections, templates and six data files."

Put achieved rates beside every recovery figure and avoid "at equal false-alarm rate". A late-slide rate-matched comparison is useful only if labelled post hoc. It cannot reverse the ranking: loosening full-log to 6/h cannot reduce its recovery.

Finally, 6/h is a pilot operating point, far too permissive to support a detection claim.
