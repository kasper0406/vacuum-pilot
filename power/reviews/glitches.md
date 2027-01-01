Fewer surviving time-slide coincidences do not by themselves show glitch rejection. One loud glitch can appear in many shifted pairs, so those counts are correlated. Cluster by parent glitch, report the number of unique parents vetoed, and bootstrap over parents or time blocks, not pairs. If few labeled seconds are removed, the gain may come from a handful of repeat offenders.

**Injections:** Inject identical power-law and log signals (same parameters, SNR and phases) on the labeled transient and on a nearby clean control matched in PSD, detector state and duration. Report the paired efficiency difference by morphology and SNR. On-glitch loss measures signal safety under contamination, while control loss measures intrinsic veto cost.

**Rate:** The primary result should use thresholds frozen on independent data, reporting both achieved FAR and efficiency. Retrospectively equalizing rates is a useful ranking diagnostic, but it reuses the background and hides calibration failure. Recompute it within each bootstrap replicate.

**Robustness test:** Leave one glitch family (or contiguous time block) out: tune on the remainder, freeze everything, then measure FAR and sensitive volume-time on the held-out set. If the improvement vanishes, it was glitch-specific.
