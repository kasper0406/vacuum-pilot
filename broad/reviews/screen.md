The main weakness is mixing two statistical claims. Keep the parts separate, with separate exposures, ranking statistics and conclusions.

**Catalog part**
- Exposure is the two-site coincident livetime after data-quality cuts and segment edges, not run duration.
- Public lists are already thresholded, so sensitivity below threshold is unknown. Without injections through Omicron, quote no rate limit here, only a loudest-event significance.
- Cluster triggers before both coincidence and shifting. Shifts must exceed the light-travel window plus the autocorrelation time, and each shift's livetime must be recomputed.
- With background time T_b and N louder background events, use p = 1 − exp[−T(N+1)/T_b]. Reused triggers make shifts correlated, so extra shifts eventually stop helping.
- Shifts assume locally stationary noise, and they miss correlated noise such as Schumann resonances.
- Strain follow-up is diagnostic. Fix veto criteria beforehand and apply them blindly to shifted events too; otherwise the p-values are biased.

**Matched-filter part**
- High-duty selection may favour quiet data, so limits apply to the sampled livetime. Extrapolating to the full run requires a stated rate and sensitivity assumption.
- Freeze the seed, segments, templates and threshold before unblinding.
- Maximise over templates identically in background and foreground, which absorbs the bank trials.
- For zero events above a predetermined threshold, R90 = 2.303/(εT). Report ε by waveform and amplitude, marginalising calibration uncertainty. Avoid counting dead time in both ε and T.

**Combining**
- Overlapping data make the parts dependent: never add exposures. Predeclare one primary test, or apply Bonferroni across both.
