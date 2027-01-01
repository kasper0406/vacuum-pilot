**Main risk:** the design can show "no loss detected for these injections", not "no signal loss".

**Pitfalls**
- **Nested banks:** the broader bank's maximum score can't be lower, so its background rises too. Compare only at matched false-alarm rate (FAR), and charge trials for both banks and the veto.
- **Veto bias:** log-minus-binary is a difference of maxima, not a likelihood ratio. It depends on SNR, bank density and template mismatch. Short high-mass, precessing, eccentric or higher-mode signals may favor the log chirp.
- **Calibration:** shared slides are good for pairing, but they correlate threshold errors. Slides reuse the same glitches, so effective sample size is below the slide count. Freeze thresholds, then report achieved FAR on test-date slides.
- **Zero lag:** unveto only after freezing everything. Few events means weak validation.
- **Percentile matching:** this is a secondary estimate. If it uses test slides, label it post hoc, and recompute thresholds inside every bootstrap replicate.
- **Bootstrap:** resample whole dates or multi-hour blocks, keeping methods, slides and injections paired. Few dates make intervals unreliable.
- **Tiles:** cluster adjacent tiles and test signals straddling boundaries.
- **GW190706_222641:** exclude it from efficiency and significance claims. Report it as a design check, and disclose any tuning on it.

**Bounding loss**
- Prespecify a non-inferiority margin, e.g. a one-sided 95% upper bound on loss below 1%.
- With zero losses in *n* independent injections, the bound is about 3/*n*. Zero in 300 still allows 1%. Correlated injections need a larger *n*.
- Report discordant pairs (lost and gained), not just net recovery.
- Use sensitive volume-time weighted by a stated population, plus worst-stratum loss.

**Failure modes to tabulate**
- False-veto rate by detector-frame mass, mass ratio, spin, precession, SNR, tile phase and date
- Losses split by cause: veto, raised threshold, or bank mismatch
- Veto efficiency on real glitches by class, not only synthetic log chirps
- Sensitivity to PSD, calibration error, waveform family and both veto cuts

**Safe claim:** "At the achieved FAR, loss was below X% (95% upper bound) for this injection population and these dates."
