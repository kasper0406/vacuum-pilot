**Verdict:** defensible as a conservative, waveform-conditional rate limit, but not as a detection claim.

**Coverage:** Two 95% bounds guarantee only 90% jointly (Bonferroni); use 97.5% each for 95%. Hoeffding needs fixed weights and independent bounded terms. If the files are fixed, independently randomized placements can count separately. If generalizing to new files, average the four placements and treat pairs as the units; neighboring pairs may still be correlated. Shared placements preserve each model's pointwise coverage, but correlate errors across models. Simultaneous claims need multiplicity correction.

**Glitches:** Omitting background subtraction is conservative if noise only adds counts. However, glitches cluster, so total passing seconds may not be Poisson. Glitches near injections can also inflate efficiency, so run injection-free controls.

**Selection:** Freeze the threshold, vetoes, model list and file choices before examining real counts. Exposure must match the searched live time, including edge losses. Conditioning, calibration and sky/polarization priors need systematic allowances.

**What survives:** An upper limit on the rate of signals matching the injected morphology, amplitude and orientation distribution, during the analyzed time. It establishes neither astrophysical origin nor absence of other signals.
