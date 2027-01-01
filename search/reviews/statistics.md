**Overall:** the design is sound if the ranking, cut, live mask, clustering, and stopping rule are frozen before unshifted data are examined. Significance and rate limits need separate validity arguments.

**Coverage**
- With no subtraction, noise can only add counts, so the Poisson upper limit is conservative. Signals must not suppress passing seconds through vetoes or whitening.
- Passing seconds are not arrivals: one burst may span two. Without clustering, the limit remains conservative if every detected arrival contributes at least one distinct second.
- For count n, compute the 95% Poisson upper limit μ and divide by efficiency × live time. For n=0, μ≈3.00.
- Efficiency is binomial and uncertain. Use a one-sided Clopper-Pearson lower bound, splitting the error budget: 97.5% each gives at least 95% jointly, and μ≈3.69 at n=0.
- The limit applies only to the stated waveform, strain, and orientation distribution. Include calibration uncertainty.

**Time matching**
- Draw injection times continuously and uniformly over live time, with isotropic sky position, polarization, and inclination. Apply detector delays and time-dependent antenna responses.
- Rerun the full pipeline, including conditioning and vetoes. Keep edge losses in the denominator.
- Fix a narrow recovery window. Do not credit injections to seconds already passing without them.

**Background and trials**
- Shifts assume approximate stationarity within each minute and independent detector noise. They miss correlated disturbances and sub-minute glitch clustering.
- Shifting compressed live seconds joins non-adjacent times. Sparse minutes offer few distinct shifts, and a lone live second always returns zero lag.
- Shifts reuse the same data, so thousands of them are not thousands of independent experiments. Loud single-detector glitches recur.
- Compare full-search maxima at identical exposure, including every band, template, and ranking choice. Use p=(1+k)/(1+N), counting ties in k.

**Conservative choices**
1. Exclude minutes with too few live seconds, identically in search, background, and injections.
2. Exclude shifts shorter than signal duration plus light-travel time and filter memory.
3. Keep potential signals in the background.
4. Check results using longer shifts and block-based uncertainty.
5. Report p-value resolution, and never extrapolate tails for a detection claim.
6. Label limits pointwise across waveforms and strains, or correct for simultaneous coverage.
