**Yes, it is exact.** Fix the binary shape and H time, so H power h is constant. The conditions are h > L, l > L and h + l > N + c. Each is unchanged or easier to satisfy as l grows, so some lag passes if and only if the largest allowed l passes.

This requires:
- L, N and c don't depend on lag.
- The maximum covers exactly the allowed lags, including clipped edges and valid-data masks.
- Both sites use the same shape, with no lag-dependent weights or phase/amplitude cuts.

**Checking only the best binary minimum is not equivalent.** It is sufficient but not necessary, so it misses vetoes. Take L=10, N=22, c=2:
- Trial A (12,12) has the best minimum, but its sum of 24 fails the strict > 24.
- Trial B (11,20) sums to 31 and passes.

Ties in the minimum also make that version order-dependent.

**Pooled-PSD failure modes**
- A per-site scale error shifts all log powers at that site equally. The sum comparison cancels it, but the minima may not.
- Frequency-dependent mismatch doesn't cancel, and can favour binaries or logs.
- Nonstationarity, glitches or signal leaking into the pool bias powers. One loud site can carry the sum while the other barely exceeds L.
- A larger binary bank inflates maxima, so c needs calibration.

**Tests**
- Brute force versus reduced rule on random arrays, including ties, edges, gaps, NaNs and zero power.
- Counterexample above as a regression test.
- Per-site PSD rescaling and spectral tilts.
- Pooled versus local, off-source PSDs.
- Time slides, single-site glitches, and binary/log injections, reporting false-veto and missed-veto rates on held-out data.
