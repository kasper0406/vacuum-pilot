# Can an ordinary merger trigger a log-periodic filter?

**Yes.** A scan of 32 s of archived data at each LIGO detector gave a joint score of 12.105 in the second containing [GW150914](https://gwosc.org/eventapi/html/GWTC-1-confident/GW150914/v3/), a known binary black hole merger. The highest score in 25 off-source seconds was 3.855. This is a confounder test. A log-periodic filter alone cannot identify a naked singularity, and the scores have no calibrated statistical significance.

## Data and reproduction

The two [LOSC tutorial files](https://github.com/gwosc-tutorial/LOSC_Event_tutorial) are H-H1_LOSC_4_V2-1126259446-32.hdf5 and L-L1_LOSC_4_V2-1126259446-32.hdf5. Each begins at GPS 1126259446 and has 131,072 samples at 4096 Hz. All 32 one-second DQmask values were 127 in each file. We accessed these records through GitHub because direct GWOSC DNS resolution failed. The analysis used h5dump to extract the float64 arrays. Git blob hashes are in reproduce.sh, and output.txt records the raw array SHA-256 digests in H, L order.

Run `sh reproduce.sh` with internet access, curl, git, HDF5 tools and Python with JAX and NumPy. The script re-fetches the files, verifies their identities and runs the pilot. We ran the analysis with JAX 0.11.2 on CPU using the extracted data. The separate curl download route has not been tested here. window_scores.csv and score_trace.csv contain the observed maxima in one-second and 1/64-second bins respectively, relative to the file start.

## Search and controls

We tested 30 templates with phase 2πa log(τ / 0.05 s), τ the time remaining, and envelope proportional to τ^β, tapered within 35–350 Hz. Ten choices of a from 1.5 to 10 combine with β in {−0.5, 0, 0.5}. These phenomenological models do not follow directly from the curvature theorem. The records get a one-second taper at both ends, with the first and last two seconds excluded from reported peaks. Inverse-noise weighting uses median one-second Hann periodograms excluding seconds 15–18, a broadened line mask and a 32–400 Hz passband.

For each detector and template the complex filter magnitude is divided by its off-source root mean square per quadrature. Off-source times span [2,15) and [18,30) seconds. For each Hanford time, the statistic takes the smaller of its score and the largest Livingston score within ±40 samples (9.77 ms) for the same template, then maximizes over templates. This is a coincidence test with independent phases. It does not enforce a coherent polarization model.

The merger-window peak had a=2 and β=0 at Hanford endpoint 16.433838 s. This parameter choice spans only 2 log(10) ≈ 4.6 oscillations. Fitted endpoints depend on model mismatch and are not estimates of the physical merger time or intersite delay. A separate loud synthetic control was added to the same strain at 8.5 s with opposite signs, amplitude 8×10⁻²², a=4, β=0 and Livingston 28 samples earlier. It recovered a=4, β=0 and endpoint 8.499268 s at score 18.534. One injection checks timing and implementation only.

A credible extension requires comparing against binary waveforms and residuals, glitch controls, calibrated injections, multi-detector coherent consistency and many time shifts on independent longer data. This pilot neither searches O4 nor sets a rate limit.
