# Methods for the 62-day search

[Survey](README.md) · [Validation](VALIDATION.md) · [Study plan](PLAN.md) · [Follow-up design](FOLLOWUP.md) · [External method critiques](reviews/README.md)

## Samples and observing time

[Selection code](sample.py) reads the [GWOSC O3b 4 kHz R1 release](https://gwosc.org/O3/O3b/) for Hanford and Livingston from GPS 1256655618 to 1269363618. The unit of selection is a complete pair of 4,096 s files. We exclude the 98 pairs identified in the [strain](../broad/strain.json), [follow-up](../broad/follow_strain.json) and [replication](../broad/replication_strain.json) manifests. Independence here concerns strain and template scores. The [Gravity Spy catalog](https://zenodo.org/records/5649212) has been examined over this run.

Both sites must have DATA, CBC_CAT1, CBC_CAT2, BURST_CAT1 and BURST_CAT2, and be free of flagged binary, burst, detector-characterization and stochastic hardware injections. We mask the integer second of every confident and marginal [GWTC-3](https://gwosc.org/GWTC-3/) event plus 16 seconds on either side. Require at least 44 fully eligible GPS-aligned 64 s blocks per pair by the public timelines. This favors sustained high-quality observing periods. Select six pairs in each of six equal GPS intervals for validation. The survey uses all other eligible pairs. The [manifest](sample.json) and [selection and scoring plan](PLAN.md) specify the entire sample and seeds.

[Conditioning](../broad/run_search.py) checks the embedded flags and finite samples, downsamples from 4,096 to 1,024 Hz and requires eight off-block reference spectra in the same file. Each clean 64 s block contributes the 60 central seconds via 15 overlapping 8 s windows. The median of the reference estimates gives the local noise model. No pair was dropped for its scores.

| Use | Pairs | Included 64 s blocks | Live seconds | Hours |
|---|---:|---:|---:|---:|
| [Independent validation](results/validation_live.csv) | 36 | 2,041 | 122,460 | 34.0167 |
| [Survey](results/live.csv) | 1,592 | 89,802 | 5,388,120 | 1,496.7 |

The survey's public masks allowed 62.441 potential days. After the data and reference checks the analyzed duration was 62.3625 days. The file tables give block start offsets in seconds. Neither validation nor Virgo adds to the survey exposure.

## Scoring and noise

The [scoring engine](engine.py) uses a common shape and an arrival difference of up to five samples at 512 Hz. At each time and shape H and L denote the squared magnitudes of the normalized complex matched filters in 32–400 Hz, excluding ±1 Hz around multiples of 60 Hz. The raw ranking statistic maximizes

    min(1.35 min(H,L), 2HL/(H+L)).

Complex amplitudes at the two sites are fit independently. The [binary and glitch features](../power/ranking.py) use 390 IMRPhenomD controls. The [decision rule](../power/soft.py) rejects qualifying stronger binary fits, and halves the score once for ambiguous or glitch-like features. It can leave very loud glitches with large scores. The [302 shapes](../broad/long_sweeps.py) consist of 30 logarithmic, 72 power-law, 72 differentiated and 128 long power-law sweeps. Stored indices 30–65 are reserved for size controls. Long templates have indices 210–337, with p in {1, 1.3, 1.6, 1.9} and cycle parameter a from 10.25 to 18 in steps of 0.25.

The search keeps one score per Hanford second and alignment if it exceeds 15.82838249206543. For each of 45 controls Livingston shifts cyclically by 8 through 52 seconds within the 60 s of each block. This holds exposure and conditioning fixed. The [primary rank](results/peaks.csv) is (1 + number of shifted maxima at least as large as the real maximum) / 46. [Shared data](https://arxiv.org/abs/0906.2120) and possible correlated disturbances limit this comparison. We do not extrapolate beyond these shifts.

Three thresholds have distinct uses.

| Score rule | Purpose | Survey count | Shifted mean |
|---|---|---:|---:|
| Above 15.82838… | Storage floor | 24,546 | 24,425.09 |
| Above 18.575757… | Transfer of fixed 302-shape calibration | 1,598 | 1,596.09 |
| Above 25 | Arrival limits and detector checks | 18 | 18.53 |

At the exact [calibration threshold](results/validation_rates.csv) the shifted rate was 0.933 per hour in validation and 1.066 in the survey (71,824 in 67,351.5 shifted hours). Thresholds transfer imperfectly. The separate [matched-count experiment](VALIDATION.md) compares banks at equal measured accidental counts in validation. The survey used only the 302 shapes and did not retune either cut.

[All retained scores](results/passing.csv.gz) · [Real scores and features](results/real.csv) · [All real scores and shifted scores above 25 with features](results/detail.csv.gz) · [Alignment summaries](results/shifts.csv)

## Synthetic signals and merger controls

[Clock propagation](../expanded/CLOCKS.md) uses a spherical model. The [waveform definitions](../broad/METHODS.md#simulated-waves) impose a strain model and a time scale. They cannot predict radiation from the nonspherical vacuum construction. Each independent placement uses an isotropic direction, random inclination, phase and polarization, one of four clock profiles and a random fractional time in a uniformly drawn live second. The two-polarization root-sum-square strain is set at Earth before antenna projection. Synthetic signals enter the conditioned strain in the frequency domain with the correct antenna responses and relative arrival times.

Each placement uses nine waveforms at each of two strengths, 1 and 2 × 10⁻²² Hz⁻¹ᐟ².

- Six follow the [fixed phase calculation](../broad/phase_probe.py) with angular coefficient 10, starts 1.5, 6 or 13 and a 35–350 Hz sweep. For each start we model strain directly and via a differentiated quadrupole. Depending on profile the long case spans 33–39 cycles.
- Three use [random clock parameters](../broad/forward.py) and a direct, quadrupole or pulsed signal. These include random band edges and envelope parameters.

For each family and strength a recovery requires a score above the cut in the injected second, a peak within 50 ms of the Hanford upper crossing, and a noise-only score at or below the cut. Boundary losses remain in the denominator. The survey uses four placements per pair. Shared placements across families preserve paired comparisons and correlate the estimates.

Validation uses 24 placements per pair, 864 total. It adds [IMRPhenomXAS binary controls](../broad/binary_check.py) in two mass ranges at network signal-to-noise ratios of 8, 12 and 20. Every post-injection binary pass counts regardless of timing. The [comparison](validate_bank.py) uses fixed calibration thresholds and thresholds giving exactly 1,531 shifted passing seconds per bank. Resampling paired files within each stratum gives descriptive intervals conditional on those cuts. The [23 decision checks](results/decision.json) are engineering criteria.

## Arrival rate calculation

Count every real second above 25, including penalized matches and all those near catalog entries. Use no background subtraction. For each model and strength separately, file i supplies exposure Tᵢ in days and four independent placements. With T = Σᵢ Tᵢ each placement has weight wᵢ = Tᵢ / (4 T). Let ε sum the weights of recoveries. The [calculation](summarize_survey.py) uses

    ε_low = max(0, ε − sqrt(ln(20) × Σᵢ 4 wᵢ² / 2))
    μ_high = χ² quantile(0.95, 2n+2) / 2
    rate upper limit per day = μ_high / (T ε_low)

The one-sided weighted Hoeffding bound on efficiency and one-sided Poisson bound on the mean each have 5% error allowance. A union bound gives at least 90% pointwise coverage under the assumptions. For n = 18, μ_high = 26.6918. Of 6,368 strong long direct sweeps, 5,943 passed. Weighting gives ε = 0.93328 and ε_low = 0.91789, hence 0.4663 per day. A zero lower efficiency would give an infinite limit.

This argument conditions on the measured noise and independent random draws within each model. It assumes rare, independent Poisson arrivals at a constant rate, negligible interference and distinct passing seconds for detected arrivals. Additional accidental counts can make the bound conservative. There is no joint coverage claim across models, guarantee for all louder signals or allowance for calibration error, waveform uncertainty or unobserved data. [Individual trials](results/trials.csv.gz) and [bounds](results/limits.csv) are archived.

## Direction and detector checks

The [prespecified direction comparison](PLAN.md) requires a score above 25 with no penalty and a raw rising maximum at least 1.5 times the reversed maximum. Both maxima use all 302 shapes over the same three-second interval. Their templates and times may differ. The [directional ranking](results/selected_peaks.csv) remains separate from the primary ranking and the limits.

The [replays](inspect_hits.py) use the full noise pool, eight single spectra, eight leave-one-out pools and two half-pools. Where the windows fit, repeat in a centered alignment. Stability means a score above the storage floor within 50 ms of the fitted Hanford peak. It does not imply survival above 25. For the [spectrogram](spectra.py), a 64-sample Hann window at 1,024 Hz advances by four samples with a 128-point FFT. The plotted power is in decibels relative to the median at each frequency over the same 64 s.

[Detector context](FOLLOWUP.md) is exploratory. For every real and shifted pass above 25, [look up](tail.py) any Gravity Spy record within one second of each site's actual time, including No_Glitch labels, with no frequency or confidence cut. An absent record says little about instrumental origin. The [Virgo check](virgo.py) uses embedded quality and injection masks, the catalog mask and the same off-block estimates. It adds ±1 Hz notches around multiples of 50 Hz. Use only the winning LIGO template and maximize its single-detector magnitude within ±30 ms of the Hanford time on a 2,048 Hz grid. Compare with the same fractional time and window in each eligible second of the same file, including the target. These [controls](results/virgo_controls.csv.gz) share data. The test does not enforce a common sky location or change the search decisions.

## Reproduction

Use Python 3.12 from the repository root with the [dependencies](../followup/requirements.txt) installed as in the [project README](../README.md#explore-the-data). The following commands verify the distribution and rebuild the validation, search summaries, catalog counts and figures **offline**. They read archived trial scores, label matches, Virgo controls and spectrogram values. No detector files are required.

```sh
shasum -c MONTHS.sha256
python months/validate_bank.py
python months/summarize_survey.py
python months/tail.py
python months/figures.py
python months/check.py
```

For a **full replay from strain**, use a clean checkout, curl and a network connection suitable for roughly 430 GB of cumulative transfers. The downloader maintains at most 24 file pairs at a time, roughly 6 GB of temporary strain plus caches, environment and results. The [download code](acquire.py) uses the [OSDF distribution](https://gwosc.org/osdf/) and the GWOSC archive with resumable transfers and checks each file against the [release checksums](https://gwosc.org/archive/md5/O3b_4KHZ_R1/strain-hdf.txt). The SHA-256 receipts cover [validation](results/validation_hashes.json), [survey](results/survey_hashes.json) and [Virgo](results/virgo_hashes.json). The metadata and catalog downloads must match the pinned manifests. Numerical libraries and rendering can vary across platforms.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python broad/inputs.py --metadata --labels
python months/sample.py
```

Run the downloader and scorer **concurrently** for each stage. The downloader pauses when its queue fills. The scorer waits for files and checks each compressed result before releasing only its own matching temporary input pair. If either job fails, inspect the logs and restart that stage with the same settings. The files under `.inputs/months/` are reusable checkpoints for this exact configuration. Use a fresh cache when changing code or settings.

```sh
python months/acquire.py validation &
download_pid=$!
python months/stream.py validation --workers 3 --wait --release
wait "$download_pid"
python months/validate_bank.py --collect
python months/check.py Design Validation
```

Proceed with the survey only if the validation checks pass. The scorer also checks the decision file.

```sh
python months/acquire.py survey &
download_pid=$!
python months/stream.py survey --workers 3 --wait --release
wait "$download_pid"
python months/summarize_survey.py --collect
python months/fetch_checks.py
python months/inspect_hits.py
python months/virgo.py
python months/tail.py --run
python months/spectra.py
python months/figures.py
python months/check.py
```

The scorer keeps short snapshots for leading matches. The follow-up downloader supplies any missing Hanford or Livingston blocks needed for all 18 times and the 15 published Virgo files. Those temporary downloads remain under `.inputs/months/files/` after the replay.

An optional integration test runs `python broad/inputs.py --strain` followed by `python months/replay.py` with the metadata in place. It compares 832 stored scores from GPS file 1258373120, outside both samples, across 46 alignments and checks the direction statistic at a known peak. This optional step downloads a separate set of O3b files.
