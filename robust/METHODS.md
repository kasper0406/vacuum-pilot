# Experiment and reproduction

[Report](README.md) · [Plan saved before scoring](PLAN.md) · [Configuration](results/lock.json) · [Driver and configuration hashes](results/pretest.sha256) · [External review notes](reviews/README.md)

## Data and scope

The search builds on the [previous full-band benchmark](../expanded/METHODS.md). The earlier frequency split motivated the project. This round changes the binary veto and the fitted chirp families in the full 32–400 Hz search. It does not reselect the split or combine two tests. The 390 [binary templates](../expanded/results/bank.csv) are unchanged.

Six previously unscored pairs of 4,096-second [GWOSC O3a](https://gwosc.org/O3/O3a/) H1 and L1 files were selected using metadata for detector coverage and the presence of high-mass [GWTC-2.1 events](https://gwosc.org/GWTC-2.1/). They start at GPS 1239195648, 1246048256, 1248616448, 1248833536, 1249071104 and 1252696064. This is a targeted sample within O3a. Its dates are interleaved with other work. [File list and sizes](data.py) and [input digests](inputs.json) identify the exact strain. The three earlier calibration pairs and the GW190706_222641 development pair are disjoint from all six. Their digests and the catalog and Gravity Spy digests are in the [earlier input manifest](../followup/inputs.json).

[Detector processing](../followup/detector.py) resamples the public data from 4,096 to 1,024 Hz. Apply both sites' data quality and hardware injection masks, require finite data, and exclude each listed merger's second and eight seconds on either side from background and noise estimation. The eight-second buffers are tapered and advanced by four seconds within each 64-second block. Search the four central seconds of each valid buffer and count one maximum per one-second tile. Intersite delays span ±5 samples at 512 Hz. Common templates have independent complex responses at each site. Exclude ±1 Hz around multiples of 60 Hz. The analysis retains 21,436 unshifted seconds, or 5.95 hours, of the 24,576 seconds downloaded.

A separate replay centers an eight-second buffer on each catalog time at offset 3.5 s, and another uses the four-second alignment of that file. These are forced replays, since the ordinary search excludes catalog neighborhoods. GW190413_134308 falls at 62.7 seconds of its 64-second block. Its grid-aligned replay straddles the boundary and would be absent from routine tiling even without the catalog cut. The centered view supplies the primary event count.

[Gravity Spy](https://zenodo.org/records/5649212) associations require machine confidence ≥0.90 and peak frequency 32–400 Hz. Exclude Chirp, No_Glitch and None_of_the_Above. Index on integer GPS seconds at either detector and deduplicate retained seconds. The [label file](results/glitches.csv) includes excluded seconds with blank decisions. An association cannot establish what caused the maximum.

## Power and veto

For a fixed template, time and lag, write H and L for the two normalized squared matched-filter magnitudes. Write A for the maximum of min(H,L) over log or augmented chirp fits, N for the maximum of H+L over those same fits, and B for the largest minimum over the original 30 binary shapes. The maxima can occur at different fits. Every candidate must exceed its method's power floor and satisfy A − B > 1.2008304595947266.

The previous rule selected the added binary with the largest min(H,L), breaking ties by the first template and Hanford time after maximizing Livingston locally. Only that winner was tested. The revised rule vetoes if **any single fit** among the 360 added binary templates has H > A, L > A and H+L > N + 2 ln(360). All three inequalities use the same template, time and lag. The last margin, 11.7722, is a heuristic retained from the earlier work. It has no assigned significance. For fixed H, the greatest allowed L suffices because every condition is monotone in L. The computational shortcut is tested against brute-force enumeration.

The old 30 IMRPhenomD shapes span total masses 32–105 solar masses. The full 390 cross 26 masses out to 260 with ratios 1, 0.6 and 0.3 and common aligned spins −0.70, −0.35, 0, 0.35 and 0.70. Each search starts from the same 30 logs. The additions to that chirp bank are documented in the [clock study](WAVEFORMS.md).

| Stored name | Binary rule | Noise estimate | Extra chirp shapes |
|---|---|---|---|
| single | Previous | Partner block | None |
| any | Revised | Partner block | None |
| pool | Previous | Median of eight | None |
| robust | Revised | Median of eight | None |
| transfer | Revised | Median of eight | 36 clock sweeps |
| dense | Revised | Median of eight | 36 pure logs |
| analytic | Revised | Median of eight | 36 power laws, exploratory |

The power spectral density (PSD) in each detector is estimated from Hann-windowed four-second periodograms spaced two seconds apart, requiring at least 12 valid windows in a separate 64-second block. Use a frequency-wise median divided by ln(2), then a five-bin maximum filter. The reference partner is the other half of the same 128-second interval. The pool uses the eight closest eligible blocks in the same file within 12 strides, excluding the analyzed one and requiring its partner. Pool the broadened spectra by a frequency-wise median before inversion. No further median bias correction is applied. [Implementation](fit.py)

## Trials and calibration

Seven circular shifts of Livingston by 2 through 8 four-second strides stay within each block. Both members must be live. Reuse of these seconds and unmodeled correlations preclude a rare-event significance interpretation. Score ranks of −1 indicate failed gates or scores below a computational floor of 11.5. The screening step uses a small numerical guard, and all live tiles remain in the denominator. The stored floors exceed the screening threshold, including all resampled fits.

Each method's strict floor admits at most the integer part of slide seconds divided by 600. Calibration selects the next highest score, with 120 passes in 72,500 seconds, or 5.96/h, for each original comparison. The locked thresholds are applied unchanged to new files. A separate retrospective comparison uses 234 passes in 140,456 shifted seconds, or 5.9976/h, on the new dates. This matches the measured time-slide rate, without guaranteeing equal unshifted backgrounds. All rates count tiles, without clustering into astrophysical events.

Use up to six randomly selected clean buffers per block, 384 placements per file. Each of 2,304 placements receives four separate injections in identical noise. Parameters are deterministic from the block seed in [study.py](study.py). Times are uniform from 0.35–0.65 s into the trial, with lag uniform over ±9.5 ms, independent detector phases and amplitude ratio log-uniform from exp(−0.7) to exp(0.7). The injected strain has nominal network SNR 8, 12 or 20 in the partner PSD. It is never rescaled when changing the analysis PSD. The same SNR and response are used for each family at that placement. This tests detector responses without imposing a physical sky population.

- Ordinary logs and clock sweeps share a uniform cycle parameter a from 1.5 to 10, amplitude slope β from −0.5 to 0.5, taper fraction 0.08–0.18 and band edges 32–42 and 300–390 Hz. The clock starting label is uniform over 1.5–13. The ordinary log uses the previous phase origin at time to endpoint 0.05 s. The clock phase begins at the lower crossing.
- IMRPhenomXAS binary injections draw detector-frame total mass 35–100 solar masses, ratio 0.5–1 and equal aligned spins −0.3 to 0.3. Heavy injections instead use 105–260, 0.25–1 and −0.6 to 0.6. No higher modes or precession are included. A binary passing is a conditional classification error. It is distinct from the noise false-alarm rate.

[Paired bootstrap](metrics_run.py) enumerates 6⁶ ordered whole-file resamples, represented by 462 multiplicity vectors. Matched floors are recalculated inside each replicate with strict ties. Fixed floors remain conditional on calibration. Quoted intervals use percentile endpoints at 2.5% and 97.5%. The upper limit for net log loss is minus the 5th percentile of the paired change. It is compared with the planned one-percentage-point tolerance. This cannot guarantee retention of every previously found chirp. Dates are few and no multiple-comparison adjustment is made. SNR 0 in a table denotes all three strengths combined.

## Noise sensitivity and additional checks

The [stress table](results/test_stress.csv) contains the first group of injections in every eighth block, 48 placements per family. Recompute the same strain using eight individual PSDs, the full pool, eight pools omitting one member and two disjoint four-member pools. Each row applies the named PSD to every rule. Use one0 for the partner and all for the pooled nominal result. Rank fields in [target](results/target_events.csv) and [fresh event](results/test_events.csv) replays have the same conventions. The [event decision table](results/event_decisions.csv) counts passes by variant group. A “pass” means a merger has survived as a chirp candidate. The two window alignments of one merger are dependent.

The following analyses are exploratory and reuse the scored dates. Their results did not change any original cut.

- [Disjoint pools](halves.py) replay every injected signal. Compare partner block 0 with reference 4, then compare the four nearest references 0–3 with 4–7. References are numbered in the order returned by [fit.py](fit.py). The first member of each group supplies the individual estimate. These pools have no common blocks at a given placement. They may share detector conditions, and pools can overlap across placements. The threshold is each search's original fixed floor. This measures sensitivity to noise estimates without rematching a rate for each variant.
- [PSD perturbations](perturb.py) multiply the pooled PSDs by 1.1, its inverse or unity in all eight nontrivial detector combinations. The eight tilt variants instead exponentiate those factors by ln(f/100)/ln(3.5). These are illustrative errors in the estimated noise, with fixed strain. Real labeled glitch tiles also receive the original 19 PSD replays.
- [Failure analysis](diagnosis.py) uses 4,096 additional IMRPhenomD Sobol points in total mass 32–260, mass ratio 0.25–1 and spin −0.70 to 0.70. Recheck the two named events and the one veto-only log loss at time grids of 512 and 2,048 Hz. The additional points receive no new false-alarm calibration and do not enter the benchmark.
- [Waveform fits and analytic bank](WAVEFORMS.md) use additional synthetic comparisons and a replacement of the 36 clock templates with power laws. The replay verifies unchanged control ranks to an absolute tolerance of 10⁻⁵ in background and exact equality for injection ranks. Altering the rescore batch boundaries changed a few single-precision noise scores by at most 4.77 × 10⁻⁶. All control decisions were identical at both sets of thresholds.

## Reproduction

The archive includes code, the previous work and the numerical, trigger and decision tables. It excludes the external raw strain, downloaded catalogs, caches and Python environment. Check the original manifest before regenerating outputs. Use Python 3.12 and the [pinned packages](../followup/requirements.txt). Commands run from the project root.

```sh
shasum -c ROBUST.sha256
uv venv --python 3.12 .venv
uv pip install -r followup/requirements.txt
.venv/bin/python robust/check.py -v
.venv/bin/python robust/plots.py
.venv/bin/python robust/power_bank.py > example_sweeps.csv
```

The checks and plots require no raw data. For a full rebuild use a separate extraction. The first download includes some prior files for manifest verification. Allow several GB of disk, curl and network access. The calibration refuses to overwrite an existing lock. Move only the new study's products aside. The earlier studies remain inputs.

```sh
mv robust/results robust/archived-results
mkdir robust/results
.venv/bin/python followup/fetch.py
.venv/bin/python robust/data.py
.venv/bin/python robust/family.py
.venv/bin/python robust/study.py cal
.venv/bin/python robust/study.py target
shasum -a 256 robust/data.py robust/study.py robust/fit.py robust/family.py robust/test_run.py robust/PLAN.md robust/inputs.json robust/results/lock.json > robust/results/pretest.sha256
.venv/bin/python robust/test_run.py
.venv/bin/python robust/metrics_run.py
.venv/bin/python robust/overlaps.py
.venv/bin/python robust/surrogate.py
.venv/bin/python robust/analytic_test.py
.venv/bin/python robust/halves.py
.venv/bin/python robust/perturb.py
.venv/bin/python robust/diagnosis.py
.venv/bin/python robust/plots.py
.venv/bin/python robust/check.py -v
```

The parallel driver uses two workers. The serial alternative is `robust/study.py test`. Compression timestamps, PDF metadata and backend-dependent floating-point operations can change file hashes after regeneration. The supplied hashes verify the archived run. The local plan and hash files document ordering without an independent timestamp.

This work uses data from the Gravitational Wave Open Science Center, a service of the LIGO Laboratory, the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA, and public Gravity Spy classifications. The interpretations are the responsibility of this analysis.
