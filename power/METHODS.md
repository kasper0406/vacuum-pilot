# Power-law search and reproduction

[Report](README.md) · [Initial plan](PLAN.md) · [Confirmation plan](CONFIRM.md) · [Reviewer feedback](reviews/README.md)

## Data

This round uses 18 previously unused 4,096-second pairs of public [O3a 4 kHz H1 and L1 data](https://gwosc.org/O3/O3a/). The three samples have distinct purposes. Each covers 6.83 raw hours before masks. The 36 strain files, at about 4.6 GB in total, are omitted from the archive.

1. [Merger sample](mergers.json). Six high-coverage pairs with [GWTC-2.1 confident catalog](https://gwosc.org/GWTC-2.1/) events. These test generalization of the original hard veto and subsequently informed the soft veto.
2. [Glitch-heavy sample](rich.json). Rank non-event pairs using the union of eligible label seconds, requiring at least ten seconds at each site. Select six high-density windows with coverage and separation in time in mind. The selected starts are in [fetch_more.py](fetch_more.py). These are targeted stretches. They are never pooled into the main rate estimate.
3. [Confirmation sample](extra.json). Randomly draw four candidate file starts per approximately monthly interval, then take the first meeting a coverage cut. The [selection rule](CONFIRM.md) fixes eligibility, seed, intervals and exclusions. These files contain no listed event and test signal recovery in independent background. Their [driver](confirm_soft.py) includes the original comparisons.

The [original data manifest](../followup/inputs.json) covers calibration, the first development event GW190706_222641 and the external catalog and labels. The [previous manifest](../robust/inputs.json) covers the second development case GW190805_211137. The [first lock](results/lock.json) and [pretest digests](results/pretest.sha256) document the frozen code before the initial test. The [soft-veto lock](results/confirmation.json) covers changes before processing the third sample. These records are local, without an external timestamp.

[Gravity Spy](https://zenodo.org/records/5649212) associations require machine confidence ≥0.90 and peak frequency 32–400 Hz. Exclude Chirp, No_Glitch and None_of_the_Above. Use integer GPS seconds at either detector, counted once at zero shift. For a slide check the Hanford second and the actual shifted Livingston second. Group repeated shifted coincidences by detector and integer second for the parent counts. External labels select data and injection times and evaluate decisions. No label enters ranking or the veto. [Initial label subset](labels.csv) · [Confirmation label subset](extra_labels.csv)

## Inputs and comparison banks

The [earlier detector processing](../robust/METHODS.md) is unchanged. Resample to 1,024 Hz, require the coincident data quality and hardware injection masks, exclude known event seconds and eight seconds on each side, and use tapered eight-second buffers with four central one-second trials per buffer. The forced event replays restore the known event in the evaluation window alone. Use the same frequency-wise median of eight neighboring off-source PSDs, with no data from the analyzed 64 seconds. Each individual estimate uses overlapping four-second periodograms, median correction and line broadening. The first estimate comes from the partner half of a 128-second interval.

The full-band fit uses 32–400 Hz with 60 Hz harmonics notched, a common template, a 512 Hz arrival-time grid and intersite lag up to five samples in either direction. Each site fits its own complex amplitude. This is a coincidence search and imposes no physical sky model. The six subbands below are a consistency check. They do not replace the full-band fit.

The [simulation study](../robust/WAVEFORMS.md) motivated an instantaneous frequency f(t) = f₀(1−t/τ)⁻ᵖ. Fix τ so the total cycles are a ln(f₁/f₀) by the time the frequency reaches f₁. The p = 1 case has logarithmic phase. These are synthetic hypotheses. Spherical clock transfer, with imposed source phase and units, cannot predict gravitational radiation.

| Bank | Contents |
|---|---|
| logs | Original 30 logs at ten values of a and three amplitude slopes |
| previous | Same 30 plus the earlier 36 [analytic approximations](../robust/surrogate.py) |
| wide | Same 30 plus 72 power laws, including 18 more logs |

The 72 shapes use p in {1, 1.3, 1.6, 1.9} crossed with 18 geometrically spaced values of a from 1.5 to 10. The extra shapes use 35–350 Hz, slope zero and taper fraction 0.12. They replace the 36 prior additions. Differences in bank size, spacing and timing all contribute. The legacy log time is the extrapolated endpoint. Other shapes align at the upper frequency crossing. Feature indices 0–29 denote original logs, 30–65 are reserved for the previous additions, and 66–137 are the new additions.

## Statistic and vetoes

Let H and L be normalized squared complex matched-filter magnitudes at a common template and allowed times. A is the maximum of min(H,L), and N is the maximum of H+L over chirps. The template and times may differ. Each method retains the [pooled veto](../robust/fit.py) with a 390-template IMRPhenomD bank. It requires A ≥ 11.5 and A greater than the best minimum in the original 30 binary shapes by more than 1.20083046. It discards a candidate if one of the additional 360 binary fits has both powers above A and its sum exceeds N by more than 2 ln(360).

The new ranking uses the maximum over single fits of

    R = min(1.35 min(H,L), 2HL/(H+L))

with zero at H=L=0. At fixed H, increasing L cannot decrease this value. Take the largest Livingston power at an allowed lag and then the first maximizing template and Hanford time. Apply the residual test only at this winner. A failed check rejects or penalizes the whole tile. No alternative fit is tried. For consistency checks the reference to A and N is always the wide bank for the new methods.

The glitch flag is set by any of three conditions.

- The largest individual site peak across the wide chirps exceeds 7A+12.
- The sum of the two independently maximized peaks exceeds N by more than 30+0.20N.
- At either site the six-band residual exceeds 30+0.25 times that site's winning power. Divide the winning template into six approximately equal norm bands. With measured norm fractions qᵢ and complex filter contributions zᵢ, use Σ |zᵢ − qᵢ Σ zⱼ|²/qᵢ. This is inspired by the [Allen frequency consistency test](https://arxiv.org/abs/gr-qc/0405045). Search selection and mismatch prevent using its nominal sampling law here.

For the binary ambiguity flag, take the best summed power B of a common binary fit with each detector power above max(12, 0.65A). Flag if B > N−4. This margin was chosen after examining GW190805_211137. In that case the nominal centered powers were N = 55.32 and B = 55.21. The smallest B−N over the 38 replays was −3.01. This flags a near tie even when the binary trails. It is an operational choice, with no likelihood significance assigned to it.

| Output key | Ranking and additional action |
|---|---|
| logs, previous, wide | A for the specified bank with the pre-existing pooled veto |
| weighted | Wide bank, use R |
| glitch | Use R, discard glitch flags |
| ambiguity | Use R, discard binary ambiguity flags |
| both_min | Use A, discard both types of flag |
| combined | Use R, discard both types of flag. Primary hard veto |
| win_only | Use R, discard glitch flags and B > N |
| soft | Use R, discard B > N. Otherwise halve R once if either flag is present |

All cuts are repeated on time slides. The soft method accepts some high-scoring flagged signals that survive the strict binary test. It retains the full earlier pooled rule. The [implementation](ranking.py), [soft score](soft.py) and [archived event scores](results/target_events.csv.gz) specify the cuts. Rank −1 denotes a failed gate. Blank noise feature columns indicate a failed initial screen. No live seconds drop out of the denominator. The stored sup_base and sup_small are differences from their own bank sums. The wide sup_wide and near columns are absolute qualified binary sums with negative sentinels for absent fits.

## Calibration, recovery and uncertainty

Three earlier calibration pairs contain 72,500 shifted one-second trials. Seven nonzero circular offsets move Livingston by 2–8 buffer strides inside the same 64 seconds. Both buffers must be valid. Each method has a separate strict threshold equal to the next highest score after floor(slide seconds / 600) passes. Calibration admits 120 shifted tiles for each method. Fixed thresholds transfer without changes. Matched comparisons use the new slides retrospectively and reselect the floor per method within each whole-file bootstrap. Transport comparisons apply the first sample's matched cuts to other samples without reselection. Rates count tiles, without clustering into astrophysical events. Offsets reuse detector seconds and do not provide independent rare-event exposure.

Use at most six distinct buffers per eligible block. The five families use identical noise, detector phases, amplitude ratio, nominal SNR and arrival time at each placement, as detailed in the [driver](experiment.py). Normalize to network SNR 8, 12 or 20 in the partner PSD once and keep strain fixed across searches. Draw the amplitude ratio log-uniformly between exp(−0.7) and exp(0.7), time 0.35–0.65 s into the trial and lag uniformly within ±9.5 ms. Each placement is tested separately for each family.

- Log, power and clock chirps share a from 1.5 to 10, β from −0.5 to 0.5, taper fraction 0.08–0.18 and band edges 32–42 and 300–390 Hz. Power-law exponents are continuous from 1.10 to 2.10. Clock sweeps use four unbanked numerical profiles from the previous round and starting s from 1.5 to 13.
- Binary injections use IMRPhenomXAS with total detector-frame mass 35–100 or 105–260 solar masses, respectively. Ratios range from 0.5–1 or 0.25–1 and common aligned spins from −0.3 to 0.3 or −0.6 to 0.6. Higher modes, precession and eccentricity are omitted.
- The overlap test places the chirp endpoint at the fractional timestamp of the loudest eligible label in a second. A paired control places the identical strain at the same fractional time ≥8 s away within the block, avoiding labeled seconds and their immediate neighbors. The control is not guaranteed glitch-free. A pass in the assigned tile is a recovery proxy and can include a coincidental trigger. Also compare after excluding pairs where either unmodified tile already passed any of the three methods.

For each six-file sample, enumerate all 46,656 ordered file resamples as 462 multiplicity vectors. Keep methods, paired injections and slides together. Fixed calibration is conditional on the original dates. Percentile intervals span 2.5%–97.5%. The upper 95% bound on net loss is minus the fifth percentile of the paired change. It must fall below one percentage point for each chirp family to meet the practical margin. A claim of zero individual losses requires zero actual discordances in that direction. Samples are small, no multiple testing adjustment is applied, and a degenerate bootstrap does not bound unseen events. SNR 0 denotes all strengths.

The initial A ≥ 11.5 cut bounds omitted harmonic scores by 15.525. A few resampled floors reach below that bound. The locked gate is retained throughout. For a sensitivity bound, lowering the gate could add only scores up to 15.525, hence raise an affected matched threshold at most to that value. Count all currently retained scores above that worst threshold for the lower bound. For the upper bound also count every previously screened injection whose R exceeds the original resampled floor. [Boundary audit](boundary.py) and [confirmation calculation](validation.py) report the best and worst one-sided bounds. Neither assumes that the omitted candidates pass later cuts.

## Confirmation bookkeeping

The first confirmation invocation imported a function called run over the module alias of the same name. The six confirmation files were scored correctly for ordinary injections, shifts and coincident noise. The label selector still used the earlier data list, so no additional overlap injections were generated. [The repair](extra_overlaps.py) explicitly sets the module's file list inside a scoped context, generates the correct label subset, regenerates all ordinary injections and verifies every field against the originally stored rows before saving the extra trials. [Verification record](results/overlap_check.json). The frozen driver is retained for audit. The reproduction sequence includes this correction before any confirmation statistics are computed.

## Reproduction

The bundle includes raw scores, a label subset, evaluation scripts, figures and the previous research. Check the original manifest before regenerating outputs. Use Python 3.12 and the [pinned packages](../followup/requirements.txt). For offline checks, run these commands from the project root once dependencies are installed.

```sh
shasum -c POWER.sha256
uv venv --python 3.12 .venv
uv pip install -r followup/requirements.txt
.venv/bin/python power/check.py -v
.venv/bin/python power/figures.py
```

The following commands recompute statistical tables from archived scores without raw strain. Run on a copy if preserving file hashes.

```sh
.venv/bin/python power/report.py
.venv/bin/python power/safety.py
.venv/bin/python power/boundary.py
.venv/bin/python power/validation.py
```

To reconstruct the searches use a clean extraction with curl, several GB of disk and network access. The earlier downloaded files provide designated calibration and development windows. Earlier result tables and code stay in place as inputs. Move the packaged power results aside because the locks prevent overwriting a completed calibration.

```sh
mv power/results power/archived-results
mkdir power/results
.venv/bin/python followup/fetch.py
.venv/bin/python robust/data.py
.venv/bin/python power/fetch_more.py
.venv/bin/python power/extra_pairs.py
.venv/bin/python power/experiment.py target
.venv/bin/python power/experiment.py cal
shasum -a 256 power/experiment.py power/fetch_more.py power/ranking.py power/probe.py power/PLAN.md power/mergers.json power/rich.json power/results/lock.json > power/results/pretest.sha256
.venv/bin/python power/experiment.py mergers
.venv/bin/python power/experiment.py rich
.venv/bin/python power/confirm_soft.py
.venv/bin/python power/extra_overlaps.py
.venv/bin/python power/report.py
.venv/bin/python power/safety.py
.venv/bin/python power/boundary.py
.venv/bin/python power/validation.py
.venv/bin/python power/peaks.py
.venv/bin/python power/figures.py
.venv/bin/python power/check.py -v
```

Numerical backend differences and compression timestamps can change digests on rerun. No input downloaded from GWOSC or Gravity Spy is required for archived score verification. Gravity Spy rows with the same integer second can repeat. The summary counts deduplicate them. The optional [probe](probe.py) and [low-frequency check](lowband.py) are development diagnostics and supply no new evaluation scores.

This research uses public data from the Gravitational Wave Open Science Center, a service of the LIGO Laboratory, the LIGO Scientific Collaboration, the Virgo Collaboration and KAGRA, and public Gravity Spy classifications. The interpretations are those of this study.

For an additional descriptive check, run `.venv/bin/python power/unshifted.py`. It selects the floor anew from unshifted background after excluding known mergers, allowing exactly the integer part of the unshifted seconds divided by 600 to pass. This deliberately reuses the unshifted data and cannot validate the transferred rate. The [result](results/unshifted.csv) checks whether the comparison depends on using slides to match counts.
