# Can the search reject mergers and glitches without losing chirps?

**The soft veto recovered more chirps overall and rejected far more binaries on fresh data. It still lost individual chirps.** It rejected GW190805_211137 in every replay. The evidence for fewer real glitch triggers is promising but limited by small unshifted counts. Log recovery dropped when signals were injected directly on glitches.

I recommend the **soft veto** as the next research baseline. It retains the earlier pooled noise estimate and 390-template binary comparison. The new search uses 30 original logs plus 72 power-law shapes. It rewards a common signal in both detectors, checks its frequency content and compares it with plausible binary fits. A qualifying binary that wins on summed power vetoes the candidate. A near tie or glitch warning halves the score once, allowing a sufficiently strong candidate to survive. The original hard version discarded all flagged candidates.

[Methods and reproduction](METHODS.md) · [Initial plan](PLAN.md) · [Confirmation plan](CONFIRM.md) · [External method reviews](reviews/README.md) · [Previous search](../robust/README.md)

## The independent answer

I used 18 new pairs of public [O3a Hanford and Livingston strain files](https://gwosc.org/O3/O3a/). The first six contained catalog mergers. A second six were chosen for many labeled glitches. After observing the cost of the hard veto I froze the soft rule and tested it on **six more file pairs** drawn across O3a. Only that third sample provides independent confirmation of the soft rule. Each sample has its own background. The reference is the previous pooled search with 30 logs plus 36 analytic approximations of the numerical clocks.

In the confirmation comparison each search admitted **246 of 147,600 shifted seconds**, exactly six per hour. This retrospective rate match keeps the number of measured shifted false alarms equal. Each injection family used 2,236 identical noise placements. The changes and 95% intervals below compare soft with previous, in percentage points.

| Injected signal | Previous | Hard veto | Soft veto | Soft change and 95% interval |
|---|---:|---:|---:|---:|
| Log chirps recovered | 1,924 (86.05%) | 1,898 | **1,948 (87.12%)** | +1.07 [0.27, 2.44] |
| Power laws recovered | 1,945 (86.99%) | 1,971 | **2,003 (89.58%)** | +2.59 [0.91, 4.34] |
| Simulated clock sweeps recovered | 1,942 (86.85%) | 1,956 | **1,993 (89.13%)** | +2.28 [1.33, 3.34] |
| Lighter binaries passing | 97 (4.34%) | 11 | **16 (0.72%)** | −3.62 [−4.05, −3.22] |
| Heavier binaries passing | 230 (10.29%) | 16 | **22 (0.98%)** | −9.30 [−9.99, −8.51] |

The binary rows are classification errors on simulated mergers, measured separately from noise false alarms. The clock rows are synthetic sweeps derived from a prescribed phase in a spherical matter model. They provide no evidence for radiation from vacuum collapse.

![Changes in sensitivity and binary leakage for both vetoes in the three samples](results/recovery.png)

[Figure PDF](results/recovery.pdf) · [Confirmation recoveries](results/validation_extra_sensitivity.csv) · [Paired changes](results/validation_extra_changes.csv) · [Individual changed decisions](results/validation_extra_discordant.csv)

### What “without losing chirps” means here

The soft search lost 44 previously recovered logs and gained 68. For the power laws it lost 34 and gained 92. For the numerical sweeps it lost 37 and gained 88. Of those losses, 36, 32 and 32 respectively occurred at nominal SNR 8. At SNR 20 every previously recovered chirp in the regular confirmation trials remained recovered. These finite samples cannot establish a zero population loss rate.

The soft rule met the planned one-percentage-point **net** loss margin for all three families on the confirmation sample at both fixed and matched thresholds. The hard veto fell short for logs. Intervals use a paired bootstrap over six file pairs, conditioning on the calibration dates. The [screening bound](results/validation_extra_boundary.csv) confirms the minimum-power gate cannot change the margin conclusion for the soft rule.

### What transferred at the original thresholds

The comparison above uses fresh slides to equalize the measured rate. Thresholds set in advance on three earlier dates also improved sensitivity, but their measured background rates differed.

| Confirmation measure | Previous | Soft veto |
|---|---:|---:|
| Shifted noise per hour, frozen | 5.37 | 4.68 |
| Unshifted noise per hour, frozen | 6.64 | 5.97 |
| Logs recovered, frozen | 1,921 | 1,948 |
| Power laws recovered, frozen | 1,940 | 2,003 |
| Simulated sweeps recovered, frozen | 1,940 | 1,992 |
| Lighter / heavier binary errors, frozen | 96 / 227 | 15 / 21 |
| Unshifted noise per hour, matched on slides | 8.13 | 8.29 |

The original cuts undershot the intended shifted rate. At equal shifted counts the unshifted counts were 49 and 50 in 21,700 seconds. Therefore the search has not established a lower total coincident noise rate. A separate [retrospective match on unshifted noise itself](results/unshifted.csv) allowed 36 passes each (5.97/h). The soft rule recovered 1,948 logs versus 1,916 and passed 21 heavy binaries versus 225. This last comparison uses the unshifted data to set the cuts. It cannot certify future performance.

[All rate estimates](results/validation_extra_rates.csv) · [Calibration record](results/confirmation.json) · [By file](results/validation_extra_dates.csv) · [By chirp and response properties](results/validation_extra_subgroups.csv)

## GW190805_211137 and the other mergers

[GW190805_211137](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190805_211137/) survived the old search in all 38 replays. In the new bank the strongest summed chirp and qualifying binary powers in the centered pooled window are 55.32 and 55.21. Simply requiring a binary win rejected 22/38 replays. The near-tie flag treated the close match as ambiguous. The soft rule's highest replay score was 13.37, below both its calibrated and matched floors.

**Both new vetoes rejected all 38 replays of each of GW190805_211137 and GW190706_222641.** Each set comprises two time alignments and 19 estimates of detector noise. These two events informed the design. Replays test stability on the same event.

The six new [catalog events](https://gwosc.org/GWTC-2.1/) were GW190413_052954, GW190426_190642, GW190513_205428, GW190527_092055, GW190719_215514 and GW190917_114630. The hard veto rejected all six in their nominal windows and across 228 replays. The previous search passed the first in its nominal window and two replays of the second. The later soft rule also rejected every replay. These events independently test the hard rule only. Six selected events cannot establish a general astrophysical rejection rate.

[Event decisions](results/validation_mergers_events.csv) · [Initial alternatives](results/mergers_events.csv) · [Target scores](results/target_events.csv.gz) · [Fresh event scores](results/mergers_events.csv.gz)

## The harder problem is real glitches

The table shows unshifted seconds containing high-confidence [Gravity Spy labels](https://zenodo.org/records/5649212), with shifted noise counts matched separately in each sample. A passing second merely overlaps a label.

| Sample | Labeled seconds | Previous passes | Hard passes | Soft passes |
|---|---:|---:|---:|---:|
| Merger dates | 75 | 2 | 0 | 0 |
| Glitch-heavy dates | 665 | 5 | 2 | 2 |
| Fresh confirmation | 126 | 4 | 1 | 1 |

In confirmation the four old passing seconds were removed and one different second passed. The paired change in the labeled pass fraction was −2.38 percentage points, with 95% interval −9.09 to +1.63. This interval includes zero. The surviving Tomte-associated endpoint was 41 ms from the label. On the enriched sample both surviving seconds contained Livingston Fast Scattering labels, with endpoint offsets of +10 and −31 ms. Some removed triggers were hundreds of milliseconds away. In an exploratory ±50 ms check using the fitted endpoint and deduplicated label seconds, the three samples together had three close associations for the previous search and three for the soft rule. The endpoint convention differs by template. This timing check illustrates why counting entire seconds can overstate physical glitch rejection.

The time slides give a different diagnostic. On enriched dates the number of passing shifted pairs containing a relevant label fell from 43 to 13 of 4,079. Grouping by distinct labeled detector-second, the number producing any passing slide fell from 34 to 13 of 664. In confirmation the corresponding shifted count went from 26 to 3 of 854 and distinct parents from 20 to 3 of 126. Shifted pairs reuse glitches and are correlated. They do not multiply the number of real glitches observed.

[Confirmation label associations](results/validation_extra_glitches.csv) · [Paired background changes](results/validation_extra_background_changes.csv) · [Enriched parent counts](results/validation_rich_parents.csv) · [Merger-date offsets](results/mergers_peaks.csv) · [Enriched offsets](results/rich_peaks.csv) · [Confirmation offsets](results/extra_peaks.csv)

### Signals overlapping glitches

![Surviving labeled noise and retained chirps injected on the same glitches](results/glitches.png)

I placed synthetic chirps at the label times, then repeated each identical injection in a nearby unlabeled control tile. The hard veto removed many of those true signals. The soft veto recovered most of them.

| Confirmation, 126 paired placements | Previous on glitch | Hard on glitch | Soft on glitch | Previous control | Soft control |
|---|---:|---:|---:|---:|---:|
| Log | 108 | 85 | 105 | 115 | 112 |
| Power law | 104 | 83 | 108 | 110 | 114 |
| Simulated clock | 113 | 86 | 113 | 111 | 116 |

Seven previous log recoveries disappeared and four new ones appeared on the glitches. The net change was −2.38 points (95% interval −6.25 to −0.89). The local control showed the same three-count net drop. This does not isolate a glitch-specific loss. After excluding all pairs that triggered before injection, 121 remained, with 103 versus 101 log passes on glitches. **The one-point protection criterion did not hold across overlapping signals.**

The initial confirmation driver omitted the extra overlap trials because its label file list was misdirected. The corrected replay added 756 on-glitch and control rows. Every field of the 11,180 ordinary rows reproduced exactly, as checked in the [repair record](results/overlap_check.json). Search rules and thresholds stayed frozen.

[Figure PDF](results/glitches.pdf) · [Before-injection checks](results/validation_extra_control.csv) · [Overlap vs local controls](results/validation_extra_overlap.csv) · [Enriched comparisons](results/validation_rich_changes.csv)

## Why the soft rule is preferable

The original hard veto lost 88 logs and gained 84 in the first six files at equal shifted counts. Of the 88 losses, 70 came from the ambiguity flag alone, 15 from the glitch flags alone and one from both. The wider bank and scoring change recovered additional signals, disguising much of that cost in the net count. The one-sided upper net loss was 1.007 points, narrowly outside the tolerance. The [initial ablations](results/mergers_changes.csv) and [loss attribution](results/mergers_attribution.csv) motivated testing the separate soft rule.

The soft rule trades a few more binary errors for substantially better chirp retention. It is the stronger choice for further testing. The most useful next experiment would measure recovery with glitch waveforms subtracted or explicitly modeled, using independent dates and a time-localized association criterion. The present procedure remains a research benchmark.

[External review record](reviews/README.md) · [Original lock](results/lock.json) · [Confirmation lock](results/confirmation.json) · [Search implementation](ranking.py) · [Soft rule](soft.py)
