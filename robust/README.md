# A more stable binary veto and a practical use for the simulated clocks

**Use the revised veto with a pooled noise estimate for the main search.** At the same measured time-slide rate, it cut heavy binaries passing as log chirps from 14.67% to 8.38%. Log recovery held steady overall, from 82.77% to 83.07%. It rejected GW190706_222641 in every planned replay. One of six other mergers still passed consistently.

**Use the numerical clocks to test sensitivity to other sweep shapes.** The 36 extra clock templates recovered 25 more simulated sweeps than 36 extra ordinary logs, but recovered 36 fewer ordinary logs. A simple power law reproduced almost all the clock bank's benefit on these dates. The simulations provide useful test waveforms. The spherical model cannot predict gravitational-wave strain.

[Waveform study and generator](WAVEFORMS.md) · [Methods and rerun](METHODS.md) · [Test plan](PLAN.md) · [External reviews](reviews/README.md) · [Previous round](../expanded/README.md)

![Recovery of injected chirps and fraction of binaries mislabeled at equal shifted background](results/recovery.png)

[Figure PDF](results/recovery.pdf) · [Recovery by strength](results/sensitivity.csv) · [Paired changes and intervals](results/differences.csv) · [Background rates](results/rates.csv)

## Two changes with different effects

The old veto inspected only the binary with the strongest result at the weaker detector. A second fit could win on total power and still beat the log chirp at both detectors. The new veto checks whether **any one** of the added binary fits satisfies both requirements. It keeps the 390 binary templates and the previous 11.77 summed-power margin. Separately, I replaced the single noise reference with the median spectrum from eight neighboring off-source blocks.

The measurement uses six newly scored [O3a Hanford–Livingston pairs](https://gwosc.org/O3/O3a/), with 2,304 paired placements per injection family. Each percentage below uses the same denominator. The two binary columns are errors.

### Matched time-slide rate

Each method admitted 234 of the same 140,456 shifted one-second trials, or 5.9976 per hour. This retrospective comparison isolates performance at equal measured shifted background. The independent test with locked thresholds follows below.

| Search | Log recovery | Simulated sweep recovery | Lighter binaries passing | Heavier binaries passing |
|---|---:|---:|---:|---:|
| Previous, one estimate | 1,907 (82.77%) | 1,870 (81.16%) | 83 (3.60%) | 338 (14.67%) |
| Revised, one estimate | 1,906 (82.73%) | 1,870 (81.16%) | 79 (3.43%) | 196 (8.51%) |
| Previous, pooled | 1,915 (83.12%) | 1,896 (82.29%) | 71 (3.08%) | 329 (14.28%) |
| **Revised, pooled** | **1,914 (83.07%)** | **1,896 (82.29%)** | **68 (2.95%)** | **193 (8.38%)** |
| Revised, pooled + 36 logs | 2,011 (87.28%) | 1,966 (85.33%) | 102 (4.43%) | 215 (9.33%) |
| Revised, pooled + 36 clocks | 1,975 (85.72%) | 1,991 (86.41%) | 101 (4.38%) | 201 (8.72%) |

Changing only the veto eliminated 142 heavy-binary errors and lost one ordinary log. Changing the veto and pooling together eliminated a net 145 heavy errors, a **6.29 percentage point reduction** (paired file bootstrap 95% interval 5.73–7.12). The net log change was +0.30 points (−0.17 to +0.78). The one-sided 95% upper limit on net loss was 0.087 points, within the planned one-point margin. Six dates give limited precision.

The revised, pooled search **lost 47 previously recovered logs and gained 54**. Thus it met the net sensitivity target without preserving every individual detection. One SNR 20 chirp with a = 3.527 at GPS 1249073795 accounted for the only loss from changing the veto at fixed PSD. Both enlarged chirp banks recovered it. A finer timing grid also reversed that particular veto in a separate diagnostic.

### Independent test with frozen thresholds

Calibration used 72,500 shifted seconds from three other dates, targeting six false tiles per hour. Floors were locked before scoring the six new pairs. There were 21,436 retained unshifted seconds, or 5.95 hours. Each entry below is a rate per hour or an injection count out of 2,304.

| Search | Shifted/h | Unshifted/h | Logs | Simulated | Lighter errors | Heavier errors |
|---|---:|---:|---:|---:|---:|---:|
| Previous, one estimate | 4.56 | 6.89 | 1,902 | 1,866 | 82 | 336 |
| Revised, one estimate | 4.56 | 6.89 | 1,901 | 1,866 | 78 | 195 |
| Previous, pooled | 4.84 | 6.05 | 1,911 | 1,890 | 70 | 327 |
| **Revised, pooled** | **4.84** | **6.05** | **1,910** | **1,890** | **67** | **191** |
| Revised, pooled + 36 logs | 5.00 | 6.05 | 2,005 | 1,962 | 102 | 214 |
| Revised, pooled + 36 clocks | 4.84 | 5.54 | 1,971 | 1,988 | 100 | 200 |

The revised pooled rule lost 48 logs and gained 56 at the frozen cuts. Net log recovery changed by +0.35 points (−0.17 to +0.87). Its one-sided upper net loss was 0.13 points. The held-out shifted rate of 4.84/h had a file bootstrap interval of 4.05–5.75/h, below 6/h. **The threshold did not transfer at exactly the intended rate.** Unshifted data yielded 36 passes, 6.05/h (3.50–9.75). With retrospective matching the unshifted rates were 8.06/h for the prior search and 7.05/h for the revised pooled search. Slides reuse noise, and the unshifted exposure is short. These numbers cannot establish a rare-event false-alarm rate.

[Rate by file](results/dates.csv) · [Subgroups](results/subgroups.csv) · [Trial scores](results/test_trials.csv.gz) · [Noise scores](results/test_noise.csv.gz)

## Which decisions survive changes in noise?

For [GW190706_222641](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190706_222641/) the previous rule rejected 7/16 single-reference replays and 0/22 pooled replays. The new veto rejected **38/38**, comprising two window placements for each of 19 PSD choices. Even the smallest qualified binary sum advantage was 15.84, above the 11.77 margin. The event informed the design, so these are repeated checks of one known case. Pooling alone would have made the old rule consistently wrong on this event.

In the planned fixed-strain subset, varying eight individual PSDs changed 8/48 log decisions with the old rule and 8/48 with the new one. Varying which reference was omitted from the revised pool changed 2/48. The analogous heavy-binary counts were 11, 6 and 0. The full pool recovered 35/48 logs, the leave-one-out range was 34–36, and the two disjoint pools gave 36 and 34. Losing one recovery in this small group changes its rate by 2.08 points. The one-point margin applies to overall net recovery, without guaranteeing that every noise perturbation stays within it.

**Additional disjoint-pool check.** I repeated all injections with two individual PSDs and two nonoverlapping groups of four PSDs, keeping the original thresholds and strain fixed. Each cell counts decisions that changed between the two estimates.

| Search and reference comparison | Logs | Simulated | Lighter binaries | Heavier binaries |
|---|---:|---:|---:|---:|
| Previous, individual pair | 144 | 142 | 61 | 190 |
| Revised, individual pair | 145 | 142 | 55 | 128 |
| Previous, disjoint pools | 74 | 89 | 37 | 103 |
| Revised, disjoint pools | 74 | 89 | 34 | 61 |
| Revised + clocks, disjoint pools | 68 | 67 | 47 | 67 |

Log decisions changed 6.25% versus 3.21% of the time, a 3.04-point reduction (2.65–3.39). Heavy-binary decisions changed 8.25% versus 2.65%. Pooling accounts for most of the stability gain on logs. The rule itself accounts for most of the improved rejection of heavy binaries. In a separate set of 16 scale and spectral tilt perturbations of the pool, the revised veto still rejected the design event in both placements throughout. Log recoveries ranged from 34 to 39 of 48.

[Planned variations](results/instability.csv) · [Each noise choice](results/variant_counts.csv) · [Disjoint comparison](results/halves_summary.csv) · [Perturbations](results/perturb_summary.csv)

## A merger the search still misses

All main methods rejected GW190413_134308, GW190701_203306, GW190731_140936, GW190803_022701 and GW190916_200658 in the centered checks. All accepted [GW190805_211137](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190805_211137/) as a chirp candidate in **every one of 38 replays**. The catalog reports a network matched-filter SNR of 8.1. Stable decisions can still be wrong.

In the centered pooled window the log minimum reached 18.98 and the best added binary minimum was 17.51. The largest binary sum was 55.21 versus 46.11 for logs, a gap of 9.10. Neither test favored a veto strongly enough. An exploratory 4,096-template binary extension reached only 18.28 on the weaker detector. At fourfold finer timing its 18.43 still trailed the log's 19.44. The failure survived increased grid density. This argues for testing more physical intersite constraints and binary models on new dates before relaxing the veto.

**Real glitches remain a problem.** Of 118 retained seconds with high-confidence [Gravity Spy labels](https://zenodo.org/records/5649212), four passed the previous rule and five passed the revised pooled search with fixed cuts. The latter were associated with Blip, Extremely Loud, Fast Scattering, Koi Fish and Blip Low Frequency. The clock extension passed four. At matched slide rates the counts were five, six and five. Association in one tile does not prove which transient caused the trigger.

[Event replays](results/event_decisions.csv) · [Failure analysis](results/diagnosis.csv) · [Glitch associations](results/glitches.csv)

## What the simulation adds

The clock extension gained 4.12 percentage points over the revised pooled search on independently solved, unbanked sweeps at matched rates. Against the equal-size log control its advantage was **1.09 points** (0.26–1.78), with 52 gains and 27 losses. Frozen thresholds gave +1.13 points (0.39–1.69). The largest frozen gain came at SNR 8, where the clock bank recovered 544/795 versus 525/795. On plain logs the extra logs won by 1.56 points at matched rates (0.65–2.60). The larger banks also passed more binaries than the 30-log revised pooled search.

An exploratory substitute using 36 power laws recovered **1,989 versus 1,991** simulated sweeps at the same measured rate. Its near agreement suggests that smooth deviations from a log chirp explain much of the gain. This limits claims about a distinctive physical signature. The [waveform study](WAVEFORMS.md) gives the formula, the assumptions and a [NumPy-only generator](power_bank.py).

**Practical choice.** Keep the revised pooled veto as the reference when binary rejection matters most. For dedicated sensitivity studies of clock-like sweeps, the analytic bank is a convenient substitute. For plain log chirps, denser log spacing performed best. Running several searches and accepting their union would require new joint false-alarm calibration.
