# Can we reject GW190706_222641 and keep log chirps?

**Yes in the original setup, with an important sensitivity to the noise estimate.** The 390-template bank with an extra requirement on power across both detectors rejected the target and retained all 3,907 standard log chirps that the prior search recovered in independent strain. The same test with a direct substitution of all 390 shapes lost 442 logs and gained seven. The cautious rule preserved sensitivity by allowing more high-mass binaries through.

[Timing simulations](CLOCKS.md) · [Evaluation plan](PLAN.md) · [Methods and rerun](METHODS.md) · [External reviews](reviews/README.md) · [Results](results/)

## What fixed the target

The [GWOSC entry for GW190706_222641](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190706_222641/) gives a median source mass of 112.6 solar masses and redshift 0.60. Multiplying the medians gives a rough detector-frame mass of 180 solar masses. The original grid ended at 105.

| Fit to the original event window | Best weaker-site power |
|---|---:|
| Unchanged log bank | 56.61 |
| Original binary grid, 30 shapes | 47.04 |
| Extend only the mass grid to 260 solar masses, 78 shapes | 62.47 |
| Extend mass, mass ratio and spin, 390 shapes | 63.57 |

Extending just the mass range reverses the ranking. The full grid's best new template has total detector mass 150 solar masses, mass ratio 0.3 and common aligned spin 0.35. This is a grid winner, unsuitable as a source-parameter estimate.

The **guarded** search starts with the prior acceptance rule. A new template vetoes a log candidate only if it beats the log at the weaker site and its summed power exceeds the best summed log power by more than 11.77. At the target the difference was 133.29 − 114.14 = **19.15**. I chose this safeguard after seeing the target. It is a design check, excluded from all validation counts.

**Robustness matters.** The original noise estimate yielded a rejection for both a centered window and the ordinary one-second search grid. Using eight nearby 64-second noise estimates and both time grids, the guarded rule rejected the target in **7 of 16** replays, including both nominal ones. The mass-only and direct expansions rejected it in all 16. These are repeated analyses of one event. Anyone needing robust rejection of this particular merger should weigh the mass-only option against its measured loss of log sensitivity.

[Target scores](results/target.csv) · [Noise and alignment checks](results/target_check.csv) · [Binary templates](results/bank.csv)

## First comparison with frozen thresholds

I used six previously unscored pairs of [Hanford and Livingston O3a files](https://gwosc.org/O3/O3a/), selected to cover both high- and low-mass catalog mergers. They contribute 18,840 unshifted tile-seconds (5.23 hours) after cuts. I injected each signal family into the same 4,710 noise placements. All four searches were calibrated on the same earlier dates for 6 false one-second tiles per hour, then applied unchanged.

| Method | Shifted noise per hour | Unshifted noise per hour | Logs recovered | Light binaries called log | Heavy binaries called log | Catalog mergers called log |
|---|---:|---:|---:|---:|---:|---:|
| Original 30 | 4.39 | 5.16 | 3,907 | 182 | 2,717 | 4/6 |
| Mass only 78 | 4.13 | 5.16 | 3,843 | 166 | 145 | 1/6 |
| Direct 390 | 4.93 | 5.16 | 3,472 | 79 | 83 | 0/6 |
| Guarded 390 | 4.36 | 5.16 | 3,907 | 156 | 614 | 0/6 |

The difference between 4.39 and 4.36 per hour is one shifted tile (148 versus 147 in 121,272 seconds). The unshifted counts were 27 each. The effective exposure from shifts reuses the same physical data and cannot establish rare-event significance. Each binary column has 4,710 injections. The two detector-frame total mass ranges are 35–100 and 105–260 solar masses.

The original and guarded searches both recovered **974/1,536 at SNR 8, 1,376/1,553 at 12 and 1,557/1,621 at 20**. These were the same individual trials. No lost or gained standard log chirps appeared in any file. The calibration sample itself did have a loss of one recovered log under the guard.

A separate stress test randomized arrival time throughout the entire second. The guard retained **3,891 of the original 3,892** recoveries. One SNR 12 injection ended 0.58 ms before a tile boundary. The adjacent tile passed both searches. The primary metric counts that trial as lost, because it tests the assigned tile only. The observed loss was 0.021 percentage points over 4,710 placements. The one-sided 95th percentile from the file bootstrap was 0.056 points, below the 1-point practical margin selected in the plan.

**No measured loss in a sample cannot prove zero loss.** The standard log bootstrap is degenerate because every paired decision agreed. Under a hypothetical independent identical loss probability, zero in 3,907 recoveries would give a one-sided 95% upper limit of 0.077% per recovery. Shared detector conditions and only six files make that a scale estimate. Neither calculation gives a population guarantee.

## Exact rate matching as a secondary comparison

I also set the four log floors retrospectively on the fresh time slides to admit exactly 202 tiles each, or 5.996 per hour. This isolates the sensitivity trade-off at the same measured slide rate. The frozen comparison above remains the out-of-sample test.

| Matched rate | Logs recovered | Heavy binaries called log | Lost / gained logs vs. original |
|---|---:|---:|---:|
| Original 30 | 3,918 (83.18%) | 2,731 (57.98%) | — |
| Mass only 78 | 3,855 (81.85%) | 151 (3.21%) | 66 / 3 |
| Direct 390 | 3,473 (73.74%) | 84 (1.78%) | 448 / 3 |
| Guarded 390 | 3,918 (83.18%) | 624 (13.25%) | 0 / 0 |

![Log and heavy binary recovery at equal slide rates](results/comparison.png)

The guarded rule reduced the fraction of heavy binaries labeled log by 44.73 percentage points (paired file bootstrap 95% interval 43.19–47.09). Even with over 13% still passing, it preserved far more log chirps than the direct expansion. The direct expansion lost 9.45 points of log recovery (8.86–9.99). The rates are conditional on these templates and injection distributions.

[Figure PDF](results/comparison.pdf) · [Counts, intervals and SNR strata](results/trials.csv) · [Rates](results/rates.csv) · [Per file](results/by_file.csv) · [Individual changed decisions](results/log_changes.csv) · [Boundary replay](results/edge.csv)

## Real-event and glitch checks

The old search labeled GW190519_153544, GW190521, GW190602_175927 and GW190707_093326 as log chirps. The guarded expansion rejected all four and retained both existing rejections (GW190728_064510 and GW190924_021846). All are drawn from the [GWTC-2.1 confident catalog](https://gwosc.org/GWTC-2.1/). Six selected mergers are too few to estimate a population error rate.

Of 90 distinct retained seconds with high-confidence [Gravity Spy labels](https://zenodo.org/records/5649212), both the old and guarded methods passed the same five. They contained two Koi Fish, two Tomte and one Fast Scattering label. A shared second is an association, with no proof the labeled glitch produced the maximum. The guard does not solve the glitch problem.

[Merger decisions](results/events.csv) · [Glitch associations](results/glitches.csv) · [Mass and chirp subgroups](results/subgroups.csv)

**Recommendation.** Keep the guarded rule when preserving log recovery is the priority. Use the mass-only expansion as a second check on disputed candidates. The strong dependence of the guarded decision on the noise estimate justifies testing several noise estimates on more independent dates before treating a veto as definitive.
