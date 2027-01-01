# Independent check of the count above 19

In 48 O3b file pairs the number of unshifted seconds above 19 was 34, versus 19.11 on average with 45 shifts. This threshold was chosen after seeing the counts. The [scan](results/count_scan.csv) is exploratory.

For a separate test, take 48 further file pairs using the same quality and availability rules, eight in each of six time intervals, with seed 390202715. Exclude all primary strain pairs and both catalog follow-up pairs. The Gravity Spy catalog screen covers O3b, so the independence here refers to direct strain and template scores.

Use the same 174 shapes, 390 binary controls, pooled noise, vetoes and 45 shifts as the [primary strain search](PLAN.md). Count all seconds with final score strictly above **19**, without any label, direction, timing stability or additional quality selection. Use the full fixed sample. No interim stopping.

The single replication statistic is the unshifted count compared to each of 45 equal-exposure shifted counts. Report the difference per hour and (1 + number of shifts at least as high)/46. Call the count excess replicated only for a positive difference and rank fraction ≤ 0.05. This is a descriptive criterion given the shared recordings and possible correlated disturbances. It cannot establish an astronomical origin.

Report the maximum score, its shifted rank and counts at the storage floor and above 25 for context. Leave the primary sample's exposure, injection results and rate limits unchanged. No further threshold scan on this sample.
