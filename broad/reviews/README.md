# External method critiques

Four Claude CLI reviews used generic scientific questions in safe mode with project tools disabled. The reviewer received no project files, numerical scores or strain. The replies discuss the design and interpretation. They cannot verify the implementation, replicate the results or establish significance.

- [Physical interpretation](interpretation.md) examined what a visibility result says about gravitational-wave radiation. The analysis separates numerical clock transport, assumed oscillations and the imposed strain families. The pulse-train tests probe intermittent emission.
- [Catalog selection and exposure](screen.md) examined using both a thresholded trigger list and a strain sample. The study treats strain as primary and keeps the two background calculations separate. No catalog exposure is used to infer rates.
- [Time direction](controls.md) examined reverse-template controls and source-clock assumptions. We report the two maxima separately and check the analytic time-reversal identity and numerical alignment at two sample rates. The comparison has no veto role. The source-clock study uses only the illustrative phase from the curvature formula.
- [Replication of an excess](counts.md) examined a frozen threshold on disjoint data. We keep the 45 shifted searches together when resampling file pairs and report the difference between samples directly. The count criterion and its treatment of ties are fixed in the [count plan](../COUNT_PLAN.md). No environmental or instrumental origin has been established.

The [analysis methods](../METHODS.md) record the actual decisions and assumptions. In particular, the rate calculation reserves separate error budgets for finite injection statistics and Poisson counts. Calibration uncertainty remains outside the limits.
