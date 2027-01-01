# GW150914 as a negative control

A known binary black hole chirp can show approximately geometric timing in a short measurement window. This is a counterexample to using that feature alone to identify a new source class.

The input comes from [LIGO/Virgo, The basic physics of the binary black hole merger GW150914, Fig. 3 on page 4](https://dcc.ligo.org/public/0126/P1600161/013/BBHBasicsANDPFullAuth.pdf#page=4). The collaboration plotted frequencies estimated from successive zero crossings of combined, aligned Hanford and Livingston strain. I manually read the horizontal coordinates of all twelve green markers on a 1191-pixel-wide page rendering, rounded to the nearest pixel. The program uses gaps between those plotted marker times as a timing proxy. It does not process raw strain or infer independent measurements at each site.

Run with a standard Rust compiler from this directory.

```sh
rustc gw150914_control.rs -o /tmp/gw150914_control
/tmp/gw150914_control
```

For successive gaps dᵢ, fit ln(dᵢ) = a + i ln(q) by ordinary least squares. The first and last five gaps are disjoint, with the middle gap excluded from that comparison. For an ideal log-periodic sinusoid, the same phase markers recur with a constant gap ratio. Consecutive zero crossings correspond to half cycles.

| Gaps | Fitted ratio | RMS log residual | ±0.5 pixel corner sensitivity |
|---|---:|---:|---:|
| First five | 0.913 | 0.109 | 0.903–0.923 |
| Last five | 0.769 | 0.063 | 0.743–0.794 |
| All eleven | 0.840 | 0.151 | 0.834–0.845 |

The final five gaps span roughly 18 ms, only about 2½ cycles. Results are descriptive. The corner calculation moves each marker independently by either −0.5 or +0.5 pixel and reruns the fit for every combination. This checks sensitivity to rounding only. It excludes detector noise, transcription beyond that tolerance, correlated timing errors and selection effects. No significance, event rate or strain bound follows.

A future test should fit early cycles and score held-out later cycles against binary templates and glitch models, calibrating the whole window search with background trials. [Cabero et al.](https://arxiv.org/abs/1901.05093) found roughly two short blip glitches per hour in O1/O2 LIGO data, a useful additional negative-control population. This pilot does not measure O4 glitches.
