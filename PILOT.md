# Vacuum wave focusing and merger controls

**New results** · [Independent O3a validation with real glitches](followup/README.md) · [Paper III ray and beam simulations](followup/NUMERICS.md) · [External reviews](reviews/README.md) · [Reproduction steps](followup/METHODS.md)

## Earlier O1/O2 pilot

[Original pilot](ORIGINAL.md) · [Numerical methods](METHODS.md) · [Can we simulate one echo?](FAMILY390.md) · [Run products](results/)

**A binary fit can remove most of a log chirp.** On GW150914, subtracting a fitted binary waveform lowered the peak log-chirp score from 12.11 to 3.48. Fitting the same template removed **89.5% of the noise-weighted power** of a synthetic log chirp with the winning parameters, even in the absence of noise. A falling score alone cannot identify the source.

The detector test and the vacuum simulations answer different questions. Neither plane geometry gives a waveform at infinity. There is no detection claim, false-alarm rate, collapse exponent measurement or O4 strain search here.

## What changed in the strain study

I ran the original 30-template test on three pairs of 32 s Hanford and Livingston records from the [GWOSC tutorial](https://github.com/gwosc-tutorial/LOSC_Event_tutorial/tree/557a873b7306836faea1a321f1cd9d12745e9692). For each event I fitted the two polarizations of its supplied binary waveform and rescanned with the original noise weights and normalization held fixed.

| Known event | Original peak | Residual at original peak time | Highest residual in that second | Original off-source maximum |
|---|---:|---:|---:|---:|
| GW150914 | 12.11 | 1.55 | 3.48 | 3.85 |
| GW151226 | 4.46 | 2.21 | 4.26 | 3.77 |
| GW170104 | 7.41 | 2.02 | 3.36 | 4.40 |

GW151226 illustrates why the two residual columns matter. Its original maximum at 16.687 s shrank, but a different peak at 16.778 s survived. There are only 25 off-source seconds per event. These maxima have no calibrated significance.

![GW150914 coincidence score before and after subtraction, and fraction of synthetic power removed](results/detector.png)

**Does fitting below 100 Hz predict the higher band?** For GW150914 the 100–400 Hz score fell from 10.10 to 3.07. I also measured whether the low-band prediction reduced weighted high-band residual power. At the power of the GW150914 binary fit, this happened in 75 of 80 binary trials and 30 of 80 log-chirp trials. These are paired placements and phases in one reused record. The result motivates testing prediction on independent data, while the overlap rules out treating a positive change as a reliable classifier.

[Event results](results/binary.csv) · [Injection controls](results/injections.csv) · [Placement and phase tests](results/placement_summary.csv) · [Detector figure PDF](results/detector.pdf)

## What changed in the physics study

I launched a point-source beam through a finite wave with rotating polarization. As the dimensionless angular frequency rose from 16 to 512, the maximum displacement error against the averaged solution fell from **0.291 to 0.00425**, including the focus. On intervals away from the focus and the source, the largest error in local averages of squared shear fell from 0.461 to 0.0787. An independent adaptive solver distinguished the two crossings at 4.47888486 and 4.47888748, close to the averaged value 4.47893735.

In the collision study I built the full metric and contracted the Riemann tensor at 361 locations on each of four grids. At (0.95, 0.95) the full and original curvature calculations extrapolate to **996.86787 and 996.86783** for same-sign packets. Both use the same evolved fields. The check tests the curvature calculation independently of the original formula.

![Signed displacement through a focus and mesh convergence of the two curvature calculations](results/physics.png)

[Pulse results](results/pulse.csv) · [Crossing check](results/roots.json) · [Curvature results](results/curvature.csv) · [Physics figure PDF](results/physics.pdf)

**The full collapse calculation remains open.** The scale ordering in [Paper V, §9.3](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/paper.pdf) defeats a direct uniform grid even under a very weak separation assumption. The [feasibility note](FAMILY390.md) gives the arithmetic, required initial data and missing radiation measurement.

## Reproduce

The original JAX vacuum log, strain pilot output and both Rust summaries matched byte for byte on an Apple silicon CPU with Python 3.12.7 and JAX 0.11.2 in 64-bit mode. The nine checks in [check.py](check.py) run against the saved results without network access or detector files.

```sh
uv venv --python 3.12 .venv
uv pip install -r requirements.txt
.venv/bin/python check.py
```

To regenerate everything above, use a stable Rust compiler and run the following command. The first run retrieves nine public HDF5 files into `.inputs/` and checks their [SHA-256 hashes](strain/inputs.sha256). Omit `--download` with that cache present.

```sh
.venv/bin/python reproduce.py --download
```

For physics alone, run `vacuum/experiment.py` from its own directory, then run `vacuum/pulse.py`, `vacuum/roots.py` and `vacuum/curvature.py` with the same interpreter. The two compressed grids occupy about 110 MB. The distribution includes the results and scripts, omitting the virtual environment, raw data, grids and third-party papers. All new plots can be rebuilt from the included CSVs with `.venv/bin/python figure.py`.
