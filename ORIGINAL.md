# Vacuum collapse pilot and Codex handoff

Start with vacuum-pilot.png. These are independent tests. Neither plane model produces a detector waveform. We did not reproduce the global collapse of [Family 390](https://github.com/openai/math/blob/main/CONTENTS.md#family-390), demonstrate a naked singularity, measure its exponent or establish its astrophysical prevalence.

## Reproduce

Use Python 3.12 with NumPy, JAX (tested 0.11.2 CPU) and Matplotlib. From the extracted root run

    cd vacuum
    python experiment.py
    MPLBACKEND=Agg python view.py

The two large grid archives are regenerated locally (~110 MB total). run.txt contains the original convergence record. The time evolution uses JAX scan/JIT with no backend hardcoding. The curvature postprocessing and plotting run on the host. Verify x64 availability, precision and the benchmark before changing devices. TPU and GPU have not been tested. The plotting code also consumes the packaged strain trace. See the three data subdirectories for sources and reproduction instructions. The archive omits third-party raw detector data. No cloud compute was allocated.

## Physics checks

1. A vacuum Brinkmann plane wave has trace-free tidal matrix diag(1,-1) w cos(wu). We evolve two signed Jacobi separations from unit displacement and zero velocity by RK4. Factoring out the leading fast correction ±cos(wu)/w with the opposite sign to the forcing gives the averaged equation X'' = -X/2, since the mean of cos² is 1/2. This predicts a focus at pi/sqrt(2). From w=8 to 128 the maximum separation error on [0,4] drops from 0.281 to 0.01575. The signed solution continues through zero. A caustic alone is no curvature singularity. This is a local analogue of Paper III. Scalar polynomial curvature invariants vanish for these individual plane waves.

2. Two linearly polarized plane waves collide in ds² = -2 exp(-M) du dv + R[exp(V) dx² + exp(-V) dy²]. Incoming V is a smooth windowed sinusoid of support 0 to 0.65 (numerical envelope underflows to zero outside). On each edge M=0 and r''=-r V'²/4, r(0)=1, r'(0)=0. R=r(u)²+r(v)²-1. The midpoint characteristic scheme integrates

       2 R V_uv = -R_u V_v - R_v V_u
       2 M_uv = V_u V_v - R_u R_v/R²

   Test against the [Khan–Penrose solution, Eq. 3](https://doi.org/10.1088/2399-6528/aaaa7f) within u,v in [0,.66]. Across 160,320,640,1280 intervals the maximum V error falls from 9.98e-5 to 1.56e-6. For smooth packets we choose amplitude by bisection to leave R=0.05 at (1,1). This endpoint is imposed, never evidence for a critical threshold. At (0.95,0.95) same-sign K estimates are 1000.88, 997.87, 997.12, 996.93. Independent finite-difference null constraint residuals on the interior R>0.25 decrease from 0.629 to 0.0104. K uses the warped-product Riemann contraction, with larger discretization error near edges. The bright centre of the map is overlap, the upper right is late focusing. Opposite signs and small amplitude variations are logged. Plane symmetry excludes asymptotic flatness and these computations terminate before R=0. No causal visibility inference follows.

## Experimental tracks

- strain/ contains the actual two-detector GW150914 JAX pilot. The coincident log-template score strongly responds to an ordinary merger. The 25 s background is much too short for significance. The injection is a software check.
- candidates/ independently measures approximately geometric spacings from a digitized published figure of the same event. This uses the same physical observation, so do not combine it as independent evidence.
- bursts/ tabulates published O4a results and Rust calculations. No O4 strain search was performed. The benchmark sensitivities do not transfer to new templates without injections.

## Next Codex session

Keep JAX for physics and detector arrays and Rust for general utilities. Use available CPU first. When a GPU is needed use the Colab CLI per user preference, check account and resource availability, release capacity after the run. Keep artifacts and machine-readable checks.

1. Reproduce both convergence runs. Extend optics to rotated polarization and smooth finite pulses. Test displacement convergence through caustics and integrated squared shear away from them. Compare Paper III's exact hypotheses before claiming replication. Verify K independently by a full metric contraction. Avoid fitting Paper V's exponent to plane data.
2. Read Papers III–V and extract the attainable finite-echo initial data, symmetries and scale separation. Assess whether one echo fits a converged mesh. For the actual asymptotically flat mechanism a separate Einstein evolution with outgoing radiation extraction is needed. Compare local curvature against Bondi news and retarded time. Stop if the incoming hierarchy is unresolved. A prescribed log chirp cannot answer this transport question.
3. Before any blind search, add a binary waveform comparator and test subtraction on the same event. Run multiple mergers and glitches, use independent time slides and signal injections over SNR, phase, taper, bandwidth and sky location. Estimate efficiency at fixed false-alarm rate. Freeze cuts before a held-out O4 segment. Fit only finite bursts unless the envelope yields finite radiated energy. Keep any result conditional on the waveform family.
