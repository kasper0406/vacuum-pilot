# Can we resolve one echo?

**A direct uniform-grid evolution of the published construction is out of reach here.** Two things would have to change to run it. We would need actual constraint-satisfying initial fields, and a way to evolve their separated scales without sampling every carrier oscillation on a global grid.

This assessment uses the indicated sections of the 30 December 2026 manuscripts. The [file digests](results/papers.sha256) identify the copies consulted. It does not assess the proofs.

## What the plane test covers

[Paper III, Theorem A and equation (1.2), pp. 1–2](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/paper.pdf) starts from a smooth Einstein–massless-Vlasov solution on a finite slab with closed, connected, oriented spatial slices, zero cosmological constant and compact momentum support separated from zero. It describes a sequence of vacuum metrics, parallel frames, conjugate-point multiplicity and local shear averages away from singular displacement maps.

Our rotating plane wave specifies a tidal matrix along a ray. It tests point-source displacements, two nearby zeros and shear averaging. It supplies neither that matter background nor the prescribed sequence of four-metrics. We tested one window exponent and a finite frequency range. The conjugate points here also differ from the distinguished ray in Theorem B.

## Initial data and symmetries

[Paper IV, §1.1 and Theorem A](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/paper.pdf) uses overlapping interior and exterior regions with three-ball sections and opposite directions of echo comparison. Its linear stability statement fixes the incoming profile and frame rates in the interior, and inflow in the exterior.

[Paper V, §§3.3–4.6, Theorem 3.1 and Proposition 4.5](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/paper.pdf) describes the free evolution. For a finite interval one would start at an echo time with a spatial metric h and second fundamental form k on the entire ball including its collar. At zero cosmological constant they must obey

    R(h) + (tr_h k)² − |k|²_h = 0
    div_h(k − (tr_h k)h) = 0.

The local theorem requires proximity to a particular model in H^J × H^(J−1). For visibility one also needs the asymptotically flat extension and separate global control. An existence neighborhood gives no sampled pair (h, k) for this solver. The echo symmetry belongs to the limiting geometry. The reference data in Proposition 4.5 have no nonzero Killing initial data. Imposing plane symmetry loses essential spatial structure. Truncating a prescribed train of identical incoming pulses would also bypass the regeneration of incoming radiation.

## A deliberately permissive grid estimate

[Paper V, §§9, 9.3 and 13.2, pp. 70, 75–76, 101–102](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/paper.pdf) uses K for carrier frequency. Denote it by F here to distinguish it from the curvature scalar. The main and probe frequencies scale as F^p and F^q. The exponents obey q ≪ p ≪ m ≪ χ ≪ ε₀ ≤ 10⁻⁸. A propagated width scales as F^(−a), with a still smaller. The full period grows as D_B log F up to a bounded correction. The construction takes F large before studying evolution at fixed F.

As an illustrative numerical requirement, ask only that F^p reach 2 in the rescaled units. Even relaxing the hierarchy to p ≤ 10⁻⁸ gives

    log₂ F ≥ 1/p ≥ 100,000,000
    log₁₀ F ≥ 30,102,999.56.

Sampling a unit interval at a fixed number of points per carrier cycle already costs order F samples in one dimension. The factor 2 is my test of separation. It is not a theorem constant or a lower bound for all possible collapse mechanisms. Conversely even F = 10¹² would give F^p ≤ 1.000000277. Reducing the echo count to one does not remove this within-echo scale ratio. No direct three-dimensional run was attempted.

## What a successful transport test would measure

[Paper V, Theorems A and B, pp. 2–4](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/paper.pdf) relates curvature to an emitter clock and gives causal access to infinity. A visibility statement alone supplies no strain amplitude, phase or polarization. A numerical test would first check constraint residuals and convergence of one rescaled return for a specified model. It would then trace outgoing null characteristics, match proper or affine time to Bondi retarded time by direction, and extract the two components of Bondi news at null infinity. The plane grids supply none of these global observables.
