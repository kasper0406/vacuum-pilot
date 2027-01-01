**Verdict:** I found no algebra or sign errors against your summary. The main defects are the secondary launch and unchecked shooting results. I derived this by hand; I haven't run the code or checked it against the paper.

**Verified**
- **Interior:** the `dn/(-k)` change of variables, turn ordering, `zm=v/zp`, multipliers, and both constraints, which follow from the ODEs.
- **Launch:** `q'=1-2ql-N`, and the R² absorbed into the weights.
- **Exterior:** `Pdot`, using J=N+L₊+J₋. The fourth variable is log(eʷR), so `+P` is correct. `m-` correctly gains a factor q in w.

**Fix first**
1. **Secondary insertion violates the constraint.** Outside, this should vanish (`hp`, `I` as in code):

   `G = q - 2(1-P)(P+ΣN-ΣI) - 2qΣ[hp/(e zp)] - 2Σ(I h)`

   Switching on I at the cut gives G=-2ΣI(P+h-1). Since I∝x^(2/κ) near c, the omission falls quickly with dx for small κ, but only quadratically for κ≈1. Record I(0) and G/q.

2. **`m-` starts at one at the cut, not at c.** If the paper normalizes at c, this omits a ξ-dependent factor of about exp(-σ²dx), at most 8e-4 here. Most of it is absorbed into a; the spread across ξ is not. Integrate `log m-` through `launch`.

3. **`tune` can accept a false root.** `None` becomes χ=0, so `brentq` may converge on a jump. Require a non-`None` result, small |χ/target-1|, and small `tail` relative to target. `tune_primary` needs the same residual check.

4. **The I≥1 event may reject valid solutions.** P=1 is a one-way barrier, since Pdot>0 there. I=1 is not obviously one: I_w contains 2PI minus a positive drift, so I could exceed 1 and return. This matters most at χ/κ=0.007. Rerun near-threshold cases without that event.

5. **The baseline duration is fixed at 180.** Growth from the horizon takes roughly log(1/(κdx))/κ, so small κ may be unfinished, spoiling `scale` and the bracket. Use about 180+20/κ, handle a `None` baseline, and check bracket signs.

**Accuracy hazards**
- While V crosses the primary's support, the integrand has a moving 1/d endpoint singularity. Don't assume spectral Gauss–Legendre convergence, despite the smooth bump.
- χ comes from 1-I cancellation, so small targets amplify integration error.
- `log_strength` depends on dx through the w=0 gauge. Compare Y, R and q-peak instead.

**Inexpensive validation, in order**
1. Set a=0: expect y=-2, κ=1, R=2, l=1/2 at the horizon.
2. Check `s["constraint"]` and κ against 1-Σweights; `launch` implicitly uses the latter.
3. Evaluate G/q along the exterior, first without the secondary, then with it.
4. With no secondary, expect χ→1. Vary dx and compare at equal y.
5. Retune at dx=.1, .05, .025; secondary-omission error should scale roughly as dx^(2/κ).
6. Vary primary n (8, 16, 32), `n2`, `tol` (1e-9 to 1e-11), primary `end` (24, 28, 32) and exterior `end` (×1.5) separately.
7. Compare width→0 with the atomic case, using the same e.

Run the χ/κ=1 case through all of these before attempting 0.007.

**Confirm against the paper:** ξ∈[1.1,1.9], the bump profile, and the `m-` normalization point. Your summary doesn't specify them.
