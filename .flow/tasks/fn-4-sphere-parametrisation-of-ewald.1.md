---
satisfies: [R1, R2, R3, R5]
---
# fn-4-sphere-parametrisation-of-ewald.1 Bragg-circle sphere sampling (|q|, psi) in Single_crystal_process

## Description
Replace the tangent-plane record and sampler with the Bragg-circle scheme in spec § Architecture & Data Models. The radial part keeps the old Δd/d Gaussian N(τ, sig1) in |q|. It is multiplied by a one-step closed-form Gaussian fit of ln(r/ki²) + ln Z(r) at min(τ, 2ki), and truncated at 2ki. The change is minimal: only the plane block and the y1/y2 draw are replaced. The mosaic part is exact on the circle: NCrystal-style truncated angular Gaussian, with the circle integral by Laplace or trapezoid and the ψ draw by Gaussian or rejection, one path for both mosaic modes. The plane code is deleted; there is no fallback. Also turn `.flow/tmp/fn-4-prototype/vmf_check.py` into a kept reference script. This task is the early proof point.

**Size:** M
**Files:** `mcstas-comps/union/Single_crystal_process.comp`, `mcstas-comps/examples/Union_validation/Single_crystal_validation/sphere_reference.py` (new)
**Touches:** [mcstas-comps/union/Single_crystal_process.comp, mcstas-comps/examples/Union_validation/Single_crystal_validation/**]

### Approach
- `struct tau_data_union` (Single_crystal_process.comp:118-134): replace ox..y0y with ê, â, âp (local frame), r*, σ_r*, and the mosaic constants the scattering step needs (σ, σ2/σ3, truncation, sphere normalisation from INITIALIZE).
- `hkl_search_union` (659-753): keep the cutoff/rho test (680-687). For narrow mosaic, keep it as is. For a truncation angle ≳ 0.3 rad, use the reduced test |τ| − 2ki ≤ 5 sig1 (spec § Edge Cases). Then compute the chart, the one-step Gaussian product: g, g′, g″ of ln(r/ki²) + ln Z(r) at r0 = min(τ, 2ki) by central finite differences, then closed-form mean r*, width σ_r* and integral. Then refl with the Φ truncation. Port `onestep()` in simple_dd.py and `circle()` in vmf_check.py; the circle must use the NCrystal angular density, not the vMF stand-in.
- Normalisation: the narrow-mosaic refl must equal today's `xsect_factor*det_L*exp(-alpha)/sig123` to ≤0.3%. Derive the constant from that equality first, then check it against the brute-force integral.
- `Single_crystal_physics_scattering` (915-1000): draw r from the truncated normal (inverse-CDF or rejection) and ψ by a Gaussian (Laplace path) or rejection from uniform on the arc, then set kf = ki − r q̂. Delete the renormalisation (968-970). The weight (973), the back-rotation (977-979) and the PG derotation stay.
- Sphere normalisation of the truncated angular Gaussian: follow `GaussOnSphere::calcNormFactor`. Compute it once per reflection in INITIALIZE.
- Reference script: brute-force sphere integral in (r, ψ). Grid resolution must exceed the narrowest width; the prototype's under-resolved grid once gave a false 0.54 ratio for a perfect crystal. The script covers all R3 cases and is fed C values through a temporary `#ifndef OPENACC` debug print, or by compiling the SHARE functions with a small driver. Remove the debug print before commit.

### Investigation targets
**Required** (read before coding):
- `mcstas-comps/union/Single_crystal_process.comp:659-753` — hkl_search_union
- `mcstas-comps/union/Single_crystal_process.comp:915-1000` — scattering sampler
- `mcstas-comps/union/Single_crystal_process.comp:445-632` — sig1..3, m1..3, cutoff, the 1e-5 floor
- `.flow/tmp/fn-4-prototype/simple_dd.py` — one-step scheme (`onestep`) and its accuracy table
- `.flow/tmp/fn-4-prototype/vmf_check.py` — circle integral and brute-force reference

**Optional** (reference as needed):
- `/Users/lomholy_agentic/mamba/envs/unviz/include/NCrystal/internal/phys_utils/NCGaussOnSphere.hh` — circleIntegral / genPointOnCircle reference design
- `common/lib/share/mccode-r.c:5287` — normal_vec

### Key context
- σ (rad) = sig2/τ. Multiply by τ once only. `mosaic` is a FWHM in the code; fix the doc's \"RMS\" wording.
- The product mean r* may lie past 2ki: do not clamp it, only truncate the draw. Clamping the mode at 2ki made backscatter refl 5× too small in the prototype. The plain N(τ, sig1) draw without the fit was measured at +27% at backscatter, and it fails for a perfect crystal.
- Use // comments, no new #defines, distinct loop and index names, and device-safe math only. RNG calls take `_particle`.
- Build the lib from the branch and call mcstas directly (the mcrun MCSTAS= overlay is unreliable). The McCode version in tooling is 3.99.999.

## Acceptance
- [ ] No tangent-plane code remains; |kf| = ki to machine precision for every scattering (R1)
- [ ] Isotropic, mosaic_a/b/c and mosaic_AB modes all use the sphere density (R2)
- [ ] For every R3 case, C-computed refl matches the reference script's brute-force integral within 1%, and narrow-mosaic refl matches the pre-change value within 0.3% (R3)
- [ ] At 2θ = 170°, 179°, 179.9° and 180°, and τ slightly above 2ki, refl and kf are finite, and refl is continuous in ki across 2ki = τ (R5)
- [ ] Reference script committed next to the validation instrument, with a docstring naming how to feed it C values
- [ ] Standalone: for isotropic mosaic 1′, 30′, 5°, 30° FWHM and backscatter 2θ ≥ 179°, the per-ki total Bragg cross-section from the C values matches NCrystal Python `crossSection` (same .ncmat-derived .lau, dir1/dir2, Δd/d small) within 1% (R9)

## Done summary
Replaced the Ewald tangent-plane record and sampler in Single_crystal_process with Bragg-circle sphere sampling.
- |q| uses the old Δd/d Gaussian with a one-step fit of the circle-integral factor.
- Where the |q| window reaches 2ki, or the fit is invalid, the |q| density is tabulated on 33 nodes instead (option B, user decision).
- ψ is sampled on the Bragg circle with an NCrystal-style angular mosaic density.
- |kf| = ki holds by construction.

Added sphere_reference.py, which compiles a driver against the component's own SHARE functions and checks it against a brute-force sphere integral and against NCrystal.

Measured: `python sphere_reference.py scv.c` (branch-built) returns rc=0.
- All R3/R5 cases are within 0.09% of brute force. Backscatter at 179°, 179.9° and 180° is within 0.01%.
- Total Bragg cross-section matches NCrystal (Al) to 0.9998–1.0000 for 1′, 30′, 300′ and 1800′ at 2θ = 90°, 179° and 179.9°.
- |kf| = ki to ≤4.4e-16, and refl is continuous across 2ki = τ.

Known limit (user decision b): mosaic_AB with one axis at the 1e-5 floor at 2θ = 179° comes out at 0.80 of brute force. It is reported, not counted in the 1% check.

stage: impl-review - ran (claude, 2 rounds: NEEDS_WORK, fixed, then SHIP; same-family reviewer that could not run the script) (model: claude-opus-5-5)
OVERRIDDEN: the floor case at 179° stays 20% low. The user accepted it as a known limit ("b").

stage: plan-sync - skipped(config: planSync.enabled != true)
## Evidence
- Commits: 3d8e7c3afa740336db00f35cae446226cc5fd132, 111990c4bc2017b379a1fb0ae1f3f850742b0273, 4765d12b6f9cb87357e8c6dcb4c9fc6bff2c52ef, 5e2f2311bd904a5724785a3af9dd081c18d069f4, 74e42065bf9562ccc8439ddbdd85e0b590b13bb4, a39202189ccde1c5e68a52ac0b01b928b4638e1c, f3f76b22cdda3cabcc24b9d6830fc2e5775cbb7c
- Tests: python sphere_reference.py scv.c (branch-built, rc=0)
- PRs: