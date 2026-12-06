# Sphere parametrisation of the Ewald-sphere intersection in Single_crystal_process

## Conversation Evidence

> user (turn 1): "The Single_crystal_process parametrises a plane where the Ewald sphere of the incoming wavevector hits the gaussian ellipsoid of the reciprocal lattice vector."
> user (turn 1): "I am wondering if we could change this plane parametrisation to become a sphere parametrisation (it should still only need two generators, which are angles instead of vectors)."
> user (turn 1): "I believe this will raise some difficulties with the mathematics, but can you try to find a simple way to get it to work?"
> user (turn 1): "plan mcstas."
> user (turn 2): "You mention the near backscattering case as a case that is not included with the new model. I doubt this as this approach should exactly fix such an issue."
> user (turn 2): "Maybe have a look at the NCrystal software for a reference that does this as well, but without the limitations."
> user (turn 3): "Set as a goal that it should match NCrystal within uncertainties, for all mosaicities, and in backscattering as well."
> user (turn 4): "The changes to the component should be minimal. I don't see the advantage of using the laplace to sample the delta d over d. Rather we should stick with the old way of sampling the delta d over d, if it does not put a wrench into our other place."
> user (turn 2): "with the sphere approach, then the powder mode should really just set the mosaic to be very large (1e8 should do it) and then the approach should work. Then we can remove the "actual" powder mode"

## Goal & Context

The Union process `Single_crystal_process` (inherited from `Single_crystal`) finds each reachable reflection's contribution by projecting the 3D Gaussian of the reciprocal lattice point onto the tangent plane of the Ewald sphere. It spans that plane with two vectors (b1, b2), samples a 2D Gaussian in it, and then rescales the result back onto the sphere with |kf| = ki. The user wants the plane replaced by a parametrisation of the sphere itself, still with two generators, now angles. The sphere form should cover near-backscatter without limitation. Powder mode should become the large-mosaic limit (mosaic = 1e8), and the separate powder mode should be removed. <!-- Source: 60% user / 40% [paraphrase] -->

What the numerical prototyping found. The scripts are in `.flow/tmp/fn-4-prototype/`, and `vmf_check.py` is the final scheme. <!-- Source: 100% [inferred] -->

- The flat Cartesian Gaussian cannot simply be moved onto the sphere. With mosaic ≥1° and sharp Δd/d it is a thin flat disk, and the sphere cuts it along a ring, so any 2D Gaussian expansion is up to 2× off.
- The working scheme is the one NCrystal's `GaussOnSphere` / `GaussMos` uses: mosaic is a distribution on the unit sphere of q̂, and Bragg scattering integrates it along a circle.
  - The generators are the two angles of kf on the Ewald sphere: the scattering angle 2θ, equivalently |q| = 2 ki sin θ, and the azimuth ψ of kf around ki.
  - At fixed |q| the allowed q̂ form a circle around k̂i, with q̂·k̂i = |q|/(2ki).
  - For isotropic mosaic, the shell density exp(−m1(|q|−τ)²) · exp(−κ(1 − q̂·τ̂)) is a von Mises–Fisher distribution on the sphere, with κ = 2τ²m2 = 1/mosaic_rms². On each circle it is a von Mises distribution in ψ, so the circle integral is closed-form, 2π e^{…} I0(κ s s_τ), and the ψ draw is exact.
  - The |q| marginal is a 1D function. Its Laplace (Gaussian) approximation (tested with a von Mises–Fisher stand-in for the mosaic), with the mode allowed past 2ki and the result truncated at |q| ≤ 2ki, matched a direct numerical integral within 0.03% in every case tested. Those cases were 0.1°, 1° and 3° mosaic, a perfect crystal off Bragg, 2θ ≈ 2°, 154°, 179.9° and exactly 180°, τ slightly above 2ki, and mosaic 1e8′ (powder).
- There is no backscatter or τ ∥ ki limit. Those are the circle shrinking to a point and κ s s_τ → 0, where ψ becomes uniform. Powder is κ → 0, where ψ is uniform and the sphere normalisation becomes 4π.
- Minimal change: the reflection loop, the cutoff test, xsect, the weight formula, the back-rotation and PG stay. Only the tangent-plane block in the search and the y1/y2 draw plus renormalisation in scattering are replaced, and powder mode is deleted. [paraphrase]
- Versus today's plane-plus-renormalise sampler, integrated intensity changes ≤0.3%. The sampled 2θ changes: at 3° mosaic the old code is biased by −0.14° with 10× the true width, and at 2θ ≈ 154° it has 2× the width.

## Architecture & Data Models

- Per-reflection precomputation (`hkl_data`) is unchanged: τ, the local frame u1 = τ̂, u2, u3, sig1 (radial, Δd/d·τ), sig2, sig3 (τ·mosaic), m1..m3 and cutoff. sig2/τ and sig3/τ are read as the angular RMS mosaic widths of q̂ about τ̂. [inferred]
- Mosaic density on the q̂ sphere. [inferred]
  - Isotropic: NCrystal's `GaussOnSphere` form, a Gaussian in the great-circle angle x between q̂ and τ̂, exp(−x²/(2σ²)) with σ = mosaic_FWHM·FWHM2RMS. It is truncated at x_t = min(Ntrunc·σ, π) and normalised over the sphere: the 2D integral of the truncated density is 1, computed once per reflection in INITIALIZE. That gives π/(τ²m2) for narrow mosaic, the current value, and 4π for a huge σ (powder).
  - Anisotropic (mosaic_a/b/c, mosaic_AB): the same angular form with an elliptical metric. x² is replaced by (σ²/σ2²)(x·cos φ)² + (σ²/σ3²)(x·sin φ)², where φ is the azimuth of q̂ about τ̂ measured from u2. It uses the planar normalisation, since these modes are narrow by construction and NCrystal has no anisotropic counterpart.
- Per-neutron reachable-reflection record (`tau_data`) replaces o, b1, b2 and y0. [inferred]
  - Chart vectors in the local frame: ê = k̂i, â = the unit component of τ̂ ⟂ ê, and âp = ê × â. If τ̂ ∥ ê, take any â ⟂ ê.
  - The |q| proposal: mode r*, width σ_r* and the truncation fraction.
  - refl and xsect, as now.
- Circle at given r = |q|: c = r/(2ki), s = sqrt(max(0, 1 − c²)), and q̂(ψ) = c ê + s (cos ψ â + sin ψ âp). kf = ki − q, so |kf| = ki exactly. [inferred]
- Circle integral Z(r) = ∫ mosaic(q̂(r, ψ)) dψ, one code path for both mosaic modes, as NCrystal's `circleIntegral` does. Use Laplace in ψ around the closest approach to τ̂ when the ψ RMS width is below 0.1 rad. Otherwise use a periodic trapezoid with enough points that the step stays below the ψ width (64 or more), restricted to the arc inside the truncation cone. [inferred]
- |q| draw keeps the old Δd/d Gaussian, N(τ, sig1). It is multiplied by a closed-form Gaussian fit of g(r) = ln(r/ki²) + ln Z(r), using the value, slope and curvature at r0 = min(τ, 2ki) by finite differences (three circle-integral calls). The product is again a Gaussian, with mean r* and width σ_r*, in closed form and without iteration. Its integral, truncated at 2ki by Φ((2ki − r*)/σ_r*), gives refl. [paraphrase]
  - Why the fit is needed: drawing N(τ, sig1) alone with Z taken at τ was measured. It is fine (≤0.2%) for 5′, 1°, 3°, 2θ 2°/154° and powder. It is off by +27% at backscatter, +36% at 0.3′ mosaic, +16% for τ just above 2ki, and fails completely for a perfect crystal off Bragg, because mosaic tilt also moves |q| there. The one-step fit is within 1% of exact in every case (`.flow/tmp/fn-4-prototype/simple_dd.py`).
  - refl = xsect_factor′ · (Gaussian-product integral) / N_3D.
  - Near backscatter the |q| marginal is not Gaussian. The one-step fit was measured 6% off at 30′ with Δd/d = 1e-4 at 2θ = 179°, and gave inf for mosaic_AB at the floor. Use a short 1D quadrature in |q| (about 32 points over the fit window) when the fit window reaches the 2ki edge ((2ki − r*) < 5 σ_r*), or when the fit is invalid (non-finite, or non-positive width). refl is then the quadrature sum, and |q| is drawn by inverse CDF from the same grid. Everywhere else the Gaussian fit stays. [user decision: option B]
  - Known limit (user decision): for mosaic_AB with one axis at the 1e-5 sigma floor (the collapse guard, not a physical mosaic), where the Bragg circle grazes that ridge near backscatter (2θ = 179°), the |q| density has a spike about 6e-8 wide that the 33-node grid cannot resolve. refl stays finite but is about 20% low. The R3 1% check excludes that case, and the reference script reports it as a known limit. Here N_3D is the 3D normalisation, sqrt(π/m1) · τ² · (mosaic sphere normalisation), and xsect_factor′ carries the existing (2π)³/V0 cross-section constant. It must be reconciled so that narrow-mosaic refl equals today's value to ≤0.3%.
- Scattering. [inferred]
  - Draw r from N(r*, σ_r*) truncated to (0, 2ki]. This replaces the y1/y2 draw.
  - Draw ψ from the circle density at that r. Use a Gaussian draw where the Laplace path applies. Otherwise use rejection from uniform ψ on the arc, with the trapezoid maximum and a margin as envelope; this is NCrystal's `genPointOnCircle` approach. It is uniform for powder.
  - Set kf = ki − r q̂(ψ), with no renormalisation. The weight formula is unchanged.
- Powder mode is removed: the `powder` parameter, the random Euler rotation and derotation, and its INITIALIZE checks. Powder is obtained with `mosaic=1e8` (arc minutes). PG mode is kept. [paraphrase]

## API Contracts

- The `powder` component parameter is removed. The component doc states that `mosaic=1e8` gives a powder (Debye–Scherrer) response. [paraphrase]
- No other parameter, output or Union-interface change. `Single_crystal_physics_my` and `Single_crystal_physics_scattering` keep their signatures. [inferred]

## Edge Cases & Constraints

- Backscatter, τ ∥ ki and τ slightly above 2ki within cutoff all use the same path: the |q| mode extrapolates past 2ki and the truncation applies. [inferred]
- An unreachable reflection (outside cutoff or tau_max) is excluded as today. The cutoff test stays a conservative necessary condition. With very wide mosaic the existing |ρ| − ki cutoff is no longer valid as a reachability test, because the mosaic sphere wraps. Then the test reduces to |τ| − 2ki ≤ 5 sig1. [inferred]
- Numerical guards. Clamp the arguments of sqrt, I0 and acos. A new fprintf goes under `#ifndef OPENACC`. There are no static scratch arrays, and only device-safe math is used. [inferred]
- kf is built from the current ki at scattering time, so SPLIT reuse keeps |kf| = ki. [inferred]

## Acceptance Criteria

- **R1:** The scattered wavevector is generated from two angles on the Ewald sphere: |q| (equivalently 2θ) and the azimuth ψ around ki. |kf| = ki holds without any post-hoc renormalisation, for every reachable reflection, near-backscatter included. Errors: no geometry falls back to the tangent-plane path. [paraphrase]
- **R2:** The reflection density is the shell form: Δd/d along |q|, times the mosaic density on the q̂ sphere, with the exact sphere normalisation for isotropic mosaic. All three mosaic modes (isotropic, mosaic_a/b/c, mosaic_AB) feed it. No error surface beyond the existing mosaic-parameter validation. [inferred]
- **R3:** Per-reflection refl, as computed by the component's C code in absolute units, agrees with a brute-force sphere integral within 1%. The cases are 0.1°, 1° and 3° isotropic mosaic, anisotropic 1°/0.2°, mosaic_AB with one axis at the 1e-5 floor, a near-perfect crystal off Bragg, 2θ ≈ 2°, 11°, 154°, 179.9° and exactly 180°, τ slightly above 2ki, and mosaic 1e8′. The check is a standalone reference script kept with the test. [inferred]
- **R4:** For the same cases, sampled 2θ has mean within 0.01° and RMS width within 5% of the shell-model truth. Sampled ψ RMS width is within 5% too, or ψ is uniform within statistics where the truth is uniform. [inferred]
- **R5:** At 2θ = 170°, 179°, 179.9° and exactly 180°, and for τ slightly above 2ki, refl and kf are finite (no NaN or inf) and refl is continuous in ki across 2ki = τ. [paraphrase]
- **R6:** A test instrument with narrow mosaic (≤0.1°) gives single-point intensities that match the pre-change component within statistical error at identical settings. A 1° mosaic single-point comparison is reported with its difference. [inferred]
- **R7:** PG mode runs without errors, and its narrow-mosaic single-point intensity matches the pre-change component within statistical error. [inferred]
- **R8:** The `powder` parameter and powder-mode code are removed. With `mosaic=1e8`, a single-point Debye–Scherrer intensity matches the pre-change component's `powder=1` within statistical error at identical settings. Errors: an instrument still passing `powder=` fails to compile, which is standard McStas behaviour for an unknown parameter. [paraphrase]
- **R9:** Goal: the component matches NCrystal within statistical uncertainty, in total scattered intensity and in the 2θ distribution, for isotropic mosaicities from 1′ up to NCrystal's largest accepted value (truncation angle < π/2, about 30° FWHM). It also matches at near-exact backscatter (2θ ≥ 179°). The comparison uses identical crystal, structure factors, orientation, mosaic FWHM and wavelength, with Δd/d → small, because NCrystal's cfg has no d-spacing spread. Above NCrystal's limit, `mosaic=1e8` matches NCrystal's polycrystal (no `mos`) Bragg intensity. Checks run both standalone (NCrystal Python `crossSection`/`sampleScatter` against the reference model and C values) and in McStas at single points (`NCrystal_sample` against Union `Single_crystal_process`). Errors: none beyond reporting which point fails. [paraphrase]

## Early proof point

Task fn-4-sphere-parametrisation-of-ewald.1 validates the core approach: C-side refl and the sampled 2θ/ψ match the shell-model truth for R3/R4, including backscatter and mosaic 1e8. If it fails, re-evaluate the circle-integral scheme before continuing with fn-4-sphere-parametrisation-of-ewald.2.

## Boundaries

- The non-Union `Single_crystal.comp` and McXtrace components are not changed. [inferred]
- PG mode is not reworked. [inferred]
- No tightening of the reachability cutoff beyond what wide mosaic needs. The existing per-neutron `tau_list` write race on GPU is not fixed. [inferred]
- Instruments on other branches that pass `powder=` (for example `Test_texture_Al_sphere.instr` on the texture branches) are not changed here; they are listed as a follow-up. [inferred]

## Decision Context

Charts tried numerically:

- Tangent-plane Laplace with a curvature correction: fails at large mosaic, up to 2× off or not positive definite.
- An importance-weighted proposal: unbiased, but weight spread up to 40×.
- A fully linearised (2θ, ψ) 2D Gaussian: accurate in bulk, but singular at backscatter.

The chosen scheme follows NCrystal's `GaussOnSphere` circle integral and sampling:

- The radial (Δd/d) part keeps the old Gaussian in |q|, shifted and narrowed by a one-step Gaussian fit of the circle-integral factor, and truncated at 2ki. An iterated Laplace (Newton) was not needed.
- The mosaic part is exact on each Bragg circle.

This removes the backscatter limit. It also makes powder the σ → ∞ limit, so the separate powder mode can go. The isotropic mosaic density is NCrystal's truncated Gaussian in angle, not a von Mises–Fisher form: the two agree for narrow mosaic but differ at tens of degrees, and R9 requires matching NCrystal at all mosaicities. McStas `mosaic` is already a FWHM in the code (`FWHM2RMS*MIN2RAD*mosaic`), as is NCrystal's `mos`. The component doc's "gaussian RMS" wording is wrong and is fixed in passing. <!-- Source: 50% user / 50% [inferred] -->

## Quick commands

```bash
# reference math check (final scheme)
/opt/homebrew/bin/micromamba run -n unviz -r /Users/lomholy_agentic/mamba python .flow/tmp/fn-4-prototype/vmf_check.py
# single-point Union run
/opt/homebrew/bin/micromamba run -n unviz -r /Users/lomholy_agentic/mamba mcrun mcstas-comps/examples/Union_validation/Single_crystal_validation/Single_crystal_validation.instr -n 1e6 -d /tmp/sc_val comp_select=1
```

## Requirement coverage

| Req | Description | Task(s) | Gap justification |
| --- | --- | --- | --- |
| R1 | The scattered wavevector is generated from two angles on the Ewald sphere: \|q\| (equivalently 2θ) and the azimuth ψ around ki. \|kf\| = ki holds without any post-hoc renormalisation, for every reachable reflection, near-backscatter included. Errors: no geometry falls back to the tangent-plane path. | fn-4-sphere-parametrisation-of-ewald.1 | — |
| R2 | The reflection density is the shell form: Δd/d along \|q\|, times the mosaic density on the q̂ sphere, with the exact sphere normalisation for isotropic mosaic. All three mosaic modes (isotropic, mosaic_a/b/c, mosaic_AB) feed it. No error surface beyond the existing mosaic-parameter validation. | fn-4-sphere-parametrisation-of-ewald.1 | — |
| R3 | Per-reflection refl, as computed by the component's C code in absolute units, agrees with a brute-force sphere integral within 1%. The cases are 0.1°, 1° and 3° isotropic mosaic, anisotropic 1°/0.2°, mosaic_AB with one axis at the 1e-5 floor, a near-perfect crystal off Bragg, 2θ ≈ 2°, 11°, 154°, 179.9° and exactly 180°, τ slightly above 2ki, and mosaic 1e8′. The check is a standalone reference script kept with the test. | fn-4-sphere-parametrisation-of-ewald.1 | — |
| R4 | For the same cases, sampled 2θ has mean within 0.01° and RMS width within 5% of the shell-model truth. Sampled ψ RMS width is within 5% too, or ψ is uniform within statistics where the truth is uniform. | fn-4-sphere-parametrisation-of-ewald.2 | — |
| R5 | At 2θ = 170°, 179°, 179.9° and exactly 180°, and for τ slightly above 2ki, refl and kf are finite (no NaN or inf) and refl is continuous in ki across 2ki = τ. | fn-4-sphere-parametrisation-of-ewald.1 | — |
| R6 | A test instrument with narrow mosaic (≤0.1°) gives single-point intensities that match the pre-change component within statistical error at identical settings. A 1° mosaic single-point comparison is reported with its difference. | fn-4-sphere-parametrisation-of-ewald.2 | — |
| R7 | PG mode runs without errors, and its narrow-mosaic single-point intensity matches the pre-change component within statistical error. | fn-4-sphere-parametrisation-of-ewald.2 | — |
| R8 | The `powder` parameter and powder-mode code are removed. With `mosaic=1e8`, a single-point Debye–Scherrer intensity matches the pre-change component's `powder=1` within statistical error at identical settings. Errors: an instrument still passing `powder=` fails to compile, which is standard McStas behaviour for an unknown parameter. | fn-4-sphere-parametrisation-of-ewald.2 | — |
| R9 | Goal: the component matches NCrystal within statistical uncertainty, in total scattered intensity and in the 2θ distribution, for isotropic mosaicities from 1′ up to NCrystal's largest accepted value (truncation angle < π/2, about 30° FWHM). It also matches at near-exact backscatter (2θ ≥ 179°). The comparison uses identical crystal, structure factors, orientation, mosaic FWHM and wavelength, with Δd/d → small, because NCrystal's cfg has no d-spacing spread. Above NCrystal's limit, `mosaic=1e8` matches NCrystal's polycrystal (no `mos`) Bragg intensity. Checks run both standalone (NCrystal Python `crossSection`/`sampleScatter` against the reference model and C values) and in McStas at single points (`NCrystal_sample` against Union `Single_crystal_process`). Errors: none beyond reporting which point fails. | fn-4-sphere-parametrisation-of-ewald.2 | — |
