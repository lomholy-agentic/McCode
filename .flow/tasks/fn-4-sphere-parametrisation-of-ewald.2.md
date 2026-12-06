---
satisfies: [R4, R6, R7, R8, R9]
---
# fn-4-sphere-parametrisation-of-ewald.2 Remove powder mode; McStas validation of sphere sampling

## Description
Remove the `powder` parameter and code, since powder is now `mosaic=1e8`. Then run end-to-end single-point McStas checks of the sampled distributions and of regressions against the pre-change component.

**Size:** M
**Files:** `mcstas-comps/union/Single_crystal_process.comp`, `mcstas-comps/examples/Union_validation/Single_crystal_validation/Single_crystal_validation.instr`, `mcstas-comps/examples/Union_validation/Single_crystal_validation/README.md`
**Touches:** [mcstas-comps/union/Single_crystal_process.comp, mcstas-comps/examples/Union_validation/Single_crystal_validation/**]

### Approach
- Remove powder from the component: the parameter (line 88), its doc (67), the `randrotate_union`/`randderotate_union` helpers (769-790), the Alpha/Beta/Gamma storage used only by powder, the powder branches in `Single_crystal_physics_my` and `_scattering`, and the INITIALIZE checks (1090-1114). Keep PG. The doc line says `mosaic=1e8` gives powder.
- Instrument: drop the `powder` parameter. A powder run is then `mosaic=1e8`.
- R8: take a pre-change main-branch build with `powder=1`, and compare its single-point intensity with the new build at `mosaic=1e8` (same .lau, same settings and seed).
- R4: one monochromatic single-reflection run per spec case, with a high-resolution 2θ/ψ Monitor_nD. Compare against the reference script's truth.
- R6: comp_select=1 at the defaults (mosaic=5, delta_d_d=1e-4) against the pre-change build. Report a mosaic=60 point with its difference. The `%Test` values must still hold, or be updated with a reason.
- R9: McStas single points, `NCrystal_sample` against Union `Single_crystal_process`, with the same crystal (.lau generated from the NCrystal .ncmat), orientation, mosaic FWHM and wavelength. Run mosaic 1′, 30′, 5° and 30°, plus one backscatter point (2θ ≥ 179°). Compare total intensity and 2θ histograms within uncertainty. Also compare `mosaic=1e8` against NCrystal polycrystal (no `mos`). Reuse the dir1/dir2-to-Single_crystal orientation mapping and NCrystal-derived .lau from the master_thesis work.
- R7: a PG=1 single point against the pre-change build.
- Estimate runtime first and keep batches to minutes. The README reports intensities only.

### Investigation targets
**Required** (read before coding):
- `mcstas-comps/union/Single_crystal_process.comp:826-905` — powder/PG branches in the my-function
- `mcstas-comps/union/Single_crystal_process.comp:1085-1120` — INITIALIZE powder checks
- `mcstas-comps/examples/Union_validation/Single_crystal_validation/Single_crystal_validation.instr:57-170`

**Optional** (reference as needed):
- `mcstas-comps/examples/Union_demos/Laue_camera/Laue_camera.instr:70` — smoke run

### Key context
- At 1° and wider mosaic a difference from the old component is expected, because the old sampler biases 2θ. Report it; do not tune it away.
- Branches outside main that pass `powder=` (texture branches' `Test_texture_Al_sphere.instr`) are a follow-up, not this task.

## Acceptance
- [ ] No `powder` parameter or powder code remains in Single_crystal_process; the doc names `mosaic=1e8` (R8)
- [ ] At `mosaic=1e8`, single-point intensity matches the pre-change `powder=1` within statistical error (R8)
- [ ] Sampled 2θ mean is within 0.01°, and the 2θ and ψ RMS widths are within 5% of truth (ψ is uniform where the truth is uniform) for the R3 cases (R4)
- [ ] Narrow-mosaic single points match the pre-change component within statistical error, and the 1° difference is reported (R6)
- [ ] PG narrow-mosaic single point matches the pre-change component within statistical error (R7)
- [ ] `%Test` values hold or are updated with a reason. Laue_camera.instr runs. README reports intensities only
- [ ] McStas NCrystal_sample vs Single_crystal_process: total intensity and 2θ histogram agree within uncertainty at mosaic 1′, 30′, 5°, 30° and at 2θ ≥ 179°; mosaic=1e8 agrees with NCrystal polycrystal Bragg (R9)

## Done summary
Removed the powder parameter and its code from Single_crystal_process; the doc says mosaic=1e8 gives a powder. Added the R4 sampled 2theta/psi check to sphere_reference.py, a mosaic=1e8 vs NCrystal polycrystal check, the McStas comparison instrument Single_crystal_NCrystal.instr, and the R6/R7/R8/R9 intensities in the README.

Tier: session (jev-unavailable(no_key)) at default effort (model: claude-opus-5-5)

baseline: green (sphere_reference.py on branch head, rc=0)

Measured:
- sphere_reference.py (branch build) rc=0. For every R4 case, the sampled 2theta mean is within 0.0032 deg and the 2theta and psi RMS widths are within 1%, except the accepted mosaic_AB floor at 179 deg (known limit). mosaic=1e8 matches the NCrystal polycrystal cross-section to 1.0000.
- R6, three seeds of 1e6 against the main build: det ratio 0.995 (-1.6 sigma), Banana 1.007, PSDlin 1.014. At mosaic=60, det is 1.06 (+1.3 sigma) and Banana 1.016.
- The %Test values hold as well as on main: Banana 9.81e5 on the branch and 9.74e5 on main, against 9.5e5. Laue_camera runs and its values match its %Test.
- R7 (PG=1, "not supported" and order exits removed in both test builds only): det 0.995, Banana 0.999.
- R8 (thin limit, packing 1e-4): mosaic=1e8 gives 4.10e3 +- 0.03e3, against the old powder=1 at 4.18e3 +- 0.02e3 (0.98, 2.1 sigma).
  - The old mode's Euler draw is not uniform over rotations. Measured: its orientation average is 0.96 to 1.08 of powder, while a uniform draw gives 0.98 to 0.99 +- 0.01.
  - At full packing the old powder mode is about 10x low, because each ray sees a single 5' crystallite.
  - An instrument that still passes powder= fails at mcstas with "Unmatched actual parameter powder".
- R9 McStas (Union against NCrystal_sample, Al): total intensity agrees within 0.4% and 0.4 sigma at 1', 30', 5 deg and 30 deg at 2theta 90, at 30' and 1' at 2theta 179, and for powder. The 2theta histograms agree, except at 179 deg with 1': the main peak is -1.2%, the high-side tail +10%, and Union lacks NCrystal's low-side shoulder (0.2% of the intensity).

stage: impl-review - ran (claude, same-family, one reviewer: NEEDS_WORK (R9 evidence missing, R8 setup undocumented), fixed, then SHIP)

Decisions:
- R4 runs in sphere_reference.py's C driver, which samples the component's own scattering function against the brute-force truth moments. A McStas run per case was not used: geometry and multiple scattering would blur 0.01 deg.
- The PG "not supported yet" exit stays in INITIALIZE (PG is not reworked). R7 ran with it removed in throwaway builds.

Open:
- R9 at 2theta=179 with 1' mosaic: the 2theta tails differ from NCrystal, though the totals agree. The single-scatter sampling matches the reference there. The cause is not established; a run with multiple scattering off on both sides would settle it. The person decides whether this meets R9.
- R8 is 2 sigma from the old powder=1, explained by that mode's biased orientation draw.
- Performance: mosaic=1e8 on the default thick sample takes 1.45 ms per ray (about 600x the old powder). mosaic 30 deg in Single_crystal_NCrystal takes 119 s per 1e6 rays.
- Follow-ups: docs/manuals/mcstas/union/Single_crystal_process.tex still lists powder (mcdoc output). Texture branches' Test_texture_Al_sphere.instr pass powder=.

stage: plan-sync - skipped(config: planSync.enabled != true)
## Evidence
- Commits: 8c06aff097b6d64cae36257a0b11208208785965, ef2e4f42a882d216a0ea54e4aa12c7eaf3833762, 7100715d692b69fe3710b371eab1823333e05c5a
- Tests: python sphere_reference.py scv.c (branch lib, rc=0), Single_crystal_validation comp_select=1 single points vs main build, Single_crystal_NCrystal.instr Union vs NCrystal single points
- PRs: