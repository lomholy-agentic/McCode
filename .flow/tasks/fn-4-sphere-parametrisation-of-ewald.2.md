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
TBD

## Evidence
- Commits:
- Tests:
- PRs:
