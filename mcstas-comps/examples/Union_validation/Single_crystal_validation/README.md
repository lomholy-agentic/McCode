# The `Single_crystal_validation` Instrument

*McStas: Validation of Union single crystal against standard single_crystal.*

## Identification

- **Site:** Union_validation
- **Author:** Mads Bertelsen
- **Origin:** Johns Hopkins University, Baltimore
- **Date:** May 2016

## Description

```text
Validation of Union single crystal against standard single_crystal.
comp_select selects a cylinder built from Union components (Single_crystal_process and
Incoherent_process) or Single_crystal with the same parameters. Both should give the same
results on the 4π, banana and linear monitors.
```

## Examples

- **Test: comp_select=1 Detector: Banana_monitor_I=9.5e5**
- **Test: comp_select=1 Detector: PSDlin_transmission_scattered_I=793256**
- **Test: comp_select=2 Detector: PSDlin_transmission_scattered_I=795548**

## Input parameters

Parameters in **boldface** are required; the others are optional.

| Name | Unit | Description | Default |
|------|------|-------------|---------|
| comp_select | 1 | 1: Union components, 2: Single crystal | 1 |
| material_data_file | string | Sample material definition | "YBaCuO.lau" |
| sigma_inc | barns | Sample incoherent cross-section | 2.105 |
| my_absorption_union | m^-1 | Sample mass-absorption coefficient | 8.55 |
| sigma_abs_sc | banrs | Sample absorption cross-section | 0 |
| delta_d_d |  | Sample lattice spacing variation | 1e-4 |
| mosaic | arcmin | Sample mosaicity | 5 |
| unit_cell_volume | AA | Sample unit cell volume | 173.28 |
| lam0 | AA | Source mean wavelength | 7 |
| dlam | AA | Source wavelength spread | 5 |
| xwidth | m | Sample x-dimension | 0.01 |
| yheight | m | Sample y-dimension | 0.01 |
| zdepth | m | Sample z-dimension | 0.01 |
| x_rotation_geometry | deg | Rotates union geometry component around x | 0 |
| y_rotation_geometry | deg | Rotates union geometry component around y | 0 |
| x_rotation_geometry_ref | deg | Rotates reference component around x | 0 |
| y_rotation_geometry_ref | deg | Rotates reference component around y | 0 |
| x_rotation_process | deg | Rotates crystal process (crystal orientation), x | 0 |
| y_rotation_process | deg | Rotates crystal process (crystal orientation), y | 0 |
| geometry_interact | deg | Rotates crystal process (crystal orientation), z | 0 |
| PG |  | Sample PG-mode | 0 |

## Validation of the Bragg-circle sampling

`sphere_reference.py` checks the sampling in `Single_crystal_process` against a brute-force
integral of the reflection density on the Ewald sphere, and the total Bragg cross-section against
NCrystal. See the script header for how to run it.

Single points of this instrument (union build against the previous `Single_crystal_process`,
same settings and seeds, sums of three seeds):

| Settings | Monitor | Intensity | Previous component | Ratio |
|----------|---------|-----------|--------------------|-------|
| defaults (mosaic=5) | det | 1.431e7 ± 0.003e7 | 1.439e7 ± 0.003e7 | 0.995 |
| defaults (mosaic=5) | Banana_monitor | 9.81e5 ± 0.10e5 | 9.74e5 ± 0.10e5 | 1.007 |
| defaults (mosaic=5) | PSDlin_transmission_scattered | 7.96e5 ± 0.10e5 | 7.85e5 ± 0.09e5 | 1.014 |
| mosaic=60 | det | 3.33e7 ± 0.14e7 | 3.14e7 ± 0.03e7 | 1.06 |
| mosaic=60 | Banana_monitor | 2.57e6 ± 0.10e6 | 2.53e6 ± 0.13e6 | 1.016 |
| PG=1 | det | 1.502e7 ± 0.004e7 | 1.509e7 ± 0.004e7 | 0.995 |
| PG=1 | Banana_monitor | 2.73e5 ± 0.05e5 | 2.73e5 ± 0.05e5 | 0.999 |

The PG row was run with the "PG mode not supported yet" and order checks removed from both builds,
since INITIALIZE stops on PG=1.

The powder mode is replaced by `mosaic=1e8`. With packing_factor=1e-4 (thin-sample limit),
sigma_inc=0, no absorption and dlam=0.5, det gives 4.10e3 ± 0.03e3 against 4.18e3 ± 0.02e3 for the
previous `powder=1` (ratio 0.98). The previous powder mode draws one random crystallite orientation per
ray, with angles that are not uniform over rotations, which biases its orientation average by a few
percent. At full packing it underestimates the powder intensity by about 10x, because each ray sees a
single crystallite with 5' mosaic. `mosaic=1e8` matches NCrystal's powder cross-section for Al to 1e-9.

## Links

- [Source code](Single_crystal_validation.instr) for `Single_crystal_validation.instr`.

---
