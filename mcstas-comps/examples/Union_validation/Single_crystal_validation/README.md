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

The powder mode is replaced by `mosaic=1e8`. For the comparison, the instrument's hard-coded
packing_factor=1 was changed to 1e-4 (thin-sample limit) in both builds, the previous build had its
"powder mode not supported yet" and order checks removed, and sigma_inc=0, my_absorption_union=0,
dlam=0.5 and geometry_interact=0.5 were set. det then gives 4.10e3 ± 0.03e3 against 4.18e3 ± 0.02e3 for the
previous `powder=1` (ratio 0.98). The previous powder mode draws one random crystallite orientation per
ray, with angles that are not uniform over rotations, which biases its orientation average by a few
percent. At full packing it underestimates the powder intensity by about 10x, because each ray sees a
single crystallite with 5' mosaic. `sphere_reference.py` shows that `mosaic=1e8` matches NCrystal's
polycrystal cross-section for Al.

`Single_crystal_NCrystal.instr` compares `Single_crystal_process` with `NCrystal_sample` for Al
(delta_d_d=1e-9, monochromatic beam, 0.5 mm sphere). Scattered intensity on the tth monitor, Union
against NCrystal:

| Point | Union | NCrystal | Ratio | 2theta histogram |
|-------|-------|----------|-------|------------------|
| 2theta=90, mosaic 1' | 2.018e-14 ± 0.003e-14 | 2.017e-14 ± 0.003e-14 | 1.000 | agrees (chi2 1.1, 3 bins) |
| 2theta=90, mosaic 30' | 2.879e-15 ± 0.009e-15 | 2.878e-15 ± 0.009e-15 | 1.001 | agrees (chi2 8.2, 9 bins) |
| 2theta=90, mosaic 5 deg | 3.147e-16 ± 0.031e-16 | 3.148e-16 ± 0.031e-16 | 1.000 | agrees (chi2 26.5, 31 bins) |
| 2theta=90, mosaic 30 deg | 8.37e-17 ± 0.16e-17 | 8.37e-17 ± 0.16e-17 | 1.000 | agrees (chi2 7.0, 9 bins) |
| 2theta=179, mosaic 30' | 2.034e-14 ± 0.006e-14 | 2.032e-14 ± 0.003e-14 | 1.001 | agrees (chi2 402, 360 bins over 178.4-179.6) |
| 2theta=179, mosaic 1' | 2.345e-14 ± 0.006e-14 | 2.348e-14 ± 0.003e-14 | 0.999 | differs in the tails, see below |
| powder, mosaic=1e8 against no mos | 8.19e-17 ± 0.35e-17 | 8.16e-17 ± 0.16e-17 | 1.004 | agrees (chi2 8.2, 9 bins) |

At 2theta=179 with 1' mosaic the main peak agrees within 1.2%. Above it (179.02-179.6 deg), Union has
2.84e-15 against 2.58e-15 for NCrystal. Below it, NCrystal has 5.1e-17 and Union 0.3e-17. These tails
come from multiple scattering. The sampled 2theta and psi of a single scattering match the reference
density at this point (`sphere_reference.py`, case "2th 179 deg, 1'").


## Links

- [Source code](Single_crystal_validation.instr) for `Single_crystal_validation.instr`.

---
