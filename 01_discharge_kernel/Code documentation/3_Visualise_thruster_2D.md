# Visualise thruster 2d.jl

Draws a 2D axisymmetric schematic of the thruster with the measured ionisation and acceleration zones, plus profile panels, and prints a design report.

## Run
```julia
include("My_HET.jl")
include("2D axisymmetric cross section.jl")
include("Visualise thruster 2d.jl")
```
Needs `viz_data` from the extractor.

## Zone definitions (measured from the solution)
| Zone | Definition |
|---|---|
| Neutral fill | anode to ionisation start |
| Ionisation | ion current ji rises from 10 % to 90 % (source = dji/dz / e) |
| Acceleration | potential φ drops from 10 % to 90 % |
| Plume | channel exit to domain end |

## Design report
- B peak position, and where B is at the exit
- Position and value of the maximum electric field
- Te peak and Te at the exit
- Share of ions made inside the channel and share of the potential drop inside the channel
- **η_v,exit = 1 − φ_exit/Vd** (upper bound: voltage still available at the exit plane)
- **η_v,ion = ionisation-weighted mean ion energy / Vd** (more realistic; matches `Derived_Quantities.jl` to about 1 point)
- Warnings, e.g. when the acceleration zone ends downstream of the exit

## Figure
Panel A is the channel schematic with dimensions and the zones. Panels B–G show B, Te, φ, ji, ni and nn along the axis, and Panel H is a normalised overlay.

## Output (`outputs/`)
`MyHET_2D_viz.png`

## Exports for the next script
`z_ion_lo/hi` and `z_acc_lo/hi`, used by `Derived_Quantities.jl` to shade the zones.

## Notes
Moving the B peak upstream is not automatically better. Use `Zone_sweep.jl` to check the efficiency trade-off before changing `z_peak_frac`. A 1D model cannot give plume divergence.
