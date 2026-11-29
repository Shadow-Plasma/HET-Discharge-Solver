# 2D axisymmetric cross section.jl

Data-extraction step between the simulation and the visualiser. It reads the results left in memory by `My_HET.jl` and bundles them into one NamedTuple, `viz_data`.

## Run
```julia
include("My_HET.jl")
include("2D axisymmetric cross section.jl")
```
It has no inputs of its own. Running it before `My_HET.jl` fails because `my_geometry`, `sol_avg` and the other variables don't exist yet.

## What it does
1. Takes the inner radius, outer radius and channel length from `my_geometry`, and the domain from `my_config`.
2. Takes the B profile from `z_vec`/`B_vec` and finds the peak value and position.
3. Takes the time-averaged plasma profiles from `sol_avg`: electron temperature, potential φ, ion current density ji, ion density ni and neutral density nn.
4. Reads Vd and ṁ from the config.
5. Checks that these still match the `My_HET.jl` CONFIG and prints `[OK]` or a stale-data warning.
6. Prints a short report of geometry, B-field, plasma ranges and operating conditions.

## Output
`viz_data` with fields: `r_inner, r_outer, L_ch, z_min, z_max, z_B, B_prof, z_peak, z_cells, Te, phi, ji, ni, nn, Vd, mdot_mgs`.
No files are written.

## Notes
Re-run `My_HET.jl` first whenever you change the config. The stale check catches a mismatch between the config and the data in memory.
