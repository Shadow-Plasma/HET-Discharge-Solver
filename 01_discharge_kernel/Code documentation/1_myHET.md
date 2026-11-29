# My_HET.jl

Main simulation script. Runs the nominal operating point, a 2D voltage × mass-flow performance grid, and writes plots and an Excel workbook.

## Run
```julia
include("My_HET.jl")      # from the Julia - latest project folder
```
Needs: `HallThruster`, `Plots`, `XLSX`. Runs first in the pipeline; the next three scripts reuse its variables.

## Config block (edit at the top)
| Group | Constants |
|---|---|
| Geometry | `w_new` (channel width, m), `ratio` (w/R_mean, keep 0.25–0.35), `L_w_ratio` (L/w) |
| Magnetic field | `B_ref` at `R_ref` (B scales as 1/R_mean), `z_peak_frac` (peak position / L), `sigma_frac` (Gaussian width / L) |
| Operating point | `Vd_nom` (V), `mdot_ref` (kg/s) |
| Anomalous transport | `α_inner = 1/160`, `α_outer = 1/16` (TwoZoneBohm) |
| Sweep | `Vd_sweep` (nominal plus 200–500 V), `mdot_mult` (0.75×–2.4× nominal flow) |
| Settling | `duration` 1.2 ms, `avg_frac` 0.5, `drift_max` 0.10 |
| Physical limits | `flux_lo/hi`, `pdens_max`, `eta_max`, `T_lo`, `isp_lo/hi` |

Keep the constants as plain `const NAME = number`: `ConfigV3.jl` reads them from this file with a regex.

## What it does
1. Builds the geometry and the Gaussian B-field profile, then the thruster and config.
2. Runs the nominal point and averages only the **last 50 %** of the run (`steady_avg`). It reports the half-to-half thrust drift and the oscillation level (std/mean), and warns if the nominal point is not settled.
3. Runs the Vd × ṁ grid. Each point is excluded and labelled if it is not settled (drift > 10 %) or breaks a physical limit:
   - Isp above the ideal √(2eVd/m)/g₀
   - η_anode above 70 %
   - power density above 0.6 MW/m²
   - thrust below 0.5 mN
4. Plots plasma profiles (4 panels) and performance (T/P vs Isp, T vs ṁ, Isp vs Vd).
5. Exports the Excel workbook and prints the nominal summary (power budget, geometry, B-field).

## Outputs (`outputs/`)
- `MyHET_7mN_plasma.png`
- `MyHET_7mN_performance.png`
- `MyHET_7mN_results.xlsx`: sheets Plasma Properties, Performance Summary, 2D Performance Grid, Magnetic Field

## Variables used by later scripts
`sol`, `sol_avg`, `my_config`, `my_geometry`, `z_vec`, `B_vec`, `w_new`, `Vd_nom`, `mdot_ref`, `α_inner`, `α_outer`.

## Notes
- Points near the discharge-mode transition (low ṁ, low Vd) oscillate strongly; quote thrust as ±5 %.
- Isp uses g₀ = 9.80665 m/s².
