# Derived_Quantities.jl

Computes derived plasma and performance quantities from the averaged solution, makes a 6-panel figure, and exports everything to Excel with live formulas.

## Run
```julia
include("My_HET.jl")
include("2D axisymmetric cross section.jl")
include("Visualise thruster 2d.jl")
include("Derived_Quantities.jl")
```
Run after the visualiser so it can shade the measured zones. If the zones are missing it falls back to a 0.6·L / B-peak / exit convention and warns.

## Quantities
**Profiles along the axis**
- Electric field E = −dφ/dz
- Ion velocity from energy conservation
- Ionisation rate S_iz = k_iz · nn · ni (Goebel k_iz fit)
- Hall parameter, classical ω_ce/ν_en and **effective** 1/(α + ν_en/ω_ce), bounded by 1/α
- Electron Larmor radius (B floor 1e-6 T)
- E×B drift velocity

**Scalars**
- Δφ, S_iz-weighted exit velocity, Isp from the ion velocity, thrust estimate
- η_m (propellant utilisation) from the beam current
- **η_v,ion** = ion-energy weighted ⟨E_ion⟩/Vd, η_beam = η_m · η_v
- Beam power, E_max, S_iz peak and its FWHM
- Cross-check against the simulator's thrust and Isp. The beam estimate is an upper bound.

## Figure panels
E-field, ion velocity, ionisation source, Hall parameter (classical vs effective, log axis), Larmor radius (log axis, with w and w/10 lines), E×B drift.

## Outputs (`outputs/`)
- `MyHET_derived.png`
- `MyHET_derived_data.xlsx` with 8 sheets: Constants, Electric_Field, Ion_Velocity, Ionisation_Source, Hall_Parameter, Larmor_Radius, ExB_Drift, Scalar_Metrics. It holds the primitive values plus Excel formulas, `[Julia ref]` columns to check the formulas against the Julia values, and cross-sheet formulas on Scalar_Metrics.

## Notes
- The effective Hall parameter peaks at about 156 against the limit of 160 (1/α_inner), so the anomalous transport is saturated in the channel.
- Larmor radius is well below w/10 where the electrons are well magnetised.
