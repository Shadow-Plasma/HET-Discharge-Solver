# Extracts geometry, B profile and plasma profiles from My_HET.jl results into `viz_data`.

using Printf

r_inner = my_geometry.inner_radius
r_outer = my_geometry.outer_radius
L_ch = my_geometry.channel_length
z_domain = my_config.domain

@printf("── Geometry ──────────────────────────────\n")
@printf("  Inner radius   : %.1f mm\n", r_inner * 1e3)
@printf("  Outer radius   : %.1f mm\n", r_outer * 1e3)
@printf("  Channel width  : %.1f mm\n", (r_outer - r_inner) * 1e3)
@printf("  Channel length : %.1f mm\n", L_ch * 1e3)
@printf("  Domain         : %.0f → %.0f mm\n", z_domain[1]*1e3, z_domain[2]*1e3)

z_B = z_vec
B_prof = B_vec
B_peak = maximum(B_prof)
z_peak_B = z_B[argmax(B_prof)]

@printf("\n── Magnetic Field ────────────────────────\n")
@printf("  B_max          : %.1f Gauss  (%.4f T)\n", B_peak*1e4, B_peak)
@printf("  Peak location  : z = %.2f mm  (%.1f%% of channel)\n",
    z_peak_B*1e3, z_peak_B/L_ch*100)
@printf("  z_vec length   : %d points\n", length(z_B))

z_cells = sol_avg.grid
Te_prof = sol_avg[:Tev][1]
phi_prof = sol_avg[:potential][1]
ji_prof = sol_avg[:ji][1]

frame_avg = sol_avg.frames[end]
ni_prof = frame_avg.ions[:Xe][1].n
nn_prof = frame_avg.neutrals[:Xe].n

@printf("\n── Plasma Profile ────────────────────────\n")
@printf("  Grid cells     : %d points\n", length(z_cells))
@printf("  z range        : %.2f → %.2f mm\n", minimum(z_cells)*1e3, maximum(z_cells)*1e3)
@printf("  Te  range      : %.1f → %.1f eV  (peak at z = %.2f mm)\n",
    minimum(Te_prof), maximum(Te_prof),
    z_cells[argmax(Te_prof)]*1e3)
@printf("  φ (Plasma potential) range      : %.1f → %.1f V\n", minimum(phi_prof), maximum(phi_prof))
@printf("  ji (Ion Current) range      : %.2e → %.2e A/m²\n", minimum(ji_prof), maximum(ji_prof))
@printf("  ni (Ion density) range      : %.2e → %.2e m⁻³\n", minimum(ni_prof), maximum(ni_prof))
@printf("  nn (Neutral density) range      : %.2e → %.2e m⁻³\n", minimum(nn_prof), maximum(nn_prof))

Vd = my_config.discharge_voltage

mdot = try
    my_config.propellants[1].flow_rate
catch
    mdot_ref
end

@printf("\n── Operating Conditions ──────────────────\n")
@printf("  Discharge voltage : %.0f V\n", Vd)
@printf("  Mass flow rate    : %.4f mg/s\n", mdot*1e6)

let ok = true
    if !isapprox(r_outer - r_inner, w_new; rtol=1e-6)
        @warn "Geometry in memory (w = $(round((r_outer-r_inner)*1e3,digits=2)) mm) ≠ w_new in My_HET.jl ($(w_new*1e3) mm) — stale session?"
        ok = false
    end
    if !isapprox(Vd, Vd_nom; rtol=1e-9)
        @warn "my_config Vd = $Vd V ≠ Vd_nom = $Vd_nom V — stale session?"
        ok = false
    end
    if !isapprox(mdot, mdot_ref; rtol=1e-3)
        @warn "mdot in config = $(mdot*1e6) mg/s ≠ mdot_ref = $(mdot_ref*1e6) mg/s — stale session?"
        ok = false
    end
    ok && println("\n  [OK] viz inputs match My_HET.jl CONFIG (not stale).")
end

viz_data = (
    r_inner=r_inner,
    r_outer=r_outer,
    L_ch=L_ch,
    z_min=z_domain[1],
    z_max=z_domain[2],

    z_B=z_B,
    B_prof=B_prof,
    z_peak=z_peak_B,

    z_cells=z_cells,
    Te=Te_prof,
    phi=phi_prof,
    ji=ji_prof,
    ni=ni_prof,
    nn=nn_prof,

    Vd=Vd,
    mdot_mgs=mdot * 1e6,
)

println("\n── viz_data bundle ready ─────────────────")
println("  Fields: ", keys(viz_data))
println("\nData extraction complete. Ready for visualizer.")
