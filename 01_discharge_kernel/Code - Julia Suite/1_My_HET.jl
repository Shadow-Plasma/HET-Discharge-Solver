# MyHET Hall thruster: nominal run, 2D (Vd, mdot) sweep, plots, Excel.  Edit the CONFIG block, then include this file.
using HallThruster
using Printf
using Plots
using Plots.PlotMeasures
using XLSX

gr()
OUT = mkpath(joinpath(@__DIR__, "outputs"))

const w_new     = 0.0067   # channel width        [m]  — 10 mm
const ratio     = 0.2841    # w / R_mean           [—]  — keep 0.25–0.35
const L_w_ratio = 3.123    # channel length / w   [—]  — keep 2.0–3.0

const B_ref      = 0.01847    # reference peak B field  [T]
const R_ref      = 0.0325   # reference mean radius   [m]
const z_peak_frac = 0.919    # B peak as fraction of L [—]  — ionization near exit
const sigma_frac  = 0.392     # Gaussian width / L      [—]

const Vd_nom   = 248      # discharge voltage    [V]
const mdot_ref = 5.6240993e-07 # anode mass flow rate [kg/s]  — 0.68 mg/s

const α_inner = 1/160
const α_outer = 1/16

const Vd_sweep   = sort(unique([Float64(Vd_nom); filter(v -> abs(v - Vd_nom) > 15, [200.0, 250.0, 300.0, 350.0, 400.0, 500.0])]))   # [V]
const mdot_mult  = [0.75, 0.85, 1.0, 1.25, 1.5, 2.0, 2.4]
const mdot_sweep = mdot_mult .* mdot_ref                                   # [kg/s]
const flux_lo = 0.4e-3
const flux_hi = 1.6e-3
const A_channel = 2π * (w_new / ratio) * w_new       # annulus area at R_mean [m²]

const g₀ = 9.80665
const domain_end = 0.05     # domain length [m]  — channel (2.5 cm) + plume
const n_cells    = 50       # EvenGrid cell count

const dt_normal       = 1e-9
const dt_lean         = 1e-9
const duration_normal = 1.2e-3
const duration_lean   = 1.2e-3
const num_save_normal = 600
const num_save_lean   = 600
const avg_frac        = 0.5      # average over the last 50 % of the run
const drift_max       = 0.10     # exclude a point if mean thrust differs >10 % between the two halves of the window

const isp_lo = 600.0    # minimum physical Isp  [s]
const isp_hi = 3000.0   # absolute cap  [s] (the ideal-Isp check below is the real limit)
const e_charge_c = 1.602176634e-19
const m_Xe_kg    = 2.1801714e-25
const pdens_max  = 0.6e6  # max discharge power per channel area [W/m²] (SPT-100 ≈ 0.34e6, BHT-200 ≈ 0.43e6) — thermal/erosion practicality
const eta_max    = 0.70   # anode efficiency above this is not credible for a 1-D Bohm-closure run
const T_lo   = 0.5e-3   # minimum physical thrust [N]
const cathode_frac = 0.07   # cathode flow as fraction of anode flow (typical 5–10 %) — for total-flow Isp only

function steady_avg(s)
    n  = length(s.t)
    f0 = max(1, round(Int, (1 - avg_frac) * n) + 1)
    avg = HallThruster.time_average(s, f0)
    T   = HallThruster.thrust(s)[f0:end]
    h   = length(T) ÷ 2
    m1, m2 = sum(T[1:h]) / h, sum(T[h+1:end]) / (length(T) - h)
    μ   = sum(T) / length(T)
    σ   = sqrt(sum((T .- μ) .^ 2) / length(T))
    return avg, abs(m2 - m1) / max(abs(μ), 1e-12), σ / max(abs(μ), 1e-12)
end

R_mean_new = w_new / ratio

my_geometry = HallThruster.Geometry1D(
    inner_radius   = R_mean_new - w_new/2,
    outer_radius   = R_mean_new + w_new/2,
    channel_length = w_new * L_w_ratio,
)

for md in mdot_sweep
    fx = md / A_channel
    (flux_lo <= fx <= flux_hi) ||
        @warn @sprintf("sweep ṁ = %.3f mg/s gives anode mass flux %.2e kg/s/m² — outside the practical window [%.1e, %.1e]",
            md*1e6, fx, flux_lo, flux_hi)
end

L      = my_geometry.channel_length
B_max  = B_ref * (R_ref / R_mean_new)
z_peak = z_peak_frac * L
sigma  = sigma_frac  * L

z_vec = collect(range(0.0, domain_end, length=100))
B_vec = B_max .* exp.(.-(z_vec .- z_peak) .^ 2 ./ (2 * sigma^2))

my_Bfield_data = HallThruster.MagneticField(
    file = "",
    z    = z_vec,
    B    = B_vec,
)

my_thruster = HallThruster.Thruster(
    name           = "MyHET_7mN",
    geometry       = my_geometry,
    magnetic_field = my_Bfield_data,
    shielded       = false,
)

my_config = HallThruster.Config(
    thruster             = my_thruster,
    discharge_voltage    = Vd_nom,
    anode_mass_flow_rate = mdot_ref,
    domain               = (0.0, domain_end),
    anom_model           = HallThruster.TwoZoneBohm(α_inner, α_outer),
)

my_sim = HallThruster.SimParams(
    grid     = HallThruster.EvenGrid(n_cells),
    num_save = num_save_lean,
    dt       = dt_lean,
    duration = duration_lean,
)

@printf("Running nominal simulation (%.0f V, %.4f mg/s)...\n", Vd_nom, mdot_ref*1e6)
@time sol = HallThruster.run_simulation(my_config, my_sim)
println("Retcode : ", sol.retcode)

sol_avg, drift_nom, osc_nom = steady_avg(sol)
@printf("Averaging window : last %.0f %% of run | half-to-half thrust drift %.1f %% | oscillation std/mean %.0f %%\n",
    avg_frac*100, drift_nom*100, osc_nom*100)
if drift_nom > drift_max
    @printf("  [!] NOMINAL POINT NOT SETTLED: thrust differs %.0f %% between the two halves of the averaging window\n", drift_nom*100)
    println("      (the grid excludes this same point). Treat the nominal thrust/Isp below as ±15 % — the discharge is")
    println("      switching between oscillation modes at this Vd/ṁ. Check discharge-current oscillation before relying on it.")
end

T   = HallThruster.thrust(sol_avg)[]
Id  = HallThruster.discharge_current(sol_avg)[]
η   = HallThruster.anode_eff(sol_avg)[]
Isp = T / (mdot_ref * g₀)
P   = Vd_nom * Id

@printf("\n── Nominal Results (%.0f V, %.4f mg/s) ──────────\n", Vd_nom, mdot_ref*1e6)
@printf("Thrust            : %.2f mN\n", T * 1e3)
@printf("Discharge current : %.2f A\n",  Id)
@printf("Power             : %.1f W\n",  P)
@printf("Isp               : %.0f s\n",  Isp)
@printf("Anode efficiency  : %.1f %%\n", η * 100)

println("\n2D Performance Grid (Vd × ṁ)")
@printf("%-8s  %-9s  %-10s  %-8s  %-9s  %-9s\n",
    "Vd(V)", "ṁ(mg/s)", "T(mN)", "Isp(s)", "P(W)", "η(%)")
println(repeat("─", 62))

grid_results = []

for Vd in Vd_sweep, mdot in mdot_sweep

    is_lean = mdot < 1.0e-6

    cfg = HallThruster.Config(
        thruster             = my_thruster,
        discharge_voltage    = Vd,
        anode_mass_flow_rate = mdot,
        domain               = (0.0, domain_end),
        anom_model           = HallThruster.TwoZoneBohm(α_inner, α_outer),
    )
    sim = HallThruster.SimParams(
        grid     = HallThruster.EvenGrid(n_cells),
        num_save = is_lean ? num_save_lean   : num_save_normal,
        dt       = is_lean ? dt_lean         : dt_normal,
        duration = is_lean ? duration_lean   : duration_normal,
    )

    s = HallThruster.run_simulation(cfg, sim)

    if s.retcode == :success
        avg, drift_sw, osc_sw = steady_avg(s)
        T_sw   = HallThruster.thrust(avg)[]
        Id_sw  = HallThruster.discharge_current(avg)[]
        η_sw   = HallThruster.anode_eff(avg)[]
        Isp_sw = T_sw / (mdot * g₀)
        P_sw   = Vd * Id_sw

        Isp_ideal = sqrt(2 * e_charge_c * Vd / m_Xe_kg) / g₀
        if drift_sw > drift_max
            @printf("%-8.0f  %-9.3f  EXCLUDED (not settled: thrust drifts %.0f%% between window halves; T=%.2f mN)\n",
                Vd, mdot*1e6, drift_sw*100, T_sw*1e3)
        elseif T_sw < T_lo || Isp_sw < isp_lo || Isp_sw > isp_hi ||
           Isp_sw > Isp_ideal || η_sw > eta_max || P_sw / A_channel > pdens_max
            @printf("%-8.0f  %-9.3f  EXCLUDED (T=%.2f mN, Isp=%.0f s [ideal %.0f], η=%.0f%%, P/A=%.0f kW/m² [max %.0f]) — unphysical or thermally impractical\n",
                Vd, mdot*1e6, T_sw*1e3, Isp_sw, Isp_ideal, η_sw*100, P_sw/A_channel/1e3, pdens_max/1e3)
        else
            @printf("%-8.0f  %-9.3f  %-10.2f  %-8.0f  %-9.1f  %-9.1f  osc %.0f%%\n",
                Vd, mdot*1e6, T_sw*1e3, Isp_sw, P_sw, η_sw*100, osc_sw*100)
            push!(grid_results, (Vd=Vd, mdot=mdot*1e6, T_mN=T_sw*1e3,
                                  Isp=Isp_sw, P_W=P_sw, eta=η_sw*100))
        end
    else
        @printf("%-8.0f  %-9.3f  FAILED (%s)\n", Vd, mdot*1e6, s.retcode)
    end

end

z_cells = sol_avg.grid .* 100
exit_x  = L * 100

p1 = Plots.plot(z_vec .* 100, B_vec .* 1e4,
    xlabel="z (cm)", ylabel="B (Gauss)",
    title="Magnetic Field Profile", label="B(z)",
    color=:blue, linewidth=2,
    titlefontsize=10, guidefontsize=9, margin=6mm, legend=:topright,
)
Plots.vline!([exit_x], color=:red, linestyle=:dash, label="channel exit")

Te = sol_avg[:Tev][1]
p2 = Plots.plot(z_cells, Te,
    xlabel="z (cm)", ylabel="Te (eV)",
    title="Electron Temperature", label="Tev",
    color=:orange, linewidth=2,
    titlefontsize=10, guidefontsize=9, margin=6mm, legend=:topright,
)
Plots.vline!([exit_x], color=:red, linestyle=:dash, label=false)

phi = sol_avg[:potential][1]
p3 = Plots.plot(z_cells, phi,
    xlabel="z (cm)", ylabel="Potential (V)",
    title="Plasma Potential", label="ϕ(z)",
    color=:green, linewidth=2,
    titlefontsize=10, guidefontsize=9, margin=6mm, legend=:topright,
)
Plots.vline!([exit_x], color=:red, linestyle=:dash, label=false)

ji = sol_avg[:ji][1]
p4 = Plots.plot(z_cells, ji,
    xlabel="z (cm)", ylabel="Ion current (A/m²)",
    title="Ion Current Density", label="ji(z)",
    color=:purple, linewidth=2,
    titlefontsize=10, guidefontsize=9, margin=6mm, legend=:bottomright,
)
Plots.vline!([exit_x], color=:red, linestyle=:dash, label=false)

fig_plasma = Plots.plot(p1, p2, p3, p4,
    layout=(2, 2), size=(1400, 900),
    plot_title="MyHET_7mN — Plasma Properties ($(Int(Vd_nom)) V, $(round(mdot_ref*1e6, digits=4)) mg/s)",
    plot_titlefontsize=13,
    left_margin=12mm, right_margin=10mm, top_margin=10mm, bottom_margin=10mm,
)

savefig(fig_plasma, joinpath(OUT, "MyHET_7mN_plasma.png"))
println("Saved → MyHET_7mN_plasma.png")
display(fig_plasma)

p_tp = Plots.plot(
    xlabel="Isp (s)", ylabel="T/P (mN/W)", title="Thrust/Power vs Isp",
    legend=:topright, titlefontsize=10, guidefontsize=9, margin=6mm,
)
for Vd in Vd_sweep
    rws = sort(filter(r -> r.Vd == Vd, grid_results), by=r -> r.Isp)
    isempty(rws) && continue
    Plots.plot!(p_tp,
        [r.Isp for r in rws], [r.T_mN/r.P_W for r in rws],
        label="$(Int(Vd)) V", linewidth=2, marker=:circle, markersize=4,
    )
end

p_T = Plots.plot(
    xlabel="Mass flow rate ṁ (mg/s)", ylabel="Thrust (mN)", title="Thrust vs Mass Flow Rate",
    legend=:topleft, titlefontsize=10, guidefontsize=9, margin=6mm,
)
for Vd in Vd_sweep
    rws = sort(filter(r -> r.Vd == Vd, grid_results), by=r -> r.mdot)
    isempty(rws) && continue
    Plots.plot!(p_T,
        [r.mdot for r in rws], [r.T_mN for r in rws],
        label="$(Int(Vd)) V", linewidth=2, marker=:circle, markersize=4,
    )
end

p_isp = Plots.plot(
    xlabel="Discharge voltage Vd (V)", ylabel="Isp (s)", title="Isp vs Discharge Voltage",
    legend=:bottomright, titlefontsize=10, guidefontsize=9, margin=6mm,
)
for mdot in mdot_sweep
    rws = sort(
        filter(r -> isapprox(r.mdot, mdot*1e6, rtol=1e-3), grid_results),
        by=r -> r.Vd,
    )
    isempty(rws) && continue
    Plots.plot!(p_isp,
        [r.Vd for r in rws], [r.Isp for r in rws],
        label="$(round(mdot*1e6, digits=2)) mg/s",
        linewidth=1.5, marker=:square, markersize=4,
    )
end

isempty(grid_results) && error("No converged/physical points in the 2D grid — nothing to plot.")
ref_pts = filter(r -> r.Vd == Float64(Vd_nom) && isapprox(r.mdot, mdot_ref*1e6, rtol=0.01), grid_results)
isempty(ref_pts) && (ref_pts = [grid_results[1]])
Vd_anchor   = ref_pts[1].Vd
Isp_anchor  = ref_pts[1].Isp
Vd_theory   = collect(range(minimum(Vd_sweep), maximum(Vd_sweep), length=100))
Isp_theory  = Isp_anchor .* sqrt.(Vd_theory ./ Vd_anchor)
Plots.plot!(p_isp, Vd_theory, Isp_theory,
    label="√Vd theory (anchored at nominal)",
    linewidth=2, linestyle=:dash, color=:black,
)

fig_perf = Plots.plot(p_tp, p_T, p_isp,
    layout=(1, 3), size=(1600, 500),
    plot_title="MyHET_7mN — Performance Characterisation",
    plot_titlefontsize=12,
    left_margin=12mm, right_margin=8mm, top_margin=10mm, bottom_margin=10mm,
)

savefig(fig_perf, joinpath(OUT, "MyHET_7mN_performance.png"))
println("Saved → MyHET_7mN_performance.png")
display(fig_perf)

nom_grid = filter(r -> r.Vd == Vd_nom && isapprox(r.mdot, mdot_ref*1e6, rtol=0.01),
                  grid_results)
if !isempty(nom_grid)
    nom        = nom_grid[1]
    T_nom      = nom.T_mN * 1e-3
    Id_nom     = nom.P_W / Vd_nom
    η_nom      = nom.eta / 100.0
    Isp_nom_xl = nom.Isp
    P_nom      = nom.P_W
else
    T_nom      = T
    Id_nom     = Id
    η_nom      = η
    Isp_nom_xl = Isp
    P_nom      = P
end

XLSX.openxlsx(joinpath(OUT, "MyHET_7mN_results.xlsx"), mode="w") do xf

    sheet1 = xf[1]
    XLSX.rename!(sheet1, "Plasma Properties")
    sheet1["A1"] = "z (cm)"
    sheet1["B1"] = "B field (Gauss)"
    sheet1["C1"] = "Electron Temp Te (eV)"
    sheet1["D1"] = "Plasma Potential (V)"
    sheet1["E1"] = "Ion Current Density (A/m²)"

    for i in eachindex(z_cells)
        sheet1[i+1, 1] = z_cells[i]
        sheet1[i+1, 2] = B_max * exp(-((z_cells[i]/100 - z_peak)^2) / (2*sigma^2)) * 1e4
        sheet1[i+1, 3] = Te[i]
        sheet1[i+1, 4] = phi[i]
        sheet1[i+1, 5] = ji[i]
    end

    XLSX.addsheet!(xf, "Performance Summary")
    sheet2 = xf[2]
    sheet2["A1"] = "Parameter"
    sheet2["B1"] = "Value"
    sheet2["C1"] = "Unit"

    summary_data = [
        "Thrust"            T_nom*1e3                       "mN"
        "Discharge Current" Id_nom                          "A"
        "Power"             P_nom                           "W"
        "Isp"               Isp_nom_xl                      "s"
        "Anode Efficiency"  η_nom*100                       "%"
        "Discharge Voltage" Vd_nom                          "V"
        "Mass Flow Rate"    mdot_ref*1e6                    "mg/s"
        "Peak B Field"      B_max*1e4                       "Gauss"
        "B Peak Location"   z_peak*100                      "cm"
        "Channel Length"    L*100                           "cm"
        "Inner Radius"      my_geometry.inner_radius*1e3    "mm"
        "Outer Radius"      my_geometry.outer_radius*1e3    "mm"
        "Mean Radius"       R_mean_new*1e3                  "mm"
        "Channel Width"     w_new*1e3                       "mm"
        "w/R_mean"          ratio                           "—"
        "L/w"               L_w_ratio                       "—"
    ]

    for i in 1:size(summary_data, 1)
        sheet2[i+1, 1] = summary_data[i, 1]
        sheet2[i+1, 2] = summary_data[i, 2]
        sheet2[i+1, 3] = summary_data[i, 3]
    end

    XLSX.addsheet!(xf, "2D Performance Grid")
    sheet3 = xf[3]
    sheet3["A1"] = "Discharge Voltage (V)"
    sheet3["B1"] = "Mass Flow (mg/s)"
    sheet3["C1"] = "Thrust (mN)"
    sheet3["D1"] = "Isp (s)"
    sheet3["E1"] = "Power (W)"
    sheet3["F1"] = "Anode Efficiency (%)"
    sheet3["G1"] = "T/P (mN/W)"

    for (i, r) in enumerate(grid_results)
        sheet3[i+1, 1] = r.Vd
        sheet3[i+1, 2] = r.mdot
        sheet3[i+1, 3] = r.T_mN
        sheet3[i+1, 4] = r.Isp
        sheet3[i+1, 5] = r.P_W
        sheet3[i+1, 6] = r.eta
        sheet3[i+1, 7] = r.T_mN / r.P_W
    end

    XLSX.addsheet!(xf, "Magnetic Field")
    sheet4 = xf[4]
    sheet4["A1"] = "z (m)"
    sheet4["B1"] = "z (cm)"
    sheet4["C1"] = "B field (Tesla)"
    sheet4["D1"] = "B field (Gauss)"

    for i in eachindex(z_vec)
        sheet4[i+1, 1] = z_vec[i]
        sheet4[i+1, 2] = z_vec[i] * 100
        sheet4[i+1, 3] = B_vec[i]
        sheet4[i+1, 4] = B_vec[i] * 1e4
    end

end

println("Excel saved → MyHET_7mN_results.xlsx")


Id_sum   = HallThruster.discharge_current(sol_avg)[]
η_c_sum  = HallThruster.current_eff(sol_avg)[]
TP_sum   = (T_nom * 1e3) / P_nom
P_sys_lo = P_nom / 0.90
P_sys_hi = P_nom / 0.85
w_ch     = my_geometry.outer_radius - my_geometry.inner_radius
w_R_sum  = w_ch / R_mean_new
L_w_sum  = L / w_ch

println("\n" * repeat("═", 56))
println("  MyHET_7mN — Nominal Point Summary")
println(repeat("═", 56))
println("  ── Operating Point ──────────────────────────────")
@printf("  Discharge voltage  :  %.0f V\n",          Vd_nom)
@printf("  Mass flow rate     :  %.4f mg/s\n",        mdot_ref*1e6)
println("  ── Performance ──────────────────────────────────")
@printf("  Thrust             :  %.2f mN\n",          T_nom*1e3)
@printf("  Isp (anode flow)   :  %.0f s\n",           Isp_nom_xl)
@printf("  Isp (total flow)   :  %.0f s   (cathode = %.0f %% of anode flow)\n",
        Isp_nom_xl / (1 + cathode_frac), 100*cathode_frac)
@printf("  Discharge power    :  %.1f W\n",           P_nom)
@printf("  System power (PPU) :  %.1f – %.1f W  (η_PPU=85–90%%)\n", P_sys_lo, P_sys_hi)
println("  ── Auxiliary power budget (steady-state, additional to PPU) ─")
println("     Cathode keeper/heater  :  2 – 5 W")
println("     Electromagnet coils    :  3 – 8 W")
println("     Flow controller/valves :  1 – 3 W")
@printf("     Total system (incl. aux):  %.0f – %.0f W\n", P_sys_lo + 6.0, P_sys_hi + 16.0)
@printf("  T/P                :  %.3f mN/W\n",        TP_sum)
@printf("  Anode efficiency   :  %.1f %%\n",          η_nom*100)
@printf("  Discharge current  :  %.3f A\n",           Id_sum)
@printf("  Current utilisation:  %.3f  (η_c = I_ion/I_d, healthy: 0.6–0.9)\n", η_c_sum)
println("  ── Geometry ─────────────────────────────────────")
@printf("  Inner radius       :  %.3f mm\n",          my_geometry.inner_radius*1e3)
@printf("  Outer radius       :  %.3f mm\n",          my_geometry.outer_radius*1e3)
@printf("  Mean radius        :  %.3f mm\n",          R_mean_new*1e3)
@printf("  Channel width      :  %.1f mm\n",          w_ch*1e3)
@printf("  Channel length     :  %.1f mm\n",          L*1e3)
@printf("  w/R_mean           :  %.3f  (healthy: 0.25–0.35)\n", w_R_sum)
@printf("  L/w                :  %.2f   (healthy: 2.0–3.0)\n",  L_w_sum)
println("  ── Magnetic Field ───────────────────────────────")
@printf("  B_peak             :  %.1f Gauss\n",       B_max*1e4)
@printf("  B peak location    :  %.1f mm from inlet\n", z_peak*1e3)
println(repeat("═", 56))
println("  Outputs:")
println("    MyHET_7mN_plasma.png      — plasma properties")
println("    MyHET_7mN_performance.png — T/P·Isp, T·ṁ, Isp·Vd")
println("    MyHET_7mN_results.xlsx    — all data, 4 sheets")
println(repeat("═", 56))
