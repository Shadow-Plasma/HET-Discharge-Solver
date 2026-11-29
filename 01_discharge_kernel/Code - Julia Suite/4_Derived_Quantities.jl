# Derived quantities (E, v_ion, S_iz, Hall parameter, Larmor radius, ExB), figure and Excel.  Run after the visualiser.

using Plots
using Plots.PlotMeasures
using Printf
using Statistics
gr()

const e_q = 1.60218e-19
const me = 9.10938e-31
const Mi = 2.18014e-25
const g0 = 9.80665
const eps0 = 8.85419e-12
const kB = 1.38065e-23

r_i = viz_data.r_inner
r_o = viz_data.r_outer
L_ch = viz_data.L_ch
z_min = viz_data.z_min
z_max = viz_data.z_max

z_B_m = vec(viz_data.z_B)
B_T = vec(viz_data.B_prof)

z_m = vec(viz_data.z_cells)
Te_eV = vec(viz_data.Te)
phi_V = vec(viz_data.phi)
ji_Am2 = vec(viz_data.ji)
ni_m3 = vec(viz_data.ni)
nn_m3 = vec(viz_data.nn)

Vd = viz_data.Vd
mdot_mgs = viz_data.mdot_mgs
mdot_kgs = mdot_mgs * 1e-6

z_mm = z_m .* 1e3
z_B_mm = z_B_m .* 1e3
L_ch_mm = L_ch * 1e3

A_ch = π * (r_o^2 - r_i^2)

function deriv(f, x)
    n = length(f)
    d = similar(f)
    for i in 2:(n-1)
        d[i] = (f[i+1] - f[i-1]) / (x[i+1] - x[i-1])
    end
    d[1] = (f[2] - f[1]) / (x[2] - x[1])
    d[n] = (f[n] - f[n-1]) / (x[n] - x[n-1])
    return d
end

E_field = -deriv(phi_V, z_m)

phi_max = maximum(phi_V)
dV = phi_max .- phi_V
dV = max.(dV, 0.0)
v_ion = sqrt.(2 .* e_q .* dV ./ Mi)

function k_iz_goebel(Te::Float64)::Float64
    Te = max(Te, 0.5)
    v_bar = sqrt(8.0 * e_q * Te / (π * me))
    if Te < 5.0
        sigma_bar = 1e-20 * (3.97 + 0.643*Te - 0.0368*Te^2) * exp(-12.127/Te)
    else
        sigma_bar = 1e-20 * (-1.031e-4 * Te^2 + 6.386 * exp(-12.127/Te))
    end
    return sigma_bar * v_bar
end
k_iz = k_iz_goebel.(Te_eV)

S_iz = k_iz .* nn_m3 .* ni_m3

k_en = 2.5e-13
nu_en = k_en .* nn_m3
omega_ce = e_q .* B_T ./ me
nu_en_interp = [nu_en[argmin(abs.(z_m .- zb))] for zb in z_B_m]
Omega_e = omega_ce ./ (nu_en_interp .+ 1.0)

a_in_d  = @isdefined(α_inner) ? α_inner : 1/160
a_out_d = @isdefined(α_outer) ? α_outer : 1/16
alpha_z   = [zb < L_ch ? a_in_d : a_out_d for zb in z_B_m]
Omega_eff = 1.0 ./ (alpha_z .+ 1.0 ./ max.(Omega_e, 1e-12))
in_ch_B   = z_B_m .<= L_ch

Te_J_interp = [Te_eV[argmin(abs.(z_m .- zb))] .* e_q for zb in z_B_m]
B_floor = 1e-6
r_L_m = sqrt.(2 .* me .* Te_J_interp) ./ (e_q .* max.(B_T, B_floor))
r_L_mm = r_L_m .* 1e3
channel_width_mm = (r_o - r_i) * 1e3

B_on_cells = [B_T[argmin(abs.(z_B_m .- zc))] for zc in z_m]
v_ExB = abs.(E_field) ./ (B_on_cells .+ 1e-10)
v_ExB_kms = v_ExB ./ 1e3

println("\n", "─"^52)
println("  DERIVED PERFORMANCE METRICS — MyHET")
println("─"^52)

phi_exit_val = phi_V[end]
phi_anode = maximum(phi_V)
delta_phi = phi_anode - phi_exit_val

dV_local = max.(phi_V .- phi_exit_val, 0.0)
v_local = sqrt.(2.0 .* e_q .* dV_local ./ Mi)

S_on_cells = k_iz .* nn_m3 .* ni_m3
weights = S_on_cells ./ max(sum(S_on_cells), 1e-30)

v_exit_ms = sum(weights .* v_local)
v_exit_kms = v_exit_ms / 1e3
Isp_calc = v_exit_ms / g0

ji_sorted = sort(abs.(ji_Am2), rev=true)
ji_top10 = mean(ji_sorted[1:max(1, div(length(ji_sorted), 10))])
I_beam = ji_top10 * A_ch
mdot_ion = I_beam * Mi / e_q

Thrust_est = mdot_ion * v_exit_ms
eta_m = min(mdot_ion / mdot_kgs, 1.0)
E_ion_mean = sum(weights .* dV_local)
eta_v = min(E_ion_mean / Vd, 1.0)
eta_beam = eta_m * eta_v
Power_in = Vd * I_beam

E_max = maximum(abs.(E_field))
z_Emax_mm = z_mm[argmax(abs.(E_field))]

S_peak = maximum(S_on_cells)
z_Speak = z_mm[argmax(S_on_cells)]
iz_half = findall(S_on_cells .>= 0.5 * S_peak)
iz_width = isempty(iz_half) ? NaN : z_mm[last(iz_half)] - z_mm[first(iz_half)]

@printf "  Δφ (acceleration potential) : %6.1f  V\n" delta_phi
@printf "  v_exit (S_iz-weighted)      : %6.2f  km/s\n" v_exit_kms
@printf "  Isp    (ion velocity / g0)  : %6.0f  s   (excludes η_m; effective = %.0f s)\n" Isp_calc Isp_calc*eta_m
@printf "  Thrust estimate             : %6.2f  mN\n" Thrust_est * 1e3
@printf "  η_m  (propellant util.)     : %6.1f  %%\n" eta_m * 100
@printf "  η_v,ion (ion-energy weighted <E_ion>/Vd) : %6.1f  %%   (<E_ion> = %.1f V; the 2D plot's η_v,exit = 1−φ_exit/Vd is its upper bound)\n" eta_v * 100 E_ion_mean
@printf "  η_beam (η_m × η_v)          : %6.1f  %%\n" eta_beam * 100
@printf "  Power (beam estimate)       : %6.1f  W\n" Power_in
@printf "  E_max                       : %6.1f  kV/m  at z = %.1f mm\n" E_max/1e3 z_Emax_mm
@printf "  S_iz peak                   : %6.2e  m⁻³s⁻¹  at z = %.1f mm\n" S_peak z_Speak
@printf "  Ionisation zone FWHM        : %6.1f  mm\n" iz_width
@printf "  Hall param. classical ω_ce/ν_en : %6.0f  peak  (collisions with neutrals only)\n" maximum(Omega_e)
@printf "  Hall param. EFFECTIVE (anomalous): %5.0f  peak in channel  (limit 1/α_inner = %.0f)\n" maximum(Omega_eff[in_ch_B]) 1/a_in_d
if @isdefined(sol_avg) && @isdefined(mdot_ref)
    T_sim_x   = HallThruster.thrust(sol_avg)[]
    Isp_sim_x = T_sim_x / (mdot_ref * g0)
    @printf "  ── cross-check vs HallThruster.jl ──\n"
    @printf "  Simulator thrust / Isp      : %6.2f mN / %5.0f s\n" T_sim_x*1e3 Isp_sim_x
    @printf "  Beam estimate is %+.0f %% (thrust) / %+.0f %% (effective Isp) vs simulator — it ignores electron/ion energy\n" 100*(Thrust_est/T_sim_x-1) 100*(Isp_calc*eta_m/Isp_sim_x-1)
    println("  losses and the plume potential tail, so treat it as an upper bound, not a prediction.")
end
println("─"^52)

BG = RGB(0.08, 0.08, 0.12)
C_Te = RGB(1.00, 0.55, 0.10)
C_phi = RGB(0.20, 0.85, 0.40)
C_ji = RGB(0.60, 0.30, 1.00)
C_ni = RGB(0.10, 0.75, 1.00)
C_nn = RGB(1.00, 0.30, 0.45)
C_B = RGB(0.50, 0.90, 1.00)
C_E = RGB(1.00, 0.85, 0.20)
C_v = RGB(0.80, 0.60, 1.00)
C_S = RGB(0.30, 1.00, 0.60)
C_Om = RGB(1.00, 0.60, 0.80)
C_rL = RGB(0.60, 0.90, 1.00)

_plt = (
    background_color=BG,
    background_color_inside=BG,
    foreground_color=:white,
    foreground_color_axis=:white,
    foreground_color_text=:white,
    foreground_color_grid=RGBA(1, 1, 1, 0.08),
    gridalpha=0.15,
    gridlinewidth=0.5,
    tickfontcolor=:white,
    guidefontcolor=:white,
    titlefontcolor=:white,
    legendfontcolor=:white,
    legendbackground_color=RGBA(0.08, 0.08, 0.12, 0.7),
    framestyle=:box,
    tick_direction=:out,
    minorticks=true,
    fontfamily="DejaVu Sans",
)

if @isdefined(z_ion_lo) && @isdefined(z_acc_lo)
    _zi0, _zi1, _za0, _za1 = z_ion_lo, z_ion_hi, z_acc_lo, z_acc_hi
else
    @warn "Measured zones not found (run the visualiser first) — falling back to 0.6·L / B-peak / exit convention"
    _zi0, _zi1 = 0.60 * L_ch_mm, viz_data.z_peak * 1e3
    _za0, _za1 = viz_data.z_peak * 1e3, L_ch_mm
end

function add_zones!(p)
    vspan!(p, [_zi0, _zi1]; alpha=0.07, color=:yellow, label=false)
    vspan!(p, [_za0, _za1]; alpha=0.10, color=:deepskyblue, label=false)
    vline!(p, [L_ch_mm]; color=:white, linestyle=:dash, linewidth=1.0, alpha=0.5, label=false)
end

println("Building Panel 1: Electric field...")
p1 = plot(z_mm, E_field ./ 1e3;
    color=C_E, linewidth=2.0,
    xlabel="z (mm)", ylabel="E  (kV/m)",
    title="Electric Field  E(z) = −dφ/dz", titlefontsize=10,
    label="E(z)", _plt...)
hline!(p1, [0.0]; color=:white, linestyle=:dot, linewidth=0.6, alpha=0.3, label=false)
add_zones!(p1)
scatter!(p1, [z_Emax_mm], [E_max/1e3];
    color=C_E, markersize=5, markerstrokecolor=:white,
    label="E_max = $(round(E_max/1e3, digits=1)) kV/m")
annotate!(p1, z_Emax_mm+1.5, E_max/1e3*0.90,
    text("$(round(E_max/1e3,digits=1)) kV/m\n@ z=$(round(z_Emax_mm,digits=1)) mm",
        7, :white, :left))

println("Building Panel 2: Ion velocity...")
p2 = plot(z_mm, v_ion ./ 1e3;
    color=C_v, linewidth=2.0,
    xlabel="z (mm)", ylabel="v_ion  (km/s)",
    title="Ion Velocity  v(z) from Energy Conservation", titlefontsize=10,
    label="v_ion", _plt...)
add_zones!(p2)
annotate!(p2, 35.0, maximum(v_ion)/1e3 * 0.90,
    text("v_exit = $(round(v_exit_kms, digits=1)) km/s\nIsp = $(round(Isp_calc, digits=0)) s",
        8, :white, :left))

println("Building Panel 3: Ionisation source...")
p3 = plot(z_mm, S_iz ./ 1e22;
    color=C_S, linewidth=2.0,
    xlabel="z (mm)", ylabel="S_iz  (×10²² m⁻³s⁻¹)",
    title="Ionisation Source  S_iz = k_iz(Te)·nn·ni", titlefontsize=10,
    label="S_iz", _plt...)
add_zones!(p3)
scatter!(p3, [z_Speak], [S_peak/1e22];
    color=C_S, markersize=5, markerstrokecolor=:white, label="Peak")
annotate!(p3, z_Speak+1.5, S_peak/1e22*0.88,
    text("Peak @ z=$(round(z_Speak,digits=1)) mm\nFWHM ≈ $(round(iz_width,digits=1)) mm",
        7, :white, :left))

println("Building Panel 4: Hall parameter...")
p4 = plot(z_B_mm, max.(Omega_e, 1e-2);
    color=C_Om, linewidth=1.5, linestyle=:dash, yscale=:log10,
    xlabel="z (mm)", ylabel="Hall parameter  Ω  (log)",
    title="Electron Hall Parameter — classical vs effective", titlefontsize=10,
    label="classical  ω_ce/ν_en", legendfontsize=7, _plt...)
plot!(p4, z_B_mm, max.(Omega_eff, 1e-2); color=:white, linewidth=2.2,
    label="effective  1/(α + ν_en/ω_ce)")
hline!(p4, [1.0]; color=:white, linestyle=:dot, linewidth=0.8, alpha=0.5,
    label="Ω = 1  (magnetised threshold)")
add_zones!(p4)
annotate!(p4, 1.0, 2.0,
    text("classical max = $(round(Int, maximum(Omega_e)))   |   effective max (channel) = $(round(Int, maximum(Omega_eff[in_ch_B])))   [limit 1/α = $(round(Int,1/a_in_d))]",
        7, :white, :left))

println("Building Panel 5: Larmor radius...")
r_L_ratio = r_L_mm ./ channel_width_mm
r_L_min_ch = minimum(r_L_mm[in_ch_B])
p5 = plot(z_B_mm, max.(r_L_mm, 1e-3);
    color=C_rL, linewidth=2.0, yscale=:log10,
    xlabel="z (mm)", ylabel="r_L  (mm, log)",
    title="Electron Larmor Radius  r_L(z)", titlefontsize=10,
    label="r_L", legendfontsize=7, _plt...)
hline!(p5, [channel_width_mm];
    color=:yellow, linestyle=:dash, linewidth=1.0, alpha=0.7,
    label="channel width = $(round(channel_width_mm, digits=1)) mm")
hline!(p5, [channel_width_mm / 10];
    color=:orange, linestyle=:dot, linewidth=1.0, alpha=0.8,
    label="w/10 (strongly magnetised below)")
add_zones!(p5)
annotate!(p5, 22.0, 3.0,
    text("min r_L in channel = $(round(r_L_min_ch, digits=2)) mm  ($(round(100*r_L_min_ch/channel_width_mm, digits=1)) % of w)",
        7, :white, :left))

println("Building Panel 6: ExB drift...")
p6 = plot(z_mm, v_ExB_kms;
    color=C_B, linewidth=2.0,
    xlabel="z (mm)", ylabel="v_ExB  (km/s)",
    title="E×B Drift Velocity  v_ExB = E/B", titlefontsize=10,
    label="v_ExB", _plt...)
add_zones!(p6)
scatter!(p6, [z_mm[argmax(v_ExB_kms)]], [maximum(v_ExB_kms)];
    color=C_B, markersize=5, markerstrokecolor=:white, label="Peak drift")
annotate!(p6, z_mm[argmax(v_ExB_kms)]+1.5, maximum(v_ExB_kms)*0.90,
    text("$(round(maximum(v_ExB_kms),digits=0)) km/s", 7, :white, :left))

println("Composing derived-quantities figure...")

fig2 = plot(
    p1, p2,
    p3, p4,
    p5, p6;
    layout=(3, 2),
    size=(1600, 1350),
    background_color=BG,
    plot_title="MyHET  —  Derived Plasma Quantities\n" *
        "Vd=$(Int(round(Vd))) V  |  mdot=$(round(mdot_mgs,digits=4)) mg/s  |  TwoZoneBohm(1/160,1/16)",
    plot_titlefontsize=11,
    plot_titlefontcolor=:white,
    left_margin=12mm,
    right_margin=10mm,
    top_margin=10mm,
    bottom_margin=10mm,
    dpi=150,
)

OUT = mkpath(joinpath(@__DIR__, "outputs"))
outfile2 = joinpath(OUT, "MyHET_derived.png")
savefig(fig2, outfile2)
println("\nSaved: $(abspath(outfile2))")
display(fig2)

println("\nExporting data to Excel (with live formulas)...")
using XLSX

xlsx_file = joinpath(OUT, "MyHET_derived_data.xlsx")

N_cells = length(z_mm)
N_B = length(z_B_mm)

XLSX.openxlsx(xlsx_file, mode="w") do xf

    sh1 = XLSX.addsheet!(xf, "Constants")
    sh1["A1"] = "Name"
    sh1["B1"] = "Value"
    sh1["C1"] = "Unit"
    sh1["D1"] = "Description"
    sh1["A2"] = "e_q"
    sh1["B2"] = 1.60218e-19
    sh1["C2"] = "C"
    sh1["D2"] = "Elementary charge"
    sh1["A3"] = "me"
    sh1["B3"] = 9.10938e-31
    sh1["C3"] = "kg"
    sh1["D3"] = "Electron mass"
    sh1["A4"] = "Mi"
    sh1["B4"] = 2.18014e-25
    sh1["C4"] = "kg"
    sh1["D4"] = "Natural Xe standard atomic weight (131.293 u)"
    sh1["A5"] = "g0"
    sh1["B5"] = 9.80665
    sh1["C5"] = "m/s²"
    sh1["D5"] = "Standard gravity"
    sh1["A6"] = "k_en"
    sh1["B6"] = 2.5e-13
    sh1["C6"] = "m³/s"
    sh1["D6"] = "e-n momentum transfer coeff (Xe ~10 eV)"
    sh1["A7"] = "kiz_Te_thr"
    sh1["B7"] = 5.0
    sh1["C7"] = "eV"
    sh1["D7"] = "Goebel k_iz piecewise threshold Te"
    sh1["A8"] = "kiz_E_thr"
    sh1["B8"] = 12.127
    sh1["C8"] = "eV"
    sh1["D8"] = "Goebel k_iz ionisation threshold (Xe IP in fit)"
    sh1["A9"] = "Vd"
    sh1["B9"] = Vd
    sh1["C9"] = "V"
    sh1["D9"] = "Discharge voltage"
    sh1["A10"] = "mdot_kgs"
    sh1["B10"] = mdot_kgs
    sh1["C10"] = "kg/s"
    sh1["D10"] = "Propellant mass flow rate"
    sh1["A11"] = "A_ch_m2"
    sh1["B11"] = A_ch
    sh1["C11"] = "m²"
    sh1["D11"] = "Channel cross-section area"
    sh1["A12"] = "ch_w_mm"
    sh1["B12"] = channel_width_mm
    sh1["C12"] = "mm"
    sh1["D12"] = "Channel width r_o - r_i"

    sh2 = XLSX.addsheet!(xf, "Electric_Field")
    sh2["A1"] = "z_mm"
    sh2["B1"] = "phi_V"
    sh2["C1"] = "E_kVm [formula]"
    sh2["D1"] = "E_kVm [Julia ref]"
    sh2["E1"] = "Formula used"

    sh2["E2"] = "C = -(phi[i+1]-phi[i-1])/(z[i+1]-z[i-1]) /1000  (central diff; edge rows use forward/backward)"

    for i in 1:N_cells
        r = i + 1
        sh2["A$r"] = z_mm[i]
        sh2["B$r"] = phi_V[i]
        if i == 1
            sh2["C$r"] = XLSX.Formula("=-(B3-B2)/((A3-A2)*1E-3)/1000")
        elseif i == N_cells
            prev = r - 1
            sh2["C$r"] = XLSX.Formula("=-(B$(r)-B$(r-1))/((A$(r)-A$(r-1))*1E-3)/1000")
        else
            nxt = r + 1
            prv = r - 1
            sh2["C$r"] = XLSX.Formula("=-(B$nxt-B$prv)/((A$nxt-A$prv)*1E-3)/1000")
        end
        sh2["D$r"] = E_field[i] / 1e3
    end

    sh3 = XLSX.addsheet!(xf, "Ion_Velocity")
    sh3["A1"] = "z_mm"
    sh3["B1"] = "phi_V"
    sh3["C1"] = "phi_max_V [formula]"
    sh3["D1"] = "dV_V [formula]"
    sh3["E1"] = "v_ion_kms [formula]"
    sh3["F1"] = "v_ion_kms [Julia ref]"
    sh3["G1"] = "Formula: v = SQRT(2*e_q*dV/Mi)/1000"

    for i in 1:N_cells
        r = i + 1
        sh3["A$r"] = z_mm[i]
        sh3["B$r"] = phi_V[i]
        sh3["C$r"] = XLSX.Formula("=MAX(\$B\$2:\$B\$$(N_cells+1))")
        sh3["D$r"] = XLSX.Formula("=MAX(C$r-B$r,0)")
        sh3["E$r"] = XLSX.Formula("=SQRT(2*Constants!\$B\$2*D$r/Constants!\$B\$4)/1000")
        sh3["F$r"] = v_ion[i] / 1e3
    end

    sh4 = XLSX.addsheet!(xf, "Ionisation_Source")
    sh4["A1"] = "z_mm"
    sh4["B1"] = "Te_eV"
    sh4["C1"] = "nn_m3"
    sh4["D1"] = "ni_m3"
    sh4["E1"] = "k_iz [formula]"
    sh4["F1"] = "S_iz [formula]"
    sh4["G1"] = "S_iz_1e22 [formula]"
    sh4["H1"] = "weight [formula]"
    sh4["I1"] = "k_iz [Julia ref]"
    sh4["J1"] = "S_iz [Julia ref]"
    sh4["K1"] = "Formula notes"
    sh4["K2"] = "k_iz = Goebel&Katz(2008) AppE piecewise IF(Te<5,...) formula  |  S_iz = k_iz*nn*ni  |  weight = S_iz/SUM(S_iz)"

    for i in 1:N_cells
        r = i + 1
        sh4["A$r"] = z_mm[i]
        sh4["B$r"] = Te_eV[i]
        sh4["C$r"] = nn_m3[i]
        sh4["D$r"] = ni_m3[i]
        sh4["E$r"] = XLSX.Formula(
            "=IF(MAX(B$r,0.5)<Constants!\$B\$7," *
                "1E-20*(3.97+0.643*MAX(B$r,0.5)-0.0368*MAX(B$r,0.5)^2)*EXP(-Constants!\$B\$8/MAX(B$r,0.5))," *
                "1E-20*(-1.031E-4*MAX(B$r,0.5)^2+6.386*EXP(-Constants!\$B\$8/MAX(B$r,0.5))))" *
                "*SQRT(8*Constants!\$B\$2*MAX(B$r,0.5)/(PI()*Constants!\$B\$3))")
        sh4["F$r"] = XLSX.Formula("=E$r*C$r*D$r")
        sh4["G$r"] = XLSX.Formula("=F$r/1E22")
        sh4["H$r"] = XLSX.Formula("=F$r/SUM(\$F\$2:\$F\$$(N_cells+1))")
        sh4["I$r"] = k_iz[i]
        sh4["J$r"] = S_iz[i]
    end

    sh5 = XLSX.addsheet!(xf, "Hall_Parameter")
    sh5["A1"] = "z_B_mm"
    sh5["B1"] = "B_T"
    sh5["C1"] = "nu_en_interp_s"
    sh5["D1"] = "omega_ce [formula]"
    sh5["E1"] = "Omega_e [formula]"
    sh5["F1"] = "omega_ce [Julia ref]"
    sh5["G1"] = "Omega_e [Julia ref]"
    sh5["H1"] = "Formula notes"
    sh5["H2"] = "omega_ce = e_q*B/me  |  Omega_e = omega_ce/(nu_en+1)"

    for i in 1:N_B
        r = i + 1
        sh5["A$r"] = z_B_mm[i]
        sh5["B$r"] = B_T[i]
        sh5["C$r"] = nu_en_interp[i]
        sh5["D$r"] = XLSX.Formula("=Constants!\$B\$2*B$r/Constants!\$B\$3")
        sh5["E$r"] = XLSX.Formula("=D$r/(C$r+1)")
        sh5["F$r"] = omega_ce[i]
        sh5["G$r"] = Omega_e[i]
    end

    sh6 = XLSX.addsheet!(xf, "Larmor_Radius")
    sh6["A1"] = "z_B_mm"
    sh6["B1"] = "B_T"
    sh6["C1"] = "Te_interp_eV"
    sh6["D1"] = "Te_J [formula]"
    sh6["E1"] = "r_L_m [formula]"
    sh6["F1"] = "r_L_mm [formula]"
    sh6["G1"] = "r_L_ratio [formula]"
    sh6["H1"] = "r_L_mm [Julia ref]"
    sh6["I1"] = "Formula notes"
    sh6["I2"] = "r_L = SQRT(2*me*Te_J)/(e_q*MAX(B,1E-6))*1000  |  ratio = r_L_mm / ch_width_mm"

    for i in 1:N_B
        r = i + 1
        sh6["A$r"] = z_B_mm[i]
        sh6["B$r"] = B_T[i]
        sh6["C$r"] = Te_J_interp[i] / e_q
        sh6["D$r"] = XLSX.Formula("=C$r*Constants!\$B\$2")
        sh6["E$r"] = XLSX.Formula("=SQRT(2*Constants!\$B\$3*D$r)/(Constants!\$B\$2*MAX(B$r,1E-6))")
        sh6["F$r"] = XLSX.Formula("=E$r*1000")
        sh6["G$r"] = XLSX.Formula("=F$r/Constants!\$B\$12")
        sh6["H$r"] = r_L_mm[i]
    end

    sh7 = XLSX.addsheet!(xf, "ExB_Drift")
    sh7["A1"] = "z_mm"
    sh7["B1"] = "E_kVm"
    sh7["C1"] = "B_on_cells_G"
    sh7["D1"] = "E_Vm [formula]"
    sh7["E1"] = "B_T_cell [formula]"
    sh7["F1"] = "v_ExB_kms [formula]"
    sh7["G1"] = "v_ExB_kms [Julia ref]"
    sh7["H1"] = "Formula notes"
    sh7["H2"] = "v_ExB = ABS(E[V/m]) / (B[T]+1e-10) / 1000  km/s"

    for i in 1:N_cells
        r = i + 1
        sh7["A$r"] = z_mm[i]
        sh7["B$r"] = E_field[i] / 1e3
        sh7["C$r"] = B_on_cells[i] * 1e4
        sh7["D$r"] = XLSX.Formula("=B$r*1000")
        sh7["E$r"] = XLSX.Formula("=C$r/10000")
        sh7["F$r"] = XLSX.Formula("=ABS(D$r)/(E$r+1E-10)/1000")
        sh7["G$r"] = v_ExB_kms[i]
    end

    sh8 = XLSX.addsheet!(xf, "Scalar_Metrics")
    sh8["A1"] = "Parameter"
    sh8["B1"] = "Value [Excel formula]"
    sh8["C1"] = "Unit"
    sh8["D1"] = "Formula / Notes"

    ecr = N_cells + 1
    ebr = N_B + 1

    scalar_rows = [
        ("── Operating conditions ──", "", "", ""),
        ("Discharge voltage Vd",
            "=Constants!B9",
            "V", "Constants!B9"),
        ("Mass flow rate mdot",
            "=Constants!B10*1E6",
            "mg/s", "Constants!B10 × 1e6"),
        ("Channel area A_ch",
            "=Constants!B11*1E4",
            "cm²", "Constants!B11 × 1e4"),
        ("", "", "", ""),

        ("── Potential & field ──", "", "", ""),
        ("Anode potential φ_max",
            "=MAX(Electric_Field!B2:B$(ecr))",
            "V", "MAX(Electric_Field!phi_V)"),
        ("Exit potential φ_exit",
            "=Electric_Field!B$(ecr)",
            "V", "Electric_Field!phi_V[last row]"),
        ("Acceleration potential Δφ",
            "=B8-B9",
            "V", "φ_max − φ_exit  (B9−B10)"),
        ("Peak |E| E_max",
            "=MAX(ABS(Electric_Field!C2:C$(ecr)))*1000",
            "kV/m", "MAX(ABS(Electric_Field!E_kVm_formula))*1000"),
        ("z at E_max",
            "=INDEX(Electric_Field!A2:A$(ecr),MATCH(MAX(ABS(Electric_Field!C2:C$(ecr))),ABS(Electric_Field!C2:C$(ecr)),0))",
            "mm", "INDEX/MATCH on |E_kVm| column C"),
        ("", "", "", ""),

        ("── Ionisation zone ──", "", "", ""),
        ("S_iz peak",
            "=MAX(Ionisation_Source!F2:F$(ecr))",
            "m⁻³s⁻¹", "MAX(Ionisation_Source!S_iz formula col F)"),
        ("z at S_iz peak",
            "=INDEX(Ionisation_Source!A2:A$(ecr),MATCH(MAX(Ionisation_Source!F2:F$(ecr)),Ionisation_Source!F2:F$(ecr),0))",
            "mm", "INDEX/MATCH on S_iz col F"),
        ("", "", "", ""),

        ("── Derived performance ──", "", "", ""),
        ("Ion exit velocity v_exit (S_iz-weighted)",
            "=SUMPRODUCT(Ionisation_Source!H2:H$(ecr),Ion_Velocity!E2:E$(ecr))",
            "km/s", "SUMPRODUCT(weight, v_ion_kms)"),
        ("Specific impulse Isp",
            "=B19*1000/Constants!B5",
            "s", "v_exit_ms / g0  → B19*1000/g0"),
        ("", "", "", ""),

        ("── Hall & magnetisation ──", "", "", ""),
        ("Peak Hall parameter Ω_e",
            "=MAX(Hall_Parameter!E2:E$(ebr))",
            "—", "MAX(Hall_Parameter!Omega_e formula col E)"),
        ("Peak effective Hall parameter in channel (anomalous α included)",
            round(maximum(Omega_eff[in_ch_B]), digits=1),
            "—", "Julia value: 1/(α + ν_en/ω_ce); bounded by 1/α_inner"),
        ("Min Larmor radius r_L",
            "=MIN(Larmor_Radius!F2:F$(ebr))",
            "mm", "MIN(Larmor_Radius!r_L_mm formula col F)"),
        ("Channel width",
            "=Constants!B12",
            "mm", "Constants!ch_w_mm"),
        ("", "", "", ""),

        ("── E×B drift ──", "", "", ""),
        ("Peak v_ExB",
            "=MAX(ExB_Drift!F2:F$(ecr))",
            "km/s", "MAX(ExB_Drift!v_ExB_kms formula col F)"),
        ("z at peak v_ExB",
            "=INDEX(ExB_Drift!A2:A$(ecr),MATCH(MAX(ExB_Drift!F2:F$(ecr)),ExB_Drift!F2:F$(ecr),0))",
            "mm", "INDEX/MATCH on v_ExB col F"),
    ]

    for (i, row) in enumerate(scalar_rows)
        r = i + 1
        sh8["A$r"] = row[1]
        if row[2] isa AbstractString && row[2] != "" && startswith(row[2], "=")
            sh8["B$r"] = XLSX.Formula(row[2])
        else
            sh8["B$r"] = row[2]
        end
        sh8["C$r"] = row[3]
        sh8["D$r"] = row[4]
    end

end

println("Excel saved → $(abspath(xlsx_file))")
println("  Sheets: Constants | Electric_Field | Ion_Velocity | Ionisation_Source |")
println("          Hall_Parameter | Larmor_Radius | ExB_Drift | Scalar_Metrics")
println("  Formula columns labelled [formula]; primitive inputs labelled with no suffix.")
println("  Julia [ref] columns provided for cross-check — values should match.")
