# 2D thruster schematic + measured ionisation/acceleration zones.  Needs viz_data.

using Plots
using Plots.PlotMeasures
using Printf
using Statistics
gr()

r_i   = viz_data.r_inner
r_o   = viz_data.r_outer
L_ch  = viz_data.L_ch
z_min = viz_data.z_min
z_max = viz_data.z_max

z_B    = viz_data.z_B .* 1e3
B_prof = viz_data.B_prof .* 1e4

z_cells = vec(viz_data.z_cells) .* 1e3
Te  = vec(viz_data.Te)
phi = vec(viz_data.phi)
ji  = vec(viz_data.ji)
ni  = vec(viz_data.ni) ./ 1e17
nn  = vec(viz_data.nn) ./ 1e19

Vd       = viz_data.Vd
mdot_mgs = viz_data.mdot_mgs

r_i_mm   = r_i * 1e3
r_o_mm   = r_o * 1e3
L_ch_mm  = L_ch * 1e3
z_max_mm = z_max * 1e3
z_Bpeak_mm = viz_data.z_peak * 1e3

function lerp(x, y, x0)
    x0 <= x[1]   && return y[1]
    x0 >= x[end] && return y[end]
    k = searchsortedlast(x, x0)
    return y[k] + (x0 - x[k]) / (x[k+1] - x[k]) * (y[k+1] - y[k])
end

function xcross(x, y, level; rising=true)
    if (rising && y[1] >= level) || (!rising && y[1] <= level)
        return x[1]
    end
    for k in 1:length(x)-1
        y1, y2 = y[k], y[k+1]
        if (rising && y1 < level <= y2) || (!rising && y1 > level >= y2)
            return x[k] + (level - y1) / (y2 - y1) * (x[k+1] - x[k])
        end
    end
    return NaN
end

norm01(v) = (lo = minimum(v); hi = maximum(v); hi > lo ? (v .- lo) ./ (hi - lo) : zeros(length(v)))

plume_mask = z_cells .>= L_ch_mm
ji_lo = minimum(ji[z_cells .<= 0.5 * L_ch_mm])
ji_pl = any(plume_mask) ? mean(ji[plume_mask]) : maximum(ji)
f_ji  = (ji .- ji_lo) ./ (ji_pl - ji_lo)

z_ion_lo = xcross(z_cells, f_ji, 0.10)
z_ion_50 = xcross(z_cells, f_ji, 0.50)
z_ion_hi = xcross(z_cells, f_ji, 0.90)

phi_hi = maximum(phi)
phi_lo = minimum(phi)
g_phi  = (phi_hi .- phi) ./ (phi_hi - phi_lo)

z_acc_lo = xcross(z_cells, g_phi, 0.10)
z_acc_50 = xcross(z_cells, g_phi, 0.50)
z_acc_hi = xcross(z_cells, g_phi, 0.90)

zE   = 0.5 .* (z_cells[1:end-1] .+ z_cells[2:end])
Efld = -diff(phi) ./ diff(z_cells)
Sion = diff(ji)   ./ diff(z_cells)
z_Emax = zE[argmax(Efld)]
E_max  = maximum(Efld)

z_Te_peak = z_cells[argmax(Te)]

isnan(z_ion_lo) && (z_ion_lo = 0.1 * L_ch_mm)
isnan(z_ion_hi) && (z_ion_hi = L_ch_mm)
isnan(z_ion_50) && (z_ion_50 = 0.5 * (z_ion_lo + z_ion_hi))
isnan(z_acc_lo) && (z_acc_lo = 0.5 * L_ch_mm)
isnan(z_acc_hi) && (z_acc_hi = L_ch_mm)
isnan(z_acc_50) && (z_acc_50 = 0.5 * (z_acc_lo + z_acc_hi))

z_neutral_end_mm = z_ion_lo
overlap_mm       = max(0.0, z_ion_hi - z_acc_lo)

phi_exit = lerp(z_cells, phi, L_ch_mm)
Te_exit  = lerp(z_cells, Te,  L_ch_mm)
eta_v_exit = 1.0 - phi_exit / Vd
let
    dji  = max.(diff(ji), 0.0)
    phim = 0.5 .* (phi[1:end-1] .+ phi[2:end])
    global eta_v_ion = sum(dji .* max.(phim .- phi[end], 0.0)) / max(sum(dji), 1e-30) / Vd
end
drop_in_channel = lerp(z_cells, g_phi, L_ch_mm)
ion_in_channel  = lerp(z_cells, f_ji,  L_ch_mm)
B_at_exit = lerp(z_B, B_prof, L_ch_mm) / maximum(B_prof)

println("Zones measured from the solution:")
@printf("  Neutral fill : 0.0  →  %.1f mm\n", z_neutral_end_mm)
@printf("  Ionisation   : %.1f  →  %.1f mm   (ji rise 10→90 %%, 50 %% at %.1f mm)\n", z_ion_lo, z_ion_hi, z_ion_50)
@printf("  Acceleration : %.1f  →  %.1f mm   (φ drop 10→90 %%, 50 %% at %.1f mm)\n", z_acc_lo, z_acc_hi, z_acc_50)
@printf("  Plume        : %.1f  →  %.1f mm   (channel exit → domain end)\n", L_ch_mm, z_max_mm)
@printf("  Ionisation/acceleration overlap : %.1f mm\n", overlap_mm)

println("\nDesign report (channel exit at z = $(round(L_ch_mm,digits=1)) mm):")
@printf("  B_peak       : %.1f mm   (%.0f %% of L)     B at exit = %.0f %% of peak\n", z_Bpeak_mm, 100*z_Bpeak_mm/L_ch_mm, 100*B_at_exit)
@printf("  max |E|      : %.1f mm   (%.1f V/mm)         Δ(E_max − B_peak) = %+.1f mm\n", z_Emax, E_max, z_Emax - z_Bpeak_mm)
@printf("  Te peak      : %.1f mm   (%.1f eV)           Te at exit = %.1f eV\n", z_Te_peak, maximum(Te), Te_exit)
@printf("  Ions made inside channel     : %.0f %%\n", 100 * ion_in_channel)
@printf("  Potential drop inside channel: %.0f %%   (φ_exit = %.1f V)\n", 100 * drop_in_channel, phi_exit)
@printf("  η_v,exit = 1 − φ_exit/Vd                = %.3f   (voltage still available at the exit plane — upper bound)\n", eta_v_exit)
@printf("  η_v,ion  = <ion energy>/Vd (birth-wtd)  = %.3f   (realistic: late-born ions don't see full Vd; matches Derived_Quantities)\n", eta_v_ion)
if z_acc_hi > L_ch_mm
    @printf("  [!] Acceleration zone ends %.1f mm DOWNSTREAM of the exit — %.0f %% of Vd is dropped in the plume.\n",
        z_acc_hi - L_ch_mm, 100 * (1 - drop_in_channel))
    println("      Ions born late see less than Vd (energy spread, lower η_v). Typical for a short channel with")
    println("      the B peak near the exit. Moving the peak upstream is NOT automatically better — it can collapse")
    println("      the discharge; run 'Zone_sweep.jl' to see the η_anode trade-off before changing z_peak_frac.")
else
    println("  [OK] Acceleration completes inside the channel.")
end
if overlap_mm > 0.25 * (z_ion_hi - z_ion_lo)
    @printf("  [i] Ionisation and acceleration overlap by %.1f mm — normal for a short channel with the\n", overlap_mm)
    println("      B peak near the exit; they are not cleanly separated.")
end
println("  NOTE: plume divergence cannot be obtained from a 1-D model; not shown.")

BG   = RGB(0.08, 0.08, 0.12)
WALL = RGB(0.55, 0.55, 0.60)

C_Te  = RGB(1.00, 0.55, 0.10)
C_phi = RGB(0.20, 0.85, 0.40)
C_ji  = RGB(0.60, 0.30, 1.00)
C_ni  = RGB(0.10, 0.75, 1.00)
C_nn  = RGB(1.00, 0.30, 0.45)
C_B   = RGB(0.50, 0.90, 1.00)
C_ION = :yellow
C_ACC = :deepskyblue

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

function filled_plot!(p, xv, yv, col; lbl="", lw=2.0)
    fc = RGBA(red(col), green(col), blue(col), 0.15)
    plot!(p, xv, zeros(length(xv)); color=fc, linewidth=0, label=false,
        fillrange=yv, fillcolor=fc, fillalpha=0.15)
    plot!(p, xv, yv; color=col, linewidth=lw, label=lbl)
end

function add_zones!(p)
    vspan!(p, [z_ion_lo, z_ion_hi]; alpha=0.07, color=C_ION, label=false)
    vspan!(p, [z_acc_lo, z_acc_hi]; alpha=0.09, color=C_ACC, label=false)
end

function add_markers!(p; emax=true)
    vline!(p, [L_ch_mm]; color=:white, linestyle=:dash, linewidth=1.0, alpha=0.5, label=false)
    emax && vline!(p, [z_Emax]; color=C_ACC, linestyle=:dot, linewidth=1.0, alpha=0.8, label=false)
end

function channel_band!(p, z0, z1; col=:white, a=0.1)
    z1 = min(z1, L_ch_mm)
    z1 > z0 || return p
    for (ya, yb) in ((r_i_mm, r_o_mm), (-r_o_mm, -r_i_mm))
        plot!(p, Shape([z0, z1, z1, z0], [ya, ya, yb, yb]);
            fillcolor=col, fillalpha=a, linealpha=0, linewidth=0, label=false)
    end
    return p
end

println("\nBuilding Panel A: geometry schematic...")

z_ch  = collect(range(0.0, L_ch_mm, length=200))
y_pad = r_i_mm * 0.70
y_ion = r_o_mm + 0.28 * y_pad
y_acc = r_o_mm + 0.58 * y_pad
y_top = r_o_mm + 0.88 * y_pad

pA = plot(;
    xlims         = (z_min*1e3 - 1, z_max_mm + 1),
    ylims         = (-r_o_mm - 0.45*y_pad, r_o_mm + y_pad),
    xlabel        = "Axial position  z (mm)",
    ylabel        = "Radius  r (mm)  [from centreline]",
    title         = "HET Cross-Section  |  Vd=$(Int(round(Vd))) V,  mdot=$(round(mdot_mgs,digits=4)) mg/s\n" *
                    "η_v,exit=$(round(eta_v_exit,digits=2)) (1−φ_exit/Vd, upper bound)  ·  η_v,ion=$(round(eta_v_ion,digits=2)) (ion-energy weighted)  ·  " *
                    "$(round(Int,100*drop_in_channel)) % of drop inside channel",
    titlefontsize = 10,
    legend        = :topright,
    legendfontsize = 7,
    _plt...)

hline!(pA, [0.0]; color=:white, linestyle=:dot, linewidth=0.8, alpha=0.4, label=false)

channel_band!(pA, 0.0, L_ch_mm; col=:cyan, a=0.06)
channel_band!(pA, z_ion_lo, z_ion_hi; col=C_ION, a=0.16)
channel_band!(pA, z_acc_lo, z_acc_hi; col=C_ACC, a=0.20)
hspan!(pA, [-r_i_mm, r_i_mm]; alpha=0.12, color=:gray, label=false)
vspan!(pA, [L_ch_mm, z_max_mm]; alpha=0.04, color=:white, label=false)

plot!(pA, z_ch, fill( r_o_mm, length(z_ch)); color=WALL, linewidth=4, label="Wall (BN)")
plot!(pA, z_ch, fill(-r_o_mm, length(z_ch)); color=WALL, linewidth=4, label=false)
plot!(pA, z_ch, fill( r_i_mm, length(z_ch)); color=WALL, linewidth=4, label=false)
plot!(pA, z_ch, fill(-r_i_mm, length(z_ch)); color=WALL, linewidth=4, label=false)

vline!(pA, [L_ch_mm];     color=:white, linestyle=:dash,    linewidth=1.2, alpha=0.6, label="Exit plane")
vline!(pA, [z_Bpeak_mm];  color=C_B,    linestyle=:dashdot, linewidth=1.2, alpha=0.9, label="B_max")
vline!(pA, [z_Emax];      color=C_ACC,  linestyle=:dot,     linewidth=1.2, alpha=0.9, label="E_max")

plot!(pA, [z_ion_lo, z_ion_hi], [y_ion, y_ion]; color=C_ION, linewidth=3, alpha=0.9, label=false)
plot!(pA, [z_acc_lo, z_acc_hi], [y_acc, y_acc]; color=C_ACC, linewidth=3, alpha=0.9, label=false)
annotate!(pA, 0.5*(z_ion_lo + z_ion_hi), y_ion + 0.12*y_pad,
    text(@sprintf("Ionisation  %.1f–%.1f mm", z_ion_lo, z_ion_hi), 6, C_ION, :center))
annotate!(pA, 0.5*(z_acc_lo + z_acc_hi), y_acc + 0.12*y_pad,
    text(@sprintf("Acceleration  %.1f–%.1f mm", z_acc_lo, z_acc_hi), 6, C_ACC, :center))
annotate!(pA, 0.5*z_neutral_end_mm, y_top, text("Neutral fill", 7, :white, :center))
annotate!(pA, 0.5*(L_ch_mm + z_max_mm), y_top, text("Plume", 7, :white, :center))

annot_x  = z_max_mm - 2.0
annot_y  = -r_i_mm - 1.5
line_gap = r_i_mm * 0.18
annotate!(pA, annot_x, annot_y,              text("r_o = $(round(r_o_mm, digits=1)) mm", 7, :white, :right))
annotate!(pA, annot_x, annot_y - line_gap,   text("w  = $(round(r_o_mm - r_i_mm, digits=1)) mm", 7, :yellow, :right))
annotate!(pA, annot_x, annot_y - 2*line_gap, text("r_i = $(round(r_i_mm, digits=1)) mm", 7, :white, :right))
annotate!(pA, L_ch_mm/2, -r_o_mm - 0.30*y_pad,
    text("L_ch = $(round(L_ch_mm, digits=1)) mm", 7, :white, :center))

println("Building Panel B: magnetic field...")
pB = plot(z_B, B_prof; color=C_B, linewidth=2.0,
    xlabel="z (mm)", ylabel="B (Gauss)",
    title="Magnetic Field  B(z)", titlefontsize=10, label="B(z)", _plt...)
add_zones!(pB); add_markers!(pB)
scatter!(pB, [z_Bpeak_mm], [maximum(B_prof)];
    color=C_B, markersize=5, markerstrokecolor=:white, label="B_peak")

println("Building Panel C: electron temperature...")
pC = plot(; xlabel="z (mm)", ylabel="Te (eV)",
    title="Electron Temperature  Te(z)", titlefontsize=10, _plt...)
filled_plot!(pC, z_cells, Te, C_Te; lbl="Te")
add_zones!(pC); add_markers!(pC)
scatter!(pC, [z_Te_peak], [maximum(Te)];
    color=C_Te, markersize=5, markerstrokecolor=:white, label="Peak")
annotate!(pC, z_Te_peak + 1.5, maximum(Te) * 0.93,
    text("$(round(maximum(Te),digits=1)) eV @ z=$(round(z_Te_peak,digits=1)) mm", 7, :white, :left))

println("Building Panel D: plasma potential...")
pD = plot(; xlabel="z (mm)", ylabel="phi (V)",
    title="Plasma Potential  phi(z)", titlefontsize=10, _plt...)
filled_plot!(pD, z_cells, phi, C_phi; lbl="phi")
add_zones!(pD); add_markers!(pD)
scatter!(pD, [L_ch_mm], [phi_exit]; color=C_phi, markersize=5, markerstrokecolor=:white,
    label="phi_exit = $(round(phi_exit,digits=1)) V")
annotate!(pD, 2.0, maximum(phi) * 0.92,
    text("$(round(Int,maximum(phi))) V -> $(round(Int,max(0.0,minimum(phi)))) V   (E_max=$(round(E_max,digits=1)) V/mm @ $(round(z_Emax,digits=1)) mm)",
        7, :white, :left))

println("Building Panel E: ion current density...")
pE = plot(z_cells, ji; color=C_ji, linewidth=2.0,
    xlabel="z (mm)", ylabel="ji (A/m2)",
    title="Ion Current Density  ji(z)", titlefontsize=10, label="ji", _plt...)
hline!(pE, [0.0]; color=:white, linestyle=:dot, linewidth=0.6, alpha=0.3, label=false)
add_zones!(pE); add_markers!(pE)
scatter!(pE, [z_ion_lo, z_ion_50, z_ion_hi],
    [ji_lo + f*(ji_pl - ji_lo) for f in (0.10, 0.50, 0.90)];
    color=C_ION, markersize=4, markerstrokecolor=:white, label="ji 10/50/90 %")

println("Building Panel F: ion number density...")
pF = plot(; xlabel="z (mm)", ylabel="ni (x1e17 m-3)",
    title="Ion Number Density  ni(z)", titlefontsize=10, _plt...)
filled_plot!(pF, z_cells, ni, C_ni; lbl="ni")
add_zones!(pF); add_markers!(pF)
scatter!(pF, [z_cells[argmax(ni)]], [maximum(ni)];
    color=C_ni, markersize=5, markerstrokecolor=:white, label="ni peak")

println("Building Panel G: neutral number density...")
pG = plot(; xlabel="z (mm)", ylabel="nn (x1e19 m-3)",
    title="Neutral Density  nn(z)", titlefontsize=10, _plt...)
filled_plot!(pG, z_cells, nn, C_nn; lbl="nn")
add_zones!(pG); add_markers!(pG)
nn_exit_frac = lerp(z_cells, nn, L_ch_mm) / nn[1]
annotate!(pG, 0.5*(z_max_mm), maximum(nn) * 0.55,
    text("nn(exit)/nn(anode) = $(round(nn_exit_frac,digits=2))", 7, :white, :center))

println("Building Panel H: normalised overlay...")
pH = plot(; xlabel="z (mm)", ylabel="Normalised (a.u.)",
    title="Normalised Overlay  (S_ion ∝ dji/dz,  |E| = −dφ/dz)", titlefontsize=10,
    ylims=(-0.05, 1.10), legend=:outerright, legendfontsize=7, _plt...)
plot!(pH, z_cells, norm01(Te);  color=C_Te,  linewidth=1.5, label="Te")
plot!(pH, z_cells, norm01(phi); color=C_phi, linewidth=1.5, label="phi")
plot!(pH, z_cells, norm01(ji);  color=C_ji,  linewidth=1.5, label="ji")
plot!(pH, z_cells, norm01(ni);  color=C_ni,  linewidth=1.2, label="ni")
plot!(pH, z_cells, norm01(nn);  color=C_nn,  linewidth=1.2, label="nn")
plot!(pH, z_B,     norm01(B_prof); color=C_B, linewidth=1.3, linestyle=:dash, label="B")
plot!(pH, zE, clamp.(Sion ./ max(maximum(Sion), eps()), -0.1, 1.0);
    color=C_ION, linewidth=2.0, label="S_ion")
plot!(pH, zE, Efld ./ max(E_max, eps()); color=C_ACC, linewidth=2.0, label="|E|")
add_zones!(pH); add_markers!(pH; emax=false)

println("Composing final figure...")

lay = @layout [a{0.21h}; grid(3, 2); h{0.20h}]
fig = plot(
    pA, pB, pC, pD, pE, pF, pG, pH;
    layout=lay,
    size=(1600, 2000),
    background_color=BG,
    plot_title="MyHET_7mN  —  HallThruster.jl 2-D Axisymmetric Visualisation\n" *
        "Vd=$(Int(round(Vd))) V  |  mdot=$(round(mdot_mgs,digits=4)) mg/s  |  " *
        "TwoZoneBohm(1/$(round(Int,1/α_inner)),1/$(round(Int,1/α_outer)))\n" *
        "Zones measured: ionisation = ji rise 10–90 % (S_ion=dji/dz/e) · acceleration = φ drop 10–90 % · " *
        "yellow = ionisation, blue = acceleration",
    plot_titlefontsize=11,
    plot_titlefontcolor=:white,
    left_margin=12mm,
    right_margin=10mm,
    top_margin=12mm,
    bottom_margin=10mm,
    dpi=150,
)

OUT = mkpath(joinpath(@__DIR__, "outputs"))
outfile = joinpath(OUT, "MyHET_2D_viz.png")
savefig(fig, outfile)
println("\nSaved: $(abspath(outfile))")
display(fig)
