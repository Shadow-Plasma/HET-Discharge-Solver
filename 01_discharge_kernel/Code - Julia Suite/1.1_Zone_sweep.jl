# Sweeps the B-peak position (z_peak_frac) at the nominal design; reports zones, thrust, Isp, efficiencies.
# Standalone. Keep the CONFIG equal to My_HET.jl.
using HallThruster, Printf, Statistics, Plots, Plots.PlotMeasures
gr()
OUT = mkpath(joinpath(@__DIR__, "outputs"))

const ZS_w          = 0.0067
const ZS_ratio      = 0.2841
const ZS_L_w        = 3.123
const ZS_B_ref      = 0.01847
const ZS_R_ref      = 0.0325
const ZS_sigma_frac = 0.392
const ZS_Vd         = 248.0
const ZS_mdot       = 5.6240993e-07
const ZS_a_in       = 1/160
const ZS_a_out      = 1/16
const ZS_domain_end = 0.05
const ZS_ncells     = 50
const ZS_dt         = 1e-9
const ZS_duration   = 1.2e-3
const ZS_nsave      = 300
const ZS_g0         = 9.80665
const ZS_fracs      = [0.60, 0.70, 0.75, 0.80, 0.85, 0.919, 0.95, 1.00]
const ZS_base_frac  = 0.919
const ZS_T_tol      = 0.05

function zs_lerp(x, y, x0)
    x0 <= x[1]   && return y[1]
    x0 >= x[end] && return y[end]
    k = searchsortedlast(x, x0)
    return y[k] + (x0 - x[k]) / (x[k+1] - x[k]) * (y[k+1] - y[k])
end

function zs_xcross(x, y, level)
    y[1] >= level && return x[1]
    for k in 1:length(x)-1
        if y[k] < level <= y[k+1]
            return x[k] + (level - y[k]) / (y[k+1] - y[k]) * (x[k+1] - x[k])
        end
    end
    return NaN
end

function zs_run(zfrac)
    R_mean = ZS_w / ZS_ratio
    geom = HallThruster.Geometry1D(inner_radius=R_mean - ZS_w/2, outer_radius=R_mean + ZS_w/2, channel_length=ZS_w * ZS_L_w)
    L = geom.channel_length
    z_vec = collect(range(0.0, ZS_domain_end, length=100))
    B_vec = ZS_B_ref * (ZS_R_ref / R_mean) .* exp.(.-(z_vec .- zfrac * L) .^ 2 ./ (2 * (ZS_sigma_frac * L)^2))
    thr = HallThruster.Thruster(name="ZoneSweep", geometry=geom,
        magnetic_field=HallThruster.MagneticField(file="", z=z_vec, B=B_vec), shielded=false)
    cfg = HallThruster.Config(thruster=thr, discharge_voltage=ZS_Vd, anode_mass_flow_rate=ZS_mdot,
        domain=(0.0, ZS_domain_end), anom_model=HallThruster.TwoZoneBohm(ZS_a_in, ZS_a_out))
    sim = HallThruster.SimParams(grid=HallThruster.EvenGrid(ZS_ncells), num_save=ZS_nsave, dt=ZS_dt, duration=ZS_duration)
    sol = HallThruster.run_simulation(cfg, sim)
    sol.retcode == :success || return nothing

    avg = HallThruster.time_average(sol, max(1, length(sol.t) ÷ 2 + 1))
    T   = HallThruster.thrust(avg)[]
    Id  = HallThruster.discharge_current(avg)[]
    ηa  = HallThruster.anode_eff(avg)[]
    z   = vec(avg.grid) .* 1e3
    phi = vec(avg[:potential][1])
    ji  = vec(avg[:ji][1])
    Te  = vec(avg[:Tev][1])
    L_mm = L * 1e3

    plume = z .>= L_mm
    ji_lo = minimum(ji[z .<= 0.5 * L_mm])
    ji_pl = any(plume) ? mean(ji[plume]) : maximum(ji)
    f_ji  = (ji .- ji_lo) ./ (ji_pl - ji_lo)
    g_phi = (maximum(phi) .- phi) ./ (maximum(phi) - minimum(phi))
    zE    = 0.5 .* (z[1:end-1] .+ z[2:end])
    Efld  = -diff(phi) ./ diff(z)
    phi_exit = zs_lerp(z, phi, L_mm)
    return (zfrac=zfrac, z_B=zfrac*L_mm, T_mN=T*1e3, Isp=T/(ZS_mdot*ZS_g0), P=ZS_Vd*Id, Id=Id, eta_a=ηa*100,
        eta_v=1 - phi_exit/ZS_Vd, phi_exit=phi_exit,
        ion_lo=zs_xcross(z, f_ji, 0.10), ion_hi=zs_xcross(z, f_ji, 0.90),
        acc_lo=zs_xcross(z, g_phi, 0.10), acc_hi=zs_xcross(z, g_phi, 0.90),
        drop_in=zs_lerp(z, g_phi, L_mm), ion_in=zs_lerp(z, f_ji, L_mm),
        z_Emax=zE[argmax(Efld)], Te_pk=maximum(Te), L_mm=L_mm)
end

println("\nZone sweep: Vd=$(ZS_Vd) V, ṁ=$(round(ZS_mdot*1e6,digits=4)) mg/s, z_peak_frac ∈ $(ZS_fracs)\n")
@printf("%-6s %-6s %-8s %-7s %-7s %-7s %-7s %-13s %-13s %-8s %-8s\n",
    "frac", "zB(mm)", "T(mN)", "Isp(s)", "P(W)", "η_a(%)", "η_v", "ion(mm)", "acc(mm)", "drop_in", "E_max")
println(repeat("─", 112))

rows = NamedTuple[]
for zf in ZS_fracs
    r = try zs_run(zf) catch err; @warn "case $zf failed" exception=err; nothing end
    if r === nothing
        @printf("%-6.3f  FAILED\n", zf); continue
    end
    if r.T_mN < 0.5
        @printf("%-6.3f  NO DISCHARGE (T=%.2f mN, Id=%.2f A); excluded\n", zf, r.T_mN, r.Id); continue
    end
    push!(rows, r)
    @printf("%-6.3f %-6.1f %-8.2f %-7.0f %-7.1f %-7.1f %-7.3f %5.1f–%-7.1f %5.1f–%-7.1f %-8.0f%% %-8.1f\n",
        r.zfrac, r.z_B, r.T_mN, r.Isp, r.P, r.eta_a, r.eta_v, r.ion_lo, r.ion_hi, r.acc_lo, r.acc_hi, 100*r.drop_in, r.z_Emax)
end
isempty(rows) && error("all cases failed")

ib   = findfirst(r -> isapprox(r.zfrac, ZS_base_frac), rows)
base = rows[ib === nothing ? length(rows) : ib]
ok   = filter(r -> abs(r.T_mN - base.T_mN) / base.T_mN <= ZS_T_tol, rows)
if !isempty(ok)
    best = ok[argmax([r.eta_a for r in ok])]
    @printf("\nBaseline (z_peak_frac=%.3f): T=%.2f mN, η_a=%.1f %%, η_v=%.3f, %.0f %% of drop inside channel\n",
        base.zfrac, base.T_mN, base.eta_a, base.eta_v, 100*base.drop_in)
    @printf("Best η_anode with thrust within ±%.0f %% of baseline: z_peak_frac=%.3f → T=%.2f mN, Isp=%.0f s, η_a=%.1f %%, η_v=%.3f\n",
        100*ZS_T_tol, best.zfrac, best.T_mN, best.Isp, best.eta_a, best.eta_v)
    println("Compare all columns; do not optimise η_v alone, and verify the chosen case with a full run.")
end

open(joinpath(OUT, "Zone_sweep.csv"), "w") do io
    println(io, "z_peak_frac,z_B_mm,T_mN,Isp_s,P_W,Id_A,eta_anode_pct,eta_v,phi_exit_V,ion_lo_mm,ion_hi_mm,acc_lo_mm,acc_hi_mm,drop_in_channel,ions_in_channel,zEmax_mm,Te_peak_eV,L_mm")
    for r in rows
        println(io, join([r.zfrac, r.z_B, r.T_mN, r.Isp, r.P, r.Id, r.eta_a, r.eta_v, r.phi_exit,
            r.ion_lo, r.ion_hi, r.acc_lo, r.acc_hi, r.drop_in, r.ion_in, r.z_Emax, r.Te_pk, r.L_mm], ","))
    end
end

fr  = [r.zfrac for r in rows]
p1  = plot(fr, [r.eta_a for r in rows]; marker=:circle, lw=2, label="η_anode (%)", xlabel="z_peak_frac", ylabel="%", title="Efficiency", legend=:best)
plot!(p1, fr, [100*r.eta_v for r in rows]; marker=:square, lw=2, label="η_v ×100")
p2  = plot(fr, [r.T_mN for r in rows]; marker=:circle, lw=2, label="Thrust (mN)", xlabel="z_peak_frac", ylabel="mN", title="Thrust / Isp", legend=:best)
p2b = twinx(p2); plot!(p2b, fr, [r.Isp for r in rows]; marker=:diamond, lw=2, color=:red, label="Isp (s)", ylabel="s", legend=:bottomright)
p3  = plot(fr, [100*r.drop_in for r in rows]; marker=:circle, lw=2, label="potential drop inside channel (%)", xlabel="z_peak_frac", ylabel="%", title="Inside the channel", legend=:best)
plot!(p3, fr, [100*r.ion_in for r in rows]; marker=:square, lw=2, label="ions produced inside channel (%)")
p4  = plot(; xlabel="z_peak_frac", ylabel="z (mm)", title="Measured zones vs B-peak", legend=:topleft)
plot!(p4, fr, [r.ion_lo for r in rows]; lw=0, label=false)
plot!(p4, fr, [r.ion_hi for r in rows]; fillrange=[r.ion_lo for r in rows], fillalpha=0.25, color=:gold, lw=2, label="ionisation 10–90 %")
plot!(p4, fr, [r.acc_hi for r in rows]; fillrange=[r.acc_lo for r in rows], fillalpha=0.25, color=:deepskyblue, lw=2, label="acceleration 10–90 %")
plot!(p4, fr, [r.z_B for r in rows]; color=:black, lw=2, ls=:dash, label="B peak")
plot!(p4, fr, [r.L_mm for r in rows]; color=:gray, lw=1, ls=:dot, label="channel exit")
fig = plot(p1, p2, p3, p4; layout=(2, 2), size=(1300, 900), margin=6mm,
    plot_title="Zone sweep — Vd=$(ZS_Vd) V, ṁ=$(round(ZS_mdot*1e6,digits=3)) mg/s")
savefig(fig, joinpath(OUT, "Zone_sweep.png"))
println("\nSaved → outputs/Zone_sweep.csv, outputs/Zone_sweep.png")
display(fig)
