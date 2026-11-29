# Optimiser: finds geometry + (Vd, mdot) for the TARGETS below; paste the printed CONFIG into My_HET.jl.
using HallThruster
using Printf
using Statistics
using LinearAlgebra

const T_target   = 8.0e-3    # target thrust            [N]
const Isp_target = 1450.0     # target specific impulse  [s]
const T_tol_rel   = 0.02      # accept |ΔT|/T   below this
const Isp_tol_rel = 0.015     # accept |ΔIsp|/Isp below this

const w_T      = 2.0
const w_Isp    = 2.0
const w_η      = 0.5
const w_P      = 0.3
const P_budget = 150.0        # discharge-power budget [W] (penalty only above this)
const w_settle = 0.5

const BOUNDS = Dict(
    :w_new       => (0.005, 0.015),
    :ratio       => (0.25, 0.35),
    :L_w_ratio   => (2.0, 3.5),
    :B_ref       => (0.012, 0.030),
    :z_peak_frac => (0.75, 0.95),
    :sigma_frac  => (0.20, 0.45),
)

const MYHET_FILE = joinpath(@__DIR__, "My_HET.jl")
function read_const(name::Symbol, default::Float64)
    isfile(MYHET_FILE) || return default
    rx = Regex("^\\s*const\\s+" * String(name) * "\\s*=\\s*([-+0-9.eE]+)")
    for line in eachline(MYHET_FILE)
        m = match(rx, line)
        m !== nothing && return parse(Float64, m.captures[1])
    end
    return default
end
const SEED_w_new       = read_const(:w_new,       0.0067)
const SEED_ratio       = read_const(:ratio,       0.2841)
const SEED_L_w_ratio   = read_const(:L_w_ratio,   3.123)
const SEED_B_ref       = read_const(:B_ref,       0.01847)
const SEED_z_peak_frac = read_const(:z_peak_frac, 0.919)
const SEED_sigma_frac  = read_const(:sigma_frac,  0.392)
const SEED_Vd          = read_const(:Vd_nom,      248.0)
const SEED_mdot        = read_const(:mdot_ref,    5.6240993e-07)

const R_ref   = 0.0325
const α_inner = 1/160     # TwoZoneBohm coefficients — keep equal to My_HET.jl
const α_outer = 1/16
const g₀      = 9.80665
const e_charge = 1.602176634e-19
const m_e      = 9.109e-31
const m_Xe     = 2.1801714e-25

const Vd_min = 120.0
const Vd_max = 600.0
const flux_lo = 0.4e-3      # anode mass-flux window [kg/s/m²]
const flux_hi = 1.6e-3
const pdens_max = 0.6e6     # W/m²
const eta_max   = 0.70
const T_lo      = 0.5e-3

const SIM_dt       = 1e-9
const SIM_duration = 1.2e-3     # same as My_HET.jl
const SIM_num_save = 600
const VAL_duration = 2.4e-3     # final validation: twice as long
const VAL_num_save = 1200
const AVG_FRAC     = 0.5        # average the last 50 % of the run
const drift_max    = 0.10       # settled if half-to-half thrust drift ≤ 10 %

const SOLVE_ITERS_SEARCH = 6
const SOLVE_ITERS_VAL    = 10
const NM_MAX_EVAL = 40
const NM_TOL      = 5e-4

const PARAM_NAMES = [:w_new, :ratio, :L_w_ratio, :B_ref, :z_peak_frac, :sigma_frac]
const N_PARAMS = length(PARAM_NAMES)

to_phys(x) = [BOUNDS[n][1] + x[i] * (BOUNDS[n][2] - BOUNDS[n][1]) for (i, n) in enumerate(PARAM_NAMES)]
to_unit(p) = [(p[i] - BOUNDS[n][1]) / (BOUNDS[n][2] - BOUNDS[n][1]) for (i, n) in enumerate(PARAM_NAMES)]

function build_thruster(p::Vector{Float64})
    w_new, ratio, L_w_ratio, B_ref, z_peak_frac, sigma_frac = p
    R_mean = w_new / ratio
    geom = HallThruster.Geometry1D(
        inner_radius   = R_mean - w_new / 2,
        outer_radius   = R_mean + w_new / 2,
        channel_length = w_new * L_w_ratio,
    )
    L = geom.channel_length
    B_max = B_ref * (R_ref / R_mean)
    z_peak = z_peak_frac * L
    sigma = sigma_frac * L
    z_vec = collect(range(0.0, 0.05, length=100))
    B_vec = B_max .* exp.(.-(z_vec .- z_peak) .^ 2 ./ (2 * sigma^2))
    thr = HallThruster.Thruster(name="MyHET_7mN_Opt", geometry=geom,
        magnetic_field=HallThruster.MagneticField(file="", z=z_vec, B=B_vec), shielded=false)
    A_ch = 2π * R_mean * w_new
    return thr, A_ch
end

function run_point(thr, Vd::Float64, mdot::Float64; dur=SIM_duration, nsave=SIM_num_save, keep_avg=false)
    cfg = HallThruster.Config(thruster=thr, discharge_voltage=Vd, anode_mass_flow_rate=mdot,
        domain=(0.0, 0.05), anom_model=HallThruster.TwoZoneBohm(α_inner, α_outer))
    sim = HallThruster.SimParams(grid=HallThruster.EvenGrid(50), num_save=nsave, dt=SIM_dt, duration=dur)
    sol = HallThruster.run_simulation(cfg, sim)
    sol.retcode == :success || return nothing
    n  = length(sol.t)
    f0 = max(1, round(Int, (1 - AVG_FRAC) * n) + 1)
    avg = HallThruster.time_average(sol, f0)
    Ts  = HallThruster.thrust(sol)[f0:end]
    h   = length(Ts) ÷ 2
    μ   = mean(Ts)
    drift = abs(mean(Ts[h+1:end]) - mean(Ts[1:h])) / max(abs(μ), 1e-12)
    osc   = std(Ts) / max(abs(μ), 1e-12)
    T   = HallThruster.thrust(avg)[]
    Id  = HallThruster.discharge_current(avg)[]
    η   = HallThruster.anode_eff(avg)[]
    (isfinite(T) && isfinite(Id) && isfinite(η)) || return nothing
    return (Vd=Vd, mdot=mdot, T=T, Isp=T / (mdot * g₀), P=Vd * Id, η=η,
        drift=drift, osc=osc, avg=keep_avg ? avg : nothing)
end

function limit_violation(r, A_ch)
    Isp_ideal = sqrt(2 * e_charge * r.Vd / m_Xe) / g₀
    r.T < T_lo                    && return "T < $(T_lo*1e3) mN"
    r.Isp > Isp_ideal             && return @sprintf("Isp %.0f > ideal %.0f", r.Isp, Isp_ideal)
    r.η > eta_max                 && return @sprintf("η %.0f%% > %.0f%%", r.η*100, eta_max*100)
    r.P / A_ch > pdens_max        && return @sprintf("P/A %.0f kW/m² > %.0f", r.P/A_ch/1e3, pdens_max/1e3)
    return nothing
end

function solve_point(thr, A_ch, Vd0, mdot0; iters=SOLVE_ITERS_SEARCH, dur=SIM_duration, nsave=SIM_num_save,
                     keep_avg=false, verbose=false)
    J0 = [0.5 1.0; 0.5 0.0]
    J  = copy(J0)
    lv = log(clamp(Vd0, Vd_min, Vd_max))
    lm = log(clamp(mdot0, flux_lo * A_ch, flux_hi * A_ch))
    best = nothing; best_score = Inf; best_conv = false
    prev_x = nothing; prev_res = nothing
    nsim = 0
    for it in 1:iters
        r = run_point(thr, exp(lv), exp(lm); dur=dur, nsave=nsave, keep_avg=keep_avg)
        nsim += 1
        r === nothing && break
        res = [log(r.T / T_target), log(r.Isp / Isp_target)]
        viol = limit_violation(r, A_ch)
        conv = abs(res[1]) < T_tol_rel && abs(res[2]) < Isp_tol_rel && r.drift <= drift_max && viol === nothing
        score = norm(res) + 2 * max(0.0, r.drift - drift_max) + (viol === nothing ? 0.0 : 1.0)
        verbose && @printf("    iter %d: Vd=%6.1f  ṁ=%.4f mg/s  T=%5.2f mN  Isp=%4.0f s  η=%4.1f%%  drift=%3.0f%%  osc=%3.0f%%%s\n",
            it, r.Vd, r.mdot*1e6, r.T*1e3, r.Isp, r.η*100, r.drift*100, r.osc*100, viol === nothing ? "" : "  [LIMIT: $viol]")
        if score < best_score
            best = r; best_score = score; best_conv = conv
        end
        conv && break
        x = [lv, lm]
        if prev_x !== nothing
            Δx = x - prev_x; Δr = res - prev_res
            if norm(Δx) > 1e-9
                J = J + ((Δr - J * Δx) * Δx') / dot(Δx, Δx)
            end
            (!all(isfinite, J) || abs(det(J)) < 1e-3 || J[1,2] <= 0) && (J = copy(J0))
        end
        prev_x = x; prev_res = res
        step = -(J \ res)
        step = clamp.(0.8 .* step, -0.25, 0.25)
        lv = clamp(lv + step[1], log(Vd_min), log(Vd_max))
        lm = clamp(lm + step[2], log(flux_lo * A_ch), log(flux_hi * A_ch))
    end
    return (best=best, converged=best_conv, nsim=nsim)
end

const WARM = Ref((SEED_Vd, SEED_mdot))
const BEST_SEEN = Ref(Inf)

function objective(x::Vector{Float64}; verbose=false)
    p = to_phys(clamp.(x, 0.0, 1.0))
    thr, A_ch = try build_thruster(p) catch; return (Inf, nothing) end
    s = try solve_point(thr, A_ch, WARM[]...; verbose=verbose) catch; return (Inf, nothing) end
    r = s.best
    r === nothing && return (Inf, nothing)
    limit_violation(r, A_ch) !== nothing && return (Inf, nothing)
    ΔT   = (r.T - T_target) / T_target
    ΔIsp = (r.Isp - Isp_target) / Isp_target
    ΔP   = max(0.0, r.P - P_budget) / P_budget
    obj  = w_T * ΔT^2 + w_Isp * ΔIsp^2 - w_η * r.η + w_P * ΔP^2 +
           w_settle * max(0.0, r.drift - drift_max) / drift_max
    if obj < BEST_SEEN[]
        BEST_SEEN[] = obj
        WARM[] = (r.Vd, r.mdot)
    end
    return (obj, merge(r, (converged=s.converged,)))
end

function nelder_mead(f_obj, x0::Vector{Float64}; max_eval=NM_MAX_EVAL, tol=NM_TOL,
                     α=1.0, γ=2.0, ρ=0.5, σ=0.5)
    n = length(x0); δ = 0.12
    simplex = [copy(x0) for _ in 1:(n+1)]
    for i in 1:n
        simplex[i+1][i] = x0[i] + δ <= 1.0 ? x0[i] + δ : x0[i] - δ
        simplex[i+1][i] = clamp(simplex[i+1][i], 0.0, 1.0)
    end
    vals = Vector{Float64}(undef, n+1); results = Vector{Any}(undef, n+1)
    for i in 1:(n+1); (vals[i], results[i]) = f_obj(simplex[i]); end
    n_eval = n + 1
    best_obj = minimum(vals); no_improve = 0
    while n_eval < max_eval
        order = sortperm(vals); simplex = simplex[order]; vals = vals[order]; results = results[order]
        if isfinite(vals[end]) && abs(vals[end] - vals[1]) < tol
            no_improve += 1; no_improve >= 3 && break
        else
            no_improve = 0
        end
        x_o = mean(simplex[1:(end-1)])
        x_r = clamp.(x_o + α * (x_o - simplex[end]), 0.0, 1.0)
        (f_r, r_r) = f_obj(x_r); n_eval += 1
        if f_r < vals[1]
            x_e = clamp.(x_o + γ * (x_r - x_o), 0.0, 1.0)
            (f_e, r_e) = f_obj(x_e); n_eval += 1
            if f_e < f_r; simplex[end] = x_e; vals[end] = f_e; results[end] = r_e
            else;         simplex[end] = x_r; vals[end] = f_r; results[end] = r_r; end
        elseif f_r < vals[end-1]
            simplex[end] = x_r; vals[end] = f_r; results[end] = r_r
        else
            x_c = clamp.(x_o + ρ * (simplex[end] - x_o), 0.0, 1.0)
            (f_c, r_c) = f_obj(x_c); n_eval += 1
            if f_c < vals[end]
                simplex[end] = x_c; vals[end] = f_c; results[end] = r_c
            else
                for i in 2:(n+1)
                    simplex[i] = clamp.(simplex[1] + σ * (simplex[i] - simplex[1]), 0.0, 1.0)
                    (vals[i], results[i]) = f_obj(simplex[i]); n_eval += 1
                end
            end
        end
        new_best = minimum(vals)
        if new_best < best_obj - 1e-5
            best_obj = new_best
            bp = to_phys(clamp.(simplex[argmin(vals)], 0.0, 1.0)); br = results[argmin(vals)]
            br !== nothing && @printf("  [NM %3d]  obj=%.5f  Vd=%.1f V  ṁ=%.3f mg/s  T=%.2f mN  Isp=%.0f s  η=%.1f%%  drift=%.0f%%  w=%.1fmm\n",
                n_eval, new_best, br.Vd, br.mdot*1e6, br.T*1e3, br.Isp, br.η*100, br.drift*100, bp[1]*1000)
        end
    end
    i = argmin(vals)
    return (x_best=simplex[i], obj_best=vals[i], result=results[i], n_eval=n_eval)
end

let
    t0 = time()
    println("\n" * repeat("═", 72))
    println("  MyHET_7mN  CONFIG Generator V3")
    println(repeat("═", 72))
    @printf("  Targets : T = %.2f mN,  Isp = %.0f s   (tolerance ±%.0f%% / ±%.1f%%)\n",
        T_target*1e3, Isp_target, T_tol_rel*100, Isp_tol_rel*100)
    @printf("  Seed    : %s\n", isfile(MYHET_FILE) ? "read from My_HET.jl" : "FALLBACK values (My_HET.jl not found next to this file)")
    @printf("            w=%.2f mm  w/R=%.4f  L/w=%.2f  B_ref=%.5f T  z_peak=%.3f  σ=%.3f   start (Vd, ṁ) = (%.0f V, %.4f mg/s)\n",
        SEED_w_new*1e3, SEED_ratio, SEED_L_w_ratio, SEED_B_ref, SEED_z_peak_frac, SEED_sigma_frac, SEED_Vd, SEED_mdot*1e6)
    println("  Search space:")
    for n in PARAM_NAMES
        lo, hi = BOUNDS[n]; @printf("    %-12s [%.4g, %.4g]\n", n, lo, hi)
    end

    println("\n" * repeat("─", 72)); println("  PHASE 1 — seed geometry, (Vd, ṁ) solved by simulation"); println(repeat("─", 72))
    seed_p = [SEED_w_new, SEED_ratio, SEED_L_w_ratio, SEED_B_ref, SEED_z_peak_frac, SEED_sigma_frac]
    x0 = clamp.(to_unit(seed_p), 0.0, 1.0)
    thr0, A0 = build_thruster(to_phys(x0))
    s0 = solve_point(thr0, A0, SEED_Vd, SEED_mdot; verbose=true)
    if s0.best !== nothing
        r = s0.best
        @printf("  Seed best: Vd=%.1f V  ṁ=%.4f mg/s  T=%.2f mN  Isp=%.0f s  η=%.1f%%  drift=%.0f%%  %s\n",
            r.Vd, r.mdot*1e6, r.T*1e3, r.Isp, r.η*100, r.drift*100, s0.converged ? "[targets met]" : "[targets NOT met with seed geometry]")
        WARM[] = (r.Vd, r.mdot)
    end

    println("\n" * repeat("─", 72)); @printf("  PHASE 2 — Nelder–Mead on geometry (max %d evals, each = joint (Vd, ṁ) solve)\n", NM_MAX_EVAL); println(repeat("─", 72))
    nm = nelder_mead(objective, x0)
    @printf("\n  NM done: %d evals, best obj = %.5f\n", nm.n_eval, nm.obj_best)

    println("\n" * repeat("─", 72)); @printf("  PHASE 3 — validation (%.1f ms run, last 50%% averaged), simulated AT the reported (Vd, ṁ)\n", VAL_duration*1e3); println(repeat("─", 72))
    p_best = to_phys(clamp.(nm.x_best, 0.0, 1.0))
    thr_b, A_b = build_thruster(p_best)
    start = nm.result === nothing ? WARM[] : (nm.result.Vd, nm.result.mdot)
    sv = solve_point(thr_b, A_b, start...; iters=SOLVE_ITERS_VAL, dur=VAL_duration, nsave=VAL_num_save, keep_avg=true, verbose=true)
    rv = sv.best
    if rv === nothing
        println("  Validation simulation failed — no config printed."); return
    end

    sens = [(f, run_point(thr_b, rv.Vd * f, rv.mdot; dur=VAL_duration, nsave=VAL_num_save)) for f in (0.97, 1.03)]
    sens_dT = [r === nothing ? NaN : abs(r.T / rv.T - 1) for (_, r) in sens]
    fragile = any(isnan, sens_dT) || maximum(sens_dT) > 0.05 || any(r !== nothing && r.drift > drift_max for (_, r) in sens)

    avg = rv.avg
    Te_peak = maximum(avg[:Tev][1])
    w_b = p_best[1]; R_mean_b = w_b / p_best[2]
    B_peak = p_best[4] * (R_ref / R_mean_b)
    v_th = sqrt(2 * e_charge * Te_peak / m_e)
    r_L = m_e * v_th / (e_charge * B_peak)
    B_floor = 10 * m_e * v_th / (e_charge * w_b)

    w_o, ratio_o, Lw_o, Bref_o, zpk_o, sig_o = p_best
    L_o = w_o * Lw_o
    viol = limit_violation(rv, A_b)
    settled = rv.drift <= drift_max

    println("\n" * repeat("═", 72)); println("  OPTIMISED CONFIG — paste into My_HET.jl  (CONFIGURATION block)"); println(repeat("═", 72))
    @printf("  const w_new     = %.4f   # channel width [m] (%.1f mm)\n", w_o, w_o*1e3)
    @printf("  const ratio     = %.4f   # w / R_mean\n", ratio_o)
    @printf("  const L_w_ratio = %.3f   # L_channel / w\n", Lw_o)
    @printf("  const B_ref       = %.5f  # B at R_ref [T]\n", Bref_o)
    @printf("  const z_peak_frac = %.3f\n", zpk_o)
    @printf("  const sigma_frac  = %.3f\n", sig_o)
    @printf("  const Vd_nom   = %.1f\n", rv.Vd)
    @printf("  const mdot_ref = %.7e   # %.4f mg/s\n", rv.mdot, rv.mdot*1e6)
    println("\n  # ── SIMULATED at exactly this (Vd, ṁ) ───────────────────────────")
    @printf("  # Thrust  : %6.2f mN   (target %.2f, %+.1f%%)\n", rv.T*1e3, T_target*1e3, (rv.T/T_target-1)*100)
    @printf("  # Isp     : %6.0f s    (target %.0f, %+.1f%%)\n", rv.Isp, Isp_target, (rv.Isp/Isp_target-1)*100)
    @printf("  # η_anode : %6.1f %%\n", rv.η*100)
    @printf("  # P_disch : %6.1f W    (P_sys %.1f–%.1f W for η_PPU 90–85 %%)\n", rv.P, rv.P/0.90, rv.P/0.85)
    @printf("  # Anode mass flux : %.2f g/s/m²  (window %.1f–%.1f)   P/A = %.0f kW/m²\n", rv.mdot/A_b*1e3, flux_lo*1e3, flux_hi*1e3, rv.P/A_b/1e3)
    println("\n  # ── Derived geometry ─────────────────────────────────────────────")
    @printf("  # R_mean %.2f mm | R_in %.2f | R_out %.2f | L %.2f mm | w/R %.3f | L/w %.2f | B_peak %.1f G\n",
        R_mean_b*1e3, (R_mean_b-w_o/2)*1e3, (R_mean_b+w_o/2)*1e3, L_o*1e3, w_o/R_mean_b, Lw_o, B_peak*1e4)
    println("\n  # ── Change from seed ─────────────────────────────────────────────")
    for (name, seed, opt) in zip(PARAM_NAMES, seed_p, p_best)
        pct = abs(seed) > 1e-12 ? (opt - seed) / seed * 100 : 0.0
        lo, hi = BOUNDS[name]
        edge = (opt - lo) / (hi - lo) < 0.03 ? "  [AT LOWER BOUND]" : ((hi - opt) / (hi - lo) < 0.03 ? "  [AT UPPER BOUND]" : "")
        @printf("  #   %-12s seed=%.5g → opt=%.5g  (%+.1f%%)%s\n", name, seed, opt, pct, edge)
    end
    println("\n  # ── Verdict ──────────────────────────────────────────────────────")
    @printf("  # Targets met          : %s\n", sv.converged ? "YES (T within ±$(T_tol_rel*100)%, Isp within ±$(Isp_tol_rel*100)%)" : "NO — best simulated point shown; targets may not be reachable inside the bounds/limits")
    @printf("  # Settled              : %s  (half-to-half thrust drift %.1f %%, oscillation std/mean %.0f %%)\n",
        settled ? "YES" : "NO — treat T/Isp as ±$(round(Int, rv.drift*100)) %", rv.drift*100, rv.osc*100)
    for ((f, r), d) in zip(sens, sens_dT)
        r === nothing ? @printf("  # Robustness Vd×%.2f   : simulation failed\n", f) :
            @printf("  # Robustness Vd×%.2f   : T = %.2f mN (%+.1f%%), drift %.0f%%\n", f, r.T*1e3, (r.T/rv.T-1)*100, r.drift*100)
    end
    fragile && println("  # [!] FRAGILE: thrust moves >5 % (or a neighbouring point is unsettled) for a ±3 % change in Vd (√Vd scaling gives ~1.5 %). The target sits on a discharge-mode transition — expect run-to-run / version-to-version scatter; prefer a point with a flatter T(Vd).")
    rv.osc > 1.0 && println("  # [!] Strong breathing-mode oscillation: check discharge-current peak-to-peak before relying on this point.")
    viol === nothing || println("  # [!] Physical limit violated: $viol")
    @printf("  # Larmor check         : Te_peak %.1f eV, r_L %.3f mm vs w/10 = %.3f mm → %s (B_min for r_L<w/10: %.0f G)\n",
        Te_peak, r_L*1e3, w_o*1e2, r_L < w_o/10 ? "OK, well magnetised" : "UNDER-magnetised", B_floor*1e4)
    @printf("  # Wall time            : %.0f s\n", time() - t0)
    println(repeat("═", 72))
end
