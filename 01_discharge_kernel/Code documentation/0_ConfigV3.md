# ConfigV3.jl

Design optimiser. Searches the thruster geometry and B-field, and solves (Vd, ṁ) by simulation, to hit a thrust and Isp target. It prints a CONFIG block to paste into `My_HET.jl`.

## Run
```julia
include("ConfigV3.jl")     # takes about 1 minute; writes no files
```
Needs `My_HET.jl` in the same folder as its seed.

## Settings (top of file)
| Setting | Current value |
|---|---|
| `T_target`, `Isp_target` | 8.0 mN, 1450 s |
| Tolerances | ±2 % thrust, ±1.5 % Isp |
| Objective weights | `w_T`, `w_Isp`, `w_η`, `w_P` (power budget `P_budget`), `w_settle` |
| `BOUNDS` | w_new 5–15 mm, ratio 0.25–0.35, L/w 2.0–3.5, B_ref 0.012–0.030 T, z_peak_frac 0.75–0.95, sigma_frac 0.20–0.45 |
| Vd range | 120–600 V |
| Fidelity | search runs 1.2 ms; validation 2.4 ms; `NM_MAX_EVAL = 40` |

## How it works
1. **Seed.** Reads the six geometry/B constants plus `Vd_nom` and `mdot_ref` from `My_HET.jl` (plain-number `const` lines only).
2. **Phase 1.** Simulates the seed geometry; a 2×2 Broyden solver on (ln Vd, ln ṁ) tries to meet the targets.
3. **Phase 2.** Nelder–Mead on the six geometry parameters. Each evaluation is a full (Vd, ṁ) solve. Points that break the physical limits get an infinite penalty, and unsettled runs get a penalty.
4. **Phase 3.** Validates the best design with a run twice as long, simulated at exactly the reported (Vd, ṁ).
5. **Robustness check.** Runs Vd × 0.97 and × 1.03 and flags the design FRAGILE if thrust moves by more than 5 % or a neighbour is unsettled.

## Output (printed)
- CONFIG block to paste into `My_HET.jl`
- Simulated thrust, Isp, η, power, mass flux and power density at that point
- Derived geometry and change from the seed, with flags for parameters at their bounds
- Verdict: targets met, settled, robustness, Larmor-radius check (r_L < w/10)

## Latest result
The optimiser returned the current design unchanged: 7.93 mN, 1438 s, η 44.6 %, 125 W, drift 5 %. Robustness is −2.6 % / +4.9 %. All checks pass.

## Notes
Using a different thrust or Isp target will change the result. After pasting a new config, re-run the full pipeline and `Zone_sweep.jl`.
