# ============================================================================
# scripts/run_simulation.jl — 実行エントリーポイント
#
# Phase 1: R32・直管溝付き管・Lumped-P モデル
# 使い方:
#   cd phase1_r32_straight
#   julia --project=. scripts/run_simulation.jl [condition_idx|all]
# ============================================================================

using Pkg
Pkg.activate(dirname(@__DIR__))

include(joinpath(dirname(@__DIR__), "src", "HeatPumpModel.jl"))
using .HeatPumpModel
using Printf

function run_single(condition_idx::Int; t_end::Float64 = 1500.0)
    ec = EXPERIMENTAL_CONDITIONS[condition_idx]
    @info "=" ^ 60
    @info @sprintf("Condition %d: Q_target = %.1f kW, f_comp = %.1f Hz", condition_idx, ec.Q_target, ec.f_comp)
    @info "=" ^ 60

    sol, sys = run_simulation(condition_idx; t_end = t_end)

    if sol.retcode == :Success || sol.retcode == :Terminated || string(sol.retcode) == "Success"
        res = extract_results(sol, sys)

        @info @sprintf("  P_cond:  %.3f MPa (exp: %.3f MPa, err: %+.1f%%)",
                       res.P_cond, res.P_cond_exp,
                       (res.P_cond - res.P_cond_exp) / res.P_cond_exp * 100)
        @info @sprintf("  P_evap:  %.3f MPa (exp: %.3f MPa)",
                       res.P_evap, res.P_evap_exp)
        @info @sprintf("  SH:     %.1f K", res.SH)
        @info @sprintf("  T_d:    %.1f °C (exp: %.1f °C)",
                       res.T_discharge, ec.T_discharge - 273.15)
        @info @sprintf("  f_comp: %.1f Hz (init: %.1f Hz)",
                       res.f_comp, res.f_comp_exp)
        @info @sprintf("  W_comp: %.3f kW (exp: %.3f kW)",
                       res.W_comp, ec.W_comp)
        @info @sprintf("  Q_cond: %.3f kW (exp: %.3f kW)",
                       res.Q_cond, ec.Q_heat)
        @info @sprintf("  COP_h:  %.2f (exp: %.2f, err: %+.1f%%)",
                       res.COP_h, res.COP_h_exp,
                       (res.COP_h - res.COP_h_exp) / res.COP_h_exp * 100)
        return res
    else
        @warn "Simulation failed: retcode = $(sol.retcode)"
        return nothing
    end
end

function run_all(; t_end::Float64 = 1500.0)
    results = []
    for i in 1:6
        res = run_single(i; t_end = t_end)
        push!(results, res)
        println()
    end

    @info "\n" * "=" ^ 90
    @info "SUMMARY (Lumped-P model, N=10)"
    @info "=" ^ 90
    @info @sprintf("%-6s  %-8s  %-8s  %-6s  %-7s  %-7s  %-8s  %-8s  %-8s",
                   "Q[kW]", "Pc[MPa]", "Pc_e", "SH[K]", "f[Hz]", "f_e", "COP_h", "COP_e", "err[%]")
    @info "-" ^ 90
    for (i, res) in enumerate(results)
        if res !== nothing
            @info @sprintf("%-6.1f  %-8.3f  %-8.3f  %-6.1f  %-7.1f  %-7.1f  %-8.2f  %-8.2f  %+.1f",
                           EXPERIMENTAL_CONDITIONS[i].Q_target,
                           res.P_cond, res.P_cond_exp, res.SH,
                           res.f_comp, res.f_comp_exp,
                           res.COP_h, res.COP_h_exp,
                           (res.COP_h - res.COP_h_exp) / res.COP_h_exp * 100)
        else
            @info @sprintf("%-6.1f  FAILED", EXPERIMENTAL_CONDITIONS[i].Q_target)
        end
    end

    results
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) >= 1 && ARGS[1] == "all"
        run_all()
    elseif length(ARGS) >= 1
        idx = parse(Int, ARGS[1])
        run_single(idx)
    else
        @info "Running condition 3 (Q=1.8 kW) as default..."
        @info "Usage: julia --project=. scripts/run_simulation.jl [1-6|all]"
        run_single(3)
    end
end
