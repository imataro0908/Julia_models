# ============================================================================
# scripts/test_full.jl — 1500秒フルシミュレーション（条件3: Q=1.8kW）
# ============================================================================

using Pkg
Pkg.activate(dirname(@__DIR__))

include(joinpath(dirname(@__DIR__), "src", "HeatPumpModel.jl"))
using .HeatPumpModel
using Printf

println("=" ^ 60)
println("Full Simulation Test (t=1500s, Q=1.8 kW)")
println("=" ^ 60)

t_start = time()
sol, sys = run_simulation(3; t_end = 1500.0, max_step = 1.0)
elapsed = time() - t_start

println("\nRetcode: $(sol.retcode)")
println("Time steps: $(length(sol.t))")
println("Final time: $(sol.t[end]) s")
@printf("Wall clock: %.1f s\n", elapsed)

# 結果抽出
if string(sol.retcode) in ["Success", "Terminated", "Default"]
    res = extract_results(sol, sys)
    ec = EXPERIMENTAL_CONDITIONS[3]
    
    println("\n--- Results vs Experiment ---")
    @printf("P_cond:  %.3f MPa (exp: %.3f, err: %+.1f%%)\n",
            res.P_cond, res.P_cond_exp,
            (res.P_cond - res.P_cond_exp) / res.P_cond_exp * 100)
    @printf("P_evap:  %.3f MPa (exp: %.3f, err: %+.1f%%)\n",
            res.P_evap, res.P_evap_exp,
            (res.P_evap - res.P_evap_exp) / res.P_evap_exp * 100)
    @printf("SH:      %.1f K (target: 5.0 K)\n", res.SH)
    @printf("T_d:     %.1f °C (exp: %.1f °C)\n",
            res.T_discharge, ec.T_discharge - 273.15)
    @printf("W_comp:  %.3f kW (exp: %.3f kW)\n",
            res.W_comp, ec.W_comp)
    @printf("COP_h:   %.2f (exp: %.2f, err: %+.1f%%)\n",
            res.COP_h, res.COP_h_exp,
            (res.COP_h - res.COP_h_exp) / res.COP_h_exp * 100)
    
    # 時系列データの抽出（最終200秒間でのP_condの安定性）
    idx = sys.idx
    t_data = sol.t
    last_idx = findlast(t -> t >= sol.t[end] - 200.0, t_data)
    if last_idx !== nothing
        P_cond_late = [sol.u[i][idx.P_cond[1]] / 1e6 for i in last_idx:length(t_data)]
        P_evap_late = [sol.u[i][idx.P_evap[idx.N]] / 1e6 for i in last_idx:length(t_data)]
        @printf("\nLast 200s P_cond range: %.3f - %.3f MPa\n",
                minimum(P_cond_late), maximum(P_cond_late))
        @printf("Last 200s P_evap range: %.3f - %.3f MPa\n",
                minimum(P_evap_late), maximum(P_evap_late))
    end
else
    println("⚠ Simulation did not converge: $(sol.retcode)")
end

println("\n" * "=" ^ 60)
println("Test complete!")
println("=" ^ 60)
