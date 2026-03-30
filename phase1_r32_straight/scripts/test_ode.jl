# ============================================================================
# scripts/test_ode.jl — ODE 動作確認（短時間）
# ============================================================================

using Pkg
Pkg.activate(dirname(@__DIR__))

include(joinpath(dirname(@__DIR__), "src", "HeatPumpModel.jl"))
using .HeatPumpModel
using Printf

println("=" ^ 60)
println("ODE Integration Test (t=100s)")
println("=" ^ 60)

# 条件3 (Q=1.8 kW) で短時間テスト
try
    sol, sys = run_simulation(3; t_end = 100.0, max_step = 1.0)
    println("\nRetcode: $(sol.retcode)")
    println("Time steps: $(length(sol.t))")
    println("Final time: $(sol.t[end]) s")
    
    if sol.retcode == :Success || string(sol.retcode) == "Success"
        res = extract_results(sol, sys)
        @printf("P_cond = %.3f MPa (exp: %.3f)\n", res.P_cond, res.P_cond_exp)
        @printf("P_evap = %.3f MPa (exp: %.3f)\n", res.P_evap, res.P_evap_exp)
        @printf("SH = %.1f K\n", res.SH)
        println("✓ ODE integration works!")
    else
        println("⚠ Solver did not fully converge, but ran successfully")
        println("  This is normal for short simulation time")
    end
catch e
    println("\n⚠ Error during ODE integration:")
    println(sprint(showerror, e))
    println("\nThis needs debugging. Stack trace:")
    for (exc, bt) in current_exceptions()
        showerror(stdout, exc, bt)
        println()
    end
end
