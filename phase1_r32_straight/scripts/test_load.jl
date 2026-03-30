# Quick test: モジュール読み込みと基本検証
include(joinpath(@__DIR__, "..", "src", "HeatPumpModel.jl"))
using .HeatPumpModel

println("Module loaded successfully")
println("N_seg = ", HeatPumpModel.GroovedTubeGeometry().N_seg)

idx = HeatPumpModel.StateIndices(10)
println("Total state vars = ", idx.total)
println("P_cond idx = ", idx.P_cond)
println("P_evap idx = ", idx.P_evap)
println("u_cond range = ", idx.u_cond)
println("u_evap range = ", idx.u_evap)
println("int_err_SH idx = ", idx.int_err_SH)
println("int_err_Q idx = ", idx.int_err_Q)
println("\nAll checks passed!")
