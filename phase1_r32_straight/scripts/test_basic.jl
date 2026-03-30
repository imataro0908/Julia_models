# ============================================================================
# scripts/test_basic.jl — 基本動作確認テスト
#
# モジュールの読み込み、CoolProp接続、各コンポーネントの単体テストを実施。
# ============================================================================

using Pkg
Pkg.activate(".")

println("=" ^ 60)
println("Phase 1 Basic Test")
println("=" ^ 60)

# --- モジュール読み込み ---
println("\n[1] Loading HeatPumpModel...")
include(joinpath(dirname(@__DIR__), "src", "HeatPumpModel.jl"))
using .HeatPumpModel
println("    ✓ Module loaded successfully")

# --- CoolProp 接続テスト ---
println("\n[2] Testing CoolProp (R32)...")
ref = Refrigerant("R32")
println("    P_crit = $(ref.P_crit / 1e6) MPa")
println("    T_crit = $(ref.T_crit - 273.15) °C")

# (P, u) で状態取得
sat = HeatPumpModel.get_sat(ref, 2.7e6)
println("    T_sat(2.7 MPa) = $(round(sat.T_sat - 273.15, digits=1)) °C")
println("    h_fg = $(round(sat.h_fg / 1000, digits=1)) kJ/kg")
println("    ✓ CoolProp works")

# --- パラメータテスト ---
println("\n[3] Testing Parameters...")
geo = HeatPumpModel.GroovedTubeGeometry()
println("    L_total = $(geo.L_total) m")
println("    N_seg = $(geo.N_seg)")
println("    seg_length = $(round(HeatPumpModel.seg_length(geo), digits=3)) m")
println("    D_mean = $(round(HeatPumpModel.D_mean(geo) * 1000, digits=3)) mm")
println("    p_groove = $(round(HeatPumpModel.p_groove(geo) * 1000, digits=4)) mm")
println("    ✓ Parameters OK")

# --- 圧縮機テスト ---
println("\n[4] Testing Compressor...")
ec = EXPERIMENTAL_CONDITIONS[3]  # Q=1.8 kW
comp = HeatPumpModel.CompressorParams(
    η_isen = ec.η_isen, η_mech = ec.η_mech, η_inv = ec.η_inv, η_v_nominal = ec.η_v
)

# 吸入状態を (P, T) から作成
using CoolProp
h_suc = CoolProp.AbstractState_factory("HEOS", "R32")
pt_idx = CoolProp.get_input_pair_index("PT_INPUTS")
CoolProp.AbstractState_update(h_suc, pt_idx, ec.P_suction, ec.T_suction)
u_suction = CoolProp.AbstractState_keyed_output(h_suc, CoolProp.get_param_index("Umass"))

mdot, h_d, W_comp, T_d = HeatPumpModel.compressor_mass_flow(
    ec.P_suction, u_suction, ec.P_discharge, ec.f_comp, comp, ref
)
println("    ṁ = $(round(mdot * 1000, digits=2)) g/s")
println("    T_discharge = $(round(T_d - 273.15, digits=1)) °C (exp: $(round(ec.T_discharge - 273.15, digits=1)) °C)")
println("    W_comp = $(round(W_comp / 1000, digits=3)) kW (exp: $(ec.W_comp) kW)")
println("    ✓ Compressor OK")

# --- 伝熱相関式テスト ---
println("\n[5] Testing Heat Transfer Correlations...")
Re_test = 5000.0
Pr_test = 3.0
Nu_goto = HeatPumpModel.nu_liquid_goto(Re_test, Pr_test, geo)
Nu_mori = HeatPumpModel.nu_vapor_mori(Re_test, Pr_test)
println("    Nu_liquid_goto(Re=5000, Pr=3.0) = $(round(Nu_goto, digits=1))")
println("    Nu_vapor_mori(Re=5000, Pr=3.0) = $(round(Nu_mori, digits=1))")
println("    ✓ Correlations OK")

# --- 水物性テスト ---
println("\n[6] Testing Water Properties...")
T_water = 303.15  # 30°C
println("    cp(30°C) = $(round(HeatPumpModel.water_cp(T_water), digits=1)) J/(kg·K)")
println("    ρ(30°C) = $(round(HeatPumpModel.water_rho(T_water), digits=1)) kg/m³")
println("    μ(30°C) = $(round(HeatPumpModel.water_mu(T_water) * 1e3, digits=3)) mPa·s")
println("    k(30°C) = $(round(HeatPumpModel.water_k(T_water), digits=3)) W/(m·K)")
println("    ✓ Water properties OK")

# --- 実験条件一覧 ---
println("\n[7] Experimental Conditions:")
println("    idx  Q[kW]  f[Hz]  Ps[MPa] Pd[MPa] COP_h  COP_c")
println("    " * "-" ^ 55)
for (i, e) in enumerate(EXPERIMENTAL_CONDITIONS)
    println("    $(i)    $(e.Q_target)    $(e.f_comp)    $(round(e.P_suction/1e6, digits=2))    $(round(e.P_discharge/1e6, digits=2))    $(e.COP_heat)  $(e.COP_cool)")
end

println("\n" * "=" ^ 60)
println("All basic tests passed! ✓")
println("=" ^ 60)
