# ============================================================================
# Parameters.jl — 全パラメータ定義
#
# 工藤論文 表2.10.1〜2.10.4, 表3.1.1 および川喜多実験データに基づく。
# 全て SI 基本単位 (W, Pa, kg/s, m, K)。
# ============================================================================

"""
溝付管の幾何学パラメータ [工藤論文 表3.1.1, 表2.10.2]
"""
Base.@kwdef struct GroovedTubeGeometry
    L_total::Float64    = 7.2           # 全長 [m]
    N_seg::Int          = 10            # セグメント分割数
    D_in_inner::Float64 = 0.00753       # 内管内径 [m]
    D_out_inner::Float64= 0.00953       # 内管外径 [m]
    D_in_outer::Float64 = 0.01388       # 外管内径 [m]
    D_out_outer::Float64= 0.01588       # 外管外径 [m]
    N_groove::Int       = 65            # 溝条数
    h_fin::Float64      = 0.00015       # フィン高さ [m]
    θ_deg::Float64      = 25.0          # ヘリカル角 [°]
    η::Float64          = 1.56          # 面積拡大率
    t_groove_bottom::Float64 = 7.5e-5   # 溝底幅 [m]
    wall_thickness::Float64  = 0.00043  # 底壁厚 [m]
    k_wall::Float64     = 386.0         # 銅 熱伝導率 [W/(m·K)]
    ρ_pipe::Float64     = 0.128         # 管線密度 [kg/m]
    cp_pipe::Float64    = 386.0         # 管比熱 [J/(kg·K)]
    ε_surface::Float64  = 15e-6         # 内面絶対粗さ [m]
end

# --- 導出量 ---
seg_length(g::GroovedTubeGeometry) = g.L_total / g.N_seg
D_mean(g::GroovedTubeGeometry) = g.D_in_inner + g.h_fin
D_groove(g::GroovedTubeGeometry) = g.D_in_inner + 2.0 * g.h_fin
θ_rad(g::GroovedTubeGeometry) = deg2rad(g.θ_deg)
p_groove(g::GroovedTubeGeometry) = (g.D_in_inner * π / g.N_groove) * cos(θ_rad(g))
t_groove(g::GroovedTubeGeometry) = 0.85 * D_groove(g) / g.N_groove
S_inner(g::GroovedTubeGeometry) = π / 4.0 * g.D_in_inner^2
S_outer(g::GroovedTubeGeometry) = π / 4.0 * (g.D_in_outer^2 - g.D_out_inner^2)
D_h_inner(g::GroovedTubeGeometry) = g.D_in_inner
D_h_outer(g::GroovedTubeGeometry) = g.D_in_outer - g.D_out_inner
S_surf_inner(g::GroovedTubeGeometry) = π * g.D_in_inner * seg_length(g) * g.η
S_surf_outer(g::GroovedTubeGeometry) = π * g.D_out_inner * seg_length(g)
V_inner(g::GroovedTubeGeometry) = S_inner(g) * seg_length(g)
V_outer(g::GroovedTubeGeometry) = S_outer(g) * seg_length(g)
M_wall_seg(g::GroovedTubeGeometry) = g.ρ_pipe * seg_length(g)
R_wall(g::GroovedTubeGeometry) = log(g.D_out_inner / g.D_in_inner) / (2π * g.k_wall * seg_length(g))

"""
圧縮機パラメータ [工藤論文 表2.10.1]
"""
Base.@kwdef struct CompressorParams
    V_disp::Float64       = 11e-6      # 排除体積 [m³/rev]
    f_nominal::Float64    = 80.0       # 公称周波数 [Hz]
    η_v_nominal::Float64  = 0.93       # 公称体積効率
    η_isen::Float64       = 0.81       # 等エントロピー効率
    η_mech::Float64       = 0.88       # 機械効率
    η_inv::Float64        = 0.95       # インバータ効率
    D_port::Float64       = 0.00753    # ポート径 [m]
    # PI制御パラメータ（暖房能力制御）
    Kp_comp::Float64      = 15.0       # 比例ゲイン [Hz/kW]
    Ki_comp::Float64      = 1.5        # 積分ゲイン [Hz/(kW·s)]
    f_min::Float64        = 20.0       # 最小周波数 [Hz]
    f_max::Float64        = 120.0      # 最大周波数 [Hz]
end

"""
凝縮器パラメータ [工藤論文 表2.10.2]
"""
Base.@kwdef struct CondenserParams
    geo::GroovedTubeGeometry = GroovedTubeGeometry()
    T_TL_in::Float64      = 303.15     # 熱媒入口温度 [K] (30 ℃)
    T_TL_target::Float64  = 318.15     # 熱媒目標出口温度 [K] (45 ℃)
    P_TL::Float64         = 0.09e6     # 熱媒圧力 [Pa]
    P_ref_init::Float64   = 2.7e6      # 冷媒初期圧力 [Pa]
end

"""
蒸発器パラメータ [工藤論文 表2.10.3]
"""
Base.@kwdef struct EvaporatorParams
    geo::GroovedTubeGeometry = GroovedTubeGeometry()
    T_TL_in::Float64      = 293.15     # 熱媒入口温度 [K] (20 ℃)
    T_TL_target::Float64  = 283.15     # 熱媒目標出口温度 [K] (10 ℃)
    P_TL::Float64         = 0.12e6     # 熱媒圧力 [Pa]
    P_ref_init::Float64   = 1.0e6      # 冷媒初期圧力 [Pa]
end

"""
膨張弁パラメータ [工藤論文 表2.10.4]
"""
Base.@kwdef struct ExpansionValveParams
    S_port::Float64       = 4.45e-5    # ポート断面積 [m²]
    S_AR_min::Float64     = 4.45e-13   # 最小絞り面積 [m²]
    S_AR_max::Float64     = 3.61e-5    # 最大絞り面積 [m²]
    Cd::Float64           = 0.64       # 流量係数
    B_laminar::Float64    = 0.999      # 層流圧力比
    target_SH::Float64    = 5.0        # 目標過熱度 [K]
    Kp_valve::Float64     = 0.03       # 比例ゲイン [1/K]
    Ki_valve::Float64     = 0.001      # 積分ゲイン [1/(K·s)]
end

"""
ソルバーパラメータ
"""
Base.@kwdef struct SolverParams
    t_end::Float64        = 1500.0     # シミュレーション終了時刻 [s]
    rtol::Float64         = 1e-3       # 相対誤差
    atol::Float64         = 1e-6       # 絶対誤差
    max_step::Float64     = 0.5        # 最大ステップ幅 [s]
    t_ramp::Float64       = 30.0       # PI制御ランプ時間 [s]
end

"""
実験条件 [川喜多データ / 工藤論文 表3.1.2-3.1.3]
"""
struct ExperimentalCondition
    Q_target::Float64     # 目標冷房能力 [kW]
    f_comp::Float64       # 圧縮機周波数 [Hz]
    P_suction::Float64    # 吸入圧力 [Pa]
    T_suction::Float64    # 吸入温度 [K]
    P_discharge::Float64  # 吐出圧力 [Pa]
    T_discharge::Float64  # 吐出温度 [K]
    η_v::Float64          # 体積効率
    η_isen::Float64       # 等エントロピー効率
    η_mech::Float64       # 機械効率
    η_inv::Float64        # インバータ効率
    W_comp::Float64       # 圧縮機仕事 [kW]
    Q_heat::Float64       # 暖房能力 [kW]
    Q_cool::Float64       # 冷房能力 [kW]
    COP_heat::Float64     # 暖房 COP
    COP_cool::Float64     # 冷房 COP
    ṁ_TL_cond::Float64   # 凝縮器熱媒流量 [L/h]
    ṁ_TL_evap::Float64   # 蒸発器熱媒流量 [L/h]
end

"川喜多実験の6条件データ (R32)"
const EXPERIMENTAL_CONDITIONS = [
    ExperimentalCondition(1.4, 37.5, 1.08e6, 273.15+18.7, 2.79e6, 273.15+89.6,
        0.91, 0.79, 0.84, 0.93, 0.26, 1.61, 1.40, 4.82, 4.18, 92.4, 117.0),
    ExperimentalCondition(1.6, 43.0, 1.07e6, 273.15+16.6, 2.83e6, 273.15+88.3,
        0.92, 0.81, 0.86, 0.93, 0.30, 1.85, 1.61, 4.89, 4.24, 106.0, 134.0),
    ExperimentalCondition(1.8, 48.5, 1.06e6, 273.15+15.9, 2.86e6, 273.15+89.2,
        0.93, 0.80, 0.88, 0.94, 0.35, 2.09, 1.81, 4.93, 4.27, 120.0, 151.0),
    ExperimentalCondition(2.0, 53.9, 1.04e6, 273.15+16.0, 2.89e6, 273.15+90.8,
        0.95, 0.82, 0.88, 0.95, 0.39, 2.34, 2.01, 4.94, 4.21, 134.0, 168.0),
    ExperimentalCondition(2.2, 59.8, 1.04e6, 273.15+14.8, 2.92e6, 273.15+90.0,
        0.93, 0.81, 0.89, 0.95, 0.44, 2.59, 2.21, 4.96, 4.24, 149.0, 186.0),
    ExperimentalCondition(2.4, 66.0, 1.03e6, 273.15+14.9, 2.96e6, 273.15+92.3,
        0.93, 0.81, 0.90, 0.95, 0.49, 2.86, 2.41, 4.93, 4.17, 165.0, 203.0),
]
