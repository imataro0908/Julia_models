# ============================================================================
# Components/expansion_valve.jl — 膨張弁モデル
#
# 工藤論文 式(2.52)-(2.59)
# オリフィス式膨張弁の質量流量を代数的に計算。
# v1 では固定弁面積 + P制御補正を使用。
# ============================================================================

"""
    expansion_valve_flow(P_in, u_in, P_out, S_AR, params, ref) -> (ṁ, h_out)

膨張弁を通過する質量流量と出口エンタルピーを計算。

# 引数
- `P_in`:  入口圧力 [Pa]（凝縮器出口圧力）
- `u_in`:  入口比内部エネルギー [J/kg]
- `P_out`: 出口圧力 [Pa]（蒸発器入口圧力）
- `S_AR`:  弁絞り面積 [m²]
- `params`: ExpansionValveParams
- `ref`:   Refrigerant

# 戻り値
- `ṁ`: 質量流量 [kg/s]（正: A→B方向）
- `h_out`: 出口エンタルピー [J/kg]（等エンタルピー膨張）
"""
function expansion_valve_flow(P_in::Float64, u_in::Float64, P_out::Float64,
                               S_AR::Float64, params::ExpansionValveParams,
                               ref::Refrigerant)
    # 入口状態
    props_in = update_Pu(ref, P_in, u_in)
    v_in = props_in.v
    h_in = props_in.h
    
    # 圧力差
    ΔP = P_in - P_out
    ΔP = max(ΔP, 0.0)  # 逆流防止
    
    # 弁面積のクランプ
    S_AR_clamped = clamp(S_AR, params.S_AR_min, params.S_AR_max)
    S_port = params.S_port
    Cd = params.Cd
    
    # 層流圧力差 [式(2.57)]
    P_avg = (P_in + P_out) / 2.0
    ΔP_laminar = P_avg * (1.0 - params.B_laminar)
    
    if ΔP <= ΔP_laminar
        # 層流 [式(2.54)]
        ṁ = Cd * S_AR_clamped * ΔP * sqrt(2.0 / max(ΔP_laminar * v_in * (1.0 - (S_AR_clamped / S_port))^2, 1e-20))
    else
        # 乱流 [式(2.55)]
        # K_T [式(2.56)]: 制限面積係数
        ratio = S_AR_clamped / S_port
        
        # 弁直後の比体積を近似（入口と同程度）
        v_AR = v_in
        
        K_T = (1.0 + ratio) * (1.0 - (v_in / v_AR) * ratio) - 2.0 * ratio * (1.0 - (v_in / v_AR) * ratio)
        K_T = max(K_T, 0.01)
        
        ṁ = Cd * S_AR_clamped * ΔP * sqrt(2.0 / max(abs(ΔP) * v_AR * K_T, 1e-20))
    end
    
    ṁ = max(ṁ, 1e-8)
    
    # 等エンタルピー膨張: 出口エンタルピー = 入口エンタルピー
    h_out = h_in
    
    (ṁ, h_out)
end

"""
    valve_area_from_condition(f_comp, params) -> Float64

v1用: 実験条件に基づく弁面積の初期推定 [m²]
圧縮機周波数に比例した簡易モデル。
"""
function valve_area_from_condition(f_comp::Float64, params::ExpansionValveParams)::Float64
    # 公称弁面積 × (周波数比)
    S_nominal = params.S_port * params.gain_p  # gain_p をスケーリングに転用
    clamp(S_nominal * f_comp / 66.0, params.S_AR_min, params.S_AR_max)
end
