# ============================================================================
# Components/controller.jl — PI 制御器
#
# 1) 膨張弁 PI 制御: 過熱度 SH → 弁面積 S_AR
# 2) 圧縮機 PI 制御: 暖房能力 Q_cond → 圧縮機周波数 f_comp
# 両方とも Anti-windup（積分飽和防止）付き。
# ============================================================================

"""
    pi_valve_control(SH, target_SH, S_AR_nom, int_err_SH, params, ramp) -> (S_AR, d_int_err_SH)

膨張弁の PI 制御。過熱度を目標値に制御。

- SH > target → 弁を開く（S_AR 増加）
- SH < target → 弁を閉じる（S_AR 減少）
"""
function pi_valve_control(SH::Float64, target_SH::Float64,
                           S_AR_nom::Float64, int_err_SH::Float64,
                           params::ExpansionValveParams, ramp::Float64)
    err = SH - target_SH

    # PI出力（rampでゲインを徐々に有効化）
    correction = 1.0 + ramp * (params.Kp_valve * err + params.Ki_valve * int_err_SH)
    S_AR_raw = S_AR_nom * correction
    S_AR = clamp(S_AR_raw, params.S_AR_min, params.S_AR_max)

    # Anti-windup: 飽和時は積分を停止
    if S_AR == S_AR_raw  # 飽和していない
        d_int_err = err
    else
        d_int_err = 0.0
    end

    (S_AR, d_int_err)
end

"""
    pi_compressor_control(Q_target, Q_actual, f_comp_init, int_err_Q, params, ramp) -> (f_comp, d_int_err_Q)

圧縮機の PI 制御。暖房能力を目標値に制御。

- Q_actual < Q_target → 周波数増加
- Q_actual > Q_target → 周波数減少
"""
function pi_compressor_control(Q_target::Float64, Q_actual::Float64,
                                f_comp_init::Float64, int_err_Q::Float64,
                                params::CompressorParams, ramp::Float64)
    err = Q_target - Q_actual  # 正 → もっと加熱が必要

    # PI出力
    f_comp_raw = f_comp_init + ramp * (params.Kp_comp * err + params.Ki_comp * int_err_Q)
    f_comp = clamp(f_comp_raw, params.f_min, params.f_max)

    # Anti-windup
    if f_comp == f_comp_raw
        d_int_err = err
    else
        d_int_err = 0.0
    end

    (f_comp, d_int_err)
end

"""
    compute_superheat(P_evap, u_evap_out, ref) -> Float64

蒸発器出口の過熱度 SH [K] を計算。
"""
function compute_superheat(P_evap::Float64, u_evap_out::Float64, ref::Refrigerant)::Float64
    props = update_Pu(ref, P_evap, u_evap_out)
    sat = get_sat(ref, P_evap)
    props.T - sat.T_sat
end

"""
    compute_nominal_valve_area(ec, comp, valve, ref) -> Float64

二分法で圧縮機流量にマッチする公称弁面積を推定。
"""
function compute_nominal_valve_area(ec, comp::CompressorParams,
                                     valve::ExpansionValveParams,
                                     ref::Refrigerant)::Float64
    # 凝縮器出口状態（サブクール5K）
    sat_d = get_sat(ref, ec.P_discharge)
    T_subcool = sat_d.T_sat - 5.0
    h = ref.handle
    CoolProp.AbstractState_update(h, CP_PT_INPUTS, ec.P_discharge, T_subcool)
    u_cond_out = CoolProp.AbstractState_keyed_output(h, CP_iUmass)

    # 目標質量流量（圧縮機）
    CoolProp.AbstractState_update(h, CP_PT_INPUTS, ec.P_suction, ec.T_suction)
    v_suc = 1.0 / CoolProp.AbstractState_keyed_output(h, CP_iDmass)
    n_rev = ec.f_comp / 2.0
    ṁ_target = ec.η_v * n_rev * comp.V_disp / v_suc

    # 二分法
    lo, hi = 1e-8, 1e-5
    for _ in 1:40
        mid = (lo + hi) / 2.0
        ṁ_v, _ = expansion_valve_flow(ec.P_discharge, u_cond_out,
                                       ec.P_suction, mid, valve, ref)
        if ṁ_v < ṁ_target
            lo = mid
        else
            hi = mid
        end
    end
    (lo + hi) / 2.0
end
