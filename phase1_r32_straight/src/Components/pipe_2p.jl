# ============================================================================
# Components/pipe_2p.jl — 冷媒配管セグメント (Lumped-P モデル用)
#
# 工藤論文 式(2.9)-(2.22):
#   エネルギー保存 → du/dt
#   摩擦損失 → dPdz (System.jl の dP/dt に集約)
#   密度偏導関数 → ∂ρ/∂P, ∂ρ/∂u (System.jl の質量保存に使用)
# ============================================================================

"""
セグメント計算結果
"""
struct SegmentResult
    du_dt::Float64      # 比内部エネルギー変化率 [J/(kg·s)]
    q_H::Float64        # 壁面熱流量 [W] (正: 壁→冷媒)
    α_inner::Float64    # 内管熱伝達率 [W/(m²·K)]
    dPdz::Float64       # 摩擦圧力勾配 [Pa/m]
    drho_dP::Float64    # ∂ρ/∂P|_u [kg/(m³·Pa)]
    drho_du::Float64    # ∂ρ/∂u|_P [kg·s²/m⁵]
end

"""
壁面温度の計算（熱伝達率加重平均）

内管冷媒 ←α_inner→ 壁面 ←α_outer→ 外管熱媒
T_wall = (α_inner × T_ref + α_outer × T_TL) / (α_inner + α_outer)
"""
function compute_wall_temp(T_ref::Float64, T_TL::Float64,
                           α_inner::Float64, α_outer::Float64)::Float64
    α_sum = α_inner + α_outer
    α_sum < 1.0 && return (T_ref + T_TL) / 2.0
    (α_inner * T_ref + α_outer * T_TL) / α_sum
end

"""
冷媒側熱伝達率を計算（相状態に応じてブレンド）
"""
function compute_heat_transfer_coeff(props::RefrigerantProps, sat::SaturationProps,
                                      G::Float64, q_flux::Float64, T_wall::Float64,
                                      geo::GroovedTubeGeometry, is_condenser::Bool)::Float64
    x = props.x
    Re_L = G * D_h_inner(geo) / max(sat.μ_L, 1e-8)
    Re_V = G * D_h_inner(geo) / max(sat.μ_V, 1e-8)

    Nu_l = nu_liquid_goto(max(Re_L, 100.0), sat.Pr_L, geo)
    α_l = Nu_l * sat.k_L / D_h_inner(geo)

    Nu_v = nu_vapor_mori(max(Re_V, 100.0), sat.Pr_V)
    α_v = Nu_v * sat.k_V / D_h_inner(geo)

    if is_condenser
        Nu_2p = nu_twophase_cond(x, G, sat, T_wall, geo)
        α_2p = Nu_2p * sat.k_L / D_h_inner(geo)
    else
        Nu_2p = nu_twophase_evap(x, G, q_flux, sat, geo)
        α_2p = Nu_2p * sat.k_L / D_h_inner(geo)
    end

    bf = blend_factor(x)
    if x <= 0.0
        return max(α_l, 10.0)
    elseif x >= 1.0
        return max(α_v, 10.0)
    elseif x <= PHASE_BLEND_WIDTH
        return max((1.0 - bf) * α_l + bf * α_2p, 10.0)
    elseif x >= 1.0 - PHASE_BLEND_WIDTH
        return max((1.0 - bf) * α_v + bf * α_2p, 10.0)
    else
        return max(α_2p, 10.0)
    end
end

"""
冷媒側圧力勾配を計算（相状態に応じてブレンド）
"""
function compute_pressure_gradient(props::RefrigerantProps, sat::SaturationProps,
                                    G::Float64, geo::GroovedTubeGeometry,
                                    is_condenser::Bool)::Float64
    x = props.x
    Re_L = G * D_h_inner(geo) / max(sat.μ_L, 1e-8)
    Re_V = G * D_h_inner(geo) / max(sat.μ_V, 1e-8)

    f_l = f_liquid_goto(max(Re_L, 100.0), geo)
    dPdz_l = dPdz_single(f_l, G, sat.ρ_L, D_h_inner(geo))

    f_v = f_vapor_mori(max(Re_V, 100.0))
    dPdz_v = dPdz_single(f_v, G, sat.ρ_V, D_h_inner(geo))

    if is_condenser
        dPdz_2p = dPdz_twophase_cond(x, G, sat.ρ_V, sat.ρ_L, sat.μ_V, sat.μ_L, geo)
    else
        dPdz_2p = dPdz_twophase_evap(x, G, sat.ρ_V, sat.ρ_L, sat.μ_V, sat.μ_L, geo)
    end

    bf = blend_factor(x)
    if x <= 0.0
        return dPdz_l
    elseif x >= 1.0
        return dPdz_v
    elseif x <= PHASE_BLEND_WIDTH
        return (1.0 - bf) * dPdz_l + bf * dPdz_2p
    elseif x >= 1.0 - PHASE_BLEND_WIDTH
        return (1.0 - bf) * dPdz_v + bf * dPdz_2p
    else
        return dPdz_2p
    end
end

"""
    compute_segment(P, u, ṁ, h_in, T_TL, α_outer, geo, ref, is_condenser, Q_target) -> SegmentResult

Lumped-P モデル用セグメント計算。

戻り値: SegmentResult (du_dt, q_H, α_inner, dPdz, drho_dP, drho_du)
"""
function compute_segment(P::Float64, u::Float64, ṁ::Float64,
                          h_in::Float64, T_TL::Float64, α_outer::Float64,
                          geo::GroovedTubeGeometry, ref::Refrigerant,
                          is_condenser::Bool, Q_target::Float64)::SegmentResult
    # 物性値
    props = update_Pu(ref, P, u)
    sat = get_sat(ref, P)

    # セグメント幾何
    V = V_inner(geo)
    S_surf = S_surf_inner(geo)
    S = S_inner(geo)

    # 質量速度
    G = abs(ṁ) / max(S, 1e-10)

    # 熱流束（推定値: 相関式用）
    q_flux = Q_target * 1000.0 / max(geo.N_seg * S_surf, 1e-10)
    q_flux = max(q_flux, 3000.0)

    # 冷媒側熱伝達率
    α_inner = compute_heat_transfer_coeff(props, sat, G, q_flux, (props.T + T_TL)/2.0, geo, is_condenser)

    # 壁面温度（熱伝達率加重平均）
    T_wall = compute_wall_temp(props.T, T_TL, α_inner, α_outer)

    # 壁面熱流量 [式(2.10)]
    q_H = α_inner * S_surf * (T_wall - props.T)

    # エネルギー保存 [式(2.9)]: M * du/dt = ṁ * (h_in - h) + q_H
    M = props.ρ * V
    du_dt = (ṁ * (h_in - props.h) + q_H) / max(M, 1e-6)

    # 摩擦圧力勾配 [Pa/m]
    dPdz = compute_pressure_gradient(props, sat, G, geo, is_condenser)

    # 密度偏導関数（質量保存方程式用）
    drho_dP, drho_du = density_partials(ref, P, u)

    SegmentResult(du_dt, q_H, α_inner, dPdz, drho_dP, drho_du)
end
