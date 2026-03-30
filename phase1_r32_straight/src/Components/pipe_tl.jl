# ============================================================================
# Components/pipe_tl.jl — 熱媒配管 Pipe(TL) の ODE 右辺計算
#
# 工藤論文 式(2.23)-(2.25):
#   エネルギー保存: M*cp*dT/dt = q_wall + q_advection
#   q_wall = α_outer × S_H × (T_wall - T_TL)    壁面からの熱伝達
#   q_advection = ṁ × cp × (T_in - T_TL)         移流
# ============================================================================

"""
    pipe_tl_rhs(T_TL, ṁ_TL, T_in, T_wall, geo, α_outer) -> (dT_dt, q_wall)

熱媒配管の1セグメントに対する ODE 右辺を計算。
"""
function pipe_tl_rhs(T_TL::Float64, ṁ_TL::Float64, T_in::Float64,
                      T_wall::Float64, geo::GroovedTubeGeometry,
                      α_outer::Float64)
    V = V_outer(geo)
    S_H = S_surf_outer(geo)

    cp = water_cp(T_TL)
    ρ = water_rho(T_TL)
    M_TL = ρ * V

    # 壁面からの熱伝達
    q_wall = α_outer * S_H * (T_wall - T_TL)

    # 移流
    ṁ_abs = max(abs(ṁ_TL), 1e-8)
    q_advection = ṁ_abs * cp * (T_in - T_TL)

    # エネルギー保存
    dT_dt = (q_wall + q_advection) / (M_TL * cp)

    (dT_dt, q_wall)
end

"""
    compute_alpha_outer(ṁ_TL, T_TL, geo) -> Float64

外管（環状流）の熱伝達率 α_outer [W/(m²·K)] を Monrad の式で計算。
"""
function compute_alpha_outer(ṁ_TL::Float64, T_TL::Float64, geo::GroovedTubeGeometry)::Float64
    D_h = D_h_outer(geo)
    S = S_outer(geo)

    μ = water_mu(T_TL)
    Pr = water_Pr(T_TL)
    k = water_k(T_TL)

    G = abs(ṁ_TL) / S
    Re = G * D_h / max(μ, 1e-8)

    Nu = nu_monrad(max(Re, 100.0), Pr, geo.D_in_outer, geo.D_out_inner)

    max(Nu * k / D_h, 10.0)
end
