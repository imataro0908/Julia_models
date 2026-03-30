# ============================================================================
# Correlations/heat_transfer.jl — 伝熱相関式
#
# 工藤論文 第2章の式番号に対応。
# 凝縮器: 五島(液)、森(蒸気)、米本-小山(2相)
# 蒸発器: 森(2相+蒸気単相)
# 外管:   Monrad (環状流)
# ============================================================================

const g_accel = 9.80665  # 重力加速度 [m/s²]

# ============================================================================
# 共通ユーティリティ
# ============================================================================

"Lockhart-Martinelli パラメータ Xtt [式(2.34)]"
function Xtt(x::Float64, ρ_V::Float64, ρ_L::Float64, μ_L::Float64, μ_V::Float64)::Float64
    x_safe = clamp(x, 1e-6, 1.0 - 1e-6)
    ((1.0 - x_safe) / x_safe)^0.9 * (ρ_V / ρ_L)^0.5 * (μ_L / μ_V)^0.1
end

"Smith のボイド率 ζ_Smith [式(2.37)]"
function void_smith(x::Float64, ρ_V::Float64, ρ_L::Float64)::Float64
    x_safe = clamp(x, 1e-6, 1.0 - 1e-6)
    r = (1.0 - x_safe) / x_safe
    inner = 0.4 + 0.6 * sqrt((ρ_V / ρ_L + 0.4 * r) / (1.0 + 0.4 * r))
    inv(1.0 + (ρ_V / ρ_L) * r * inner)
end

"均質流のボイド率 ζ_Homo [式(2.38)]"
function void_homo(x::Float64, ρ_V::Float64, ρ_L::Float64)::Float64
    x_safe = clamp(x, 1e-6, 1.0 - 1e-6)
    inv(1.0 + ((1.0 - x_safe) / x_safe) * (ρ_V / ρ_L))
end

"溝付管用ボイド率 ζ [式(2.36)]"
function void_grooved(x::Float64, ρ_V::Float64, ρ_L::Float64)::Float64
    x_safe = clamp(x, 1e-6, 1.0 - 1e-6)
    ζ_S = void_smith(x_safe, ρ_V, ρ_L)
    ζ_H = void_homo(x_safe, ρ_V, ρ_L)
    0.81 * ζ_S + 0.91 * x_safe^100 * (ρ_V / ρ_L)^0.8 * ζ_H
end

"ボイド関数 H(ζ) [式(2.35)]"
function H_void(ζ::Float64)::Float64
    ζ_safe = clamp(ζ, 1e-8, 1.0 - 1e-8)
    ζ_safe + (10.0 * (1.0 - ζ_safe)^0.1 - 8.9) * sqrt(ζ_safe) * (1.0 - sqrt(ζ_safe))
end


# ============================================================================
# 凝縮器 — 液単相ヌセルト数: 五島の式 [式(2.26)/(2.44)]
# ============================================================================

"""
    nu_liquid_goto(Re, Pr, geo) -> Float64

液単相ヌセルト数（五島の式）[式(2.26)]
"""
function nu_liquid_goto(Re::Float64, Pr::Float64, geo)::Float64
    θ = θ_rad(geo)
    p = p_groove(geo)
    D = geo.D_in_inner
    η = geo.η
    Pr_safe = max(Pr, 0.1)
    0.031 * Re^0.8 * Pr_safe^(1/3) * η^0.8 * cos(θ)^(-1.3) *
        (1.0 + (10.0 * p / D)^2.3)
end


# ============================================================================
# 凝縮器 — 蒸気単相ヌセルト数: 森の式 [式(2.45) + Gnielinski]
# ============================================================================

"""
    nu_vapor_mori(Re, Pr) -> Float64

蒸気単相ヌセルト数（森の式: Gnielinski + 溝付管摩擦係数）[式(2.45)]
"""
function nu_vapor_mori(Re::Float64, Pr::Float64)::Float64
    Re_safe = max(Re, 100.0)
    f = 0.308 * Re_safe^(-0.33)  # 式(2.45)
    # Gnielinski式 [式(2.13)]
    num = (f / 8.0) * (Re_safe - 1000.0) * Pr
    den = 1.0 + 12.7 * sqrt(f / 8.0) * (Pr^(2/3) - 1.0)
    max(num / den, 3.66)
end


# ============================================================================
# 凝縮器 — 2相ヌセルト数: 米本-小山の式 [式(2.28)-(2.43)]
# ============================================================================

"Carnavos の蒸気管摩擦係数 fv [式(2.31)]"
function f_carnavos(Re_V::Float64, geo)::Float64
    Dm = D_mean(geo)
    Dh = D_h_inner(geo)
    θ = θ_rad(geo)
    0.046 * Re_V^(-0.2) * (Dm / Dh) * cos(θ)^0.75
end

"フルード数 Fr [式(2.33)]"
function froude(G::Float64, ρ_V::Float64, ρ_L::Float64, geo)::Float64
    Dm = D_mean(geo)
    G / sqrt(g_accel * Dm * ρ_V * (ρ_L - ρ_V))
end

"Lockhart-Martinelli 2相倍増係数 Φ_V [式(2.32)]"
function phi_V_cond(Fr::Float64, X_tt::Float64)::Float64
    1.0 + 1.2 * Fr^0.05 * X_tt^0.5
end

"ボンド数 Bo [式(2.39)]"
function bond_number(ρ_L::Float64, ρ_V::Float64, σ::Float64, geo)::Float64
    Dm = D_mean(geo)
    Dm^2 * g_accel * (ρ_L - ρ_V) / σ
end

"ガリレオ数 Ga [式(2.42)]"
function galileo(ρ_L::Float64, μ_L::Float64, geo)::Float64
    Dm = D_mean(geo)
    g_accel * ρ_L^2 * Dm^3 / μ_L^2
end

"相変化数 PhL [式(2.43)]"
function phase_change_number(cp_L::Float64, T_sat::Float64, T_wall::Float64, h_fg::Float64)::Float64
    cp_L * abs(T_sat - T_wall) / max(h_fg, 1.0)
end

"""
    nu_twophase_cond(x, G, sat, T_wall, geo) -> Float64

凝縮2相ヌセルト数（米本-小山の式）[式(2.28)]
"""
function nu_twophase_cond(x::Float64, G::Float64, sat::SaturationProps, T_wall::Float64, geo)::Float64
    x_safe = clamp(x, 0.01, 0.99)
    
    # 無次元数
    Re_L = G * (1.0 - x_safe) * D_mean(geo) / sat.μ_L
    Re_V = G * x_safe * D_mean(geo) / sat.μ_V
    
    X_tt_val = Xtt(x_safe, sat.ρ_V, sat.ρ_L, sat.μ_L, sat.μ_V)
    fv = f_carnavos(max(Re_V, 100.0), geo)
    Fr_val = froude(G, sat.ρ_V, sat.ρ_L, geo)
    Φ_V = phi_V_cond(Fr_val, X_tt_val)
    
    # 強制対流凝縮 Nu_F [式(2.29)]
    Nu_F = 2.12 * sqrt(fv * Φ_V) *
           (sat.ρ_L / sat.ρ_V) * (x_safe / (1.0 - x_safe)) *
           sat.Pr_L^0.5 * max(Re_L, 10.0)^0.5
    
    # 自然対流凝縮 Nu_B [式(2.30)]
    ζ = void_grooved(x_safe, sat.ρ_V, sat.ρ_L)
    Hζ = H_void(ζ)
    Bo = bond_number(sat.ρ_L, sat.ρ_V, sat.σ, geo)
    Ga = galileo(sat.ρ_L, sat.μ_L, geo)
    PhL = phase_change_number(sat.cp_L, sat.T_sat, T_wall, sat.h_fg)
    
    Nu_B = (1.98 / geo.η^0.5) * Hζ * Bo^(-0.1) *
           (Ga * sat.Pr_L / max(PhL, 1e-6))^0.25
    
    # 合成 [式(2.28)]
    sqrt(Nu_F^2 + Nu_B^2)
end


# ============================================================================
# 蒸発器 — 2相ヌセルト数: 森の式 [式(2.60)-(2.73)]
# ============================================================================

"""
    φ0_wetted(x, ρ_V, ρ_L) -> Float64

水平面濡れ角度 φ₀ [式(2.62)]: ニュートン法で求解
"""
function φ0_wetted(x::Float64, ρ_V::Float64, ρ_L::Float64)::Float64
    x_safe = clamp(x, 1e-6, 1.0 - 1e-6)
    # 目標: f(φ₀) = 1/(1+(1-x)/x * ρ_V/ρ_L) - (1 - φ₀/π + sin(φ₀)cos(φ₀)/π) = 0 [式(2.62)]
    target = inv(1.0 + ((1.0 - x_safe) / x_safe) * (ρ_V / ρ_L))
    
    # ニュートン法
    φ = π / 2.0  # 初期値
    for _ in 1:50
        f_val = (1.0 - φ / π + sin(φ) * cos(φ) / π) - target
        f_deriv = -1.0 / π + (cos(φ)^2 - sin(φ)^2) / π
        φ_new = φ - f_val / f_deriv
        φ = clamp(φ_new, 0.01, π - 0.01)
        abs(f_val) < 1e-10 && break
    end
    φ
end

"""
    nu_twophase_evap(x, G, q_flux, sat, geo) -> Float64

蒸発2相ヌセルト数（森の式）[式(2.60)]
"""
function nu_twophase_evap(x::Float64, G::Float64, q_flux::Float64, sat::SaturationProps, geo)::Float64
    x_safe = clamp(x, 0.01, 0.99)
    Dm = D_mean(geo)
    
    # 質量速度ベースの無次元数
    Re_L = G * (1.0 - x_safe) * Dm / sat.μ_L
    
    # X_tt
    X_tt_val = Xtt(x_safe, sat.ρ_V, sat.ρ_L, sat.μ_L, sat.μ_V)
    
    # φ₀ [式(2.62)]
    φ₀ = φ0_wetted(x_safe, sat.ρ_V, sat.ρ_L)
    
    # 濡れ角度指数 n [式(2.63)] — 注: ρ_L - ρ_L は ρ_L - ρ_V の誤植
    q_safe = max(q_flux, 3000.0)  # フロア値
    Bo_boiling = q_safe / (G * sat.h_fg)  # ボイリング数 [式(2.68)]
    n_val = 0.26 * (G^2 / (g_accel * Dm * sat.ρ_V * (sat.ρ_L - sat.ρ_V)))^0.42 *
            (Bo_boiling * 1e4)^(-0.16)
    
    # φ_s [式(2.61)]
    φ_s = φ₀ * (1.0 + 0.75 * (x_safe / (1.0 - x_safe) * (sat.ρ_L / sat.ρ_V)^0.5)^n_val *
                 exp(1.06 - 23.8 * (sat.ρ_V / sat.ρ_L)))
    φ_s = clamp(φ_s, 0.01, π)
    
    # --- α_B: 管底側熱伝達率 [式(2.65)] ---
    # 液熱伝達率 α_L [式(2.71)]
    α_L = (sat.k_L / Dm) * 0.023 * geo.η^1.3 *
          max(Re_L, 10.0)^0.8 * sat.Pr_L^0.4
    
    # 係数 C_f [式(2.66)]
    GDm_scaled = G * Dm * 1e-4 / sat.μ_L
    C_f = 37.0 * (geo.h_fin / Dm)^(-0.4) *
          (t_groove(geo) / Dm)^0.8 *
          GDm_scaled * (1.0 - 0.93 * exp(-5.0 * GDm_scaled)) *
          (sat.ρ_V / sat.ρ_L)
    
    # 係数 C_b [式(2.67)]
    C_b = inv(1.6 + X_tt_val^(-0.3) * GDm_scaled^0.3)
    
    # Bo × 10⁴ for [式(2.65)]
    Bo_e4 = Bo_boiling * 1e4
    
    α_B = (1.0 + C_f * X_tt_val^(-0.93) + C_b * Bo_e4^0.8) * α_L
    
    # --- α_T: 管頂側メニスカス液膜熱伝達率 [式(2.72)-(2.73)] ---
    tg = t_groove(geo)
    We_tg = G^2 * tg / (sat.σ * sat.ρ_L)   # ウェーバー数（t_groove基準）
    
    C_m = 530.0 * (geo.h_fin / Dm)^0.8 *
          We_tg^0.15 *
          (1.0 - 0.6 / (1.0 + 25.0 * We_tg^1.2 * Bo_e4^0.5)) *
          X_tt_val^(-0.2)
    
    α_T = C_m * sat.k_L / tg
    
    # --- 合成 [式(2.60)] ---
    Nu_inner = (φ_s / π) * α_B + (1.0 - φ_s / π) * α_T
    
    # ヌセルト数に変換（α * D / k）
    Nu_inner * Dm / sat.k_L
end


# ============================================================================
# 外管（環状流・熱媒側）: Monrad の式 [式(2.51)]
# ============================================================================

"""
    nu_monrad(Re, Pr, D_in_outer, D_out_inner) -> Float64

環状流のヌセルト数（Monrad の式）[式(2.51)]
"""
function nu_monrad(Re::Float64, Pr::Float64, D_in_outer::Float64, D_out_inner::Float64)::Float64
    Re_safe = max(Re, 10.0)
    Pr_safe = max(Pr, 0.1)
    0.02 * (D_in_outer / D_out_inner)^0.53 * Re_safe^0.8 * Pr_safe^(1/3)
end
