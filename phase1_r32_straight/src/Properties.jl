# ============================================================================
# Properties.jl — 冷媒・熱媒物性値（CoolProp ラッパー）
#
# CoolProp.jl の API:
#   - AbstractState_factory("HEOS", fluid) -> handle::Int32
#   - AbstractState_update(handle, input_pair_idx, val1, val2)
#   - AbstractState_keyed_output(handle, param_idx) -> Float64
#   - get_input_pair_index("PT_INPUTS") -> Int32
#   - get_param_index("T") -> Int32
#   - PropsSI("T", "P", P, "Q", 0.0, fluid) -> Float64
# ============================================================================

using CoolProp

# ── CoolProp 定数（起動時に1回だけ取得） ──
const CP_PT_INPUTS    = CoolProp.get_input_pair_index("PT_INPUTS")
const CP_PQ_INPUTS    = CoolProp.get_input_pair_index("PQ_INPUTS")
const CP_PU_INPUTS    = CoolProp.get_input_pair_index("PUmass_INPUTS")
const CP_HmassP_INPUTS = CoolProp.get_input_pair_index("HmassP_INPUTS")
const CP_PSmass_INPUTS = CoolProp.get_input_pair_index("PSmass_INPUTS")

const CP_iT           = CoolProp.get_param_index("T")
const CP_iP           = CoolProp.get_param_index("P")
const CP_iDmass       = CoolProp.get_param_index("Dmass")
const CP_iUmass       = CoolProp.get_param_index("Umass")
const CP_iHmass       = CoolProp.get_param_index("Hmass")
const CP_iSmass       = CoolProp.get_param_index("Smass")
const CP_iCpmass      = CoolProp.get_param_index("Cpmass")
const CP_iCvmass      = CoolProp.get_param_index("Cvmass")
const CP_iviscosity   = CoolProp.get_param_index("viscosity")
const CP_iconductivity = CoolProp.get_param_index("conductivity")
const CP_iQ           = CoolProp.get_param_index("Q")
const CP_iPhase       = CoolProp.get_param_index("Phase")
const CP_isurface_tension = CoolProp.get_param_index("surface_tension")

# ── 定数 ──
const PHASE_BLEND_WIDTH = 0.1

# ============================================================================
# 冷媒物性値
# ============================================================================

struct RefrigerantProps
    P::Float64; T::Float64; ρ::Float64; u::Float64; h::Float64; s::Float64
    cp::Float64; cv::Float64; μ::Float64; k::Float64; Pr::Float64; v::Float64
    x::Float64
end

struct SaturationProps
    T_sat::Float64; ρ_L::Float64; ρ_V::Float64; h_L::Float64; h_V::Float64
    u_L::Float64; u_V::Float64; cp_L::Float64; μ_L::Float64; μ_V::Float64
    k_L::Float64; k_V::Float64; Pr_L::Float64; Pr_V::Float64; σ::Float64; h_fg::Float64
end

mutable struct Refrigerant
    fluid::String
    handle::Int32
    P_crit::Float64
    T_crit::Float64
end

function Refrigerant(fluid::String = "R32")
    handle = CoolProp.AbstractState_factory("HEOS", fluid)
    P_crit = CoolProp.PropsSI("Pcrit", "T", 0.0, "P", 0.0, fluid)
    T_crit = CoolProp.PropsSI("Tcrit", "T", 0.0, "P", 0.0, fluid)
    Refrigerant(fluid, handle, P_crit, T_crit)
end

function update_Pu(ref::Refrigerant, P::Float64, u::Float64)::RefrigerantProps
    h = ref.handle
    P_safe = clamp(P, 1e4, ref.P_crit * 1.5)
    
    # R32 の内部エネルギー適正範囲を概算でクランプ
    u_safe = clamp(u, 100_000.0, 650_000.0)
    
    try
        CoolProp.AbstractState_update(h, CP_PU_INPUTS, P_safe, u_safe)
    catch
        # フォールバック: 飽和液状態で近似
        try
            CoolProp.AbstractState_update(h, CP_PQ_INPUTS, P_safe, 0.5)
        catch
            # 最終フォールバック
            return RefrigerantProps(P_safe, 300.0, 100.0, u_safe, u_safe + P_safe/100.0,
                                    1000.0, 1500.0, 1000.0, 1e-5, 0.01, 1.5, 0.01, 0.5)
        end
    end
    
    T   = CoolProp.AbstractState_keyed_output(h, CP_iT)
    ρ   = CoolProp.AbstractState_keyed_output(h, CP_iDmass)
    u_  = CoolProp.AbstractState_keyed_output(h, CP_iUmass)
    h_  = CoolProp.AbstractState_keyed_output(h, CP_iHmass)
    s   = CoolProp.AbstractState_keyed_output(h, CP_iSmass)
    cp  = CoolProp.AbstractState_keyed_output(h, CP_iCpmass)
    cv  = CoolProp.AbstractState_keyed_output(h, CP_iCvmass)
    
    μ = try CoolProp.AbstractState_keyed_output(h, CP_iviscosity) catch; 1e-5 end
    k = try CoolProp.AbstractState_keyed_output(h, CP_iconductivity) catch; 0.01 end
    
    Pr = cp * μ / max(k, 1e-10)
    v  = 1.0 / max(ρ, 0.1)
    
    x = try
        q = CoolProp.AbstractState_keyed_output(h, CP_iQ)
        q < 0.0 ? 0.0 : (q > 1.0 ? 1.0 : q)
    catch
        0.5  # フォールバック
    end
    
    RefrigerantProps(P_safe, T, ρ, u_, h_, s, cp, cv, μ, k, Pr, v, x)
end

function get_sat(ref::Refrigerant, P::Float64)::SaturationProps
    h = ref.handle
    P_safe = clamp(P, 1e4, ref.P_crit * 0.99) # 臨界点未満にクリップ

    try
        CoolProp.AbstractState_update(h, CP_PQ_INPUTS, P_safe, 0.0)
        T_sat = CoolProp.AbstractState_keyed_output(h, CP_iT)
        ρ_L   = CoolProp.AbstractState_keyed_output(h, CP_iDmass)
        u_L   = CoolProp.AbstractState_keyed_output(h, CP_iUmass)
        h_L   = CoolProp.AbstractState_keyed_output(h, CP_iHmass)
        cp_L  = CoolProp.AbstractState_keyed_output(h, CP_iCpmass)
        μ_L   = CoolProp.AbstractState_keyed_output(h, CP_iviscosity)
        k_L   = CoolProp.AbstractState_keyed_output(h, CP_iconductivity)
        σ     = try CoolProp.AbstractState_keyed_output(h, CP_isurface_tension) catch; 0.01 end
        Pr_L  = cp_L * μ_L / max(k_L, 1e-10)
        
        CoolProp.AbstractState_update(h, CP_PQ_INPUTS, P_safe, 1.0)
        ρ_V   = CoolProp.AbstractState_keyed_output(h, CP_iDmass)
        u_V   = CoolProp.AbstractState_keyed_output(h, CP_iUmass)
        h_V   = CoolProp.AbstractState_keyed_output(h, CP_iHmass)
        μ_V   = CoolProp.AbstractState_keyed_output(h, CP_iviscosity)
        k_V   = CoolProp.AbstractState_keyed_output(h, CP_iconductivity)
        cp_V  = CoolProp.AbstractState_keyed_output(h, CP_iCpmass)
        Pr_V  = cp_V * μ_V / max(k_V, 1e-10)
        
        h_fg  = max(h_V - h_L, 1000.0)
        
        return SaturationProps(T_sat, ρ_L, ρ_V, h_L, h_V, u_L, u_V, cp_L, μ_L, μ_V, k_L, k_V, Pr_L, Pr_V, σ, h_fg)
    catch
        # 最終的なフォールバック（ソルバー発散防止用）
        return SaturationProps(300.0, 1000.0, 10.0, 200_000.0, 500_000.0, 190_000.0, 480_000.0,
                               1500.0, 1e-4, 1e-5, 0.1, 0.01, 1.5, 1.0, 0.01, 300_000.0)
    end
end

"""
密度偏導関数を有限差分で計算（CoolProp.jl の first_partial_deriv にバグがあるため）
"""
function density_partials(ref::Refrigerant, P::Float64, u::Float64)
    h = ref.handle
    dP = max(P * 1e-5, 10.0)
    du = max(abs(u) * 1e-5, 10.0)
    
    drho_dP = try
        CoolProp.AbstractState_update(h, CP_PU_INPUTS, P + dP, u)
        ρ_plus = CoolProp.AbstractState_keyed_output(h, CP_iDmass)
        CoolProp.AbstractState_update(h, CP_PU_INPUTS, max(P - dP, 1e4), u)
        ρ_minus = CoolProp.AbstractState_keyed_output(h, CP_iDmass)
        (ρ_plus - ρ_minus) / (2.0 * dP)
    catch
        1e-6
    end
    
    drho_du = try
        CoolProp.AbstractState_update(h, CP_PU_INPUTS, P, u + du)
        ρ_plus = CoolProp.AbstractState_keyed_output(h, CP_iDmass)
        CoolProp.AbstractState_update(h, CP_PU_INPUTS, P, u - du)
        ρ_minus = CoolProp.AbstractState_keyed_output(h, CP_iDmass)
        (ρ_plus - ρ_minus) / (2.0 * du)
    catch
        -1e-3
    end
    
    (drho_dP, drho_du)
end

# ============================================================================
# ブレンド関数
# ============================================================================

function blend_factor(x::Float64; width::Float64 = PHASE_BLEND_WIDTH)::Float64
    if x <= 0.0 || x >= 1.0
        return 0.0
    elseif x <= width
        t = x / width
        return 3.0 * t^2 - 2.0 * t^3
    elseif x >= 1.0 - width
        t = (1.0 - x) / width
        return 3.0 * t^2 - 2.0 * t^3
    else
        return 1.0
    end
end

# ============================================================================
# 水の物性値（簡易式）
# ============================================================================

function water_cp(T::Float64)::Float64
    T_C = T - 273.15
    4217.6 - 3.453 * T_C + 0.1338 * T_C^2 - 2.578e-3 * T_C^3 + 1.94e-5 * T_C^4
end

function water_rho(T::Float64)::Float64
    T_C = T - 273.15
    999.83 + 0.06694 * T_C - 0.006886 * T_C^2 + 2.221e-5 * T_C^3
end

function water_mu(T::Float64)::Float64
    T_C = T - 273.15
    1.792e-3 * exp(-0.03361 * T_C)
end

function water_k(T::Float64)::Float64
    T_C = T - 273.15
    0.569 + 1.88e-3 * T_C - 7.23e-6 * T_C^2
end

function water_Pr(T::Float64)::Float64
    water_cp(T) * water_mu(T) / water_k(T)
end
