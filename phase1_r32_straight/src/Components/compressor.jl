# ============================================================================
# Components/compressor.jl — 圧縮機モデル
#
# 工藤論文 式(2.1)-(2.8)
# ============================================================================

function compressor_mass_flow(P_s::Float64, u_s::Float64, P_d::Float64,
                               f_comp::Float64, params::CompressorParams,
                               ref::Refrigerant)
    # 吸入状態
    props_s = update_Pu(ref, P_s, u_s)
    v_s = props_s.v
    h_s = props_s.h
    s_s = props_s.s
    
    # 回転数 [rev/s]: 4極モータ → n = f_comp / 2
    n_rev = f_comp / 2.0

    # 等エントロピー吐出状態
    h_out_isen = try
        handle = ref.handle
        CoolProp.AbstractState_update(handle, CP_PSmass_INPUTS, P_d, s_s)
        CoolProp.AbstractState_keyed_output(handle, CP_iHmass)
    catch
        h_s + 30000.0
    end
    
    v_out_nom = try
        handle = ref.handle
        CoolProp.AbstractState_update(handle, CP_PSmass_INPUTS, P_d, s_s)
        1.0 / CoolProp.AbstractState_keyed_output(handle, CP_iDmass)
    catch
        v_s * 0.3
    end
    
    # クリアランス体積率 C [式(2.4)]
    vr_nom = v_s / max(v_out_nom, 1e-10)
    C = (1.0 - params.η_v_nominal) / max(vr_nom - 1.0, 0.01)
    
    # 体積効率 [式(2.3)]
    η_v = 1.0 + C - C * vr_nom
    η_v = clamp(η_v, 0.3, 1.0)
    
    # 質量流量 [式(2.1)]: ṁ = η_v * n_rev * V_disp / v_s
    ṁ = η_v * n_rev * params.V_disp / v_s
    ṁ = max(ṁ, 1e-6)
    
    # 吐出エンタルピー
    Δh_isen = h_out_isen - h_s
    Δh_actual = Δh_isen / params.η_isen
    h_d = h_s + Δh_actual
    
    # 吐出温度
    T_d = try
        handle = ref.handle
        CoolProp.AbstractState_update(handle, CP_HmassP_INPUTS, h_d, P_d)
        CoolProp.AbstractState_keyed_output(handle, CP_iT)
    catch
        props_s.T + 50.0
    end
    
    # 圧縮機仕事率 [W]
    W_comp = ṁ * Δh_actual / (params.η_mech * params.η_inv)
    
    (ṁ, h_d, W_comp, T_d)
end
