# ============================================================================
# System.jl — Lumped-P ヒートポンプシステム ODE
#
# アーキテクチャ:
#   熱交換器ごとに1つの集中圧力（P_cond, P_evap）
#   各セグメントの状態変数は比内部エネルギー u のみ
#   圧力変化は全セグメントの質量保存から導出
#
# 状態変数 (N=10, 合計 44):
#   P_cond[1], P_evap[1],
#   u_cond[1..N], u_evap[1..N],
#   T_TL_cond[1..N], T_TL_evap[1..N],
#   int_err_SH[1], int_err_Q[1]
# ============================================================================

using DifferentialEquations

"""
状態変数インデックス管理（Lumped-P 版）
"""
struct StateIndices
    N::Int
    P_cond::Int               # 凝縮器集中圧力
    P_evap::Int               # 蒸発器集中圧力
    u_cond::UnitRange{Int}    # 凝縮器セグメント内部エネルギー
    u_evap::UnitRange{Int}    # 蒸発器セグメント内部エネルギー
    T_TL_cond::UnitRange{Int} # 凝縮器熱媒温度
    T_TL_evap::UnitRange{Int} # 蒸発器熱媒温度
    int_err_SH::Int           # 弁PI積分誤差
    int_err_Q::Int            # 圧縮機PI積分誤差
    total::Int
end

function StateIndices(N::Int)
    i = 0
    P_cond    = (i += 1)
    P_evap    = (i += 1)
    u_cond    = (i+1):(i+N);   i += N
    u_evap    = (i+1):(i+N);   i += N
    T_TL_cond = (i+1):(i+N);   i += N
    T_TL_evap = (i+1):(i+N);   i += N
    int_err_SH = (i += 1)
    int_err_Q  = (i += 1)
    StateIndices(N, P_cond, P_evap, u_cond, u_evap, T_TL_cond, T_TL_evap,
                 int_err_SH, int_err_Q, i)
end

"""
シミュレーション全パラメータ
"""
struct SystemParams
    comp::CompressorParams
    cond::CondenserParams
    evap::EvaporatorParams
    valve::ExpansionValveParams
    solver::SolverParams
    ec::ExperimentalCondition
    ref::Refrigerant
    idx::StateIndices
    S_AR_nominal::Float64      # 公称弁面積 [m²]
    f_comp_init::Float64       # 初期圧縮機周波数 [Hz]
    Q_heat_target::Float64     # 暖房能力目標 [kW]
end

"""
初期状態ベクトル構築
"""
function build_initial_state(sys::SystemParams)::Vector{Float64}
    N = sys.idx.N
    y0 = zeros(sys.idx.total)
    ec = sys.ec
    ref = sys.ref

    # 凝縮器圧力
    y0[sys.idx.P_cond] = ec.P_discharge

    # 蒸発器圧力
    y0[sys.idx.P_evap] = ec.P_suction

    # 凝縮器冷媒: 乾き度 1→0 の線形分布
    for i in 1:N
        x_init = clamp(1.0 - (i - 0.5) / N, 0.01, 0.99)
        h = ref.handle
        CoolProp.AbstractState_update(h, CP_PQ_INPUTS, ec.P_discharge, x_init)
        y0[sys.idx.u_cond[i]] = CoolProp.AbstractState_keyed_output(h, CP_iUmass)
    end

    # 蒸発器冷媒: 乾き度 0→1 の線形分布
    for i in 1:N
        x_init = clamp((i - 0.5) / N, 0.01, 0.99)
        h = ref.handle
        CoolProp.AbstractState_update(h, CP_PQ_INPUTS, ec.P_suction, x_init)
        y0[sys.idx.u_evap[i]] = CoolProp.AbstractState_keyed_output(h, CP_iUmass)
    end

    # 凝縮器熱媒温度: 対向流 → seg1(高温)..segN(低温)
    T_lo = sys.cond.T_TL_in
    T_hi = sys.cond.T_TL_target
    for i in 1:N
        y0[sys.idx.T_TL_cond[i]] = T_lo + (T_hi - T_lo) * (i - 0.5) / N
    end

    # 蒸発器熱媒温度: 対向流 → seg1(低温)..segN(高温)
    T_hi_e = sys.evap.T_TL_in
    T_lo_e = sys.evap.T_TL_target
    for i in 1:N
        y0[sys.idx.T_TL_evap[i]] = T_hi_e - (T_hi_e - T_lo_e) * (i - 0.5) / N
    end

    # PI制御器: 初期値 0
    y0[sys.idx.int_err_SH] = 0.0
    y0[sys.idx.int_err_Q] = 0.0

    y0
end

"""
    heatpump_ode!(dy, y, sys, t)

Lumped-P ヒートポンプ ODE 右辺関数。
"""
function heatpump_ode!(dy, y, sys::SystemParams, t)
    idx = sys.idx
    N = idx.N
    ref = sys.ref
    ec = sys.ec
    geo_c = sys.cond.geo
    geo_e = sys.evap.geo

    # ===== 状態変数の取得 =====
    P_c = Float64(y[idx.P_cond])
    P_e = Float64(y[idx.P_evap])
    int_err_SH = Float64(y[idx.int_err_SH])
    int_err_Q  = Float64(y[idx.int_err_Q])

    # ===== ランプ係数（PI 制御の段階的有効化）=====
    t_ramp = sys.solver.t_ramp
    ramp = clamp(t / max(t_ramp, 1.0), 0.0, 1.0)

    # ===== 暖房能力の計算（圧縮機 PI 用）=====
    ṁ_TL_cond = ec.ṁ_TL_cond / 3600.0 * water_rho(sys.cond.T_TL_in) / 1000.0
    ṁ_TL_evap = ec.ṁ_TL_evap / 3600.0 * water_rho(sys.evap.T_TL_in) / 1000.0

    # Q_cond = ṁ_TL × cp × (T_out - T_in) [W→kW]
    T_TL_cond_out = Float64(y[idx.T_TL_cond[1]])  # 対向流: seg1が熱媒出口
    cp_TL = water_cp(sys.cond.T_TL_in)
    Q_cond_actual = ṁ_TL_cond * cp_TL * (T_TL_cond_out - sys.cond.T_TL_in) / 1000.0

    # ===== 圧縮機 PI 制御 =====
    f_comp, d_int_err_Q = pi_compressor_control(
        sys.Q_heat_target, Q_cond_actual, sys.f_comp_init, int_err_Q,
        sys.comp, ramp)

    # ===== 過熱度・膨張弁 PI 制御 =====
    SH = compute_superheat(P_e, Float64(y[idx.u_evap[N]]), ref)
    S_AR, d_int_err_SH = pi_valve_control(
        SH, sys.valve.target_SH, sys.S_AR_nominal, int_err_SH,
        sys.valve, ramp)

    # ===== 圧縮機 (初回推定: 摩擦補正なし) =====
    ṁ_comp_0, h_d_comp, W_comp, T_d = compressor_mass_flow(
        P_e, Float64(y[idx.u_evap[N]]), P_c, f_comp, sys.comp, ref)

    # ===== 膨張弁 (初回推定: 摩擦補正なし) =====
    ṁ_valve_0, h_valve_out = expansion_valve_flow(
        P_c, Float64(y[idx.u_cond[N]]), P_e, S_AR, sys.valve, ref)

    # ===== セグメント内の流量 =====
    ṁ_seg = (ṁ_comp_0 + ṁ_valve_0) / 2.0

    # ===== 凝縮器セグメント計算 =====
    sum_drho_dP_V_c = 0.0
    sum_drho_du_V_dudt_c = 0.0
    ΔP_fric_cond = 0.0

    for i in 1:N
        ui = Float64(y[idx.u_cond[i]])
        T_TL_i = Float64(y[idx.T_TL_cond[i]])

        # 外管熱伝達率
        α_outer = compute_alpha_outer(ṁ_TL_cond, T_TL_i, geo_c)

        # 流入エンタルピー
        if i == 1
            h_in = h_d_comp
        else
            props_prev = update_Pu(ref, P_c, Float64(y[idx.u_cond[i-1]]))
            h_in = props_prev.h
        end

        # セグメント計算
        seg = compute_segment(P_c, ui, ṁ_seg, h_in, T_TL_i, α_outer,
                              geo_c, ref, true, ec.Q_heat)

        # du/dt 書き込み
        dy[idx.u_cond[i]] = seg.du_dt

        # 質量保存用の集約
        V_i = V_inner(geo_c)
        sum_drho_dP_V_c += seg.drho_dP * V_i
        sum_drho_du_V_dudt_c += seg.drho_du * V_i * seg.du_dt

        # 摩擦損失集約
        ΔP_fric_cond += seg.dPdz * seg_length(geo_c)

        # 熱媒 dT/dt（対向流: T_in は i+1 のセグメント、i==N なら reservoir）
        T_in_TL = i == N ? sys.cond.T_TL_in : Float64(y[idx.T_TL_cond[i+1]])
        T_wall = compute_wall_temp(
            update_Pu(ref, P_c, ui).T, T_TL_i, seg.α_inner, α_outer)
        dT, _ = pipe_tl_rhs(T_TL_i, ṁ_TL_cond, T_in_TL, T_wall, geo_c, α_outer)
        dy[idx.T_TL_cond[i]] = dT
    end

    # ===== 蒸発器セグメント計算 =====
    sum_drho_dP_V_e = 0.0
    sum_drho_du_V_dudt_e = 0.0
    ΔP_fric_evap = 0.0

    for i in 1:N
        ui = Float64(y[idx.u_evap[i]])
        T_TL_i = Float64(y[idx.T_TL_evap[i]])

        α_outer = compute_alpha_outer(ṁ_TL_evap, T_TL_i, geo_e)

        if i == 1
            h_in = h_valve_out
        else
            props_prev = update_Pu(ref, P_e, Float64(y[idx.u_evap[i-1]]))
            h_in = props_prev.h
        end

        seg = compute_segment(P_e, ui, ṁ_seg, h_in, T_TL_i, α_outer,
                              geo_e, ref, false, ec.Q_cool)

        dy[idx.u_evap[i]] = seg.du_dt

        V_i = V_inner(geo_e)
        sum_drho_dP_V_e += seg.drho_dP * V_i
        sum_drho_du_V_dudt_e += seg.drho_du * V_i * seg.du_dt

        ΔP_fric_evap += seg.dPdz * seg_length(geo_e)

        T_in_TL = i == N ? sys.evap.T_TL_in : Float64(y[idx.T_TL_evap[i+1]])
        T_wall = compute_wall_temp(
            update_Pu(ref, P_e, ui).T, T_TL_i, seg.α_inner, α_outer)
        dT, _ = pipe_tl_rhs(T_TL_i, ṁ_TL_evap, T_in_TL, T_wall, geo_e, α_outer)
        dy[idx.T_TL_evap[i]] = dT
    end

    # ===== 摩擦補正後の質量流量 =====
    P_d_eff = P_c + ΔP_fric_cond / 2.0    # 圧縮機吐出側
    P_s_eff = P_e - ΔP_fric_evap / 2.0    # 圧縮機吸入側
    P_v_in  = P_c - ΔP_fric_cond / 2.0    # 弁入口側
    P_v_out = P_e + ΔP_fric_evap / 2.0    # 弁出口側

    ṁ_comp, _, _, _ = compressor_mass_flow(
        P_s_eff, Float64(y[idx.u_evap[N]]), P_d_eff, f_comp, sys.comp, ref)
    ṁ_valve, _ = expansion_valve_flow(
        P_v_in, Float64(y[idx.u_cond[N]]), P_v_out, S_AR, sys.valve, ref)

    # ===== 圧力 ODE（質量保存）=====
    # dP/dt = [ṁ_in - ṁ_out - Σ(∂ρ/∂u × V × du/dt)] / Σ(∂ρ/∂P × V)
    denom_c = max(abs(sum_drho_dP_V_c), 1e-12)
    dy[idx.P_cond] = (ṁ_comp - ṁ_valve - sum_drho_du_V_dudt_c) / denom_c

    denom_e = max(abs(sum_drho_dP_V_e), 1e-12)
    dy[idx.P_evap] = (ṁ_valve - ṁ_comp - sum_drho_du_V_dudt_e) / denom_e

    # ===== PI 制御器の積分項 =====
    dy[idx.int_err_SH] = d_int_err_SH
    dy[idx.int_err_Q]  = d_int_err_Q

    nothing
end

"""
    run_simulation(condition_idx; kwargs...) -> (ODESolution, SystemParams)
"""
function run_simulation(condition_idx::Int;
                         t_end::Float64 = 1500.0,
                         rtol::Float64 = 1e-3,
                         max_step::Float64 = 0.5,
                         t_ramp::Float64 = 30.0)
    ec = EXPERIMENTAL_CONDITIONS[condition_idx]
    N = 10

    ref = Refrigerant("R32")
    idx = StateIndices(N)
    comp = CompressorParams(η_isen=ec.η_isen, η_mech=ec.η_mech,
                            η_inv=ec.η_inv, η_v_nominal=ec.η_v)
    valve = ExpansionValveParams()

    S_AR_nom = compute_nominal_valve_area(ec, comp, valve, ref)
    @info @sprintf("Nominal valve area: %.3e m² (bisection)", S_AR_nom)

    sys = SystemParams(
        comp,
        CondenserParams(P_ref_init=ec.P_discharge),
        EvaporatorParams(P_ref_init=ec.P_suction),
        valve,
        SolverParams(t_end=t_end, rtol=rtol, max_step=max_step, t_ramp=t_ramp),
        ec, ref, idx, S_AR_nom,
        ec.f_comp,       # f_comp_init
        ec.Q_heat,       # Q_heat_target [kW]
    )

    y0 = build_initial_state(sys)

    # 変数別 atol
    atol_vec = fill(1e-6, idx.total)
    atol_vec[idx.P_cond] = 1e3
    atol_vec[idx.P_evap] = 1e3
    atol_vec[idx.u_cond] .= 1e2
    atol_vec[idx.u_evap] .= 1e2
    atol_vec[idx.T_TL_cond] .= 0.5
    atol_vec[idx.T_TL_evap] .= 0.5
    atol_vec[idx.int_err_SH] = 1.0
    atol_vec[idx.int_err_Q] = 1.0

    tspan = (0.0, t_end)
    prob = ODEProblem(heatpump_ode!, y0, tspan, sys)

    @info "Starting simulation: Q_heat=$(ec.Q_heat) kW, f_comp=$(ec.f_comp) Hz, N_seg=$N"

    sol = solve(prob, FBDF(autodiff=false);
                reltol=rtol, abstol=atol_vec,
                dtmax=max_step, maxiters=1_000_000, progress=true)

    @info "Simulation complete: retcode=$(sol.retcode), steps=$(length(sol.t))"
    (sol, sys)
end

"""
    extract_results(sol, sys) -> NamedTuple
"""
function extract_results(sol, sys::SystemParams)
    idx = sys.idx
    ref = sys.ref
    ec = sys.ec
    N = idx.N

    y_end = sol.u[end]

    P_c = y_end[idx.P_cond]
    P_e = y_end[idx.P_evap]
    SH = compute_superheat(P_e, y_end[idx.u_evap[N]], ref)

    # 圧縮機の最終状態
    int_err_Q = y_end[idx.int_err_Q]
    ramp = 1.0  # t_end >> t_ramp
    Q_cond_actual = begin
        ṁ_TL = ec.ṁ_TL_cond / 3600.0 * water_rho(sys.cond.T_TL_in) / 1000.0
        cp = water_cp(sys.cond.T_TL_in)
        T_out = y_end[idx.T_TL_cond[1]]
        ṁ_TL * cp * (T_out - sys.cond.T_TL_in) / 1000.0
    end
    f_comp_final, _ = pi_compressor_control(
        sys.Q_heat_target, Q_cond_actual, sys.f_comp_init, int_err_Q,
        sys.comp, ramp)

    _, _, W_comp, T_d = compressor_mass_flow(
        P_e, y_end[idx.u_evap[N]], P_c, f_comp_final, sys.comp, ref)

    COP_h = Q_cond_actual * 1000.0 / max(W_comp, 1.0)

    (
        P_cond = P_c / 1e6,
        P_evap = P_e / 1e6,
        SH = SH,
        T_discharge = T_d - 273.15,
        W_comp = W_comp / 1000.0,
        Q_cond = Q_cond_actual,
        COP_h = COP_h,
        COP_h_exp = ec.COP_heat,
        P_cond_exp = ec.P_discharge / 1e6,
        P_evap_exp = ec.P_suction / 1e6,
        f_comp = f_comp_final,
        f_comp_exp = ec.f_comp,
    )
end
