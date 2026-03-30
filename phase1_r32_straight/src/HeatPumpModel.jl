# ============================================================================
# HeatPumpModel.jl — メインモジュール
#
# Phase 1: R32・直管溝付き管・基礎モデル（Lumped-P アーキテクチャ）
# ============================================================================

module HeatPumpModel

using Printf
using CoolProp
using DifferentialEquations

# --- ソースファイルの読み込み（順序が重要） ---

include("Parameters.jl")
include("Properties.jl")
include(joinpath("Correlations", "heat_transfer.jl"))
include(joinpath("Correlations", "pressure_drop.jl"))
include(joinpath("Components", "compressor.jl"))
include(joinpath("Components", "expansion_valve.jl"))
include(joinpath("Components", "pipe_2p.jl"))
include(joinpath("Components", "pipe_tl.jl"))
include(joinpath("Components", "controller.jl"))
include("System.jl")

# --- エクスポート ---
export run_simulation, extract_results
export EXPERIMENTAL_CONDITIONS
export Refrigerant, RefrigerantProps, SaturationProps
export SystemParams, StateIndices

end # module
