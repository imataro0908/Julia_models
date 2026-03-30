using CoolProp

# Check available API for AbstractState
h = CoolProp.AbstractState_factory("HEOS", "R32")
println("Handle type: ", typeof(h))

# Get input pair indices
pt_idx = CoolProp.get_input_pair_index("PT_INPUTS")
pq_idx = CoolProp.get_input_pair_index("PQ_INPUTS")
pu_idx = CoolProp.get_input_pair_index("PUmass_INPUTS")
hmassP_idx = CoolProp.get_input_pair_index("HmassP_INPUTS")
psmass_idx = CoolProp.get_input_pair_index("PSmass_INPUTS")
println("PT_INPUTS = ", pt_idx)
println("PQ_INPUTS = ", pq_idx)
println("PUmass_INPUTS = ", pu_idx)
println("HmassP_INPUTS = ", hmassP_idx)
println("PSmass_INPUTS = ", psmass_idx)

# Get parameter indices
params = ["T", "P", "Dmass", "Umass", "Hmass", "Smass", "Cpmass", "Cvmass",
          "viscosity", "conductivity", "Q", "Phase", "surface_tension",
          "Pcrit", "Tcrit"]
for p in params
    try
        idx = CoolProp.get_param_index(p)
        println("  $p = $idx")
    catch e
        println("  $p = ERROR: $e")
    end
end

# Test update + keyed_output
CoolProp.AbstractState_update(h, pt_idx, 2.7e6, 350.0)
T = CoolProp.AbstractState_keyed_output(h, CoolProp.get_param_index("T"))
rho = CoolProp.AbstractState_keyed_output(h, CoolProp.get_param_index("Dmass"))
println("\nPT update: T = $T K, rho = $rho kg/m3")

# Test PQ
CoolProp.AbstractState_update(h, pq_idx, 2.7e6, 0.0)
T_sat = CoolProp.AbstractState_keyed_output(h, CoolProp.get_param_index("T"))
println("T_sat(2.7 MPa) = $(T_sat - 273.15) C")

# Test PropsSI
Pc = CoolProp.PropsSI("Pcrit", "T", 0.0, "P", 0.0, "R32")
Tc = CoolProp.PropsSI("Tcrit", "T", 0.0, "P", 0.0, "R32")
println("Pcrit = $(Pc / 1e6) MPa, Tcrit = $(Tc - 273.15) C")

# Test first_partial_deriv
CoolProp.AbstractState_update(h, pu_idx, 2.0e6, 300000.0)
drho_dP = CoolProp.AbstractState_first_partial_deriv(h,
    CoolProp.get_param_index("Dmass"),
    CoolProp.get_param_index("P"),
    CoolProp.get_param_index("Umass"))
println("drho/dP|u = $drho_dP")

println("\nDone!")
