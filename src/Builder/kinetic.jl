export build_kinetic_system

"""
    build_kinetic_system(kin_conf::Dict, context::Dict)

Constructs the kinetic equation and relaxation source term for kinetic simulations.
Requires a `:velocities` key in the kinetic configuration dictionary. Extracts the relaxation parameter (`epsilon`), edge indices (`indices`), and `interior_factor` to build a `Kin2Macro` mapping, a `LinearAdvection` kinetic equation, and a `RelaxationSourceTerm`. Returns the tuple `(eq_kin, source_term)`.
"""
function build_kinetic_system(kin_conf::Dict, context::Dict)
    T = context[:T]::DataType
    D = context[:D]::Int
    NM = context[:M]::Int
    eq_macro = context[:Equation]
    
    if !haskey(kin_conf, :velocities)
        error("Kinetic simulation requested, but no ':velocities' found in the Kinetic configuration namespace.")
    end
    
    relax_config = kin_conf[:velocities]::Tuple
    relax_eps = T(kin_conf[:epsilon])
    relax_indices = collect(Int, kin_conf[:indices])      # a Vector or a tuple, as for every other key
    eq_kin = LinearAdvection(relax_config, T)
    NK = get_M(eq_kin)
    # (one range of kinetic components per macroscopic component: a list of another length was a bare BoundsError)
    (length(relax_indices) == NM + 1 && issorted(relax_indices; lt = <=) && first(relax_indices) == 1 &&
     last(relax_indices) == NK + 1) ||
        throw(ArgumentError(":Kinetic_indices must be the $(NM + 1) increasing edges of the ranges of kinetic components of the $NM " *
                            "component(s) of $(nameof(typeof(eq_macro))), from 1 to the number of kinetic components + 1 = " *
                            "$(NK + 1); got $(relax_indices)"))

    km = Kin2Macro(relax_indices)
    
    coeffs = State{NM, T}(ntuple(m -> one(T) / T(relax_indices[m+1] - relax_indices[m]), Val(NM)))
    interior_factor = T(get(kin_conf, :interior_factor, D)) 
    
    source_term = RelaxationSourceTerm(km, relax_eps, coeffs, eq_macro, eq_kin, interior_factor)
        
    return eq_kin, source_term
end