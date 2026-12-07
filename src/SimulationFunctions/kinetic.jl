export  run_kinetic_simulation

"""
    run_kinetic_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

Manages the execution pipeline for highly coupled kinetic relaxation systems.
Builds a two-tier equation architecture by first constructing the base macroscopic equation, then constructing the kinetic system and its associated `RelaxationSourceTerm`. Dynamically overwrites the execution context to operate in the higher `NK`-dimensional space during integration. Automatically collapses the `NK`-dimensional kinetic data back into the macroscopic state before returning the output, unless `save_relax` is set to true. BGK configurations (`:PDE_name => :bgk`), which are kinetic already,
are handed to [`run_bgk_simulation`](@ref).
"""
function run_kinetic_simulation(params::ParamDict)::Union{AbstractSimData, Nothing}
    _is_bgk(params) && return run_bgk_simulation(params)   # BGK brings its own collision term
    return _run(params, _Kinetic())
end

"The physics of `run_kinetic_simulation`: the kinetic relaxation system of the macroscopic equation (`Kinetic` namespace)."
struct _Kinetic <: _Physics end
_banner(::_Kinetic) = "Kinetic N-Dimensional Simulation"
_label(::_Kinetic) = "Kinetic"

function _setup!(context::Dict, ::_Kinetic, eq_macro, conf, params::ParamDict)
    get(conf.PDE, :block_width, 0) == 0 ||
        error(":PDE_block_width runs the block form of the BGK models (run_bgk_simulation); it has no effect on the " *
              "kinetic relaxation of $(nameof(typeof(eq_macro)))")
    _refuse_block_keys(conf.PDE)
    # the initial condition and the kinetic system are built from the macroscopic equation, the rest of the run in the
    # higher `NK`-dimensional space of the kinetic system
    _set_equation!(context, eq_macro, get_M(eq_macro))
    IC = build_ic(conf.IC, context)
    eq_kin, source_term = build_kinetic_system(conf.Kinetic, context)
    _set_equation!(context, eq_kin, get_M(eq_kin))
    _set_sources!(context, ((), (source_term,)))
    return _KineticRun(eq_kin, source_term, eq_macro), IC
end
