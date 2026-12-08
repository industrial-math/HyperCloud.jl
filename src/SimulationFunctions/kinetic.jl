export run_kinetic_simulation

"""
    run_kinetic_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

An alias of [`run_simulation`](@ref), kept for the parameter sets that name it in `:sim_func_name` (the name is part of
their hash, and [`create_method`](@ref) names it for IMEX steppers): it runs what the parameters describe, so a BGK
configuration runs the BGK model and a configuration without a `Kinetic` namespace the direct run. The kinetic
relaxation, the physics of parameters with `:Kinetic_velocities` (no BGK equation, not named `run_direct_simulation`), builds a two-tier system: the
macroscopic equation of the `PDE` namespace gives the initial condition, the kinetic system of the `Kinetic` namespace
and its `RelaxationSourceTerm` are stepped in the higher `NK`-dimensional space. The snapshots hold the macroscopic
state, or the kinetic states with `:save_relax => true`.
"""
run_kinetic_simulation(params::ParamDict)::Union{AbstractSimData, Nothing} = run_simulation(params)

"The kinetic relaxation (`run_simulation` with a `Kinetic` namespace): the kinetic relaxation system of the macroscopic equation."
struct _Kinetic <: _Physics end
_banner(::_Kinetic) = "Kinetic N-Dimensional Simulation"
_label(::_Kinetic) = "Kinetic"

function _setup!(context::Dict, ::_Kinetic, eq_macro, conf, params::ParamDict)
    _refuse_block_form(conf.PDE, "the kinetic relaxation of $(nameof(typeof(eq_macro)))")
    # the initial condition and the kinetic system are built from the macroscopic equation, the rest of the run in the
    # higher `NK`-dimensional space of the kinetic system
    _set_equation!(context, eq_macro)
    IC = build_ic(conf.IC, context)
    eq_kin, source_term = build_kinetic_system(conf.Kinetic, context)
    _set_equation!(context, eq_kin)
    _set_sources!(context, ((), (source_term,)))
    return _KineticRun(eq_kin, source_term, eq_macro), IC
end
