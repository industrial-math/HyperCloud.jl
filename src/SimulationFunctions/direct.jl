export run_direct_simulation

"""
    run_direct_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

An alias of [`run_simulation`](@ref), kept for the parameter sets that name it in `:sim_func_name` (the name is part of
their hash): it runs what the parameters describe. The direct run, the physics of parameters without a BGK equation
and without a `Kinetic` namespace, steps the equation of the `PDE` namespace as built: the equation, the domain and the
particle grid, the spatial scheme and the time stepper are built from the namespaces, the initial condition is set on
the particles, and the snapshots hold its conservative state. As this runner always did, a run named
`run_direct_simulation` ignores a `Kinetic` namespace (a BGK equation still runs the BGK model).
"""
run_direct_simulation(params::ParamDict)::Union{AbstractSimData, Nothing} = _run(params, _physics(params, :run_direct_simulation))

"The direct run (`run_simulation` without a BGK equation or a `Kinetic` namespace): the equation is stepped as built, without sources."
struct _Direct <: _Physics end
_banner(::_Direct) = "Direct N-Dimensional Simulation"
_label(::_Direct) = "Direct"

function _setup!(context::Dict, ::_Direct, eq, conf, params::ParamDict)
    _refuse_block_form(conf.PDE, string(nameof(typeof(eq))))
    _set_equation!(context, eq)
    _set_sources!(context, ((), ()))
    return _DirectRun(eq), build_ic(conf.IC, context)
end
