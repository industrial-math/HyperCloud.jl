export run_direct_simulation

"""
    run_direct_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

Orchestrates the standard execution pipeline for explicit macroscopic PDEs.
Extracts configuration namespaces, builds the mathematical equation system, continuous domain, and particle grid, and instantiates the spatial numerical schemes. Applies the initial condition directly to the particle grid and executes the main solver loop, packaging the raw conservative state vectors into an `AbstractSimData` object. BGK configurations
(`:PDE_name => :bgk`) are handed to [`run_bgk_simulation`](@ref), which attaches their collision term.
"""
function run_direct_simulation(params::ParamDict)::Union{AbstractSimData, Nothing}
    _is_bgk(params) && return run_bgk_simulation(params)   # BGK brings its own collision term
    return _run(params, _Direct())
end

"The physics of `run_direct_simulation`: the equation is stepped as built, without sources."
struct _Direct <: _Physics end
_banner(::_Direct) = "Direct N-Dimensional Simulation"
_label(::_Direct) = "Direct"

function _setup!(context::Dict, ::_Direct, eq, conf, params::ParamDict)
    get(conf.PDE, :block_width, 0) == 0 ||
        error(":PDE_block_width runs the block form of the BGK models (run_bgk_simulation); it has no effect on $(nameof(typeof(eq)))")
    _refuse_block_keys(conf.PDE)
    _set_equation!(context, eq, get_M(eq))
    _set_sources!(context, ((), ()))
    return _DirectRun(eq), build_ic(conf.IC, context)
end
