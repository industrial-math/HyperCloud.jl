export analytic_closure, analytical_solution, euler_limit_solution

"""
    analytical_solution(shared_params::ParamDict)

Builds the equation, domain and initial condition from the `PDE`, `Grid` and `IC`
namespaces and returns the standalone closure `exact_u(st)` from [`analytic_closure`](@ref).
`st` is the spacetime vector `SVector(x..., t)`.

The reference is computed in `shared_params[:real_type]` (default `Float64`), independently
of the simulation precision `:T`, so Float32 runs are still compared to a Float64 reference.
"""
function analytical_solution(shared_params::ParamDict)
    # The reference precision is independent of the simulation precision :T.
    T = get(shared_params, :real_type, Float64)
    context = Dict{Symbol, Any}()
    context[:T] = T

    pde_conf    = extract_namespace(shared_params, :PDE)
    domain_conf = extract_namespace(shared_params, :Grid)
    ic_conf     = extract_namespace(shared_params, :IC)

    eq = build_equation(pde_conf, context)
    D = get_D(eq)
    
    context[:Equation] = eq
    context[:D] = D
    context[:M] = _ic_length(eq)
    
    geom = _build_run_domain(domain_conf, context)
    context[:Domain] = geom
    
    IC = build_ic(ic_conf, context)
    return analytic_closure(eq, IC, geom)
end

"""
    euler_limit_solution(params::ParamDict)

Reference for BGK runs (`:PDE_name => :bgk`) in the hydrodynamic limit `τ → 0`: the exact solution of
the Euler equations with the same `:PDE_D`, `:PDE_gamma` (default `(D + 2) / D`, as for the BGK model),
initial condition and domain, i.e. [`analytical_solution`](@ref) with `:PDE_name => :euler`. Pass it as the
`reference` of a `SimulationConfig`; it accepts any parameter set with an Euler-compatible `PDE` namespace.
"""
function euler_limit_solution(params::ParamDict)
    p = copy(params)
    p[:PDE_name] = :euler
    haskey(p, :PDE_gamma) || (p[:PDE_gamma] = (p[:PDE_D] + 2) / p[:PDE_D])
    return analytical_solution(p)
end

# Components of the initial condition: the state itself, except for kinetic models whose initial data are
# macroscopic (the BGK distribution starts in the Maxwellian of an Euler state, a mixture's species in theirs).
_ic_length(eq::HyperbolicPDE) = get_M(eq)
_ic_length(eq::BGKEquation) = get_D(eq) + 2
_ic_length(eq::BGKMixture) = num_species(eq) * (get_D(eq) + 2)

# ==============================================================================
# PDE-SPECIFIC CLOSURE GENERATORS
# ==============================================================================

# Generic fallback
"""
    analytic_closure(eq::HyperbolicPDE, ic::InitialCondition, geom::GeometricDomain)

Returns a closure `st -> State{M}` evaluating the exact solution at the spacetime point
`st = SVector(x..., t)`. The available solutions depend on the equation and initial condition.

The generic fallback emits a warning and returns `nothing`. For unsupported Burgers initial
conditions, the Burgers fallback warns and returns a closure that evaluates the initial condition.
"""
analytic_closure(eq::HyperbolicPDE, ic::InitialCondition, geom::GeometricDomain) = @warn "No Analytical Solution implemented for $(typeof(eq)) with $(typeof(ic)) on domain $(typeof(geom))!"
