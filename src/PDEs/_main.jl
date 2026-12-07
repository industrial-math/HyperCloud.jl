export EquationRepresentation, Conservative, analytical_solution

"""
    EquationRepresentation

Abstract base type for categorizing the mathematical formulation of a PDE system.

# Subtypes
- `Conservative`: the conservative form, the only one implemented.
"""
abstract type EquationRepresentation end
struct Conservative <: EquationRepresentation end

# --- Representation Parsing ---
# Only the conservative form is implemented: `:primitive`, `:lagrangian` and any other name are rejected.
function parse_representation(pde_conf::Dict)
    rep_sym = get(pde_conf, :representation, :conservative)::Symbol
    return _parse_representation(Val(rep_sym), pde_conf)
end

_parse_representation(::Val{:conservative}, pde_conf::Dict) = Conservative()
_parse_representation(::Val{R}, pde_conf::Dict) where {R} = throw(ArgumentError(
    "PDE representation :$R is not supported; only :conservative is implemented"))

include("burgers.jl")
include("linear_advection.jl")
include("euler.jl")
include("bgk.jl")
include("bgk_mixture.jl")
include("bgk_blocks.jl")
include("bgk_mixture_blocks.jl")
include("bodies.jl")
