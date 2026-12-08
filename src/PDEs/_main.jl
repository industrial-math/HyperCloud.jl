export analytical_solution, prim2cons

"""
    prim2cons(eq::HyperbolicPDE, V::State) -> State

The conservative state of the primitive state `V`; the inverse of HyperCloudCore's `cons2prim`. Optional: the default
is the identity (an equation whose primitive and conservative variables agree needs no method). Used for initial and
wall states given in primitive variables; runs inside kernels.
"""
@inline prim2cons(eq::HyperbolicPDE, u::State) = u

include("burgers.jl")
include("linear_advection.jl")
include("euler.jl")
include("bgk.jl")
include("bgk_mixture.jl")
include("bgk_blocks.jl")
include("bgk_mixture_blocks.jl")
include("bodies.jl")
