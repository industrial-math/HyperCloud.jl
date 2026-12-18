export Riemann

"""
    Riemann{D, M, T} <: InitialCondition

Defines a standard discontinuous Riemann problem (e.g., a shock tube or half-space) split by a hyperplane.

# Fields
- `uL::State{M, T}`: The physical state vector on the "left" side of the hyperplane.
- `uR::State{M, T}`: The physical state vector on the "right" side of the hyperplane.
- `p0::Space{D, T}`: An origin point located exactly on the separating hyperplane.
- `n::Space{D, T}`: The normal vector of the hyperplane pointing toward the right state.

Returns `uL` if the dot product of the relative position and the normal is negative, and `uR` otherwise.
"""
struct Riemann{D, M, T} <: InitialCondition
    uL::State{M, T}
    uR::State{M, T}
    p0::Space{D, T}
    n::Space{D, T}
end

function Riemann(uL::State{M}, uR::State{M}, p0::Space{D}, n::Space{D}) where {D, M}
    T = promote_type(eltype(uL), eltype(uR), eltype(p0), eltype(n))
    return Riemann{D, M, T}(uL, uR, p0, n)
end

# The signed distance is summed without `dot`, which uses `muladd`: a fused multiply-add rounds differently
# from mul + add, and whether `muladd` fuses depends on the compiled context, so a particle exactly on the
# hyperplane got different states from the runner and from the analytic reference.
# (an internal name: `signed_distance` is HyperCloudCore's exported function of the shapes, which a function of that
# name in this module hid, so `signed_distance(Ball(…), x)` failed after `using HyperCloud`)
# The planar Burgers reference (`src/PDEs/burgers.jl`) uses the same function, so it agrees with this initial
# condition on which side of the plane a point lies.
@inline _plane_distance(p0::Space{D}, n::Space{D}, pos::Space{D}) where {D} =
    sum(ntuple(d -> (pos[d] - p0[d]) * n[d], Val(D)))
@inline _plane_distance(ic::Riemann{D}, pos::Space{D}) where {D} = _plane_distance(ic.p0, ic.n, pos)
(ic::Riemann{D})(pos::Space{D}) where {D} = _plane_distance(ic, pos) < 0 ? ic.uL : ic.uR

function build_ic(::Val{:riemann}, conf::Dict, ctx::Dict)
    T, D, M = ctx[:T]::DataType, ctx[:D]::Int, ctx[:M]::Int
    
    uL = _ic_vector(conf, :uL, M, T)
    uR = _ic_vector(conf, :uR, M, T)
    p0 = _ic_vector(conf, :p0, D, T)
    
    n = _ic_normal(conf, D, T)
    
    return Riemann(uL, uR, p0, n)
end