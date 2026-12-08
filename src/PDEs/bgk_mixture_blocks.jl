export MixtureBlocks, species_of_block

# =========================================================================
# THE GAS MIXTURE AS A BLOCK EQUATION
# =========================================================================
"""
    MixtureBlocks(mix::BGKMixture, ::Val{W}) <: HyperbolicPDE{D, W, T}

The mixture of [`BGKMixture`](@ref) as a block equation of HyperCloudCore's block pipeline: the state of every
species (`M_s` components, `f` then the Chu `h`) splits into `M_s / W` blocks of `W` consecutive components, the
blocks of species 1 first; `W` must divide every `M_s`, so no block straddles two species.
[`species_of_block`](@ref) maps a block to its species and its position there. Transport is per block with the
per-velocity upwind dissipation of the block's velocities; the collision ([`MixtureBlockRelaxation`](@ref))
couples all blocks through the species' moments. [`block_moments`](@ref) reduces the species' number moments
(the macroscopic state of [`moments`](@ref)) from a `BlockState`.
"""
struct MixtureBlocks{D, W, T, NB, L, MIX <: BGKMixture{D}} <: HyperbolicPDE{D, W, T}
    mix::MIX
    block_offsets::SVector{L, Int}      # blocks before species s
    nblocks::SVector{L, Int}            # blocks of species s
end

function MixtureBlocks(mix::BGKMixture{D, M, T, L, S}, ::Val{W}) where {D, M, T, L, S, W}
    (W isa Int && W >= 1) || throw(ArgumentError("MixtureBlocks: the block width must be a positive Int, got $W"))
    sizes = _block_sizes(S)
    for (s, Ms) in enumerate(sizes)
        Ms % W == 0 || throw(ArgumentError("MixtureBlocks: the block width $W does not divide the state length $Ms of species $s"))
    end
    nbs  = SVector{L, Int}(ntuple(s -> sizes[s] ÷ W, L))
    offs = SVector{L, Int}(ntuple(s -> sum(nbs[1:(s - 1)]; init = 0), L))
    return MixtureBlocks{D, W, T, sum(nbs), L, typeof(mix)}(mix, offs, nbs)
end

HyperCloudCore.num_blocks(::MixtureBlocks{D, W, T, NB}) where {D, W, T, NB} = NB
num_species(mb::MixtureBlocks) = num_species(mb.mix)
num_velocities(mb::MixtureBlocks) = num_velocities(mb.mix)

"""
    species_of_block(mb::MixtureBlocks, b::Int) -> (s, bl)

The species `s` of block `b` and the block's index `bl` among the blocks of that species (its components are
`(bl − 1) W + 1 … bl W` of the species' state).
"""
@inline function species_of_block(mb::MixtureBlocks{D, W, T, NB, L}, b::Int) where {D, W, T, NB, L}
    s = 1
    @inbounds while s < L && b > mb.block_offsets[s + 1]
        s += 1
    end
    return s, b - (@inbounds mb.block_offsets[s])
end

# `f(species[s])` for a run-time `s` without a dynamic lookup in the heterogeneous species tuple: an unrolled chain,
# type stable when `f` returns the same type for every species
@inline _select(f::F, sp::Tuple{Any}, s::Int) where {F} = f(sp[1])
@inline _select(f::F, sp::Tuple, s::Int) where {F} = s == 1 ? f(sp[1]) : _select(f, Base.tail(sp), s - 1)

# Velocities of the components of block `bl` of species `s` along axis `d`
@inline function _block_speeds(mb::MixtureBlocks{D, W, T}, b::Int, d::Int) where {D, W, T}
    s, bl = species_of_block(mb, b)
    off = (bl - 1) * W
    return _select(@inline(sp -> State{W, T}(ntuple(@inline(j -> _velocity_component(sp, off + j, d)), Val(W)))), mb.mix.species, s)
end

# (`@inline` closures in the kernel functions: see the BGK blocks)
@inline HyperCloudCore.block_flux(mb::MixtureBlocks{D, W, T}, U::State{W, T}, b::Int) where {D, W, T} =
    Flux{D, W, T}(ntuple(@inline(d -> _block_speeds(mb, b, d) .* U), Val(D)))
@inline HyperCloudCore.block_max_eigenvalue(mb::MixtureBlocks, U::State, d::Int, b::Int) = @inbounds mb.mix.max_speed[d]
# (the node speeds as the block's transport speeds, see the BGK blocks)
@inline HyperCloudCore.block_transport_speeds(mb::MixtureBlocks, d::Int, b::Int) = _block_speeds(mb, b, d)

# The node speed of a block of one velocity (see the BGK blocks)
@inline HyperCloudCore.block_wave_speed(mb::MixtureBlocks{D, 1}, U::State, d::Int, b::Int) where {D} = _block_speeds(mb, b, d)[1]

"""
    species_block_moments(mb::MixtureBlocks, Y, N, nb, p[, blocks::UnitRange]) -> NTuple{L, SVector{D + 2}}

Number moments `(n_s, n_s u_s…, e_s)` of every species of particle `p` from the block-major state array `Y`
(the [`species_moments`](@ref) of the single state); with `blocks` the contribution of the velocities in those blocks
only (the additive form of the reduction). Runs inside kernels.
"""
@inline species_block_moments(mb::MixtureBlocks, Y, N::Int, nb::Int, p::Int) = species_block_moments(mb, Y, N, nb, p, 1:nb)
@inline function species_block_moments(mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, p::Int, blocks::UnitRange) where {D, W, T, NB, L}
    return ntuple(Val(L)) do s
        boff = @inbounds mb.block_offsets[s]
        _select(sp -> _species_moments_from_blocks(sp, Y, N, p, boff, Val(W), blocks), mb.mix.species, s)
    end
end

"""
    block_moments(mb::MixtureBlocks, Y, N, nb, p) -> SVector{L (D + 2)}
    block_moments(mb::MixtureBlocks, bs::BlockState, p) -> SVector{L (D + 2)}

The species' number moments one after the other (the macroscopic state of [`moments`](@ref) of the mixture) of
particle `p`.
"""
@inline block_moments(mb::MixtureBlocks, Y, N::Int, nb::Int, p::Int) = _cat(species_block_moments(mb, Y, N, nb, p))
@inline block_moments(mb::MixtureBlocks, Y, N::Int, nb::Int, p::Int, blocks::UnitRange) = _cat(species_block_moments(mb, Y, N, nb, p, blocks))
block_moments(mb::MixtureBlocks, bs::BlockState, p::Int) = block_moments(mb, parent(bs.data), bs.N[], bs.nb, p)

# The Lagrangian movers move the particle with the mass-averaged mixture velocity
@inline HyperCloudCore.block_fluid_velocity(mb::MixtureBlocks, Y, N::Int, nb::Int, p::Int) =
    _mixture_velocity(mb.mix, species_block_moments(mb, Y, N, nb, p))

@inline HyperCloudCore.block_max_eigenvalue(mb::MixtureBlocks{D, W, T}, U::State, d::Int, b::Int, shift::Real) where {D, W, T} =
    maximum(map(@inline(sp -> _max_relative_speed(sp, d, T(shift))), mb.mix.species))

# The additive forms for a state split over devices: the species' moments of a block range (flattened), the
# mass-averaged velocity and the admissibility of every species from the sums
HyperCloudCore.fluid_velocity_partial_type(::MixtureBlocks{D, W, T, NB, L}) where {D, W, T, NB, L} = SVector{L * (D + 2), T}
@inline HyperCloudCore.block_fluid_velocity_partial(mb::MixtureBlocks, Y, N::Int, nb::Int, blocks::UnitRange, p::Int) =
    block_moments(mb, Y, N, nb, p, blocks)
@inline HyperCloudCore.finalize_fluid_velocity(mb::MixtureBlocks, v::SVector) = _mixture_velocity(mb.mix, _split_species(mb, v))
HyperCloudCore.admissible_partial_type(::MixtureBlocks{D, W, T, NB, L}) where {D, W, T, NB, L} = SVector{L * (D + 2), T}
@inline HyperCloudCore.block_admissible_partial(mb::MixtureBlocks, Y, N::Int, nb::Int, blocks::UnitRange, p::Int) =
    block_moments(mb, Y, N, nb, p, blocks)
@inline HyperCloudCore.finalize_admissible(mb::MixtureBlocks, v::SVector) = _admissible_species(mb.mix, _split_species(mb, v))

# The PAD of MOOD across the blocks: every species with finite moments, positive density and temperature
@inline HyperCloudCore.block_admissible(mb::MixtureBlocks, Y, N::Int, nb::Int, p::Int) =
    _admissible_species(mb.mix, species_block_moments(mb, Y, N, nb, p))

# The species' moments of a flattened `L (D + 2)` vector (the summed partial reductions of a state split over devices)
@inline function _split_species(::MixtureBlocks{D, W, T, NB, L}, v::SVector{Q, T}) where {D, W, T, NB, L, Q}
    return ntuple(s -> SVector{D + 2, T}(ntuple(i -> (@inbounds v[(s - 1) * (D + 2) + i]), Val(D + 2))), Val(L))
end

# Block `bl` of the discrete Maxwellian of species `s` with the parameters α
@inline _species_equilibrium_block(mb::MixtureBlocks{D, W}, α::SVector, s::Int, bl::Int) where {D, W} =
    _select(@inline(sp -> _maxwellian_block(sp, α, (bl - 1) * W, Val(W))), mb.mix.species, s)

"""
    set_initial_conditions!(bs::BlockState, mb::MixtureBlocks, pg::ParticleGrid, IC::InitialCondition)

Every species of every particle starts in its conservative discrete Maxwellian of the species' number moments
given by `IC(x)` (`L (D + 2)` numbers, see [`mixture_state`](@ref)); one Newton solve per particle and species.
"""
function set_initial_conditions!(bs::BlockState{W, T}, mb::MixtureBlocks{D, W, T, NB, L}, pg::ParticleGrid{D, W, T},
                                 IC::InitialCondition) where {D, W, T, NB, L}
    N   = pg.meta.N
    P   = L * (D + 2)
    pos = host_view(pg.core.positions, N)
    buf = Vector{State{W, T}}(undef, bs.nb * N)
    n_bad, worst = 0, zero(T)
    for i in 1:N
        U = IC(pos[i])
        length(U) == P || error("mixture initial conditions give the species' number moments (n_s, n_s u_s..., e_s) of length $P, got $(length(U))")
        Uv = SVector{P, T}(U)
        for s in 1:L
            off = (s - 1) * (D + 2)
            Us  = SVector{D + 2, T}(ntuple(k -> Uv[off + k], Val(D + 2)))
            r = _select(sp -> _equilibrium_blocks!(buf, bs, sp, Us, i, N, mb.block_offsets[s], mb.nblocks[s]), mb.mix.species, s)
            r === nothing && error("initial state $Us of species $s at $(pos[i]) is not admissible for the mixture (n > 0, T > 0)")
            r > sqrt(eps(T)) && (n_bad += 1; worst = max(worst, r))
        end
    end
    _store_blocks!(bs, buf, N)
    n_bad > 0 && @warn "mixture initial state: a velocity grid cannot represent the macroscopic state of $n_bad " *
                       "species state(s) (relative moment error up to $worst); enlarge `vmax` or refine that grid"
    return nothing
end
