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
couples all blocks through the species' moments. HyperCloudCore's `block_moments(mb, bs, p)` reduces the species'
number moments (the macroscopic state of [`moments`](@ref)) from a `BlockState` (the sum over the blocks of the
per-block contribution `block_moments(mb, U, b)`).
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
# (the kernel form, `kernel_tables`: the species' grids on the stepper's storage)
function Adapt.adapt_structure(to, mb::MixtureBlocks{D, W, T, NB, L}) where {D, W, T, NB, L}
    mix = Adapt.adapt(to, mb.mix)
    return MixtureBlocks{D, W, T, NB, L, typeof(mix)}(mix, mb.block_offsets, mb.nblocks)
end
num_species(mb::MixtureBlocks) = num_species(mb.mix)
num_velocities(mb::MixtureBlocks) = num_velocities(mb.mix)

"""
    species_of_block(mb::MixtureBlocks, b::Int) -> (s, bl)

The species `s` of block `b` and the block's index `bl` among the blocks of that species (its components are
`(bl − 1) W + 1 … bl W` of the species' state).
"""
@inline function species_of_block(mb::MixtureBlocks, b::Int)
    s, bl, _ = _species_block(mb, b)
    return s, bl
end
# The same and the blocks before the species. The offsets increase, so the species is the last whose offset lies below
# `b`: a chain over the species (constant positions in the offsets: a run-time index into the equation's offsets, an
# `SVector` in the kernel arguments, copied all of them to local memory on a GPU)
@inline function _species_block(mb::MixtureBlocks{D, W, T, NB, L}, b::Int) where {D, W, T, NB, L}
    offs = mb.block_offsets
    s, o = _unrolled_fold((1, (@inbounds offs[1])), Val(L - 1)) do (s, o), t
        @inline
        b > (@inbounds offs[t + 1]) ? (t + 1, (@inbounds offs[t + 1])) : (s, o)
    end
    return s, b - o, o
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

# (`@inline` closures in the kernel functions: see the BGK blocks; the block flux is Core's default from the transport speeds)
# (the node speeds as the block's transport speeds, see the BGK blocks; Core derives the block flux and the speed of a
# block of one velocity from them)
@inline HyperCloudCore.block_transport_speeds(mb::MixtureBlocks, d::Int, b::Int) = _block_speeds(mb, b, d)


"""
    block_moments(mb::MixtureBlocks, U::State{W}, b::Int) -> SVector{L (D + 2)}

The contribution of block `b` (state `U`) of a particle to the species' number moments one after the other (the
macroscopic state of [`moments`](@ref) of the mixture): the moments of the block's components (as for
[`BGKBlocks`](@ref)) at the place of the block's species, zero for the others. HyperCloudCore sums it over the blocks (`block_moments(mb, Y, N, nb, p)`,
`block_moments(mb, bs, p)`). Runs inside kernels.
"""
@inline function HyperCloudCore.block_moments(mb::MixtureBlocks{D, W, T, NB, L}, U::State{W, T}, b::Int) where {D, W, T, NB, L}
    s, bl = species_of_block(mb, b)
    m = _select(@inline(sp -> _species_block_moments(sp, U, (bl - 1) * W)), mb.mix.species, s)
    return SVector{L * (D + 2), T}(ntuple(@inline(i -> (i - 1) ÷ (D + 2) + 1 == s ? (@inbounds m[(i - 1) % (D + 2) + 1]) : zero(T)), Val(L * (D + 2))))
end

"""
    species_block_moments(mb::MixtureBlocks, Y, N, nb, p) -> NTuple{L, SVector{D + 2}}

Number moments `(n_s, n_s u_s…, e_s)` of every species of particle `p` from the block-major state array `Y`
(the [`species_moments`](@ref) of the single state): HyperCloudCore's `block_moments` of the mixture split by species.
Runs inside kernels.
"""
@inline species_block_moments(mb::MixtureBlocks, Y, N::Int, nb::Int, p::Int) = _split_species(mb, block_moments(mb, Y, N, nb, p))

# (the bound of the whole mixture over all species and velocities, see the BGK blocks)
@inline HyperCloudCore.block_max_eigenvalue(mb::MixtureBlocks{D, W, T}, U::State, d::Int, b::Int, shift::Real) where {D, W, T} =
    _max_relative_speed(mb.mix, d, T(shift))

# The Lagrangian movers move the particle with the mass-averaged mixture velocity, and the PAD of MOOD across the blocks
# asks every species for finite moments, positive density and temperature: both from the summed species' moments
# (flattened), on a state split over devices too
@inline HyperCloudCore.finalize_fluid_velocity(mb::MixtureBlocks, v::SVector) = _mixture_velocity(mb.mix, _split_species(mb, v))
@inline HyperCloudCore.finalize_admissible(mb::MixtureBlocks, v::SVector) = _admissible_species(mb.mix, _split_species(mb, v))
# (the hooks that do not depend on the layout of the state forward to the mixture, see the BGK blocks)
HyperCloudCore.parent_equation(mb::MixtureBlocks) = mb.mix

# The species' moments of a flattened `L (D + 2)` vector (the summed moments)
@inline function _split_species(::MixtureBlocks{D, W, T, NB, L}, v::SVector{Q, T}) where {D, W, T, NB, L, Q}
    return ntuple(@inline(s -> SVector{D + 2, T}(ntuple(@inline(i -> (@inbounds v[(s - 1) * (D + 2) + i])), Val(D + 2)))), Val(L))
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
    αs  = Matrix{SVector{D + 2, T}}(undef, N, L)
    n_bad, worst = 0, zero(T)
    for i in 1:N
        U = IC(pos[i])
        length(U) == P || error("mixture initial conditions give the species' number moments (n_s, n_s u_s..., e_s) of length $P, got $(length(U))")
        Uv = SVector{P, T}(U)
        for s in 1:L
            off = (s - 1) * (D + 2)
            Us  = SVector{D + 2, T}(ntuple(k -> Uv[off + k], Val(D + 2)))
            fit = _select(sp -> _equilibrium_fit(sp, Us), mb.mix.species, s)
            fit === nothing && error("initial state $Us of species $s at $(pos[i]) is not admissible for the mixture (n > 0, T > 0)")
            αs[i, s], r, decaying = fit
            (!_moment_fit_ok(r) || !decaying) && (n_bad += 1; worst = max(worst, r))
        end
    end
    _store_blocks!(bs, N) do i, gb
        s, bl, _ = _species_block(mb, gb)
        _select(sp -> _maxwellian_block(sp, αs[i, s], (bl - 1) * W, Val(W)), mb.mix.species, s)
    end
    n_bad > 0 && @warn "mixture initial state: a velocity grid cannot represent the macroscopic state of $n_bad " *
                       "species state(s) (non-negative energy multiplier or relative moment error up to $worst); enlarge `vmax` or refine that grid"
    return nothing
end
