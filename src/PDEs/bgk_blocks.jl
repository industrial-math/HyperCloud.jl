export BGKBlocks, equilibrium_block, block_moments

# =========================================================================
# THE BGK EQUATION AS A BLOCK EQUATION (HyperCloudCore's block pipeline)
# =========================================================================
"""
    BGKBlocks(eq::BGKEquation, ::Val{W}) <: HyperbolicPDE{D, W, T}

The BGK model of `eq` as a block equation of HyperCloudCore's block pipeline (`BlockState`, `BlockTimeStepper`):
the `M` components of the state of `eq` (the `f` values at the velocity nodes, then the `h` values of the Chu
reduction) split into `M / W` blocks of `W` consecutive components; block `b` holds the components
`(b − 1) W + 1 … b W`. Every block is transported on its own (`block_flux`: `v_{k,d} f_k` per component, the
per-velocity upwind dissipation of `RusanovFlux`, `UpwindFlux`, `AlignedRusanovFlux`), the collision
([`BGKBlockRelaxation`](@ref)) couples the blocks through the moments. `W` must divide `M`.

The equation object is `eq` itself (its small node tables); only the state is distributed, so the state
length `M` can be thousands of components without compiling anything of that size. [`block_moments`](@ref)
reduces the moments of a particle from a `BlockState`, [`equilibrium_block`](@ref) gives one block of the
discrete Maxwellian of a macroscopic state (initial conditions).
"""
struct BGKBlocks{D, W, T, NB, EQ <: BGKEquation{D}} <: HyperbolicPDE{D, W, T}
    eq::EQ
end

function BGKBlocks(eq::BGKEquation{D, M, T}, ::Val{W}) where {D, M, T, W}
    (W isa Int && W >= 1) || throw(ArgumentError("BGKBlocks: the block width must be a positive Int, got $W"))
    M % W == 0 || throw(ArgumentError("BGKBlocks: the block width $W does not divide the state length $M of the BGK equation"))
    return BGKBlocks{D, W, T, M ÷ W, typeof(eq)}(eq)
end

HyperCloudCore.num_blocks(::BGKBlocks{D, W, T, NB}) where {D, W, T, NB} = NB
num_velocities(bk::BGKBlocks) = num_velocities(bk.eq)

# The velocities of the components of block `b` along axis `d` (node-table lookups with a run-time offset)
@inline function _block_speeds(bk::BGKBlocks{D, W, T}, b::Int, d::Int) where {D, W, T}
    off = (b - 1) * W
    return State{W, T}(ntuple(@inline(j -> _velocity_component(bk.eq, off + j, d)), Val(W)))
end

# (The closures of the block's kernel functions are `@inline`: one that the compiler kept as a call captured the whole
# equation, and on a GPU every call built that closure in local memory, a copy of the equation per pair and axis; the
# flux pass of a 3600-component mixture spent 15 ms per block in it; `closure_calls` in the tests checks them.)
@inline HyperCloudCore.block_flux(bk::BGKBlocks{D, W, T}, U::State{W, T}, b::Int) where {D, W, T} =
    Flux{D, W, T}(ntuple(@inline(d -> _block_speeds(bk, b, d) .* U), Val(D)))
@inline HyperCloudCore.block_max_eigenvalue(bk::BGKBlocks, U::State, d::Int, b::Int) = @inbounds bk.eq.max_speed[d]

# The node speeds of a block are its transport speeds (HyperCloudCore's `block_transport_speeds`): Core's numerical fluxes
# dissipate every velocity of the block with its own speed (also through UpwindFlux, AlignedRusanovFlux and in the ALE
# frame), and the stepper tabulates them once for the flux pass, which reads them from that table (computed in the
# kernel, the run-time index into the node tables copied the whole equation to local memory in every GPU thread)
@inline HyperCloudCore.block_transport_speeds(bk::BGKBlocks, d::Int, b::Int) = _block_speeds(bk, b, d)

# The node speed of a block of one velocity (the speed-based schemes: Upwind, WENO; the numerical fluxes take the
# speeds from `block_transport_speeds`)
@inline HyperCloudCore.block_wave_speed(bk::BGKBlocks{D, 1}, U::State, d::Int, b::Int) where {D} = _block_speeds(bk, b, d)[1]

"""
    block_moments(bk::BGKBlocks, Y, N, nb, p[, blocks::UnitRange]) -> State{D + 2}
    block_moments(bk::BGKBlocks, bs::BlockState, p) -> State{D + 2}

Macroscopic state `(ρ, ρu..., E)` of particle `p` from a block-major state array `Y` (block `b` at
`Y[(b − 1) N + p]`) or a `BlockState`: the quadrature of [`moments`](@ref) over the blocks, summed in the same
order as for a single state (the `h` value of a velocity is read from its block). With `blocks` the contribution of
the components in those blocks only (the additive form of the reduction: an `f` value gives its mass, momentum and
kinetic energy, an `h` value its internal energy, so the contributions of disjoint block ranges add up to the whole).
Runs inside kernels.
"""
@inline block_moments(bk::BGKBlocks, Y, N::Int, nb::Int, p::Int) = block_moments(bk, Y, N, nb, p, 1:nb)
@inline block_moments(bk::BGKBlocks{D, W}, Y, N::Int, nb::Int, p::Int, blocks::UnitRange) where {D, W} =
    _species_moments_from_blocks(bk.eq, Y, N, p, 0, Val(W), blocks)

# Component `k` of a species' state at particle `p` of a block-major array `Y` (blocks of `W` components, block `b` at
# `Y[(b − 1) N + p]`; the species' blocks follow the first `boff`, none before a single gas)
@inline _block_component(Y, N::Int, p::Int, boff::Int, ::Val{W}, k::Int) where {W} = @inbounds Y[(boff + (k - 1) ÷ W) * N + p][(k - 1) % W + 1]

# Number moments of a species (the `moments` of its BGKEquation, summed in the same order) from the block-major array, its
# blocks after the first `boff`; with `blocks` (global block indices) the contribution of the components in those blocks
# only (the additive form: an `f` value gives its mass, momentum and kinetic energy, an `h` value its internal energy)
@inline _species_moments_from_blocks(sp::BGKEquation{D, Ms, T, NV1, NV}, Y, N::Int, p::Int, boff::Int, ::Val{W}) where {D, Ms, T, NV1, NV, W} =
    _species_moments_from_blocks(sp, Y, N, p, boff, Val(W), (boff + 1):(boff + Ms ÷ W))     # (all blocks of the species, f and h)
@inline function _species_moments_from_blocks(sp::BGKEquation{D, Ms, T, NV1, NV}, Y, N::Int, p::Int, boff::Int, ::Val{W},
                                              blocks::UnitRange) where {D, Ms, T, NV1, NV, W}
    m = zero(SVector{D + 2, T})
    c_lo = max(1, (first(blocks) - 1 - boff) * W + 1)          # the species' components in the range
    c_hi = (last(blocks) - boff) * W
    k_lo, k_hi = c_lo, min(NV, c_hi)
    @inbounds for k in k_lo:k_hi
        v, w = velocity_node(sp, k)
        fk = _block_component(Y, N, p, boff, Val(W), k)
        e  = T(0.5) * sum(abs2, v) * fk
        if _has_h(sp)
            kh = k + NV
            c_lo <= kh <= c_hi && (e += _block_component(Y, N, p, boff, Val(W), kh))
        end
        m += w * SVector{D + 2, T}(fk, (fk * v)..., e)
    end
    if _has_h(sp)                          # the h values in the range whose f lies outside it (none for the whole range)
        @inbounds for kh in max(NV + 1, c_lo):min(2NV, c_hi)
            k = kh - NV
            k_lo <= k <= k_hi && continue
            _, w = velocity_node(sp, k)
            hk = _block_component(Y, N, p, boff, Val(W), kh)
            m += w * SVector{D + 2, T}(ntuple(i -> i == D + 2 ? hk : zero(T), Val(D + 2)))
        end
    end
    return m
end
block_moments(bk::BGKBlocks, bs::BlockState, p::Int) = block_moments(bk, parent(bs.data), bs.N[], bs.nb, p)

# The Lagrangian movers of the block pipeline move the particle with the mean velocity of the moments
@inline HyperCloudCore.block_fluid_velocity(bk::BGKBlocks{D, W, T}, Y, N::Int, nb::Int, p::Int) where {D, W, T} =
    _primitives(bk.eq, block_moments(bk, Y, N, nb, p))[2]
# The additive forms for a state split over devices (HyperCloudCore's `BlockDevices`): the moments of a block range,
# the velocity and the admissibility from the summed moments
HyperCloudCore.fluid_velocity_partial_type(::BGKBlocks{D, W, T}) where {D, W, T} = SVector{D + 2, T}
@inline HyperCloudCore.block_fluid_velocity_partial(bk::BGKBlocks, Y, N::Int, nb::Int, blocks::UnitRange, p::Int) =
    block_moments(bk, Y, N, nb, p, blocks)
@inline HyperCloudCore.finalize_fluid_velocity(bk::BGKBlocks, U::SVector) = _primitives(bk.eq, U)[2]
HyperCloudCore.admissible_partial_type(::BGKBlocks{D, W, T}) where {D, W, T} = SVector{D + 2, T}
@inline HyperCloudCore.block_admissible_partial(bk::BGKBlocks, Y, N::Int, nb::Int, blocks::UnitRange, p::Int) =
    block_moments(bk, Y, N, nb, p, blocks)
@inline HyperCloudCore.finalize_admissible(bk::BGKBlocks, U::SVector) = _admissible_moments(bk.eq, U)

# The wave speed bound in a frame moving at `shift`: the exact largest relative node speed (the default `v_max + |shift|`
# over-estimated it)
@inline HyperCloudCore.block_max_eigenvalue(bk::BGKBlocks{D, W, T}, U::State, d::Int, b::Int, shift::Real) where {D, W, T} =
    _max_relative_speed(bk.eq, d, T(shift))

# The PAD of MOOD across the blocks: positive density and temperature of the moments (the per-block check of the
# pipeline covers finiteness; individual f_k may dip below zero, as for the single state)
@inline HyperCloudCore.block_admissible(bk::BGKBlocks, Y, N::Int, nb::Int, p::Int) = _admissible_moments(bk.eq, block_moments(bk, Y, N, nb, p))

"""
    equilibrium_block(bk::BGKBlocks, U::State{D + 2}, b::Int) -> State{W}

Block `b` of the conservative discrete Maxwellian of the macroscopic state `U` (for initial conditions:
`set_block_states!((x, b) -> equilibrium_block(bk, U0(x), b), bs, pg)`). Errors for a non-physical `U`.
"""
function equilibrium_block(bk::BGKBlocks{D, W, T}, U::SVector{P, T}, b::Int) where {D, W, T, P}
    α, ok = equilibrium_parameters(bk.eq, U)
    ok || error("equilibrium_block: the macroscopic state $U is not admissible for the BGK equation (ρ > 0, θ > 0)")
    return _equilibrium_block(bk, α, b)
end
@inline _equilibrium_block(bk::BGKBlocks{D, W}, α::SVector, b::Int) where {D, W} = _maxwellian_block(bk.eq, α, (b - 1) * W, Val(W))

"""
    set_initial_conditions!(bs::BlockState, bk::BGKBlocks, pg::ParticleGrid, IC::InitialCondition)

Every particle starts in the conservative discrete Maxwellian of the macroscopic state `IC(x)` (as
`set_initial_conditions!` for the single state): one Newton solve per particle ([`equilibrium_parameters`](@ref)),
then the blocks from the parameters. Warns once if the velocity grid cannot represent a state (the discrete
moments of the Maxwellian off by more than `√ε` relative to the state, as for the single state).
"""
function set_initial_conditions!(bs::BlockState{W, T}, bk::BGKBlocks{D, W, T}, pg::ParticleGrid{D, W, T}, IC::InitialCondition) where {D, W, T}
    eq  = bk.eq
    N   = pg.meta.N
    pos = host_view(pg.core.positions, N)
    buf = Vector{State{W, T}}(undef, bs.nb * N)
    n_bad, worst = 0, zero(T)
    for i in 1:N
        U = IC(pos[i])
        length(U) == D + 2 || error("BGK initial conditions give the macroscopic state (ρ, ρu..., E) of length $(D + 2), got $(length(U))")
        r = _equilibrium_blocks!(buf, bs, eq, SVector{D + 2, T}(U), i, N, 0, HyperCloudCore.num_blocks(bk))
        r === nothing && error("initial state $U at $(pos[i]) is not admissible for the BGK equation (ρ > 0, θ > 0)")
        r > sqrt(eps(T)) && (n_bad += 1; worst = max(worst, r))
    end
    _store_blocks!(bs, buf, N)
    n_bad > 0 && @warn "BGK initial state: the velocity grid cannot represent the macroscopic state of $n_bad " *
                       "particle(s) (relative moment error up to $worst); enlarge `vmax` or refine the velocity grid"
    return nothing
end

# The blocks of particle `i` of species `sp` (its blocks `boff + 1 … boff + nbl`, of them those `bs` holds) in the discrete
# Maxwellian of the macroscopic state `Us`, into the block-major host buffer of `bs`'s blocks; returns the relative moment
# error of that Maxwellian (`_representation_error`), `nothing` for a state that is not admissible
function _equilibrium_blocks!(buf::Vector{State{W, T}}, bs::BlockState{W, T}, sp::BGKEquation, Us::SVector, i::Int, N::Int, boff::Int,
                              nbl::Int) where {W, T}
    α, ok = equilibrium_parameters(sp, Us)
    ok || return nothing
    for bl in 1:nbl
        gb = boff + bl                                                     # (the global block: `bs` may hold a range)
        gb in bs.blocks && (buf[(gb - first(bs.blocks)) * N + i] = _maxwellian_block(sp, α, (bl - 1) * W, Val(W)))
    end
    return _representation_error(sp, Us, first(_equilibrium_system(sp, α)))
end

# The block state from the block-major host buffer of its `N` particles
function _store_blocks!(bs::BlockState, buf::Vector, N::Int)
    bs.N[] = N
    HyperCloudCore.ensure_capacity!(bs.data, bs.nb * N)
    copyto!(parent(bs.data), 1, buf, 1, bs.nb * N)
    return bs
end
