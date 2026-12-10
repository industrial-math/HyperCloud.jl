export BGKBlocks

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
length `M` can be thousands of components without compiling anything of that size. HyperCloudCore's
`block_moments(bk, bs, p)` reduces the moments of a particle from a `BlockState` (the sum over the blocks of the
per-block contribution `block_moments(bk, U, b)`); `set_initial_conditions!(bs, bk, pg, IC)` starts every particle
in the discrete Maxwellian of the macroscopic initial state.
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
# (the kernel form, `kernel_tables`: the equation's, with its grid on the stepper's storage)
Adapt.adapt_structure(to, bk::BGKBlocks{D, W, T, NB}) where {D, W, T, NB} = (eq = Adapt.adapt(to, bk.eq); BGKBlocks{D, W, T, NB, typeof(eq)}(eq))
num_velocities(bk::BGKBlocks) = num_velocities(bk.eq)

# The velocities of the components of block `b` along axis `d` (node-table lookups with a run-time offset)
@inline function _block_speeds(bk::BGKBlocks{D, W, T}, b::Int, d::Int) where {D, W, T}
    off = (b - 1) * W
    return State{W, T}(ntuple(@inline(j -> _velocity_component(bk.eq, off + j, d)), Val(W)))
end

# (The closures of the block's kernel functions are `@inline`: one that the compiler kept as a call captured the whole
# equation, and on a GPU every call built that closure in local memory, a copy of the equation per pair and axis; the
# flux pass of a 3600-component mixture spent 15 ms per block in it; `closure_calls` in the tests checks them.)

# The node speeds of a block are its transport speeds (HyperCloudCore's `block_transport_speeds`): Core's numerical fluxes
# dissipate every velocity of the block with its own speed (also through UpwindFlux, AlignedRusanovFlux and in the ALE
# frame), and the stepper tabulates them once for the flux pass, which reads them from that table (computed in the
# kernel, the run-time index into the node tables copied the whole equation to local memory in every GPU thread). The
# block flux `v_{k,d} f_k` is Core's default `block_flux` for a block equation with transport speeds, and so is the node
# speed of a block of one velocity (`block_wave_speed`, for the speed-based schemes: Upwind, WENO).
@inline HyperCloudCore.block_transport_speeds(bk::BGKBlocks, d::Int, b::Int) = _block_speeds(bk, b, d)

"""
    block_moments(bk::BGKBlocks, U::State{W}, b::Int) -> SVector{D + 2}

The contribution of block `b` (state `U`) of a particle to its macroscopic state `(ρ, ρu..., E)`, the quadrature of
[`moments`](@ref) over the components of the block (HyperCloudCore's per-block hook, which HyperCloudCore sums over the
blocks: `block_moments(bk, Y, N, nb, p)` for a block-major array, `block_moments(bk, bs, p)` for a `BlockState`): an `f`
value gives its mass, momentum and kinetic energy, an `h` value of the Chu reduction its internal energy, whatever block
the `f` value of its velocity lies in. The sum over the blocks agrees with `moments` of the single state to round-off
(the order of the sum differs). Runs inside kernels.
"""
@inline HyperCloudCore.block_moments(bk::BGKBlocks{D, W, T}, U::State{W, T}, b::Int) where {D, W, T} =
    _species_block_moments(bk.eq, U, (b - 1) * W)

# Component `k` of a species' state at particle `p` of a block-major array `Y` (blocks of `W` components, block `b` at
# `Y[(b − 1) N + p]`; the species' blocks follow the first `boff`, none before a single gas)
@inline _block_component(Y, N::Int, p::Int, boff::Int, ::Val{W}, k::Int) where {W} = @inbounds Y[(boff + (k - 1) ÷ W) * N + p][(k - 1) % W + 1]

# The contribution of the components `off + 1 … off + W` of a species' state (one block, `U`) to its number moments
@inline function _species_block_moments(sp::BGKEquation{D, Ms, T, NV1, NV}, U::State{W, T}, off::Int) where {D, Ms, T, NV1, NV, W}
    return _unrolled_fold(zero(SVector{D + 2, T}), Val(W)) do m, j
        @inline
        k = off + j
        @inbounds if k <= NV                         # an f value: mass, momentum, kinetic energy
            v, w = velocity_node(sp, k)
            fk = U[j]
            m + w * SVector{D + 2, T}(fk, (fk * v)..., T(0.5) * sum(abs2, v) * fk)
        else                                         # an h value of the Chu reduction: internal energy
            _, w = velocity_node(sp, k - NV)
            m + w * SVector{D + 2, T}(ntuple(@inline(i -> i == D + 2 ? U[j] : zero(T)), Val(D + 2)))
        end
    end
end

# The Lagrangian movers of the block pipeline move the particle with the mean velocity of the moments, and the PAD of
# MOOD across the blocks is the positivity of density and temperature of the moments (the per-block check of the pipeline
# covers finiteness; individual f_k may dip below zero, as for the single state): both from the summed moments, on a
# state split over devices too (HyperCloudCore exchanges the moments)
@inline HyperCloudCore.finalize_fluid_velocity(bk::BGKBlocks, U::SVector) = _primitives(bk.eq, U)[2]
@inline HyperCloudCore.finalize_admissible(bk::BGKBlocks, U::SVector) = _admissible_moments(bk.eq, U)
# (the hooks that do not depend on the layout of the state, `wall_species`, `wall_face`, `wall_traction`, forward to it)
HyperCloudCore.parent_equation(bk::BGKBlocks) = bk.eq

# The wave speed bound of every block in a frame moving at `shift`: the largest relative node speed over all velocities
# (not of the block: the block CFL takes the minimum over the blocks; `shift = 0`: the largest node speed `max_speed[d]`)
@inline HyperCloudCore.block_max_eigenvalue(bk::BGKBlocks{D, W, T}, U::State, d::Int, b::Int, shift::Real) where {D, W, T} =
    _max_relative_speed(bk.eq, d, T(shift))

"""
    equilibrium_block(bk::BGKBlocks, U::State{D + 2}, b::Int) -> State{W}

Block `b` of the conservative discrete Maxwellian of the macroscopic state `U` (for initial conditions:
`set_block_states!((x, b) -> equilibrium_block(bk, U0(x), b), bs, pg)`; `set_initial_conditions!` does this for an
`InitialCondition`). Errors for a non-physical `U`. Internal.
"""
function equilibrium_block(bk::BGKBlocks{D, W, T}, U::SVector{P, T}, b::Int) where {D, W, T, P}
    α, _, physical = _fit_equilibrium(_newton_eq(bk.eq), U, Val(true))
    physical || error("equilibrium_block: the macroscopic state $U is not admissible for the BGK equation (ρ > 0, θ > 0)")
    return _equilibrium_block(bk, α, b)
end
@inline _equilibrium_block(bk::BGKBlocks{D, W}, α::SVector, b::Int) where {D, W} = _maxwellian_block(bk.eq, α, (b - 1) * W, Val(W))

"""
    set_initial_conditions!(bs::BlockState, bk::BGKBlocks, pg::ParticleGrid, IC::InitialCondition)

Every particle starts in the conservative discrete Maxwellian of the macroscopic state `IC(x)` (as
`set_initial_conditions!` for the single state): one Newton solve per particle ([`equilibrium_parameters`](@ref)),
then the blocks from the parameters. Warns once for a failed moment fit or a non-negative energy multiplier,
using the best iterate as in the single-state initialization.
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
        fit = _equilibrium_blocks!(buf, bs, eq, SVector{D + 2, T}(U), i, N, 0, HyperCloudCore.num_blocks(bk))
        fit === nothing && error("initial state $U at $(pos[i]) is not admissible for the BGK equation (ρ > 0, θ > 0)")
        r, decaying = fit
        (!_moment_fit_ok(r) || !decaying) && (n_bad += 1; worst = max(worst, r))
    end
    _store_blocks!(bs, buf, N)
    n_bad > 0 && @warn "BGK initial state: the velocity grid cannot represent the macroscopic state of $n_bad " *
                       "particle(s) (non-negative energy multiplier or relative moment error up to $worst); enlarge `vmax` or refine the velocity grid"
    return nothing
end

# The blocks of particle `i` of species `sp` (its blocks `boff + 1 … boff + nbl`, of them those `bs` holds) in the discrete
# Maxwellian of the macroscopic state `Us`, into the block-major host buffer of `bs`'s blocks; returns the relative moment
# error of that Maxwellian and whether its energy multiplier is negative, or `nothing` for a non-physical state
function _equilibrium_blocks!(buf::Vector{State{W, T}}, bs::BlockState{W, T}, sp::BGKEquation, Us::SVector, i::Int, N::Int, boff::Int,
                              nbl::Int) where {W, T}
    α, residual, physical = _fit_equilibrium(_newton_eq(sp), Us, Val(true))
    physical || return nothing
    for bl in 1:nbl
        gb = boff + bl                                                     # (the global block: `bs` may hold a range)
        gb in bs.blocks && (buf[(gb - first(bs.blocks)) * N + i] = _maxwellian_block(sp, α, (bl - 1) * W, Val(W)))
    end
    return residual, _negative_energy_multiplier(α)
end

# The block state from the block-major host buffer of its `N` particles
function _store_blocks!(bs::BlockState, buf::Vector, N::Int)
    bs.N[] = N
    HyperCloudCore.ensure_capacity!(bs.data, bs.nb * N)
    copyto!(parent(bs.data), 1, buf, 1, bs.nb * N)
    return bs
end
