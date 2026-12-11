export BGKBlockRelaxation, ExplicitBGKBlockRelaxation

# =========================================================================
# THE BGK COLLISION TERM IN TWO PASSES (block pipeline)
# =========================================================================
"""
    BGKBlockRelaxation(bk::BGKBlocks) <: AbstractImplicitBlockSource
    ExplicitBGKBlockRelaxation(bk::BGKBlocks) <: AbstractExplicitBlockSource

The BGK collision term `(M[f] − f) / τ` of [`BGKRelaxation`](@ref) for the block form [`BGKBlocks`](@ref), as a
block source of HyperCloudCore's block pipeline (wrap it in a `BlockSourceTerm`). The reduction over the blocks
of a particle gives the moments `U`, the relaxation time `τ(U)`, the exponential parameters `α` of the
conservative discrete Maxwellian ([`equilibrium_parameters`](@ref)) and the stiffness `λ = Δt a_ii / τ`.
The Newton moment sums factor across the tensor-product velocity grid in two and three dimensions. The
update of block `b` evaluates the Maxwellian component by component ([`equilibrium_component`](@ref)).
The implicit stage uses `f = (f* + λ M) / (1 + λ)` (`τ = 0` projects onto `M`), and the explicit evaluation
uses `(M − f) / τ`. The block and `SVector` runs agree to round-off. A particle with non-physical moments
or a failed equilibrium fit is left untouched (zero source).
"""
struct BGKBlockRelaxation{B <: BGKBlocks} <: AbstractImplicitBlockSource
    blocks::B
end

"The explicit form of the block collision term, see [`BGKBlockRelaxation`](@ref)."
struct ExplicitBGKBlockRelaxation{B <: BGKBlocks} <: AbstractExplicitBlockSource
    blocks::B
end

const _BGKBlockCollision = Union{BGKBlockRelaxation, ExplicitBGKBlockRelaxation}
# (the kernel form of the stepper, `kernel_tables`: with the equation's)
Adapt.adapt_structure(to, st::BGKBlockRelaxation) = BGKBlockRelaxation(Adapt.adapt(to, st.blocks))
Adapt.adapt_structure(to, st::ExplicitBGKBlockRelaxation) = ExplicitBGKBlockRelaxation(Adapt.adapt(to, st.blocks))

# The collision term of a block run (see `bgk_sources`), with its parameter arrays on the run's storage
_gas(bk::BGKBlocks) = bk.eq
_collision_term(bk::BGKBlocks, ::Val{true}, storage) = BlockSourceTerm(BGKBlockRelaxation(bk); storage = storage)
_collision_term(bk::BGKBlocks, ::Val{false}, storage) = BlockSourceTerm(ExplicitBGKBlockRelaxation(bk); storage = storage)

# The reduced parameters of a particle: α of the Maxwellian, τ, λ = dt_coeff / τ, and whether the state is physical
struct BGKBlockParams{P, T}
    alpha::SVector{P, T}
    tau::T
    lambda::T
    ok::Bool
end

HyperCloudCore.reduction_type(st::_BGKBlockCollision) = _bgk_params_type(st.blocks)
_bgk_params_type(::BGKBlocks{D, W, T}) where {D, W, T} = BGKBlockParams{D + 2, T}

# The parameters from the moments of the particle (HyperCloudCore sums the equation's `block_moments` over the blocks, on a
# state split over devices over every part's blocks and then over the parts)
@inline function HyperCloudCore.finalize_reduction(st::_BGKBlockCollision, U::SVector{P, T}, dt_coeff, p, pg, t) where {P, T}
    eq = st.blocks.eq
    α, ok = _block_equilibrium_parameters(eq, U)
    τ  = ok ? relaxation_time(eq, U) : one(T)
    return BGKBlockParams(α, τ, T(dt_coeff) / τ, ok)
end

struct _TensorEquilibrium{D, T}
    center::Space{D, T}
end

@inline _tensor_newton_eq(eq::BGKEquation) = _grid_view(eq, (axis = eq.grid.axis, axis_weights = eq.grid.axis_weights))

# The tensor product needs only five 1-D moments per axis. The products below use normalized moments,
# so that the mass appears once in each entry of the gradient and Hessian.
@inline function _axis_equilibrium_moments(nodes, weights, center::T, a::T, b::T, c::T) where {T}
    s = zero(SVector{5, T})
    @inbounds for k in eachindex(nodes)
        v = center + nodes[k]
        q = T(0.5) * v^2
        g = weights[k] * exp(a + b * v + c * q)
        s += SVector(g, v * g, q * g, v * (q * g), q * (q * g))
    end
    return s
end

@inline function (system::_TensorEquilibrium{D, T})(eq::_GridView{D, M, T}, α::SVector{P, T}) where {D, M, T, P}
    # θ, c and the normalisation as for the sums over all nodes: zero without a Chu reduction, where the energy
    # multiplier may be non-negative (on a finite grid every 1-D sum is finite then too)
    θ, c, lognorm = _chu_parameters(eq, α[P])
    a = (α[1] + lognorm) / T(D)
    axes = ntuple(Val(D)) do d
        @inline
        _axis_equilibrium_moments(eq.grid.axis, eq.grid.axis_weights, system.center[d], a, α[d + 1], α[P])
    end
    ρ = prod(map(@inline(s -> s[1]), axes))
    means = map(@inline(s -> s / s[1]), axes)
    energy = sum(map(@inline(s -> s[3]), means)) + c * θ
    μ = SVector{P, T}(one(T), map(@inline(s -> s[2]), means)..., energy)
    # Mixed moments of different axes factor. Add the within-axis covariances and the independent
    # variance of the internal energy (zero without a Chu reduction).
    vq = sum(map(@inline(s -> s[5] - s[3]^2), means)) + c * θ^2
    cov = SMatrix{P, P, T}(ntuple(Val(P * P)) do k
        @inline
        i, j = (k - 1) % P + 1, (k - 1) ÷ P + 1
        if i == 1 || j == 1
            zero(T)
        elseif i == P && j == P
            vq
        elseif i == P || j == P
            s = means[min(i, j) - 1]
            s[4] - s[2] * s[3]
        elseif i == j
            s = means[i - 1]
            T(2) * s[3] - s[2]^2
        else
            zero(T)
        end
    end)
    return ρ * μ, ρ * (μ * μ' + cov)
end

@inline function _block_equilibrium_parameters(eq::BGKEquation{D, M, T, NV1, NV, R, G}, U) where {D, M, T, NV1, NV, R, G}
    (D == 1 || G === Nothing) && return equilibrium_parameters(eq, U)
    v = _tensor_newton_eq(eq)
    # The same iteration, line search and acceptance as `equilibrium_parameters` (positive energy multiplier without
    # a Chu reduction, `ok` for a residual within 64 eps), on the factored sums.
    α, residual, physical = _fit_equilibrium(v, U, Val(true), _TensorEquilibrium(eq.center))
    physical && _moment_fit_ok(residual) && return α, true
    # Badly scaled axis factors can underflow or overflow separately. Keep the original iteration and its best
    # iterate (with its `ok`) when the factored fit cannot match the target.
    return equilibrium_parameters(eq, U)
end

@inline function HyperCloudCore.block_implicit_solve(st::BGKBlockRelaxation, f::State{W, T}, b::Int, prm::BGKBlockParams,
                                                     dt_coeff, p, pg, t) where {W, T}
    prm.ok || return f
    return _relax(f, _equilibrium_block(st.blocks, prm.alpha, b), prm.lambda)
end

@inline function HyperCloudCore.block_source(st::_BGKBlockCollision, f::State{W, T}, b::Int, prm::BGKBlockParams, p, pg, t) where {W, T}
    prm.ok || return zero(f)
    M = _equilibrium_block(st.blocks, prm.alpha, b)
    return (M - f) / prm.tau
end
