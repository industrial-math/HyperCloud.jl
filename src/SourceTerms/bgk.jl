export BGKRelaxation, ExplicitBGKRelaxation

# =========================================================================
# BGK COLLISION TERM
# =========================================================================
"""
    BGKRelaxation(eq::BGKEquation) <: AbstractImplicitSourceTerm
    ExplicitBGKRelaxation(eq::BGKEquation) <: AbstractExplicitSourceTerm

The BGK collision term `S(f) = (M[f] - f) / τ` with the conservative discrete Maxwellian `M[f]` of
[`equilibrium`](@ref) and `τ` from the equation's [`RelaxationTimeModel`](@ref), treated implicitly
(IMEX tableaus) or explicitly (explicit RK tableaus, only stable for `Δt ≲ τ`).

The implicit stage equation `f = f* + Δt a_ii S(f)` is solved in closed form: the collision conserves
the moments, so `M[f] = M[f*]` and `τ(f) = τ(f*)`, and `f = (f* + λ M[f*]) / (1 + λ)` with
`λ = Δt a_ii / τ`. This is exact for any stiffness (`τ → 0` projects onto the equilibrium, and `τ = 0`,
i.e. `λ = Inf`, returns `M[f*]`), which makes the IMEX scheme asymptotic preserving towards the Euler
equations. The explicit form divides by `τ`, so `bgk_sources` rejects `τ = 0` for explicit tableaus. A non-physical particle state
(`ρ ≤ 0` or `θ ≤ 0`) is left untouched (zero source).
"""
struct BGKRelaxation{E <: BGKEquation} <: AbstractImplicitSourceTerm
    eq::E
end

"The explicit form of the BGK collision term, see [`BGKRelaxation`](@ref)."
struct ExplicitBGKRelaxation{E <: BGKEquation} <: AbstractExplicitSourceTerm
    eq::E
end

const _BGKCollision = Union{BGKRelaxation, ExplicitBGKRelaxation}

@inline function evaluate_source(st::_BGKCollision, f::State{M, T}, p_idx::Int, pg, t::Real) where {M, T}
    U = moments(st.eq, f)
    f_eq, ok = equilibrium(st.eq, U)
    ok || return zero(f)
    # τ = 0 gives ±Inf/NaN here. The IMEX steppers only evaluate it at stages with a_ii = 0, and in the shipped
    # tableaus it never enters the update there: IMEX_Euler_Tableau and IMEX_ARS233_Tableau (config keys :IMEXEuler,
    # :ARS233) have a zero first column and b[1] = 0; IMEX_ARS222_Tableau, IMEX_PRSSP3_Tableau and IMEX_SSP2332_Tableau
    # (:ARS222, :PRSSP3, :SSP332) have no
    # such stage. A tableau that used it would turn the run into NaN
    # (loudly) rather than silently drop the collision.
    return (f_eq - f) / relaxation_time(st.eq, U)
end

@inline function implicit_solve(st::BGKRelaxation, f::State{M, T}, dt_coeff::Real, p_idx::Int, pg, t::Real) where {M, T}
    U = moments(st.eq, f)
    f_eq, ok = equilibrium(st.eq, U)
    ok || return f
    return _relax(f, f_eq, T(dt_coeff) / relaxation_time(st.eq, U))
end

# The implicit stage of the collision, `(f + λ M) / (1 + λ)` with `λ = Δt a_ii / τ` (the single state and the blocks)
@inline function _relax(f::State{K, T}, M::State{K, T}, λ::T) where {K, T}
    isinf(λ) && return M                    # τ = 0: projection onto the equilibrium (Inf / Inf otherwise)
    return (f + λ * M) / (one(T) + λ)
end

"""
    bgk_sources(eq, tableau::IMEXButcherTableau; storage = Array) -> (explicit, implicit)

The source tuples of a BGK run, for the single gas ([`BGKEquation`](@ref)), the mixture ([`BGKMixture`](@ref)) and
their block forms ([`BGKBlocks`](@ref), [`MixtureBlocks`](@ref)): the collision term implicit for an IMEX tableau
([`BGKRelaxation`](@ref), [`MixtureRelaxation`](@ref), [`BGKBlockRelaxation`](@ref), [`MixtureBlockRelaxation`](@ref)),
explicit for a purely explicit one (their `Explicit…` forms), and none in the collisionless limit
(`ConstantRelaxationTime(Inf)`; for a mixture every `λ_sr = 0`, or `ε = κ = Inf`). A block source comes wrapped in a
`BlockSourceTerm` with its parameter arrays on `storage` (the point forms have none). A zero relaxation time of the
single gas (`τ = 0`, or a zero viscosity) needs an IMEX tableau: the explicit collision term `(M[f] - f) / τ` is then
undefined, so it throws an `ArgumentError`.
"""
function bgk_sources(eq, tableau::IMEXButcherTableau; storage::Type = Array)
    gas = _gas(eq)
    _is_collisionless(gas) && return (), ()
    all(iszero, tableau.a) || return (), (_collision_term(eq, Val(true), storage),)
    _is_zero_relaxation(gas) && throw(ArgumentError(
        "BGK: the relaxation time is zero, which the explicit collision term (M[f] - f) / τ cannot handle; " *
        "use an IMEX time stepper (e.g. :ARS222) for τ = 0"))
    return (_collision_term(eq, Val(false), storage),), ()
end

# The gas an equation relaxes (the point form of a block form), and its collision term (`Val(true)`: the implicit one).
# The block forms define theirs in bgk_blocks.jl and bgk_mixture_blocks.jl, the mixture in bgk_mixture.jl
_gas(eq::DiscreteVelocityEquation) = eq
_is_zero_relaxation(eq::BGKEquation) = _is_zero_relaxation(eq.relaxation)
_collision_term(eq::BGKEquation, ::Val{true}, storage) = BGKRelaxation(eq)
_collision_term(eq::BGKEquation, ::Val{false}, storage) = ExplicitBGKRelaxation(eq)

# =========================================================================
# INITIAL CONDITIONS
# =========================================================================

"""
    set_initial_conditions!(pg::ParticleGrid, eq::BGKEquation, IC::InitialCondition)

For the BGK equation `IC` gives the macroscopic state `(ρ, ρu..., E)` (the conservative Euler variables
of [`euler_limit`](@ref)); every particle starts in the conservative discrete Maxwellian of that state.
If a state requires a non-negative energy multiplier or the fitted moments differ from `U` by more than `√ε`
(relative to ρ, ρ(|u| + √θ) and E), it warns once with the number of affected particles. For a large moment error the run then starts from a different
macroscopic state (and in the unresolved cold case the collision may not conserve it). (`equilibrium` itself runs
in kernels and stops silently at the closest equilibrium.)
"""
function set_initial_conditions!(pg::ParticleGrid, eq::BGKEquation{D, M, T}, IC::InitialCondition) where {D, M, T}
    n_bad, worst = Ref(0), Ref(zero(T))
    set_states!(pg) do pos
        U = IC(pos)
        length(U) == D + 2 || error("BGK initial conditions give the macroscopic state (ρ, ρu..., E) of length $(D + 2), got $(length(U))")
        Uv = SVector{D + 2, T}(U)
        α, ok = equilibrium_parameters(eq, Uv)
        ok || error("initial state $U at $pos is not admissible for the BGK equation (ρ > 0, θ > 0)")
        f = _equilibrium_state(eq, α)
        r = _representation_error(eq, Uv, moments(eq, f))
        (r > sqrt(eps(T)) || !_negative_energy_multiplier(α)) && (n_bad[] += 1; worst[] = max(worst[], r))
        f
    end
    n_bad[] > 0 && @warn "BGK initial state: the velocity grid cannot represent the macroscopic state of $(n_bad[]) " *
                         "particle(s) (relative moment error up to $(worst[])); enlarge `vmax` or refine the velocity grid"
    return nothing
end
