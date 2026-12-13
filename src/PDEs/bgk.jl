export BGKEquation, RelaxationTimeModel, ConstantRelaxationTime, ViscosityRelaxationTime
export velocity_grid, num_velocities, velocity_node, moments, equilibrium, relaxation_time, euler_limit
export equilibrium_parameters, equilibrium_component

# =========================================================================
# RELAXATION TIME MODELS
# =========================================================================

"""
    RelaxationTimeModel

Relaxation time `τ(ρ, θ)` of the BGK collision operator `(M[f] - f) / τ`, evaluated from the
macroscopic density `ρ` and temperature `θ = p / ρ` of a particle. Subtypes implement
`relaxation_time(model, ρ, θ)`; it runs inside kernels.
"""
abstract type RelaxationTimeModel end

"""
    ConstantRelaxationTime(tau)

Constant relaxation time `τ ≥ 0` (the Knudsen number of the non-dimensional BGK equation). `τ = Inf` is the
collisionless (free transport) limit: the runners drop the collision term and `analytic_closure` returns
the exact solution of the discrete-velocity model. `τ = 0` projects onto the equilibrium in every implicit
stage (IMEX tableaus only); `BGKEquation` rejects `τ < 0`.
"""
struct ConstantRelaxationTime{T} <: RelaxationTimeModel
    tau::T
end

"""
    ViscosityRelaxationTime(mu_ref, omega)

`τ = μ(θ) / p` with the power-law viscosity `μ = mu_ref θ^ω` (the Chapman–Enskog viscosity of the BGK
model is `τ p`), i.e. `τ = mu_ref θ^(ω - 1) / ρ`. `ω = 1/2` are hard spheres, `ω = 1` Maxwell molecules.
"""
struct ViscosityRelaxationTime{T} <: RelaxationTimeModel
    mu_ref::T
    omega::T
end

"""
    relaxation_time(model::RelaxationTimeModel, ρ, θ)
    relaxation_time(eq::BGKEquation, U::State)

Relaxation time of the BGK collision term for density `ρ` and temperature `θ`, or for the macroscopic
state `U = (ρ, ρu..., E)` of the equation.
"""
@inline relaxation_time(m::ConstantRelaxationTime, ρ, θ) = m.tau
@inline relaxation_time(m::ViscosityRelaxationTime{T}, ρ, θ) where {T} = m.mu_ref * θ^(m.omega - one(T)) / ρ

_is_collisionless(m::ConstantRelaxationTime) = isinf(m.tau)
_is_collisionless(::RelaxationTimeModel) = false

_is_zero_relaxation(m::ConstantRelaxationTime) = iszero(m.tau)
_is_zero_relaxation(m::ViscosityRelaxationTime) = iszero(m.mu_ref)
_is_zero_relaxation(::RelaxationTimeModel) = false

# τ < 0 (or NaN) has no meaning; τ = 0 is the Euler limit (implicit collision only), τ = Inf collisionless.
_check_relaxation(m::ConstantRelaxationTime) = m.tau >= 0 ||
    throw(ArgumentError("BGK: the relaxation time τ must be ≥ 0 (Inf is collisionless), got τ = $(m.tau)"))
_check_relaxation(m::ViscosityRelaxationTime) = m.mu_ref >= 0 ||
    throw(ArgumentError("BGK: the reference viscosity must be ≥ 0, got mu_ref = $(m.mu_ref)"))
_check_relaxation(::RelaxationTimeModel) = true

_convert_relaxation(::Type{T}, m::ConstantRelaxationTime) where {T} = ConstantRelaxationTime{T}(T(m.tau))
_convert_relaxation(::Type{T}, m::ViscosityRelaxationTime) where {T} = ViscosityRelaxationTime{T}(T(m.mu_ref), T(m.omega))
_convert_relaxation(::Type, m::RelaxationTimeModel) = m

# =========================================================================
# VELOCITY GRIDS
# =========================================================================

"""
    velocity_grid(kind::Symbol, Nv::Int, vmax::Real, ::Type{T} = Float64) -> (nodes, weights)

One-dimensional velocity nodes and quadrature weights (`SVector{Nv, T}` each) of a discrete-velocity
model; the BGK equation uses their tensor product in every spatial direction.

- `:uniform`: midpoint rule on `[-vmax, vmax]`, `v_j = -vmax + (j - 1/2) Δv`, weights `Δv = 2 vmax / Nv`.
  Spectrally accurate for Maxwellians that decay inside the interval; the robust choice for strongly
  non-equilibrium flows.
- `:gauss_hermite`: Gauss–Hermite nodes scaled so that the outermost node is `±vmax`, with the weights
  `w_j e^{x_j^2}` that integrate `f` itself. Exact for polynomials times the Gaussian of that scale, so
  near-equilibrium flows need far fewer nodes (the conservative equilibrium keeps the moments exact
  either way). Weights come from the Christoffel function of the Hermite functions (stable for large `Nv`).
"""
function velocity_grid(kind::Symbol, Nv::Int, vmax::Real, ::Type{T} = Float64) where {T}
    Nv >= 2 || throw(ArgumentError("a velocity grid needs at least 2 nodes, got Nv = $Nv"))
    vmax > 0 || throw(ArgumentError("vmax must be positive, got $vmax"))
    V = Float64(vmax)
    if kind === :uniform
        dv = 2V / Nv
        nodes = [-V + (j - 0.5) * dv for j in 1:Nv]
        weights = fill(dv, Nv)
    elseif kind === :gauss_hermite
        x = eigvals(SymTridiagonal(zeros(Nv), [sqrt(j / 2) for j in 1:(Nv - 1)]))
        # Restore the exact reflection symmetry of the quadrature after the eigensolve.
        x = (x - reverse(x)) / 2
        # w_j e^{x_j^2} = 1 / Σ_k φ_k(x_j)^2 with the orthonormal Hermite functions φ_k (no over- or underflow)
        W = map(x) do xj
            φ_prev, φ = 0.0, π^(-0.25) * exp(-xj^2 / 2)
            s = φ^2
            for k in 1:(Nv - 1)
                φ_prev, φ = φ, sqrt(2 / k) * xj * φ - sqrt((k - 1) / k) * φ_prev
                s += φ^2
            end
            1 / s
        end
        scale = V / maximum(abs, x)
        nodes = scale .* x
        weights = scale .* W
    else
        throw(ArgumentError("unknown velocity grid :$kind (use :uniform or :gauss_hermite)"))
    end
    return SVector{Nv, T}(T.(nodes)), SVector{Nv, T}(T.(weights))
end

# =========================================================================
# THE EQUATION
# =========================================================================

"""
    DiscreteVelocityEquation{D, M, T} <: HyperbolicPDE{D, M, T}

Kinetic equations whose particle state is a distribution sampled at discrete velocities, with the diagonal
transport `∂_t f_k + v_k·∇f_k = …` ([`BGKEquation`](@ref), [`BGKMixture`](@ref)). A subtype provides the
velocity of every state component along an axis (`_component_speeds(eq, Val(d))`), `moments`,
`is_admissible`, `fluid_velocity` and `max_eigenvalue`; HyperCloudCore's `transport_speeds` (the per-velocity upwind
dissipation of its numerical fluxes, static and in the moving frames) is shared, and the flux `v_{k,d} f_k` is Core's
default for an equation with transport speeds.
"""
abstract type DiscreteVelocityEquation{D, M, T} <: HyperbolicPDE{D, M, T} end

"""
    BGKEquation{D, M, T, NV1, NV, R} <: HyperbolicPDE{D, M, T}
    BGKEquation(::Val{D}, nodes, weights, gamma, relaxation; center = 0)

Discrete-velocity model of the BGK equation `∂_t f + v·∇f = (M[f] - f) / τ` in `D` space dimensions. The
velocity space is the tensor product of the strictly increasing 1-D `nodes` (with quadrature `weights`, see
[`velocity_grid`](@ref)) in every direction, shifted by `center`: `NV = NV1^D` discrete velocities.

The state of a particle is the vector of distribution values at the nodes, so the number of equations is
the number of velocities. Degrees of freedom beyond the `D` resolved velocity directions (the remaining
velocity directions of a 3-D gas and internal ones, `K = 2 / (γ - 1) - D` in total) are carried by a
second distribution `h` (a Chu reduction, `h = ∫ |ξ|²/2 f dξ` over the unresolved directions): for
`K = 0` (`γ = (D + 2) / D`) the state is `f` (`M = NV`), otherwise `(f, h)` (`M = 2 NV`). Any `γ` thus
needs only a `D`-dimensional velocity grid.

The macroscopic state is `U = (ρ, ρu..., E) = Σ_k w_k (1, v_k, |v_k|²/2) f_k + (0, 0, h_k)` (see
[`moments`](@ref)), the conservative variables of the Euler equations with the same `γ`
([`euler_limit`](@ref)), which the BGK solution approaches for `τ → 0`. The collision term relaxes
towards the conservative discrete Maxwellian of [`equilibrium`](@ref) (source terms `BGKRelaxation`,
`ExplicitBGKRelaxation`) with the relaxation time of `relaxation` (a [`RelaxationTimeModel`](@ref)).

The transport is linear and diagonal (velocity `k` moves with `v_k`): the flux is `v_{k,d} f_k`, the
Rusanov and Upwind fluxes reduce to exact upwinding per velocity (dissipation `|v_{k,d}|` instead of the
largest speed for every component), and `max_eigenvalue` is the largest node speed. The equation object
is a small bits type (nodes, weights, center, `K`, `γ`, the relaxation model); node indices are resolved
at compile time. The kernels of a block stepper get the equation with its velocity grid as arrays on the stepper's
storage (HyperCloudCore's `kernel_tables`: the velocity and weight of every node, read with the run-time index of a
block's component; a run-time index into the `SVector`s of the equation, an argument of the kernel, copied all
arguments of a GPU kernel to local memory); the values are the same.
"""
struct BGKEquation{D, M, T, NV1, NV, R <: RelaxationTimeModel, G} <: DiscreteVelocityEquation{D, M, T}
    nodes::SVector{NV1, T}
    weights::SVector{NV1, T}
    center::SVector{D, T}
    max_speed::SVector{D, T}
    K::T
    gamma::T
    relaxation::R
    grid::G           # kernel tables for (v_k..., w_k), 1-D nodes and 1-D weights, or `nothing` on the host equation
end

function BGKEquation(::Val{D}, nodes::SVector{NV1, T}, weights::SVector{NV1, T}, gamma::Real,
                     relaxation::RelaxationTimeModel; center = ntuple(_ -> 0, D)) where {D, NV1, T}
    all(i -> nodes[i - 1] < nodes[i], 2:NV1) || throw(ArgumentError("BGKEquation: nodes must be strictly increasing"))
    (isfinite(gamma) && gamma > 1) || throw(ArgumentError(
        "γ = $gamma: BGK needs 1 < γ ≤ (D + 2) / D = $((D + 2) / D) (γ = 1 would be infinitely many internal degrees of freedom)"))
    K = 2 / (Float64(gamma) - 1) - D
    gamma_max = (D + 2) / D
    (abs(K) <= 1e-8 || (gamma isa AbstractFloat && gamma == oftype(gamma, gamma_max))) && (K = 0.0)
    K >= 0 || throw(ArgumentError("γ = $gamma is too large for D = $D (BGK needs γ ≤ (D + 2) / D = $((D + 2) / D))"))
    NV = NV1^D
    M  = iszero(K) ? NV : 2NV
    c  = SVector{D, T}(ntuple(d -> T(center[d]), Val(D)))
    smax = SVector{D, T}(ntuple(d -> maximum(abs, c[d] .+ nodes), Val(D)))
    rel = _convert_relaxation(T, relaxation)
    _check_relaxation(rel)
    return BGKEquation{D, M, T, NV1, NV, typeof(rel), Nothing}(nodes, weights, c, smax, T(K), T((D + K + 2) / (D + K)), rel, nothing)
end

# The equation with the grid `g` (`nothing`: the equation of the host)
_with_grid(eq::BGKEquation{D, M, T, NV1, NV, R}, g) where {D, M, T, NV1, NV, R} =
    BGKEquation{D, M, T, NV1, NV, R, typeof(g)}(eq.nodes, eq.weights, eq.center, eq.max_speed, eq.K, eq.gamma, eq.relaxation, g)

# The kernel form for a stepper with arrays of type `AT` (HyperCloudCore's `kernel_tables`): the velocity and the weight
# of every node, `(v..., w)` as `velocity_node` gives them, and the 1-D nodes, as arrays of type `AT`. Every other `Adapt`
# target moves the arrays it holds (a kernel view, a device copy).
function Adapt.adapt_structure(::KernelTables{AT}, eq::BGKEquation{D, M, T, NV1, NV}) where {AT, D, M, T, NV1, NV}
    host = _with_grid(eq, nothing)
    rows = [SVector{D + 1, T}(velocity_node(host, k)[1]..., velocity_node(host, k)[2]) for k in 1:NV]
    return _with_grid(eq, (nodes = Adapt.adapt(AT, rows), axis = Adapt.adapt(AT, collect(eq.nodes)),
                           axis_weights = Adapt.adapt(AT, collect(eq.weights))))
end
Adapt.adapt_structure(to, eq::BGKEquation) = _with_grid(eq, Adapt.adapt(to, eq.grid))

"""
    num_velocities(eq::BGKEquation) -> Int

Number of discrete velocities `NV = NV1^D` (the number of equations is `NV`, or `2 NV` with internal
degrees of freedom).
"""
num_velocities(::BGKEquation{D, M, T, NV1, NV}) where {D, M, T, NV1, NV} = NV

_is_collisionless(eq::BGKEquation) = _is_collisionless(eq.relaxation)

@inline _has_h(::BGKEquation{D, M, T, NV1, NV}) where {D, M, T, NV1, NV} = M != NV

# What the Newton solve of the conservative Maxwellian reads of the kernel form of an equation: `K` and its grid tables.
# `_fit_equilibrium` is a call the GPU compiler keeps (it is large, and inlined into a kernel that calls it several
# times it costs registers there), and a call that gets the equation gets a pointer into the kernel arguments, which then
# are all copied to local memory; this small value is built in the kernel instead. The host form solves on the equation.
struct _GridView{D, M, T, NV1, NV, G}
    K::T
    grid::G
end
const _NewtonEq{D, M, T, NV1, NV} = Union{BGKEquation{D, M, T, NV1, NV}, _GridView{D, M, T, NV1, NV}}
@inline _newton_eq(eq::BGKEquation{D, M, T, NV1, NV, R, Nothing}) where {D, M, T, NV1, NV, R} = eq
@inline _newton_eq(eq::BGKEquation{D, M, T, NV1, NV, R, G}) where {D, M, T, NV1, NV, R, G} =
    _grid_view(eq, (nodes = eq.grid.nodes,))
@inline _grid_view(eq::BGKEquation{D, M, T, NV1, NV}, grid::G) where {D, M, T, NV1, NV, G} =
    _GridView{D, M, T, NV1, NV, G}(eq.K, grid)
@inline _has_h(::_GridView{D, M, T, NV1, NV}) where {D, M, T, NV1, NV} = M != NV
@inline velocity_node(g::_GridView, k::Int) = _velocity_node(g.grid, g, k)

# 1-D node index along `d` of state component `k` (the `h` components share the nodes of `f`), the first
# axis running fastest.
_node_index(NV1::Int, NV::Int, k::Int, d::Int) = ((k - 1) % NV) ÷ NV1^(d - 1) % NV1 + 1

# The node indices of all components as a compile-time constant (a literal tuple): the index arithmetic
# never runs in the kernels, a runtime `k` is a table load and a constant one folds away.
@generated function _node_table(::BGKEquation{D, M, T, NV1, NV}) where {D, M, T, NV1, NV}
    table = ntuple(k -> ntuple(d -> _node_index(NV1, NV, k, d), D), M)
    return :($table)
end
@inline _node_index(eq::BGKEquation, k::Int, d::Int) = @inbounds _node_table(eq)[k][d]

# `op(…op(op(init, 1), 2)…, N)`: the loop `for j in 1:N; acc = op(acc, j); end` unrolled, in the same order (the same
# round-off). For the loops over the components of a block (`N = W`) in kernel code: in a loop `U[j]` is a run-time index
# into a static vector, which puts the vector into local memory on a GPU; unrolled, every index is a constant.
@generated function _unrolled_fold(op::F, init, ::Val{N}) where {F, N}
    ex = :init
    for j in 1:N
        ex = :(op($ex, $j))
    end
    return Expr(:block, Expr(:meta, :inline), ex)
end

@inline _velocity_component(eq::BGKEquation, k::Int, d::Int) = _velocity_component(eq.grid, eq, k, d)
@inline _velocity_component(::Nothing, eq::BGKEquation, k::Int, d::Int) = @inbounds eq.center[d] + eq.nodes[_node_index(eq, k, d)]
@inline _velocity_component(g, eq::BGKEquation, k::Int, d::Int) = @inbounds g.nodes[_grid_row(eq, k)][d]
# The row of the grid of component `k` (the `h` components share the nodes of `f`)
@inline _grid_row(::_NewtonEq{D, M, T, NV1, NV}, k::Int) where {D, M, T, NV1, NV} = k > NV ? k - NV : k
# The 1-D nodes (sorted) as the kernels read them with a run-time index
@inline _grid_axis(eq::BGKEquation) = _grid_axis(eq.grid, eq)
@inline _grid_axis(::Nothing, eq::BGKEquation) = eq.nodes
@inline _grid_axis(g, eq::BGKEquation) = g.axis
# Entry `i` of a short static vector (the axes) for a run-time `i`, as a chain of selects: a run-time index into a vector of
# the equation would copy the kernel's arguments to local memory on a GPU
@inline _entry(v::SVector{N}, i::Int) where {N} = _unrolled_fold(@inline((x, j) -> ifelse(i == j, (@inbounds v[j]), x)), (@inbounds v[1]), Val(N))

"""
    velocity_node(eq::BGKEquation, k::Int) -> (v::Space{D, T}, w::T)

Velocity and quadrature weight of state component `k` (components `NV + 1 … 2 NV` of `h` share the
nodes of `f`).
"""
@inline velocity_node(eq::BGKEquation, k::Int) = _velocity_node(eq.grid, eq, k)
@inline function _velocity_node(::Nothing, eq::BGKEquation{D, M, T}, k::Int) where {D, M, T}
    v = Space{D, T}(ntuple(@inline(d -> _velocity_component(eq, k, d)), Val(D)))
    w = prod(ntuple(@inline(d -> (@inbounds eq.weights[_node_index(eq, k, d)])), Val(D)))
    return v, w
end
@inline function _velocity_node(g, eq::_NewtonEq{D, M, T}, k::Int) where {D, M, T}
    e = @inbounds g.nodes[_grid_row(eq, k)]
    return Space{D, T}(ntuple(@inline(d -> (@inbounds e[d])), Val(D))), (@inbounds e[D + 1])
end

# Velocities of all state components along axis `d`, unrolled with literal node indices.
@generated function _component_speeds(eq::BGKEquation{D, M, T, NV1, NV}, ::Val{d}) where {D, M, T, NV1, NV, d}
    terms = [:(eq.center[$d] + eq.nodes[$(_node_index(NV1, NV, k, d))]) for k in 1:M]
    return :(@inbounds State{$M, $T}(($(terms...),)))
end

# =========================================================================
# MOMENTS AND EQUILIBRIUM
# =========================================================================

"""
    moments(eq::BGKEquation, f::State) -> State{D + 2}

Macroscopic conservative state `(ρ, ρu..., E)` of the distribution `f` by quadrature over the velocity
grid (`E` includes the energy `Σ w_k h_k` of the unresolved degrees of freedom).
"""
@inline function moments(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}) where {D, M, T, NV1, NV}
    m = zero(SVector{D + 2, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(eq, k)
        fk = f[k]
        e  = T(0.5) * sum(abs2, v) * fk
        _has_h(eq) && (e += f[k + NV])
        m += w * SVector{D + 2, T}(fk, (fk * v)..., e)
    end
    return m
end

# Density, velocity and temperature θ = p / ρ of a macroscopic state.
@inline function _primitives(eq::_NewtonEq{D, M, T}, U::SVector{P, T}) where {D, M, T, P}
    ρ = U[1]
    u = Space{D, T}(ntuple(@inline(d -> U[1 + d]), Val(D))) / ρ
    θ = T(2) * (U[P] - T(0.5) * ρ * sum(abs2, u)) / ((T(D) + eq.K) * ρ)
    return ρ, u, θ
end

@inline function relaxation_time(eq::BGKEquation{D, M, T}, U::SVector{P, T}) where {D, M, T, P}
    ρ, _, θ = _primitives(eq, U)
    return T(relaxation_time(eq.relaxation, ρ, θ))
end

# The conservative discrete Maxwellian is f_k = exp(α·ψ_k) (2π θ̂)^(K/2), h_k = (K/2) θ̂ f_k with
# ψ_k = (1, v_k, |v_k|²/2) and θ̂ = -1/α_E when K > 0. Only Chu reduction needs α_E < 0 for the integral.
# The moments are the gradient of the convex dual potential
# Φ(α) = Σ_k w_k exp(α·ψ_k) (2π θ̂)^(K/2), so the Newton matrix (the Hessian of Φ) is symmetric positive
# definite. Returns the moments m(α) and the Hessian J(α).
@inline function _chu_parameters(eq::_NewtonEq, αE::T) where {T}
    _has_h(eq) || return zero(T), zero(T), zero(T)
    θh = -one(T) / αE
    c = T(0.5) * eq.K
    return θh, c, c * log(T(2π) * θh)
end

@inline function _equilibrium_system(eq::_NewtonEq{D, M, T, NV1, NV}, α::SVector{P, T}) where {D, M, T, NV1, NV, P}
    θh, c, lognorm = _chu_parameters(eq, α[P])
    S0 = zero(T)
    S1 = zero(SVector{P, T})
    S2 = zero(SMatrix{P, P, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(eq, k)
        ψ  = SVector{P, T}(one(T), v..., T(0.5) * sum(abs2, v))
        G  = w * exp(foldl(+, α .* ψ) + lognorm)   # in basis order, as `_equilibrium_value` (no SIMD reassociation)
        S0 += G
        S1 += G * ψ
        S2 += G * (ψ * ψ')
    end
    _has_h(eq) || return S1, S2
    eP = SVector{P, T}(ntuple(@inline(i -> i == P ? one(T) : zero(T)), Val(P)))
    m  = S1 + (c * θh * S0) * eP
    J  = S2 + (c * θh) * (S1 * eP' + eP * S1') + ((c^2 + c) * θh^2 * S0) * (eP * eP')
    return m, J
end

# The moments of the Maxwellian with the parameters `α` as the collision emits it: the sums of `_equilibrium_system`
# (the same terms in the same order, so the moments its residual measures) without the Hessian.
@inline function _equilibrium_moments(eq::_NewtonEq{D, M, T, NV1, NV}, α::SVector{P, T}) where {D, M, T, NV1, NV, P}
    θh, c, lognorm = _chu_parameters(eq, α[P])
    S0 = zero(T)
    S1 = zero(SVector{P, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(eq, k)
        ψ  = SVector{P, T}(one(T), v..., T(0.5) * sum(abs2, v))
        G  = w * exp(foldl(+, α .* ψ) + lognorm)
        S0 += G
        S1 += G * ψ
    end
    _has_h(eq) || return S1
    eP = SVector{P, T}(ntuple(@inline(i -> i == P ? one(T) : zero(T)), Val(P)))
    return S1 + (c * θh * S0) * eP
end

# Cholesky solve of a small SPD system without allocation (kernel safe); `false` if not positive definite. Unrolled for
# the size `P` (the moment systems: P ≤ 5, the species systems of a mixture: P = L): the operations of the column-wise
# loops in their order, on scalars. (The loops indexed the factor with run-time indices: on a GPU a frame of ~1 kB of
# local memory in the non-inlined Newton solve, `_fit_equilibrium`, of every kernel that runs it.)
@generated function _spd_solve(A::SMatrix{P, P, T}, b::SVector{P, T}) where {P, T}
    l(i, j) = Symbol(:l_, i, :_, j)
    y(i) = Symbol(:y_, i)
    x(i) = Symbol(:x_, i)
    ex = Expr[]
    for j in 1:P                                   # the factor L, column by column
        push!(ex, :(s = @inbounds A[$j, $j]))
        for k in 1:(j - 1)
            push!(ex, :(s -= $(l(j, k))^2))
        end
        push!(ex, :(s > zero(T) || return b, false))
        push!(ex, :($(l(j, j)) = sqrt(s)))
        for i in (j + 1):P
            push!(ex, :(t = @inbounds A[$i, $j]))
            for k in 1:(j - 1)
                push!(ex, :(t -= $(l(i, k)) * $(l(j, k))))
            end
            push!(ex, :($(l(i, j)) = t / $(l(j, j))))
        end
    end
    for i in 1:P                                   # L y = b
        push!(ex, :(t = @inbounds b[$i]))
        for k in 1:(i - 1)
            push!(ex, :(t -= $(l(i, k)) * $(y(k))))
        end
        push!(ex, :($(y(i)) = t / $(l(i, i))))
    end
    for i in P:-1:1                                # L' x = y
        push!(ex, :(t = $(y(i))))
        for k in (i + 1):P
            push!(ex, :(t -= $(l(k, i)) * $(x(k))))
        end
        push!(ex, :($(x(i)) = t / $(l(i, i))))
    end
    return quote
        @inline
        $(ex...)
        return SVector{P, T}($([x(i) for i in 1:P]...)), true
    end
end

# Moment residual relative to the natural scale of each component (mass ρ, momentum ρ(|u| + √θ), energy E).
@inline function _scaled_residual(r::SVector{P, T}, scale::SVector{P, T}) where {P, T}
    return maximum(abs.(r) ./ scale)
end

# The scales of `_scaled_residual` for the target `U` with the primitives `ρ, u, θ`
@inline function _residual_scale(::_NewtonEq{D}, U::SVector{P, T}, ρ::T, u, θ::T) where {D, P, T}
    vscale = sqrt(sum(abs2, u)) + sqrt(θ)
    return SVector{P, T}(ρ, ntuple(@inline(_ -> ρ * vscale), Val(D))..., U[P])
end

const _BGK_NEWTON_ITERATIONS = 12
const _BGK_LINE_SEARCH_STEPS = 6

"""
    equilibrium(eq::BGKEquation, U::State{D + 2}) -> (f_eq::State{M}, ok::Bool)

Conservative discrete Maxwellian of the macroscopic state `U = (ρ, ρu..., E)`: the discrete entropic
equilibrium `f_k = exp(α·ψ_k)` (Mieussens), whose discrete moments reproduce `U` to round-off on the
velocity grid, so the collision term conserves mass, momentum and energy exactly. `α` is found by a
damped Newton iteration on the convex dual problem, started from the continuous Maxwellian (on a grid
that resolves the Maxwellian that start is already accurate to the quadrature error, so one or two
iterations suffice). With internal degrees of freedom `h_k = (K/2) θ̂ f_k`.

`ok` means the returned moments match `U` to round-off. If the iteration falls short, it returns the best
iterate it reached with `ok = false`. For a non-physical `U` (non-finite, `ρ ≤ 0` or `θ ≤ 0`), it returns
a zero state with `ok = false`. On finite grids without internal modes, a successful moment fit can have
a non-negative energy multiplier `α_E`. Collisions use that fit to conserve the moments. For initial-condition
and wall checks, a grid represents a Maxwellian only with a negative energy multiplier and adequate moment
accuracy. Allocation free, runs inside kernels. [`equilibrium_parameters`](@ref) gives `α` alone and
[`equilibrium_component`](@ref) one component from it (the block pipeline never builds the whole state).
"""
function equilibrium(eq::BGKEquation{D, M, T}, U::SVector{P, T}) where {D, M, T, P}
    α, residual, physical = _fit_equilibrium(_newton_eq(eq), U, Val(true))
    physical || return zero(State{M, T}), false
    return _equilibrium_state(eq, α), _moment_fit_ok(residual)
end

# Collisions and walls need the moments of a successful fit before using its state.
@inline function _equilibrium(eq::BGKEquation{D, M, T}, U::SVector, allow_nonnegative::Val = Val(true)) where {D, M, T}
    α, ok = _equilibrium_parameters(_newton_eq(eq), U, allow_nonnegative)
    ok || return zero(State{M, T}), false
    return _equilibrium_state(eq, α), true
end

"""
    equilibrium_parameters(eq::BGKEquation, U::State{D + 2}) -> (α::SVector{D + 2}, ok::Bool)

The exponential parameters `α` of the conservative discrete Maxwellian `f_k = exp(α·ψ_k)` of
[`equilibrium`](@ref), including its best iterate on a failed fit, without building the state.
"""
@inline equilibrium_parameters(eq::BGKEquation, U::SVector) = _equilibrium_parameters(_newton_eq(eq), U, Val(true))
@inline function _equilibrium_parameters(eq::_NewtonEq, U::SVector, allow_nonnegative::Val)
    α, residual, physical = _fit_equilibrium(eq, U, allow_nonnegative)
    return α, physical && _moment_fit_ok(residual)
end

# The Newton tolerance is 16 eps; allow a small margin for the round-off floor.
@inline _moment_fit_ok(residual::T) where {T} = residual <= T(64) * eps(T)

# `system(eq, α)` gives the moments and the Hessian at `α`: `_equilibrium_system` (the sums over all nodes), or the
# factored sums over the tensor grid of the block collision (`_TensorEquilibrium`).
function _fit_equilibrium(eq::_NewtonEq{D, M, T, NV1, NV}, U::SVector{P, T}, ::Val{AllowNonnegative},
                          system::F = _equilibrium_system) where {D, M, T, NV1, NV, P, AllowNonnegative, F}
    ρ, u, θ = _primitives(eq, U)
    (isfinite(ρ) && isfinite(θ) && all(isfinite, u) && ρ > zero(T) && θ > zero(T)) ||
        return zero(SVector{P, T}), T(Inf), false

    # Start: the continuous Maxwellian ρ (2πθ)^(-(D+K)/2) exp(-|v - u|²/(2θ)) in the exponential form
    α = SVector{P, T}(log(ρ) - T(0.5) * (T(D) + eq.K) * log(T(2π) * θ) - T(0.5) * sum(abs2, u) / θ,
                      (u / θ)..., -one(T) / θ)
    scale  = _residual_scale(eq, U, ρ, u, θ)
    tol    = T(16) * eps(T)

    m, J = system(eq, α)
    res  = _scaled_residual(m - U, scale)
    for _ in 1:_BGK_NEWTON_ITERATIONS
        res <= tol && break
        Δ, spd = _spd_solve(J, m - U)
        spd || break
        step = one(T)
        accepted = false
        for _ in 1:_BGK_LINE_SEARCH_STEPS
            αn = α - step * Δ
            if all(isfinite, αn) && ((AllowNonnegative && !_has_h(eq)) || αn[P] < zero(T))
                mn, Jn = system(eq, αn)
                resn = _scaled_residual(mn - U, scale)
                if resn < res
                    α, m, J, res = αn, mn, Jn, resn
                    accepted = true
                    break
                end
            end
            step *= T(0.5)
        end
        accepted || break        # round-off floor (or an unrepresentable state): keep the best iterate
    end
    return α, res, true
end

@inline function _equilibrium_state(eq::BGKEquation{D, M, T, NV1, NV}, α::SVector{P, T}) where {D, M, T, NV1, NV, P}
    θh, c, lognorm = _chu_parameters(eq, α[P])
    return State{M, T}(ntuple(@inline(k -> _equilibrium_value(eq, α, k, θh, c, lognorm)), Val(M)))
end

"""
    equilibrium_component(eq::BGKEquation, α::SVector{D + 2}, k::Int) -> T

Component `k` of the discrete Maxwellian with the parameters `α` of [`equilibrium_parameters`](@ref)
(`exp(α·ψ_k)` for `k ≤ NV`, the internal-energy part `(K/2) θ̂ exp(α·ψ_k)` of the Chu reduction beyond).
The terms of the exponent are added in basis order, independent of how particles and blocks are batched.
"""
@inline function equilibrium_component(eq::BGKEquation{D, M, T}, α::SVector{P, T}, k::Int) where {D, M, T, P}
    θh, c, lognorm = _chu_parameters(eq, α[P])
    return _equilibrium_value(eq, α, k, θh, c, lognorm)
end

# `W` components of the Maxwellian with the parameters `α`, from the component `off + 1` of the species' state on (a block
# of the block forms, `off = 0` and `W = M` the whole state)
@inline _maxwellian_block(sp::BGKEquation, α, off::Int, ::Val{W}) where {W} =
    State{W, eltype(α)}(ntuple(@inline(j -> equilibrium_component(sp, α, off + j)), Val(W)))

@inline _negative_energy_multiplier(α) = last(α) < zero(eltype(α))

@inline function _equilibrium_value(eq::BGKEquation{D, M, T, NV1, NV}, α::SVector{P, T}, k::Int, θh::T, c::T, lognorm::T) where {D, M, T, NV1, NV, P}
    v, _ = velocity_node(eq, k)
    ψ = SVector{P, T}(one(T), v..., T(0.5) * sum(abs2, v))
    # StaticArrays' SIMD dot can reassociate the terms differently in the caller's and workers' loops.
    G = exp(foldl(+, α .* ψ) + lognorm)
    return k > NV ? c * θh * G : G
end

"""
    euler_limit(eq::BGKEquation) -> EulerEquation

The compressible Euler equations (conservative variables) with the ratio of specific heats of the BGK
model, which its moments approach for `τ → 0`: the reference for small relaxation times.
"""
euler_limit(eq::BGKEquation{D, M, T}) where {D, M, T} = EulerEquation(Val(D), T, eq.gamma)

# =========================================================================
# HYPERCLOUDCORE API
# =========================================================================

# (the flux `v_{k,d} f_k` is HyperCloudCore's default for an equation with `transport_speeds`, see below)
# The wave speed bound in a frame moving at `shift`: the largest relative node speed (HyperCloudCore's hook; at `shift = 0`
# the largest node speed `max_speed[d]`, the same number). Core's default from the transport speeds is the same maximum
# over all `M` components; this one looks at the two outermost nodes.
@inline max_eigenvalue(eq::BGKEquation{D, M, T}, U::State, d::Int, shift::Real) where {D, M, T} = _max_relative_speed(eq, d, T(shift))

"Admissible BGK state (MOOD PAD): finite, with positive density and temperature (individual `f_k` may dip below zero)."
@inline function is_admissible(eq::BGKEquation{D, M, T}, U::State{M, T}) where {D, M, T}
    all(isfinite, U) || return false
    ρ, _, θ = _primitives(eq, moments(eq, U))
    return ρ > zero(T) && θ > zero(T)
end

@inline fluid_velocity(eq::BGKEquation{D, M, T}, U::State{M, T}) where {D, M, T} = _primitives(eq, moments(eq, U))[2]

# Admissible macroscopic state `(ρ, ρu..., E)` (the PAD of the block forms, which reduce the moments): finite, with positive
# density and temperature
@inline function _admissible_moments(eq::BGKEquation{D, M, T}, U::SVector) where {D, M, T}
    all(isfinite, U) || return false
    ρ, _, θ = _primitives(eq, U)
    return ρ > zero(T) && θ > zero(T)
end

# The hooks of HyperCloudCore's entropy criteria and of `ShockOnly` for the standard form (one state per particle): the
# entropy and the sensor of the moments, i.e. of the Euler limit. The moments are linear in the distribution, so those
# of the gradient of the distribution are the gradient of the moments.
"""
    specific_entropy(eq::BGKEquation, f) -> T

`log(p / ρ^γ)` of the moments of the distribution `f` ([`euler_limit`](@ref)): the entropy whose minimum principle
holds in the Euler limit `τ → 0` (with a finite relaxation time heat conduction can lower it locally). For
`:MOOD_criterion => :SMIN` on the standard form; the block form has no state of a particle to take it from.
"""
@inline HyperCloudCore.specific_entropy(eq::BGKEquation{D, M, T}, f::State{M, T}) where {D, M, T} =
    HyperCloudCore.specific_entropy(euler_limit(eq), moments(eq, f))
"""
    entropy_density(eq::BGKEquation, f) -> T

`−ρ log(p / ((γ − 1) ρ^γ))` of the moments of the distribution `f`: the entropy of eMOOD's indicator for the Euler
limit (see the method of `EulerEquation`), not the kinetic entropy `∫ f log f`. For `:MOOD_criterion => :SPROD` on the
standard form.
"""
@inline HyperCloudCore.entropy_density(eq::BGKEquation{D, M, T}, f::State{M, T}) where {D, M, T} =
    HyperCloudCore.entropy_density(euler_limit(eq), moments(eq, f))
"`(div u, Σ_d |∂_d p| / p)` of the moments of the distribution `f` with the gradient `G` (see the method of `EulerEquation`)."
@inline HyperCloudCore.shock_sensor(eq::BGKEquation{D, M, T}, f::State{M, T}, G) where {D, M, T} =
    HyperCloudCore.shock_sensor(euler_limit(eq), moments(eq, f), ntuple(@inline(d -> moments(eq, @inbounds(G[d]))), Val(D)))

# The transport is linear and diagonal: HyperCloudCore's `transport_speeds` hook (the velocities of all components along
# `d`). With it Core's `RusanovFlux` (and `UpwindFlux`, `AlignedRusanovFlux`) is the exact upwind flux of every velocity,
# dissipation |v_{k,d}| per component instead of the largest node speed for all of them (which smears the slow velocities
# and dominates the error near equilibrium); in the moving frames the relative |v_{k,d} − w_d| (`ALEFrame`: the particle's
# velocity, `LagrangianFrame`: `w(U) = α u(U)` of the mean interface state; the generic frame dissipated every velocity
# with the largest relative speed, v_max + |w| ≈ 7 on the Sod, which smeared the contact on Lagrangian particles: width
# 0.135 against 0.036 on the static cloud at N = 800 with EPD2, study/bgk-lagrangian-contact of the simulations); and the
# wave speed bound, `max_eigenvalue(eq, U, d, shift)`, is the exact largest relative node speed (see above).
@inline HyperCloudCore.transport_speeds(eq::DiscreteVelocityEquation, d::Int) = _speeds_along(eq, d)
@generated function _speeds_along(eq::DiscreteVelocityEquation{D}, d::Int) where {D}
    ex = :(_component_speeds(eq, Val($D)))
    for dd in (D - 1):-1:1
        ex = :(d == $dd ? _component_speeds(eq, Val($dd)) : $ex)
    end
    return Expr(:block, Expr(:meta, :inline), ex)
end

# The largest relative node speed along `d` in a frame moving at `shift` (the bound of the standard and the block forms,
# over all velocities): the nodes are sorted (`velocity_grid`), so it is at one of the outermost two
@inline _max_relative_speed(eq::BGKEquation{D, M, T}, d::Int, shift::T) where {D, M, T} =
    @inbounds max(abs(_entry(eq.center, d) + eq.nodes[1] - shift), abs(_entry(eq.center, d) + eq.nodes[end] - shift))

# =========================================================================
# ANALYTIC CLOSURE (collisionless limit)
# =========================================================================

"""
    analytic_closure(eq::BGKEquation, ic::InitialCondition, geom::GeometricDomain)

For the collisionless model (`ConstantRelaxationTime(Inf)`) the exact solution of the discrete-velocity
equation: every velocity is transported, `f_k(x, t) = f_k^0(x - v_k t)` with the equilibrium initial data
of `ic` (wrapped on periodic axes), and the closure returns its moments `(ρ, ρu..., E)` like the BGK
runner. Finite relaxation times have no closed-form solution (warns, returns `nothing`); compare with the
Euler limit `analytic_closure(euler_limit(eq), ic, geom)` for small `τ` instead.
"""
function analytic_closure(eq::BGKEquation{D, M, T, NV1, NV}, ic::InitialCondition, geom::GeometricDomain) where {D, M, T, NV1, NV}
    if !_is_collisionless(eq.relaxation)
        @warn "No Analytical Solution implemented for the BGK equation with a finite relaxation time; " *
              "compare with analytic_closure(euler_limit(eq), ic, geom) for small τ."
        return nothing
    end
    mins, maxs, is_per = geom.mins, geom.maxs, geom.is_periodic

    return function exact_free_transport(st::SVector)
        t   = T(st[end])
        pos = Space{D, T}(ntuple(d -> T(st[d]), Val(D)))
        U   = zero(SVector{D + 2, T})
        for k in 1:NV
            v, w = velocity_node(eq, k)
            x0 = pos - v * t
            x0 = Space{D, T}(ntuple(Val(D)) do d
                is_per[d] ? T(mins[d] + mod(x0[d] - mins[d], maxs[d] - mins[d])) : x0[d]
            end)
            α, _, physical = _fit_equilibrium(_newton_eq(eq), SVector{D + 2, T}(ic(x0)), Val(true))
            physical || error("initial state at $x0 is not admissible for the BGK equation")
            f0 = _equilibrium_state(eq, α)
            e = T(0.5) * sum(abs2, v) * f0[k]
            _has_h(eq) && (e += f0[k + NV])
            U += w * SVector{D + 2, T}(f0[k], (f0[k] * v)..., e)
        end
        return U
    end
end
