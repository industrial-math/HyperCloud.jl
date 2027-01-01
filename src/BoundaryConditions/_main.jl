export SlipWall, DiffuseWall, slip_wall, diffuse_wall

# =========================================================================
# WALL OPERATORS for HyperCloudCore's MirrorBC
# =========================================================================
#
# `MirrorBC(op; degree, bounded)` evaluates the interior solution at a ghost particle's mirror point behind the
# wall and stores `op(eq, U, wall::WallPoint)`. The operators below turn that mirrored state into the ghost state
# of a physical wall: `wall.normal` is the outward unit normal (into the solid), `wall.velocity` the wall's
# velocity there (zero for a static wall, the piece's velocity for a `Moving` one). They are bits types and run
# inside the kernel.

# -------------------------------------------------------------------------
# Slip wall: reflection of the velocity relative to the wall (Euler), specular reflection (BGK)
# -------------------------------------------------------------------------
"""
    SlipWall()

Operator of a reflecting (slip, adiabatic) wall for [`MirrorBC`](@extref HyperCloudCore HyperCloudCore.MirrorBC):
[`slip_wall`](@ref) builds the condition.

- **Euler:** the normal velocity relative to the wall is reflected, `u' ⋅ n = 2 w ⋅ n - u ⋅ n` with the wall
  velocity `w` (zero for a static wall), so the normal velocity at the wall equals the wall's. At a flat, static or
  uniformly moving wall that is all (density, pressure and tangential velocity are mirrored evenly). At an
  accelerating, rotating or curved wall the even mirror (`∂p/∂n = 0`) is first order; the ghost's pressure then takes
  the normal momentum of the fluid along the wall, `p' = p + 2 d ∂p/∂n` with the ghost's wall distance `d` and
  `∂p/∂n = -ρ (n ⋅ a + 2 n ⋅ Ω (u - w) - u_t ⋅ H u_t)` (the `WallPoint`'s acceleration `a`, spin `Ω` and
  curvature `H`, `u_t` the tangential velocity relative to the wall), extrapolated log-linearly (always positive;
  the exponent `2 d ∂p/∂n / p` bounded to ±1/2), its density follows isentropically and its tangential velocity that
  of a flow along the curved wall that is irrotational in the lab frame, `u_t' = u_t - 2 d (H u_t - P_t(Ωᵀ n))`
  relative to the wall (Dadone & Grossman's curvature-corrected symmetry, Galilean invariant; the measurements are on
  the [Verification](@ref "Walls and moving boundaries: measurements") page). The tangential correction is bounded by half the
  relative tangential speed, like the pressure exponent.
- **BGK:** specular reflection of the distribution, `f'(v) = f(v - 2 ((v - w) ⋅ n) n)`. Exact on the tensor
  velocity grid when the reflection maps the grid onto itself: a wall normal along an axis whose normal wall
  velocity equals the grid centre on that axis (`:PDE_vcenter`; a static wall on a grid centred at 0), where the
  node index is flipped. Normals within the finite-difference accuracy of an axis also use this flip.
  Otherwise (oblique or curved walls, moving walls, a shifted grid) the reflected velocity
  is not a node: the reflection is split into the discrete equilibrium of the reflected macroscopic state
  (density and internal energy kept, velocity reflected as for Euler), which is exact, and the non-equilibrium
  rest of the distribution, interpolated (multilinearly on the tensor grid) at the reflected velocities. The
  components leaving the wall are then scaled so that the net mass flux through the wall vanishes, as for
  [`DiffuseWall`](@ref). A gas at rest next to a curved wall is reflected exactly, a drifting equilibrium at an
  oblique wall up to the zero-flux scaling (2e-4 to 2e-3 in the moments, shrinking with the velocity grid); the
  interpolated non-equilibrium part is clipped at zero (it made the ghost negative for strongly non-equilibrium
  gases, -10 % of max f for two beams at an oblique wall), so the reflection stays non-negative.
"""
struct SlipWall end

@inline function (::SlipWall)(eq::EulerEquation{D, M, T}, U::State{M, T}, wall::WallPoint{D, T}) where {D, M, T}
    V  = cons2prim(eq, U)
    ρ, p = V[1], V[M]
    u  = Space{D, T}(ntuple(@inline(d -> V[1 + d]), Val(D)))
    n  = wall.normal
    ur = u - wall.velocity                       # relative to the wall
    un = sum(ur .* n)
    ut = ur - un * n
    d, H, Ω = wall.distance, wall.hessian, wall.spin
    # Normal momentum of the fluid along the wall: acceleration and rotation of the wall, and its curvature
    dpdn = -ρ * (sum(wall.acceleration .* n) + 2 * sum(n .* (Ω * ur)) - sum(ut .* (H * ut)))
    # Tangential velocity of a flow that is irrotational in the lab frame, relative to the wall (Galilean invariant):
    # ∂u_t/∂n = -H (u - w)_t + P_t(Ωᵀ n), P_t the projection onto the tangent plane (Dadone & Grossman's
    # curvature-corrected symmetry for a moving wall; in vector form, so 3-D flows oblique to the principal directions
    # are covered). For a disc spinning in a gas at rest both corrections vanish.
    ωn  = Ω' * n
    dut = -2d * (H * ut - (ωn - sum(ωn .* n) * n))
    # bounded like the pressure: at most half the relative tangential speed (a wall of radius below 2d reversed the
    # ghost's tangential velocity, a convex one amplified it without limit; zero for the spinning disc, untouched)
    qd, qt = sum(abs2, dut), sum(abs2, ut)
    qd > qt / 4 && (dut = dut * sqrt(qt / (4qd)))
    (iszero(dpdn) && iszero(dut)) && return prim2cons(eq, State{M, T}(ρ, (u - (2 * un) * n)..., p))   # flat, static, uniform motion
    # Log-linear pressure (second order like p + 2d ∂p/∂n, always positive), the exponent bounded to ±1/2: beyond that
    # the linearisation is meaningless (behind a cylinder in Mach 2 flow the linear form reached the old 1 % clamp
    # and the run lost positivity); the density follows isentropically
    p2 = p * exp(clamp(2d * dpdn / p, -T(0.5), T(0.5)))
    ρ2 = ρ * (p2 / p)^(1 / eq.gamma)
    return prim2cons(eq, State{M, T}(ρ2, (wall.velocity + ut + dut - un * n)..., p2))
end

# The axis of a normal, with slack for rotations and the central-difference boundary_normal fallback.
# With a step of cbrt(eps(T)), its error away from edges is a few cbrt(eps(T))^2.
@inline function _axis_of(n::Space{D, T}) where {D, T}
    len = sqrt(sum(abs2, n))
    isfinite(len) && len > zero(T) || return 0
    tol = (4 * cbrt(eps(T))^2) * len
    ax = _unrolled_fold(0, Val(D)) do ax, d
        @inline
        abs(n[d]) <= tol && return ax
        return iszero(ax) ? d : -1
    end
    return max(ax, 0)
end

@inline function _node_flip(eq::BGKEquation, n::Space, w::Space)
    ax = _axis_of(n)
    return ax, ax > 0 && _entry(eq.center, ax) == _entry(w, ax)
end

# Component whose velocity is that of `k` with the node index along axis `d` flipped (symmetric node sets)
# The stride `NV1^(d − 1)` of the node index along axis `d` in the component index, for a run-time `d` (a select among
# constants: the power is a call the GPU compiler keeps)
@inline _axis_stride(::BGKEquation{D, M, T, NV1}, d::Int) where {D, M, T, NV1} = _entry(SVector{D, Int}(ntuple(@inline(a -> NV1^(a - 1)), Val(D))), d)
@inline function _flipped_index(eq::BGKEquation{D, M, T, NV1, NV}, k::Int, d::Int) where {D, M, T, NV1, NV}
    idx  = _node_index(eq, k, d)
    return k + (NV1 + 1 - 2 * idx) * _axis_stride(eq, d)
end

# The mass fluxes through a wall (normal `n` into the wall, moving at `w`) on the grid of `eq`: the incident flux `Φin` of
# `fin(k)` over the velocities that hit the wall ((v − w) ⋅ n > 0) and the emitted (negative) flux `Φout` of `fout(k)` over the
# others; an emission scaled by `_returning` returns what comes in (zero net mass flux)
@inline function _flux_balance(fin::FI, fout::FO, eq::BGKEquation{D, M, T, NV1, NV}, w::Space{D, T}, n::Space{D, T}) where {FI, FO, D, M, T, NV1, NV}
    Φin, Φout = zero(T), zero(T)
    @inbounds for k in 1:NV
        v, wk = velocity_node(eq, k)
        c = sum((v - w) .* n)
        if c > zero(T)
            Φin += wk * c * fin(k)
        else
            Φout += wk * c * fout(k)
        end
    end
    return Φin, Φout
end
@inline _returning((Φin, Φout)::Tuple{T, T}, default::T) where {T} = Φout < zero(T) ? max(Φin, zero(T)) / (-Φout) : default

# Bracketing node index `i` (nodes[i] ≤ x ≤ nodes[i+1], clamped to the grid) and the linear weight of node i + 1
@inline function _bracket(nodes::AbstractVector{T}, x::T) where {T}
    NV1 = length(nodes)
    i = 1
    @inbounds while i < NV1 - 1 && nodes[i + 1] < x
        i += 1
    end
    @inbounds t = clamp((x - nodes[i]) / (nodes[i + 1] - nodes[i]), zero(T), one(T))
    return i, t
end

# f (block starting at `off`: 0 for f, NV for h) interpolated multilinearly at the velocity `v` on the tensor grid
@inline function _interp_f(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}, v::Space{D, T}, off::Int) where {D, M, T, NV1, NV}
    br = ntuple(@inline(d -> _bracket(_grid_axis(eq), v[d] - eq.center[d])), Val(D))
    acc = zero(T)
    @inbounds for corner in 0:(2^D - 1)
        k, wt = 1, one(T)
        for d in 1:D
            hi = (corner >> (d - 1)) & 1 == 1
            i, t = br[d]
            k  += (hi ? i : i - 1) * _axis_stride(eq, d)
            wt *= hi ? t : one(T) - t
        end
        acc += wt * f[off + k]
    end
    return acc
end

# The moments of the mirrored distribution with its mean velocity reflected in the wall frame.
@inline function _reflected_moments(U::SVector{P, T}, w::Space{D, T}, n::Space{D, T}) where {P, D, T}
    ρ  = U[1]
    u  = Space{D, T}(ntuple(@inline(d -> U[1 + d]), Val(D))) / ρ
    ur = u - (2 * sum((u - w) .* n)) * n
    return SVector{D + 2, T}(ρ, (ρ * ur)..., U[D + 2] + T(0.5) * ρ * (sum(abs2, ur) - sum(abs2, u)))
end

@inline function _specular(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}, n::Space{D, T}, w::Space{D, T}) where {D, M, T, NV1, NV}
    ax, flip = _node_flip(eq, n, w)
    # Along the selected axis the reflection v_ax -> 2 w_ax - v_ax maps the (symmetric) grid onto itself if
    # the grid is centred at the wall's normal velocity (it used to be taken for any static wall, which reflected
    # about the grid centre: with :PDE_vcenter != 0 the wall was penetrable)
    if flip
        return State{M, T}(ntuple(@inline(k -> (@inbounds f[_flipped_index(eq, k, ax)])), Val(M)))
    end
    # Otherwise the components leaving the wall ((v - w)⋅n < 0) take the reflection of f at their reflected velocity:
    # the discrete equilibrium of the reflected macroscopic state (density and internal energy kept, velocity
    # reflected relative to the wall) plus the non-equilibrium part of f interpolated (multilinearly) at the reflected
    # velocity, then scaled so that the mass flux through the wall vanishes. The equilibrium part is reflected
    # exactly, so a gas in equilibrium (at rest next to a curved wall, or drifting) is reflected into the correct
    # equilibrium; the nearest node, used before, lost or gained mass (a gas at rest next to a disc drifted by 9 % in
    # t = 0.1). If a discrete equilibrium does not exist, the whole of f is interpolated.
    U  = moments(eq, f)
    Ur = _reflected_moments(U, w, n)
    Mf, ok1 = _equilibrium(eq, U, Val(false))
    Mr, ok2 = _equilibrium(eq, Ur, Val(false))
    use_eq  = ok1 && ok2
    neq = use_eq ? f - Mf : f
    raw = State{M, T}(ntuple(Val(M)) do k
        kk = k > NV ? k - NV : k
        v, _ = velocity_node(eq, kk)
        c = sum((v - w) .* n)
        max(zero(T), (use_eq ? (@inbounds Mr[k]) : zero(T)) + _interp_f(eq, neq, v - (2c) * n, k > NV ? NV : 0))
    end)
    # Mass flux through the wall: incident part of the interior (mirrored) state, emitted part of the reflection
    s = _returning(_flux_balance(@inline(k -> @inbounds f[k]), @inline(k -> @inbounds raw[k]), eq, w, n), one(T))
    return State{M, T}(ntuple(Val(M)) do k
        kk = k > NV ? k - NV : k
        v, _ = velocity_node(eq, kk)
        @inbounds sum((v - w) .* n) < zero(T) ? s * raw[k] : raw[k]
    end)
end

@inline (::SlipWall)(eq::BGKEquation{D, M, T}, f::State{M, T}, wall::WallPoint{D, T}) where {D, M, T} =
    _specular(eq, f, wall.normal, wall.velocity)

# -------------------------------------------------------------------------
# Diffuse (Maxwell) wall for the BGK model
# -------------------------------------------------------------------------
# Retain the velocity slot and type parameters of existing walls. The type of
# a concrete boundary dictionary is part of its serialized run identity.
struct _PrescribedWallVelocity{F}
    field::F
end

# (`_MirrorOnlyChosen`: mirror-only by an explicit `conservative = :mirror_only`, the same wall as `_MirrorOnly`, which
# `:Wall_conservation => :auto`/`:strict` leaves untouched; appended, so the stored values of the others stay)
@enum _DiffuseWallPolicy _MirrorOnly _Pairwise _MirrorHandback _MirrorOnlyChosen
_closes_pairs(policy::_DiffuseWallPolicy) = policy === _Pairwise || policy === _MirrorHandback

"""
    DiffuseWall(temperature; velocity = nothing, velocity_field = nothing, accommodation = 1, conservative = false)

Operator of a diffusely reflecting wall at the temperature `θ_w = p / ρ` for the BGK model (`:gas`: at the temperature
of the gas at the wall, see below), for
[`MirrorBC`](@extref HyperCloudCore HyperCloudCore.MirrorBC) ([`diffuse_wall`](@ref) builds the condition). The
components of the ghost state whose velocity points out of the wall into the fluid (relative to the wall,
`(v - w) ⋅ n < 0`) are the discrete Maxwellian at the wall temperature and velocity, with the density that
makes the mass flux through the wall vanish: the incident flux **of the interior distribution at the wall point**
returns (the fit of the mirror image evaluated at the wall, `uses_wall_state`); the components pointing into the
wall keep the mirrored interior values. Balanced at the ghost's mirror point instead, the returning density differed
from ghost to ghost by the depth of its mirror point, which doubled the scheme's mass flux through the wall out of
equilibrium (see [Verification](@ref "Walls and moving boundaries: measurements")). What remains is the first-order mismatch between the ghost's
balance point and the depth of its interior partners in the per-velocity upwind flux; the specular wall, an exact
node flip, conserves to the scheme's order. The wall velocity `w` is the piece's
velocity from the `WallPoint` plus `velocity` (a tangential sliding velocity, e.g. the plates of a Couette
flow; a tuple of length `D`). Alternatively pass `velocity_field`, a pure, kernel-compilable isbits callable
taking a world-coordinate `Space{D,T}` and returning a finite real `D`-vector. It is sampled at the ghost's
wall point and projected onto the tangent plane. A field requires a static boundary tag. Conservative walls
with fields require a prescribed wall temperature and exclude `:Flux_shared_wall_tags`.

With an `accommodation` coefficient `α < 1` (Maxwell's model) the emitted
distribution is `α` times the diffuse one plus `1 - α` times the specular reflection of [`SlipWall`](@ref).
At `α = 0` the diffuse operator still takes the incident components directly from the mirrored state, while
`SlipWall` reflects the whole state. The resulting ghost states and mass errors can differ.

Isothermal: a wall at the gas temperature reflects an equilibrium gas at rest into itself exactly (the discrete
flux balance is exact on the symmetric velocity grid), a colder or hotter wall drives a thermal boundary layer.
Internal degrees of freedom (`h`) are emitted at the wall temperature as well.

`DiffuseWall(:gas)` is a wall without a temperature of its own: every point of it emits at the temperature of the gas
there, that of the interior distribution at the wall point (for a mixture the thermodynamic temperature of the
mixture, `n_dof n k_B T = 2 (E − ρ |U|² / 2)`, the same for every species). It can exchange heat with a
non-equilibrium gas even when the net mass flux is zero. This option is used for bodies whose surface temperature
is taken from the surrounding gas. If a local Maxwellian fit fails, the ghost uses the mirrored state and
a conservative wall face has no diffuse emission at that point.

`conservative = true` makes every pair of an interior particle with a ghost of the wall a wall face of its own
(HyperCloudCore's `WallFaces`): the ghost's side of the pair is the wall's Maxwellian with the density that returns
what the particle sends through this pair, and the pair defects of the interior pairs next to the wall are handed back
through the wall's emission. A ghost carries one state, the mirror image across its face, while the flux through a pair
has the pair's own direction and weight: next to a corner a ghost is also the neighbour of particles on another face's
side, and through such pairs the gas leaks (most of the mass a vessel with corners gains or loses with the ghost
states). The ghost states still enter the gradients and the stencils of the limiter and of MOOD. Use it with volumes
that are a quadrature up to the wall, `:Grid_volumes => :mls`: with the default Shepard volumes what is conserved is
not the mass. For walls with full accommodation, at rest or moving (`Moving` pieces, free bodies: the pair is then closed
in the frame of the wall and carries the flux of its motion), with a temperature of their own or `:gas`.

The per-pair closure can underpredict shear at a tangentially sliding wall, including a constant-velocity lid.
For single-gas BGK with a fixed-temperature wall, `conservative = :mirror_handback` retains
mirror transport and returns each stage's mass residual through the physical entering half.
This option requires HyperCloudCore's `wall_closure_mode` hook. `conservative = :mirror_only` is the mirror-only wall
of `false`, chosen explicitly: the run key `:Wall_conservation` (`:auto`, `:strict`) closes the walls left at the default
and keeps this one.
See [Which wall closure?](@ref) and [Known limitation: tangential flow along pair-closed walls](@ref) for measurements.

On fixed 2-D or 3-D boxes, the experimental run parameter `:Flux_shared_wall_tags => (3, 4)` shares one emission
density per particle, face and species on the selected faces. Use a fixed wall temperature, full accommodation
and velocity tangential to the face, for example `velocity = (0.1, 0.0)` on tag 4. Accepted groups close the
normal mass flux before local hand-back. Local return can perturb a matching state on jittered clouds.
"""
struct DiffuseWall{T, V}
    temperature::T                 # NaN: the temperature of the gas at the wall point
    velocity::V
    accommodation::T
    conservative::Bool
    policy::_DiffuseWallPolicy

    function DiffuseWall{T, V}(temperature, velocity, accommodation, conservative, policy::_DiffuseWallPolicy) where {T, V}
        enabled = convert(Bool, conservative)
        enabled == _closes_pairs(policy) ||
            throw(ArgumentError("DiffuseWall: conservative must agree with the wall closure policy"))
        if policy === _MirrorHandback && !isdefined(HyperCloudCore, :wall_closure_mode)
            throw(ArgumentError("DiffuseWall: conservative = :mirror_handback requires HyperCloudCore with wall_closure_mode"))
        end
        return new{T, V}(temperature, velocity, accommodation, enabled, policy)
    end
end
DiffuseWall{T, V}(temperature, velocity, accommodation) where {T, V} =
    DiffuseWall{T, V}(temperature, velocity, accommodation, false)

function DiffuseWall{T, V}(temperature, velocity, accommodation, conservative) where {T, V}
    enabled = convert(Bool, conservative)
    return DiffuseWall{T, V}(temperature, velocity, accommodation, enabled, _diffuse_wall_policy(enabled))
end
DiffuseWall(temperature::T, velocity::V, accommodation::T, conservative::Bool) where {T, V} =
    DiffuseWall{T, V}(temperature, velocity, accommodation, conservative)
DiffuseWall(temperature::T, velocity::V, accommodation::T, conservative::Bool, policy::_DiffuseWallPolicy) where {T, V} =
    DiffuseWall{T, V}(temperature, velocity, accommodation, conservative, policy)

_diffuse_wall_policy(conservative::Bool) = conservative ? _Pairwise : _MirrorOnly
function _diffuse_wall_policy(conservative::Symbol)
    conservative === :mirror_handback && return _MirrorHandback
    conservative === :mirror_only && return _MirrorOnlyChosen
    throw(ArgumentError("diffuse_wall: unknown conservative mode $(repr(conservative)); use false, true, :mirror_handback or :mirror_only"))
end

function DiffuseWall(temperature::Real; velocity = nothing, velocity_field = nothing, accommodation::Real = 1, conservative::Union{Bool, Symbol} = false)
    temperature > 0 || throw(ArgumentError("DiffuseWall: the wall temperature must be positive (`:gas` for the temperature of the gas)"))
    T = float(typeof(temperature))
    return _diffuse_wall(T(temperature), velocity, velocity_field, accommodation, conservative)
end
function DiffuseWall(temperature::Symbol; velocity = nothing, velocity_field = nothing, accommodation::Real = 1, conservative::Union{Bool, Symbol} = false)
    temperature === :gas || throw(ArgumentError("DiffuseWall: the temperature is a positive number or `:gas`, got $(repr(temperature))"))
    velocity_field !== nothing && conservative === true &&
        throw(ArgumentError("a conservative diffuse wall with a velocity field needs a prescribed wall temperature"))
    return _diffuse_wall(NaN, velocity, velocity_field, accommodation, conservative)
end

function _diffuse_wall(temperature::T, velocity, field, accommodation, conservative) where {T}
    0 <= accommodation <= 1 || throw(ArgumentError("DiffuseWall: the accommodation coefficient must be in [0, 1]"))
    velocity !== nothing && field !== nothing &&
        throw(ArgumentError("DiffuseWall: velocity and velocity_field are mutually exclusive"))
    isbits(field) || throw(ArgumentError("DiffuseWall: velocity_field must be an isbits callable"))
    vel = field === nothing ? (velocity === nothing ? nothing : SVector{length(velocity), T}(velocity...)) :
          _PrescribedWallVelocity(field)
    policy = _diffuse_wall_policy(conservative)
    return DiffuseWall(temperature, vel, T(accommodation), _closes_pairs(policy), policy)
end

# The kernel form of a diffuse wall (HyperCloudCore's `kernel_tables`: the operator the kernels of a run get, the plain
# `DiffuseWall` on the host): its temperature, sliding velocity and accommodation, with whether it is fully diffuse in
# the type. The kernels of a fully diffuse wall (`FULL = true`, accommodation 1: most walls) contain no specular share,
# no reflection off the velocity grid and no parameters of it. The partial form (`FULL = false`) in the block pipeline
# selects reflected components with static indices on a GPU and reuses the Newton call site across the fits of each species.
# `HOST_FIELD` selects the compiler workaround for a prescribed field on host storage.
struct _DiffuseKernel{FULL, T, V, HOST_FIELD}
    temperature::T
    velocity::V
    accommodation::T
end
const _FullDiffuse = _DiffuseKernel{true}
const _PartialDiffuse = _DiffuseKernel{false}
# (the operator in either form: the methods of the wall are written for both)
const _AnyDiffuse = Union{DiffuseWall, _DiffuseKernel}
Adapt.adapt_structure(::KernelTables{AT}, wd::DiffuseWall{T, V}) where {AT, T, V} =
    _DiffuseKernel{wd.accommodation == 1, T, V, AT === Array && V <: _PrescribedWallVelocity}(
        wd.temperature, wd.velocity, wd.accommodation)
# Whether the type says that the wall is fully diffuse (the plain operator: its accommodation decides at run time)
@inline _fully_diffuse(::DiffuseWall) = false
@inline _fully_diffuse(::_DiffuseKernel{FULL}) where {FULL} = FULL

# Whether the wall takes the temperature of the gas
@inline _gas_wall(wd::_AnyDiffuse) = isnan(wd.temperature)
@inline _constant_wall_velocity(w::_AnyDiffuse) = _constant_wall_velocity(w.velocity)
@inline _constant_wall_velocity(::_PrescribedWallVelocity) = nothing
@inline _constant_wall_velocity(v) = v
@inline _slip_velocity(w::_AnyDiffuse, ::Val{D}, ::Type{T}) where {D, T} =
    _slip(_constant_wall_velocity(w), Val(D), T)
@inline _slip(::Nothing, ::Val{D}, ::Type{T}) where {D, T} = zero(Space{D, T})
@inline _slip(v::SVector{D}, ::Val{D}, ::Type{T}) where {D, T} = Space{D, T}(v)

@inline HyperCloudCore.wall_velocity_field(wd::_AnyDiffuse) = _wall_callable(wd.velocity)
@inline _wall_callable(v::_PrescribedWallVelocity) = v.field
@inline _wall_callable(v) = nothing

@inline _diffuse_velocity(wd::_AnyDiffuse, wall::WallPoint) = _diffuse_velocity(HyperCloudCore.wall_velocity_field(wd), wd, wall)
@inline _diffuse_velocity(::Nothing, wd, wall::WallPoint{D, T}) where {D, T} =
    wall.velocity + _slip_velocity(wd, Val(D), T)
@inline _diffuse_velocity(field, wd, wall::WallPoint) =
    wall.velocity + HyperCloudCore._wall_sliding_velocity(field, wall)

# The macroscopic state of the wall's Maxwellian of unit density at the velocity `w` and thermal speed `θ` on the grid of
# `sp`, and the parameters of that discrete Maxwellian (`ok = false` for `θ ≤ 0` or where the grid has none)
@inline _wall_state(sp::BGKEquation{D, M, T}, w::Space{D, T}, θ::T) where {D, M, T} =
    SVector{D + 2, T}(one(T), w..., T(0.5) * sum(abs2, w) + T(0.5) * (T(D) + sp.K) * θ)
# Keep the wall fit on the negative-energy-multiplier branch, including for a local gas temperature.
@inline _wall_fit(sp::BGKEquation, U::SVector) = _equilibrium_parameters(_newton_eq(sp), U, Val(false))
@inline _wall_parameters(sp::BGKEquation{D, M, T}, w::Space{D, T}, θ::T) where {D, M, T} =
    θ > zero(T) ? _wall_fit(sp, _wall_state(sp, w, θ)) : (zero(SVector{D + 2, T}), false)

@inline HyperCloudCore.wall_velocity_valid(wd::_AnyDiffuse, eq::BGKEquation{D, M, T}, w::Space{D, T}) where {D, M, T} =
    _gas_wall(wd) || last(_wall_parameters(eq, w, T(wd.temperature)))

@inline function HyperCloudCore.wall_velocity_valid(wd::_AnyDiffuse, eq::BGKMixture{D, M, T}, w::Space{D, T}) where {D, M, T}
    _gas_wall(wd) && return true
    return all(map(eq.species, Tuple(eq.masses)) do sp, mass
        @inline
        HyperCloudCore.wall_velocity_valid(_species_wall(wd, eq, mass), sp, w)
    end)
end

@inline HyperCloudCore.wall_velocity_valid(wd::_AnyDiffuse, bk::BGKBlocks, w::Space) =
    HyperCloudCore.wall_velocity_valid(wd, bk.eq, w)
@inline HyperCloudCore.wall_velocity_valid(wd::_AnyDiffuse, mb::MixtureBlocks, w::Space) =
    HyperCloudCore.wall_velocity_valid(wd, mb.mix, w)

HyperCloudCore.uses_wall_state(::_AnyDiffuse) = true
# (the three-argument form balances at the mirror point: the operator on its own, outside a `MirrorBC`)
@inline (wd::_AnyDiffuse)(eq::BGKEquation{D, M, T}, f::State{M, T}, wall::WallPoint{D, T}) where {D, M, T} = wd(eq, f, wall, f)
# (`fw` is the interior at the wall point: its incident flux returns; `f`, the mirror image, gives the incident components)
@inline function (wd::_AnyDiffuse)(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}, wall::WallPoint{D, T}, fw::State{M, T}) where {D, M, T, NV1, NV}
    return _diffuse_ghost(wd, eq, f, fw, wall.normal, _diffuse_velocity(wd, wall))
end

@inline function _diffuse_ghost(wd, eq::BGKEquation{D, M, T, NV1, NV}, f, fw, n, w) where {D, M, T, NV1, NV}
    θw = _gas_wall(wd) ? _gas_theta(eq, moments(eq, fw)) : T(wd.temperature)
    θw > zero(T) || return f           # (a wall point without a gas temperature: the mirrored state)
    α  = T(wd.accommodation)
    # Unit-density discrete Maxwellian of the wall
    αw, ok = _wall_parameters(eq, w, θw)
    ok || return f                     # no wall Maxwellian on the grid: the runners refuse such a wall before the run
    Mw = _equilibrium_state(eq, αw)
    # Flux balance of the relative normal velocity at the wall: what the fluid sends into the wall comes back
    ρw  = _returning(_flux_balance(@inline(k -> @inbounds fw[k]), @inline(k -> @inbounds Mw[k]), eq, w, n), zero(T))
    full = _fully_diffuse(wd)          # (the kernel form of a fully diffuse wall: no specular share at all)
    spec = !full && α < one(T) ? _specular(eq, f, n, w) : f
    return State{M, T}(ntuple(Val(M)) do k
        @inline
        kk = k > NV ? k - NV : k
        v, _ = velocity_node(eq, kk)
        c = sum((v - w) .* n)
        @inbounds c > zero(T) ? f[k] : full ? α * ρw * Mw[k] : α * ρw * Mw[k] + (one(T) - α) * spec[k]
    end)
end

# -------------------------------------------------------------------------
# Walls of a gas mixture: species by species
# -------------------------------------------------------------------------
# The ghost state of a mixture is the species' ghost states one after the other. A diffuse wall at the thermodynamic
# temperature T_w emits species s at its thermal speed θ_w,s = k_B T_w / m_s, each with its own zero-flux density.
@inline (::SlipWall)(eq::BGKMixture{D, M, T}, f::State{M, T}, wall::WallPoint{D, T}) where {D, M, T} =
    _cat(map(@inline((s, b) -> _specular(s, b, wall.normal, wall.velocity)), eq.species, _blocks(eq, f)))

@inline (wd::_AnyDiffuse)(eq::BGKMixture{D, M, T}, f::State{M, T}, wall::WallPoint{D, T}) where {D, M, T} = wd(eq, f, wall, f)
@inline _host_field_projection(wd::DiffuseWall) = wd.velocity isa _PrescribedWallVelocity
@inline _host_field_projection(::_DiffuseKernel{FULL, T, V, HOST_FIELD}) where {FULL, T, V, HOST_FIELD} = HOST_FIELD

@inline function (wd::_AnyDiffuse)(eq::BGKMixture{D, M, T}, f::State{M, T}, wall::WallPoint{D, T}, fw::State{M, T}) where {D, M, T}
    # (a wall at the gas temperature: that of the mixture at the wall point, for every species)
    Tw = _gas_wall(wd) ? _mixture_temperature(eq, species_moments(eq, fw)) : T(wd.temperature)
    Tw > zero(T) || return f
    # On the host, separate the field projection from the species ghost code to avoid a crash in LLVM 20's SLP vectorizer.
    w = _host_field_projection(wd) ? (@noinline _diffuse_velocity(wd, wall)) : _diffuse_velocity(wd, wall)
    return _cat(map(eq.species, _blocks(eq, f), _blocks(eq, fw), Tuple(eq.masses)) do s, b, bw, m
        @inline
        _diffuse_ghost(_species_wall(wd, eq, m, Tw), s, b, bw, wall.normal, w)
    end)
end

@inline _species_wall(wd::DiffuseWall{Tw, V}, eq::BGKMixture{D, M, T}, m::T, temp::T = T(wd.temperature)) where {Tw, V, D, M, T} =
    DiffuseWall{T, V}(eq.kB * temp / m, wd.velocity, T(wd.accommodation), wd.conservative)
@inline _species_wall(wd::_DiffuseKernel{FULL, Tw, V, HOST_FIELD}, eq::BGKMixture{D, M, T}, m::T, temp::T = T(wd.temperature)) where {FULL, Tw, V, HOST_FIELD, D, M, T} =
    _DiffuseKernel{FULL, T, V, HOST_FIELD}(eq.kB * temp / m, wd.velocity, T(wd.accommodation))

# -------------------------------------------------------------------------
# Host-side checks before a run
# -------------------------------------------------------------------------
# The operators run inside the ghost-fit kernel: an operator without a method for the equation was a MethodError at
# the first ghost update (a compile error on a device), a sliding velocity of the wrong length too, and a wall
# Maxwellian that does not exist on the velocity grid made the wall silently an even reflection (no wall at all).
# The runners check the conditions of the domain once, before the first step.
function _check_wall_ops(eq::HyperbolicPDE{D, M, T}, geom) where {D, M, T}
    for (tag, bc) in geom.bc_map
        bc isa MirrorBC && bc.op !== nothing || continue
        _check_wall_op(bc.op, eq, tag)
        if bc.op isa DiffuseWall && HyperCloudCore.wall_velocity_field(bc) !== nothing
            # A run without checkpointing can reach this builder before its parameters have been hashed.
            get_clean_params(Dict(:Grid_bc => Dict(tag => bc)))
        end
    end
    return nothing
end

function _check_wall_op(op, eq::HyperbolicPDE{D, M, T}, tag) where {D, M, T}
    n = Space{D, T}(ntuple(d -> d == 1 ? one(T) : zero(T), Val(D)))
    applicable(op, eq, zero(State{M, T}), WallPoint(zero(Space{D, T}), n, zero(T), zero(Space{D, T}))) ||
        throw(ArgumentError("the wall operator $(nameof(typeof(op))) of boundary tag $tag has no method for $(nameof(typeof(eq))) " *
                            "(SlipWall: Euler and BGK; DiffuseWall: BGK)"))
    return nothing
end

# The specular reflection at a wall along an axis flips the node index, `i → NV1 + 1 − i`: exact only on nodes and weights
# symmetric about the grid's centre. `velocity_grid` gives such sets; the constructor `BGKEquation(Val(D), nodes, weights, …)`
# takes any, and on others the flip was a wrong reflection without a message.
# These checks have no wall point, so they require symmetry whenever a specular share can reach _node_flip.
_check_symmetric_nodes(eq, tag) = nothing
function _check_symmetric_nodes(eq::BGKEquation{D, M, T, NV1}, tag) where {D, M, T, NV1}
    tx, tw = 8 * eps(T) * maximum(abs, eq.nodes), 8 * eps(T) * maximum(abs, eq.weights)
    all(i -> abs(eq.nodes[i] + eq.nodes[NV1 + 1 - i]) <= tx && abs(eq.weights[i] - eq.weights[NV1 + 1 - i]) <= tw, 1:NV1) ||
        throw(ArgumentError("the wall of boundary tag $tag reflects specularly, which needs velocity nodes and weights that are " *
                            "symmetric about the centre of the velocity grid (`velocity_grid` gives such sets)"))
    return nothing
end
function _check_wall_op(op::SlipWall, eq::Union{BGKEquation{D, M, T}, BGKMixture{D, M, T}}, tag) where {D, M, T}
    invoke(_check_wall_op, Tuple{Any, HyperbolicPDE{D, M, T}, Any}, op, eq, tag)
    eq isa BGKMixture ? foreach(sp -> _check_symmetric_nodes(sp, tag), eq.species) : _check_symmetric_nodes(eq, tag)
    return nothing
end

function _check_wall_op(wd::DiffuseWall, eq::HyperbolicPDE{D, M, T}, tag) where {D, M, T}
    velocity = _constant_wall_velocity(wd)
    velocity === nothing || length(velocity) == D ||
        throw(ArgumentError("DiffuseWall of boundary tag $tag: the sliding velocity has length $(length(velocity)), the run is $D-D"))
    invoke(_check_wall_op, Tuple{Any, HyperbolicPDE{D, M, T}, Any}, wd, eq, tag)
    wd.accommodation < 1 && _check_symmetric_nodes(eq, tag)
    (_gas_wall(wd) || HyperCloudCore.wall_velocity_field(wd) !== nothing) && return nothing  # field fits are checked at the ghost feet
    w  = velocity === nothing ? zero(Space{D, T}) : Space{D, T}(velocity)
    Uw = _wall_state(eq, w, T(wd.temperature))
    # Reject a fit on the non-decaying branch even if its moments are exact. Check the moments as well,
    # since a cold wall on a coarse grid can miss its target without reaching that branch.
    α, residual, physical = _fit_equilibrium(_newton_eq(eq), Uw, Val(true))
    m = physical ? moments(eq, _equilibrium_state(eq, α)) : zero(Uw)
    physical && _moment_fit_ok(residual) && _negative_energy_multiplier(α) &&
        m[1] > zero(T) && maximum(abs.(m ./ m[1] .- Uw)) <= T(1e-3) * max(one(T), maximum(abs, Uw)) ||
        throw(ArgumentError("DiffuseWall of boundary tag $tag: the velocity grid has no discrete Maxwellian at the wall " *
                            "temperature $(wd.temperature) and velocity $(wd.velocity) (moments per unit density $(m ./ m[1]), " *
                            "wanted $Uw); refine or widen the velocity grid"))
    return nothing
end

# Every species needs its wall Maxwellian on its own grid: the wall of every species (a wall at the gas temperature has
# species walls at the gas temperature too, which need only the checks of the sliding velocity and the symmetric nodes)
function _check_wall_op(wd::DiffuseWall, eq::BGKMixture, tag)
    for (s, m) in zip(eq.species, eq.masses)
        _check_wall_op(_species_wall(wd, eq, m), s, tag)
    end
    return nothing
end

# -------------------------------------------------------------------------
# Conditions
# -------------------------------------------------------------------------
"""
    slip_wall(; degree = 1, bounded = true) -> MirrorBC

A reflecting wall (Euler: slip, adiabatic; BGK: specular): `MirrorBC(SlipWall(); degree, bounded)`, see
[`SlipWall`](@ref) and [`MirrorBC`](@extref HyperCloudCore HyperCloudCore.MirrorBC). Needs a shape-based domain
(wall normals); follows a `Moving` piece.
"""
slip_wall(; degree::Int = 1, bounded::Bool = true) = MirrorBC(SlipWall(); degree = degree, bounded = bounded)

"""
    diffuse_wall(temperature; velocity = nothing, velocity_field = nothing, accommodation = 1, conservative = false, degree = 1, bounded = true) -> MirrorBC

A diffusely reflecting kinetic wall:
`MirrorBC(DiffuseWall(temperature; velocity, velocity_field, accommodation, conservative); degree, bounded)`, see [`DiffuseWall`](@ref).
`diffuse_wall(:gas)` emits at the gas temperature at the wall point and can exchange heat with a non-equilibrium
distribution. At `accommodation = 0` the emitted components are specular, but the incident components come from
the mirrored state. [`slip_wall`](@ref) instead reflects both sets of components.

Set `conservative = :mirror_handback` on all active physical wall tags of a single-gas BGK run
to conserve MLS mass while retaining mirror transport at sliding walls. Other active tags may be open
faces (`FixedDirichlet()`, `OutflowBC()`): the mass then changes by the flux through their ghost slots. Use full accommodation,
a fixed positive wall temperature, static geometry and cloud, streamed MUSCL2 with Rusanov or
AlignedRusanov, and disabled MOOD and adaptivity. A constant velocity must be tangential to the tag's normals. For
curved walls use `velocity_field`. Standard and whole block states on one device are supported.
See [Mirror transport with residual hand-back](@ref) for the run configuration and limits.
`conservative = false` selects ordinary mirror transport and `true` selects the pairwise closure.
`conservative = :mirror_only` is mirror transport too, chosen explicitly: the run key `:Wall_conservation => :auto` or
`:strict` (see the configuration reference) picks a closure for every diffuse wall left at the default `false` and leaves
the walls with an explicit closure (`true`, `:mirror_handback`, `:mirror_only`) as they are. Without the key the two
mirror-only forms are the same wall.
"""
diffuse_wall(temperature::Union{Real, Symbol}; velocity = nothing, velocity_field = nothing, accommodation::Real = 1,
             conservative::Union{Bool, Symbol} = false, degree::Int = 1, bounded::Bool = true) =
    MirrorBC(DiffuseWall(temperature; velocity, velocity_field, accommodation, conservative); degree, bounded)

include("blocks.jl")
include("wall_faces.jl")
