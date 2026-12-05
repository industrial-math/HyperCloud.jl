# =========================================================================
# The load of the fluid on a free rigid body (HyperCloudCore's `free_body`)
# =========================================================================
# A free body takes its motion from the traction of the fluid over its surface. HyperCloudCore fits moments of the state
# at the surface points and asks the equation for the traction there; the equations name the moments (linear in the
# state) and turn them into the force per area on a wall:
#   Euler: the conserved state itself; the traction is the pressure along the wall's normal, p n.
#   BGK, gas mixture: density, momentum and the second moments of the distribution; the traction is the momentum flux
#   in the frame of the wall, φ n with φ_ab = Σ_s m_s ∫ (v_a − w_a)(v_b − w_b) f_s dv (a wall that neither absorbs nor
#   emits mass takes exactly this momentum). For the Chu-reduced distribution the in-plane second moments are those of
#   `f` alone.

# --- Euler ---------------------------------------------------------------------------------------------------------
HyperCloudCore.stress_moments_type(::EulerEquation{D, M, T, <:Conservative}) where {D, M, T} = SVector{M, T}
"""
    stress_moments(eq::EulerEquation, U) -> SVector

The conserved state: the load of an Euler gas on a free body ([`wall_traction`](@extref HyperCloudCore.wall_traction))
is its pressure at the wall, taken from the state fitted there.
"""
@inline HyperCloudCore.stress_moments(::EulerEquation{D, M, T, <:Conservative}, U::State{M, T}) where {D, M, T} = SVector{M, T}(U)
function HyperCloudCore.wall_traction(eq::EulerEquation{D, M, T, <:Conservative}, m::SVector{M, T}, wall) where {D, M, T}
    rho = max(m[1], _euler_floor(T))
    p   = (eq.gamma - one(T)) * (m[M] - T(0.5) * rho * _euler_speed_sq(m, rho, Val(D)))
    return max(p, zero(T)) * wall.normal
end

# --- BGK: (ρ, ρu, Π) with Π_ab = ∫ v_a v_b f dv (the upper triangle, row by row) --------------------------------------
@inline _n_stress(::Val{D}) where {D} = 1 + D + (D * (D + 1)) ÷ 2
@inline _stress_term(v::Space{1, T}) where {T} = SVector{3, T}(one(T), v[1], v[1] * v[1])
@inline _stress_term(v::Space{2, T}) where {T} = SVector{6, T}(one(T), v[1], v[2], v[1] * v[1], v[1] * v[2], v[2] * v[2])
@inline _stress_term(v::Space{3, T}) where {T} =
    SVector{10, T}(one(T), v[1], v[2], v[3], v[1] * v[1], v[1] * v[2], v[1] * v[3], v[2] * v[2], v[2] * v[3], v[3] * v[3])
@inline _stress_tensor(m::SVector{3, T}, ::Val{1}) where {T} = SMatrix{1, 1, T, 1}(m[3])
@inline _stress_tensor(m::SVector{6, T}, ::Val{2}) where {T} = SMatrix{2, 2, T, 4}(m[4], m[5], m[5], m[6])
@inline _stress_tensor(m::SVector{10, T}, ::Val{3}) where {T} = SMatrix{3, 3, T, 9}(m[5], m[6], m[7], m[6], m[8], m[9], m[7], m[9], m[10])

HyperCloudCore.stress_moments_type(::BGKEquation{D, M, T}) where {D, M, T} = SVector{_n_stress(Val(D)), T}
"""
    stress_moments(eq::BGKEquation, f) -> SVector
    stress_moments(eq::BGKMixture, f) -> SVector

Density, momentum and the second moments `∫ v_a v_b f dv` of the distribution (the upper triangle, row by row); for a
mixture the mass-weighted sum over the species. From them the momentum flux onto a wall follows
(`wall_traction`), which moves a free body (`free_body`, HyperCloudCore). Linear in the distribution, so the moments of
the particles can be fitted at a wall point and those of a block state add up over its blocks.
"""
@inline function HyperCloudCore.stress_moments(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}) where {D, M, T, NV1, NV}
    s = zero(SVector{_n_stress(Val(D)), T})
    @inbounds for k in 1:NV
        v, w = velocity_node(eq, k)
        s += (w * f[k]) * _stress_term(v)
    end
    return s
end

HyperCloudCore.stress_moments_type(::BGKMixture{D, M, T}) where {D, M, T} = SVector{_n_stress(Val(D)), T}
@inline HyperCloudCore.stress_moments(eq::BGKMixture{D, M, T}, f::State{M, T}) where {D, M, T} =
    sum(map((sp, b, m) -> m * HyperCloudCore.stress_moments(sp, b), eq.species, _blocks(eq, f), Tuple(eq.masses)))

# The momentum flux in the frame of a wall along its normal (out of the fluid): the force per area on the wall
function _kinetic_traction(m::SVector{K, T}, wall, ::Val{D}) where {K, T, D}
    w   = wall.velocity
    ρ   = m[1]
    mom = Space{D, T}(ntuple(d -> m[1 + d], Val(D)))
    φ   = _stress_tensor(m, Val(D)) - w * mom' - mom * w' + ρ * (w * w')
    return φ * wall.normal
end
HyperCloudCore.wall_traction(::Union{BGKEquation{D}, BGKMixture{D}}, m::SVector, wall) where {D} = _kinetic_traction(m, wall, Val(D))

# --- the block forms ---------------------------------------------------------------------------------------------------
# (the `f` values of a species from the block-major array: its blocks start at `boff`)
@inline function _species_stress_from_blocks(sp::BGKEquation{D, Ms, T, NV1, NV}, Y, N::Int, p::Int, boff::Int, ::Val{W}) where {D, Ms, T, NV1, NV, W}
    s = zero(SVector{_n_stress(Val(D)), T})
    @inbounds for k in 1:NV
        v, w = velocity_node(sp, k)
        fk = Y[(boff + (k - 1) ÷ W) * N + p][(k - 1) % W + 1]
        s += (w * fk) * _stress_term(v)
    end
    return s
end
HyperCloudCore.stress_moments_type(::BGKBlocks{D, W, T}) where {D, W, T} = SVector{_n_stress(Val(D)), T}
@inline HyperCloudCore.block_stress_moments(bk::BGKBlocks{D, W, T}, Y, N::Int, nb::Int, p::Int) where {D, W, T} =
    _species_stress_from_blocks(bk.eq, Y, N, p, 0, Val(W))
HyperCloudCore.stress_moments_type(::MixtureBlocks{D, W, T}) where {D, W, T} = SVector{_n_stress(Val(D)), T}
@inline function HyperCloudCore.block_stress_moments(mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, p::Int) where {D, W, T, NB, L}
    parts = ntuple(Val(L)) do s
        boff = @inbounds mb.block_offsets[s]
        (@inbounds mb.mix.masses[s]) * _select(sp -> _species_stress_from_blocks(sp, Y, N, p, boff, Val(W)), mb.mix.species, s)
    end
    return sum(parts)
end
HyperCloudCore.wall_traction(::Union{BGKBlocks{D}, MixtureBlocks{D}}, m::SVector, wall) where {D} = _kinetic_traction(m, wall, Val(D))

# --- the temperature of the gas at a wall (a diffuse wall without a temperature of its own) ----------------------------
# Single gas: θ = p / ρ of the moments. Mixture: the thermodynamic temperature of the mixture,
# n_dof n k_B T = 2 (E − ρ |U|² / 2) with the mass-weighted energy and momentum (3 n k_B T = Σ_s (3 n_s k_B T_s + ρ_s |U_s − U|²)
# for three degrees of freedom).
@inline _gas_theta(eq::BGKEquation{D, M, T}, U::SVector) where {D, M, T} = _primitives(eq, U)[3]
@inline function _mixture_temperature(mix::BGKMixture{D, M, T, L}, sm::NTuple{L, SVector{P, T}}) where {D, M, T, L, P}
    # (no closure over a variable that is assigned more than once: it would be boxed, the result untyped, and the wall's
    # kernel would not compile for a device)
    n   = sum(map(first, sm))                             # Σ_s n_s
    acc = sum(map(*, Tuple(mix.masses), sm))              # (ρ, ρ U, E) of the mixture
    return T(2) * (acc[P] - T(0.5) * _momentum_sq(acc, Val(D)) / acc[1]) / ((T(D) + mix.K) * n * mix.kB)
end
@inline _momentum_sq(m::SVector{P, T}, ::Val{1}) where {P, T} = @inbounds m[2] * m[2]
@inline _momentum_sq(m::SVector{P, T}, ::Val{2}) where {P, T} = @inbounds m[2] * m[2] + m[3] * m[3]
@inline _momentum_sq(m::SVector{P, T}, ::Val{3}) where {P, T} = @inbounds m[2] * m[2] + m[3] * m[3] + m[4] * m[4]
