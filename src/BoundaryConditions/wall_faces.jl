# =========================================================================
# The wall faces of a diffuse wall (`diffuse_wall(…; conservative = true)`, HyperCloudCore's `WallFaces`)
# =========================================================================
# The transport of a kinetic model is diagonal and its numerical flux the exact upwind flux of every velocity, per axis:
# through a pair with the slot weight c and the sorting direction dir the mass flux is
#     c ⋅ F* = Σ_d c_d [ Φ_d^{±}(f_i) + Φ_d^{∓}(f_g) ],     Φ_d^+(f) = Σ_{v_d > 0} w_k v_{k,d} f_k,   Φ_d^-(f) = Σ_{v_d < 0} …,
# with the particle's half for the velocities that leave it along the axis (+ where dir_d > 0). So what a particle sends
# through any of its pairs follows from its 2 D half-range mass fluxes, and the wall's Maxwellian returns it with the
# density λ = −a / b,  a = Σ_d c_d Φ_d^{±}(f_i),  b = Σ_d c_d Φ_d^{∓}(M_w).
#
# A wall that moves with the velocity w at the pair is closed in its own frame: with the half-range densities
# N_d^±(f) = Σ_{±v_d > 0} w_k f_k the flux relative to the wall is (a − A) + λ (b − B),  A = Σ_d c_d w_d N_d^{±}(f_i),
# B = Σ_d c_d w_d N_d^{∓}(M_w), so λ = −(a − A) / (b − B), and the pair carries A + λ B = c ⋅ w n (the density n of the
# two halves): the flux of the wall's motion, by which the content of the cloud changes between the sweeps of the
# region. The wall's Maxwellian has the wall's velocity and, for a wall at the temperature of the gas, the temperature
# of the particle: one per particle next to such a wall (`DiffuseLocal`).

HyperCloudCore.closes_wall_pairs(wd::DiffuseWall) = wd.conservative
HyperCloudCore.wall_face_local(wd::DiffuseWall) = _gas_wall(wd)

"""
    DiffuseFace{L, P, H, D, T}

The wall face of a conservative [`DiffuseWall`](@ref) (HyperCloudCore's `wall_face`). For a wall at rest with a
temperature of its own: per species the exponential parameters of the wall's Maxwellian of unit density and its
half-range mass fluxes along the axes. For a moving wall and a wall at the temperature of the gas the Maxwellian is
made per particle ([`DiffuseLocal`](@ref)) from what the face holds of the wall: its temperature (`NaN`: the gas's),
`k_B / m` per species and its sliding velocity (the velocity of the wall's piece comes from HyperCloudCore).
"""
struct DiffuseFace{L, P, H, D, T}
    alpha::SVector{L, SVector{P, T}}
    half::SVector{L, SVector{H, T}}
    temperature::T
    kbm::SVector{L, T}
    slip::Space{D, T}
end

"""
    DiffuseLocal{L, P, H, T}

The Maxwellian of unit density of a moving wall, or of a wall at the temperature of the gas, for the pairs of one
particle: per species its exponential parameters, its half-range mass fluxes and its half-range densities along the
axes; `ok = false` where the velocity grid has no such Maxwellian (the pairs then exchange nothing).
"""
struct DiffuseLocal{L, P, H, T}
    alpha::SVector{L, SVector{P, T}}
    half::SVector{L, SVector{H, T}}
    dens::SVector{L, SVector{H, T}}
    ok::Bool
end
_local_zero(::Val{L}, ::Val{D}, ::Type{T}) where {L, D, T} =
    DiffuseLocal{L, D + 2, 2D, T}(zero(SVector{L, SVector{D + 2, T}}), zero(SVector{L, SVector{2D, T}}), zero(SVector{L, SVector{2D, T}}), false)

function _check_conservative(wd::DiffuseWall)
    wd.accommodation == 1 || throw(ArgumentError("a conservative diffuse wall needs full accommodation (got $(wd.accommodation))"))
    return nothing
end

# --- helpers shared by the forms ---------------------------------------------------------------------------------------
# What a particle's pairs need of its distribution, per species: the half-range mass fluxes (Φ_1^+, Φ_1^-, …, Φ_D^+,
# Φ_D^-) and the half-range densities (N_1^+, N_1^-, …), 4 D numbers
@inline function _half_term(v::SVector{D, T}, wf::T) where {D, T}
    return SVector{4D, T}(ntuple(Val(4D)) do j
        if j <= 2D
            (isodd(j) ? max(v[(j + 1) ÷ 2], zero(T)) : min(v[j ÷ 2], zero(T))) * wf
        else
            jj = j - 2D
            (isodd(jj) ? v[(jj + 1) ÷ 2] >= zero(T) : v[jj ÷ 2] < zero(T)) ? wf : zero(T)
        end
    end)
end
# The fluxes and the densities of species `s` out of the halves of a state (species after species, 4 D each)
@inline _species_half(half::SVector{H, T}, s::Int, ::Val{D}) where {H, T, D} =
    SVector{2D, T}(ntuple(j -> (@inbounds half[(s - 1) * 4D + j]), Val(2D)))
@inline _species_dens(half::SVector{H, T}, s::Int, ::Val{D}) where {H, T, D} =
    SVector{2D, T}(ntuple(j -> (@inbounds half[(s - 1) * 4D + 2D + j]), Val(2D)))
# `W` components of the Maxwellian with the parameters `α`, scaled, from the component `off + 1` of the species' state on
@inline _maxwellian_block(sp::BGKEquation, α, s::T, off::Int, ::Val{W}) where {T, W} =
    State{W, T}(ntuple(j -> s * equilibrium_component(sp, α, off + j), Val(W)))
# The number density carried by the components `off + 1 … off + W` of a species' state
@inline function _block_mass(sp::BGKEquation{D, M, T, NV1, NV}, U::State{W, T}, off::Int) where {D, M, T, NV1, NV, W}
    n = zero(T)
    @inbounds for j in 1:W
        k = off + j
        k <= NV && (n += velocity_node(sp, k)[2] * U[j])
    end
    return n
end
# The halves of a species from the block-major state array (its blocks start after `boff` blocks)
@inline function _species_half_from_blocks(sp::BGKEquation{D, Ms, T, NV1, NV}, Y, N::Int, p::Int, boff::Int, ::Val{W}) where {D, Ms, T, NV1, NV, W}
    acc = zero(SVector{4D, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(sp, k)
        acc += _half_term(v, w * Y[(boff + (k - 1) ÷ W) * N + p][(k - 1) % W + 1])
    end
    return acc
end
# The halves of the Maxwellian with the parameters `α` (a loop over the velocities: no state of all components is made)
@inline function _maxwellian_halves(sp::BGKEquation{D, M, T, NV1, NV}, α) where {D, M, T, NV1, NV}
    acc = zero(SVector{4D, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(sp, k)
        acc += _half_term(v, w * equilibrium_component(sp, α, k))
    end
    return acc
end

# The density of the wall's Maxwellian that returns what the particle sends through the pair, and what it sends;
# a negative density where the pair sends nothing or the wall could not return it (weights of a one-sided stencil)
@inline function _face_density(half_i::SVector{H, T}, half_w::SVector{H, T}, c::Space{D, T}, dir::Space{D, T}) where {H, D, T}
    a = zero(T); b = zero(T)
    @inbounds for d in 1:D
        if dir[d] > zero(T)                 # (the particle is the left state of this axis: its values for v_d > 0)
            a += c[d] * half_i[2d - 1]; b += c[d] * half_w[2d]
        else
            a += c[d] * half_i[2d];     b += c[d] * half_w[2d - 1]
        end
    end
    return (a > zero(T) && b < zero(T)) ? (-a / b, a) : (-one(T), zero(T))
end
# The same in the frame of a wall that moves with `w` at the pair: the density, what the particle sends relative to the
# wall, and what the pair has to carry (`c ⋅ w n`; for a pair that is not closed with the particle's own density)
@inline function _face_density(half_i::SVector{H, T}, dens_i::SVector{H, T}, half_w::SVector{H, T}, dens_w::SVector{H, T}, c::Space{D, T},
                               dir::Space{D, T}, w::Space{D, T}, ok::Bool) where {H, D, T}
    a = zero(T); b = zero(T); A = zero(T); B = zero(T); q = zero(T)
    @inbounds for d in 1:D
        cw = c[d] * w[d]
        if dir[d] > zero(T)
            a += c[d] * half_i[2d - 1]; A += cw * dens_i[2d - 1]; b += c[d] * half_w[2d];     B += cw * dens_w[2d]
        else
            a += c[d] * half_i[2d];     A += cw * dens_i[2d];     b += c[d] * half_w[2d - 1]; B += cw * dens_w[2d - 1]
        end
        q += cw * (dens_i[2d - 1] + dens_i[2d])
    end
    s = a - A; e = b - B
    (ok && s > zero(T) && e < zero(T)) || return (-one(T), zero(T), q)
    λ = -s / e
    return (λ, s, A + λ * B)
end
@inline _local_density(face::DiffuseFace{L, P, H, D}, loc::DiffuseLocal, half, s::Int, c, dir, w) where {L, P, H, D} =
    @inbounds _face_density(_species_half(half, s, Val(D)), _species_dens(half, s, Val(D)), loc.half[s], loc.dens[s], c, dir, w, loc.ok)

# The Maxwellian of unit density of a species of the wall at the pairs of a particle: at the velocity `wv` of the wall's
# piece there (with the wall's sliding velocity) and at the thermal speed `θ`
@inline function _species_local(sp::BGKEquation{D, M, T}, face::DiffuseFace, θ::T, wv) where {D, M, T}
    w  = wv + face.slip
    Uw = SVector{D + 2, T}(one(T), w..., T(0.5) * sum(abs2, w) + T(0.5) * (T(D) + sp.K) * θ)
    α, ok = θ > zero(T) ? equilibrium_parameters(sp, Uw) : (zero(SVector{D + 2, T}), false)
    h = ok ? _maxwellian_halves(sp, α) : zero(SVector{4D, T})
    return α, _species_half(h, 1, Val(D)), _species_dens(h, 1, Val(D)), ok
end

# What the face holds of the wall besides its Maxwellian at rest (`temperature` the thermodynamic one of the mixture's wall)
_face_parts(wd::DiffuseWall, ::Val{D}, ::Type{T}, kbm) where {D, T} =
    (_gas_wall(wd) ? T(NaN) : T(wd.temperature), kbm, _slip_velocity(wd, Val(D), T))

# --- the single gas ------------------------------------------------------------------------------------------------
HyperCloudCore.wall_species(::BGKEquation) = 1
HyperCloudCore.wall_half_zero(::BGKEquation{D, M, T}) where {D, M, T} = zero(SVector{4D, T})
HyperCloudCore.wall_local_zero(::BGKEquation{D, M, T}) where {D, M, T} = _local_zero(Val(1), Val(D), T)

@inline function HyperCloudCore.wall_half_fluxes(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}) where {D, M, T, NV1, NV}
    acc = zero(SVector{4D, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(eq, k)
        acc += _half_term(v, w * f[k])
    end
    return acc
end

@inline function HyperCloudCore.wall_mass(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}) where {D, M, T, NV1, NV}
    n = zero(T)
    @inbounds for k in 1:NV
        n += velocity_node(eq, k)[2] * f[k]
    end
    return SVector{1, T}(n)
end

# The wall's Maxwellian of unit density on the grid of `eq`: its exponential parameters and half fluxes (a wall at rest
# with a temperature of its own; the others have theirs per particle)
function _wall_maxwellian(wd::DiffuseWall, eq::BGKEquation{D, M, T}) where {D, M, T}
    _gas_wall(wd) && return zero(SVector{D + 2, T}), zero(SVector{2D, T})
    w  = _slip_velocity(wd, Val(D), T)
    Uw = SVector{D + 2, T}(one(T), w..., T(0.5) * sum(abs2, w) + T(0.5) * (T(D) + eq.K) * T(wd.temperature))
    α, ok = equilibrium_parameters(eq, Uw)
    ok || throw(ArgumentError("a conservative diffuse wall: the velocity grid has no discrete Maxwellian at the wall temperature $(wd.temperature)"))
    return α, _species_half(_maxwellian_halves(eq, α), 1, Val(D))
end
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKEquation{D, M, T}) where {D, M, T}
    _check_conservative(wd)
    α, half = _wall_maxwellian(wd, eq)
    return DiffuseFace{1, length(α), 2D, D, T}(SVector{1}(α), SVector{1}(half), _face_parts(wd, Val(D), T, SVector{1, T}(one(T)))...)
end
@inline function HyperCloudCore.wall_local_face(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, half, x) where {D, M, T}
    θ = isnan(face.temperature) ? _gas_theta(eq, moments(eq, Ui)) : face.temperature
    α, hw, nw, ok = _species_local(eq, face, θ, x)
    return DiffuseLocal{1, D + 2, 2D, T}(SVector{1}(α), SVector{1}(hw), SVector{1}(nw), ok)
end

@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, half, c, dir) where {D, M, T}
    λ, _ = _face_density(_species_half(half, 1, Val(D)), (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return Ui                                   # no exchange
    α = @inbounds face.alpha[1]
    return State{M, T}(ntuple(k -> λ * equilibrium_component(eq, α, k), Val(M)))
end
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, half, c, dir, loc::DiffuseLocal, x) where {D, M, T}
    λ, _, _ = _local_density(face, loc, half, 1, c, dir, x)
    λ < zero(T) && return Ui
    α = @inbounds loc.alpha[1]
    return State{M, T}(ntuple(k -> λ * equilibrium_component(eq, α, k), Val(M)))
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, half, c, dir, μ) where {D, M, T}
    λ, _ = _face_density(_species_half(half, 1, Val(D)), (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return zero(State{M, T})
    α = @inbounds face.alpha[1]
    s = λ * (@inbounds μ[1])
    return State{M, T}(ntuple(k -> s * equilibrium_component(eq, α, k), Val(M)))
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, half, c, dir, μ, loc::DiffuseLocal, x) where {D, M, T}
    λ, _, _ = _local_density(face, loc, half, 1, c, dir, x)
    λ < zero(T) && return zero(State{M, T})
    α = @inbounds loc.alpha[1]
    s = λ * (@inbounds μ[1])
    return State{M, T}(ntuple(k -> s * equilibrium_component(eq, α, k), Val(M)))
end
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, half, c, dir) where {D, M, T} =
    SVector{1, T}(_face_density(_species_half(half, 1, Val(D)), (@inbounds face.half[1]), c, dir)[2])
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, half, c, dir, loc::DiffuseLocal, x) where {D, M, T} =
    SVector{1, T}(_local_density(face, loc, half, 1, c, dir, x)[2])
@inline HyperCloudCore.wall_pair_target(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, half, c, dir, loc::DiffuseLocal, x) where {D, M, T} =
    SVector{1, T}(_local_density(face, loc, half, 1, c, dir, x)[3])

# --- the single gas on blocks ------------------------------------------------------------------------------------------
HyperCloudCore.wall_species(::BGKBlocks) = 1
HyperCloudCore.wall_half_zero(bk::BGKBlocks) = HyperCloudCore.wall_half_zero(bk.eq)
HyperCloudCore.wall_local_zero(bk::BGKBlocks) = HyperCloudCore.wall_local_zero(bk.eq)
HyperCloudCore.wall_face(wd::DiffuseWall, bk::BGKBlocks) = HyperCloudCore.wall_face(wd, bk.eq)
@inline HyperCloudCore.wall_half_fluxes(bk::BGKBlocks{D, W, T}, Y, N::Int, nb::Int, p::Int) where {D, W, T} =
    _species_half_from_blocks(bk.eq, Y, N, p, 0, Val(W))
@inline function HyperCloudCore.wall_local_face(face::DiffuseFace{1}, bk::BGKBlocks{D, W, T}, Y, N::Int, nb::Int, p::Int, half, x) where {D, W, T}
    θ = isnan(face.temperature) ? _gas_theta(bk.eq, block_moments(bk, Y, N, nb, p)) : face.temperature
    α, hw, nw, ok = _species_local(bk.eq, face, θ, x)
    return DiffuseLocal{1, D + 2, 2D, T}(SVector{1}(α), SVector{1}(hw), SVector{1}(nw), ok)
end
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace{1}, bk::BGKBlocks{D, W, T}, half, c, dir) where {D, W, T} =
    SVector{1, T}(_face_density(_species_half(half, 1, Val(D)), (@inbounds face.half[1]), c, dir)[2])
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace{1}, bk::BGKBlocks{D, W, T}, half, c, dir, loc::DiffuseLocal, x) where {D, W, T} =
    SVector{1, T}(_local_density(face, loc, half, 1, c, dir, x)[2])
@inline HyperCloudCore.wall_pair_target(face::DiffuseFace{1}, bk::BGKBlocks{D, W, T}, half, c, dir, loc::DiffuseLocal, x) where {D, W, T} =
    SVector{1, T}(_local_density(face, loc, half, 1, c, dir, x)[3])
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{1}, w::BlockOf{D, W, T, <:BGKBlocks}, Ui::State{W, T}, half, c, dir) where {D, W, T}
    λ, _ = _face_density(_species_half(half, 1, Val(D)), (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return Ui
    return _maxwellian_block(w.eq.eq, (@inbounds face.alpha[1]), λ, (w.b - 1) * W, Val(W))
end
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{1}, w::BlockOf{D, W, T, <:BGKBlocks}, Ui::State{W, T}, half, c, dir, loc::DiffuseLocal, x) where {D, W, T}
    λ, _, _ = _local_density(face, loc, half, 1, c, dir, x)
    λ < zero(T) && return Ui
    return _maxwellian_block(w.eq.eq, (@inbounds loc.alpha[1]), λ, (w.b - 1) * W, Val(W))
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{1}, w::BlockOf{D, W, T, <:BGKBlocks}, Ui::State{W, T}, half, c, dir, μ) where {D, W, T}
    λ, _ = _face_density(_species_half(half, 1, Val(D)), (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return zero(State{W, T})
    return _maxwellian_block(w.eq.eq, (@inbounds face.alpha[1]), λ * (@inbounds μ[1]), (w.b - 1) * W, Val(W))
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{1}, w::BlockOf{D, W, T, <:BGKBlocks}, Ui::State{W, T}, half, c, dir, μ, loc::DiffuseLocal, x) where {D, W, T}
    λ, _, _ = _local_density(face, loc, half, 1, c, dir, x)
    λ < zero(T) && return zero(State{W, T})
    return _maxwellian_block(w.eq.eq, (@inbounds loc.alpha[1]), λ * (@inbounds μ[1]), (w.b - 1) * W, Val(W))
end
@inline HyperCloudCore.wall_mass(w::BlockOf{D, W, T, <:BGKBlocks}, U::State{W, T}) where {D, W, T} = _block_mass(w.eq.eq, U, (w.b - 1) * W)

# --- the gas mixture: every species with its own Maxwellian and its own density ---------------------------------------
HyperCloudCore.wall_species(::BGKMixture{D, M, T, L}) where {D, M, T, L} = L
HyperCloudCore.wall_half_zero(::BGKMixture{D, M, T, L}) where {D, M, T, L} = zero(SVector{4D * L, T})
HyperCloudCore.wall_local_zero(::BGKMixture{D, M, T, L}) where {D, M, T, L} = _local_zero(Val(L), Val(D), T)
@inline HyperCloudCore.wall_half_fluxes(eq::BGKMixture{D, M, T}, f::State{M, T}) where {D, M, T} =
    _cat(map((s, b) -> HyperCloudCore.wall_half_fluxes(s, b), eq.species, _blocks(eq, f)))
@inline HyperCloudCore.wall_mass(eq::BGKMixture{D, M, T}, f::State{M, T}) where {D, M, T} =
    _cat(map((s, b) -> HyperCloudCore.wall_mass(s, b), eq.species, _blocks(eq, f)))
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKMixture{D, M, T, L}) where {D, M, T, L}
    _check_conservative(wd)
    parts = map((sp, m) -> _wall_maxwellian(_species_wall(wd, eq, m), sp), eq.species, Tuple(eq.masses))
    α = SVector{L}(map(first, parts)); half = SVector{L}(map(last, parts))
    kbm = SVector{L, T}(map(m -> eq.kB / m, Tuple(eq.masses)))
    return DiffuseFace{L, length(first(α)), 2D, D, T}(α, half, _face_parts(wd, Val(D), T, kbm)...)
end
# The wall's Maxwellians of the species for the pairs of a particle with the species moments `sm`
@inline function _mixture_local(face::DiffuseFace{L}, mix::BGKMixture{D, M, T, L}, sm, x) where {L, D, M, T}
    Tw = isnan(face.temperature) ? _mixture_temperature(mix, sm) : face.temperature
    parts = map((sp, k) -> _species_local(sp, face, k * Tw, x), mix.species, Tuple(face.kbm))
    return DiffuseLocal{L, D + 2, 2D, T}(SVector{L}(map(q -> q[1], parts)), SVector{L}(map(q -> q[2], parts)), SVector{L}(map(q -> q[3], parts)),
                                         all(map(q -> q[4], parts)))
end
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, half, x) where {L, D, M, T} =
    _mixture_local(face, eq, species_moments(eq, Ui), x)
@inline _mixture_outflow(face::DiffuseFace{L}, half, c::Space{D, T}, dir) where {L, D, T} =
    SVector{L, T}(ntuple(s -> _face_density(_species_half(half, s, Val(D)), (@inbounds face.half[s]), c, dir)[2], Val(L)))
@inline _mixture_outflow(face::DiffuseFace{L}, half, c::Space{D, T}, dir, loc, x) where {L, D, T} =
    SVector{L, T}(ntuple(s -> _local_density(face, loc, half, s, c, dir, x)[2], Val(L)))
@inline _mixture_target(face::DiffuseFace{L}, half, c::Space{D, T}, dir, loc, x) where {L, D, T} =
    SVector{L, T}(ntuple(s -> _local_density(face, loc, half, s, c, dir, x)[3], Val(L)))
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace, ::BGKMixture, half, c, dir) = _mixture_outflow(face, half, c, dir)
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace, ::MixtureBlocks, half, c, dir) = _mixture_outflow(face, half, c, dir)
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace, ::BGKMixture, half, c, dir, loc::DiffuseLocal, x) = _mixture_outflow(face, half, c, dir, loc, x)
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace, ::MixtureBlocks, half, c, dir, loc::DiffuseLocal, x) = _mixture_outflow(face, half, c, dir, loc, x)
@inline HyperCloudCore.wall_pair_target(face::DiffuseFace, ::BGKMixture, half, c, dir, loc::DiffuseLocal, x) = _mixture_target(face, half, c, dir, loc, x)
@inline HyperCloudCore.wall_pair_target(face::DiffuseFace, ::MixtureBlocks, half, c, dir, loc::DiffuseLocal, x) = _mixture_target(face, half, c, dir, loc, x)
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, half, c, dir) where {D, M, T, L}
    return _cat(map(eq.species, _blocks(eq, Ui), Tuple(face.alpha), Tuple(face.half), ntuple(identity, Val(L))) do sp, b, α, hw, s
        λ, _ = _face_density(_species_half(half, s, Val(D)), hw, c, dir)
        λ < zero(T) ? b : _maxwellian_block(sp, α, λ, 0, Val(length(b)))
    end)
end
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, half, c, dir, loc::DiffuseLocal, x) where {D, M, T, L}
    return _cat(map(eq.species, _blocks(eq, Ui), Tuple(loc.alpha), ntuple(identity, Val(L))) do sp, b, α, s
        λ, _, _ = _local_density(face, loc, half, s, c, dir, x)
        λ < zero(T) ? b : _maxwellian_block(sp, α, λ, 0, Val(length(b)))
    end)
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, half, c, dir, μ) where {D, M, T, L}
    return _cat(map(eq.species, _blocks(eq, Ui), Tuple(face.alpha), Tuple(face.half), ntuple(identity, Val(L))) do sp, b, α, hw, s
        λ, _ = _face_density(_species_half(half, s, Val(D)), hw, c, dir)
        λ < zero(T) ? zero(b) : _maxwellian_block(sp, α, λ * (@inbounds μ[s]), 0, Val(length(b)))
    end)
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, half, c, dir, μ, loc::DiffuseLocal, x) where {D, M, T, L}
    return _cat(map(eq.species, _blocks(eq, Ui), Tuple(loc.alpha), ntuple(identity, Val(L))) do sp, b, α, s
        λ, _, _ = _local_density(face, loc, half, s, c, dir, x)
        λ < zero(T) ? zero(b) : _maxwellian_block(sp, α, λ * (@inbounds μ[s]), 0, Val(length(b)))
    end)
end

# --- the mixture on blocks ---------------------------------------------------------------------------------------------
HyperCloudCore.wall_species(::MixtureBlocks{D, W, T, NB, L}) where {D, W, T, NB, L} = L
HyperCloudCore.wall_half_zero(mb::MixtureBlocks) = HyperCloudCore.wall_half_zero(mb.mix)
HyperCloudCore.wall_local_zero(mb::MixtureBlocks) = HyperCloudCore.wall_local_zero(mb.mix)
HyperCloudCore.wall_face(wd::DiffuseWall, mb::MixtureBlocks) = HyperCloudCore.wall_face(wd, mb.mix)
@inline HyperCloudCore.wall_block_species(mb::MixtureBlocks, b::Int) = species_of_block(mb, b)[1]
@inline function HyperCloudCore.wall_half_fluxes(mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, p::Int) where {D, W, T, NB, L}
    return _cat(ntuple(Val(L)) do s
        boff = @inbounds mb.block_offsets[s]
        _select(sp -> _species_half_from_blocks(sp, Y, N, p, boff, Val(W)), mb.mix.species, s)
    end)
end
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, p::Int, half, x) where {L, D, W, T, NB} =
    _mixture_local(face, mb.mix, species_block_moments(mb, Y, N, nb, p), x)
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{L}, w::BlockOf{D, W, T, <:MixtureBlocks}, Ui::State{W, T}, half, c, dir) where {L, D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    λ, _ = _face_density(_species_half(half, s, Val(D)), (@inbounds face.half[s]), c, dir)
    λ < zero(T) && return Ui
    α = @inbounds face.alpha[s]
    off = (bl - 1) * W
    return _select(sp -> _maxwellian_block(sp, α, λ, off, Val(W)), mb.mix.species, s)
end
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{L}, w::BlockOf{D, W, T, <:MixtureBlocks}, Ui::State{W, T}, half, c, dir, loc::DiffuseLocal, x) where {L, D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    λ, _, _ = _local_density(face, loc, half, s, c, dir, x)
    λ < zero(T) && return Ui
    α = @inbounds loc.alpha[s]
    off = (bl - 1) * W
    return _select(sp -> _maxwellian_block(sp, α, λ, off, Val(W)), mb.mix.species, s)
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{L}, w::BlockOf{D, W, T, <:MixtureBlocks}, Ui::State{W, T}, half, c, dir, μ) where {L, D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    λ, _ = _face_density(_species_half(half, s, Val(D)), (@inbounds face.half[s]), c, dir)
    λ < zero(T) && return zero(State{W, T})
    α = @inbounds face.alpha[s]
    off = (bl - 1) * W
    sc = λ * (@inbounds μ[s])
    return _select(sp -> _maxwellian_block(sp, α, sc, off, Val(W)), mb.mix.species, s)
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{L}, w::BlockOf{D, W, T, <:MixtureBlocks}, Ui::State{W, T}, half, c, dir, μ, loc::DiffuseLocal, x) where {L, D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    λ, _, _ = _local_density(face, loc, half, s, c, dir, x)
    λ < zero(T) && return zero(State{W, T})
    α = @inbounds loc.alpha[s]
    off = (bl - 1) * W
    sc = λ * (@inbounds μ[s])
    return _select(sp -> _maxwellian_block(sp, α, sc, off, Val(W)), mb.mix.species, s)
end
@inline function HyperCloudCore.wall_mass(w::BlockOf{D, W, T, <:MixtureBlocks}, U::State{W, T}) where {D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    off = (bl - 1) * W
    return _select(sp -> _block_mass(sp, U, off), mb.mix.species, s)
end

# The run's numerical flux: with the wall faces of the grid's conditions that close their pairs
function _run_flux(flux_conf::Dict, context::Dict)
    flux = build_flux(flux_conf, context)
    (haskey(context, :Grid) && haskey(context, :Equation)) || return flux
    return HyperCloudCore.wall_faces(flux, context[:Equation], context[:Grid]; storage = storage_type(context))
end
