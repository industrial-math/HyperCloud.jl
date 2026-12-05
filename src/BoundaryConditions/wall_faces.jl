# =========================================================================
# The wall faces of a diffuse wall (`diffuse_wall(…; conservative = true)`, HyperCloudCore's `WallFaces`)
# =========================================================================
# The transport of a kinetic model is diagonal and its numerical flux the exact upwind flux of every velocity, per axis:
# through a pair with the slot weight c and the sorting direction dir the mass flux is
#     c ⋅ F* = Σ_d c_d [ Φ_d^{±}(f_i) + Φ_d^{∓}(f_g) ],     Φ_d^+(f) = Σ_{v_d > 0} w_k v_{k,d} f_k,   Φ_d^-(f) = Σ_{v_d < 0} …,
# with the particle's half for the velocities that leave it along the axis (+ where dir_d > 0). So what a particle sends
# through any of its pairs follows from its 2 D half-range mass fluxes, and the wall's Maxwellian returns it with the
# density λ = −a / b,  a = Σ_d c_d Φ_d^{±}(f_i),  b = Σ_d c_d Φ_d^{∓}(M_w).

HyperCloudCore.closes_wall_pairs(wd::DiffuseWall) = wd.conservative

"""
    DiffuseFace{L, P, H, T}

The wall face of a conservative [`DiffuseWall`](@ref) (HyperCloudCore's `wall_face`): per species the exponential
parameters of the wall's Maxwellian of unit density and its half-range mass fluxes along the axes.
"""
struct DiffuseFace{L, P, H, T}
    alpha::SVector{L, SVector{P, T}}
    half::SVector{L, SVector{H, T}}
end

function _check_conservative(wd::DiffuseWall)
    _gas_wall(wd) && throw(ArgumentError("a conservative diffuse wall needs a temperature of its own (`:gas` is not available with `conservative = true`)"))
    wd.accommodation == 1 || throw(ArgumentError("a conservative diffuse wall needs full accommodation (got $(wd.accommodation))"))
    return nothing
end

# --- the single gas ------------------------------------------------------------------------------------------------
HyperCloudCore.wall_species(::BGKEquation) = 1
HyperCloudCore.wall_half_zero(::BGKEquation{D, M, T}) where {D, M, T} = zero(SVector{2D, T})

# (Φ_1^+, Φ_1^-, …, Φ_D^+, Φ_D^-) of the distribution `f` (the first NV components of the state)
@inline function HyperCloudCore.wall_half_fluxes(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}) where {D, M, T, NV1, NV}
    acc = zero(SVector{2D, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(eq, k)
        wf = w * f[k]
        acc += SVector{2D, T}(ntuple(j -> (isodd(j) ? max(v[(j + 1) ÷ 2], zero(T)) : min(v[j ÷ 2], zero(T))) * wf, Val(2D)))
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

# The wall's Maxwellian of unit density on the grid of `eq`: its exponential parameters and half fluxes
function _wall_maxwellian(wd::DiffuseWall, eq::BGKEquation{D, M, T}) where {D, M, T}
    w  = _slip_velocity(wd, Val(D), T)
    Uw = SVector{D + 2, T}(one(T), w..., T(0.5) * sum(abs2, w) + T(0.5) * (T(D) + eq.K) * T(wd.temperature))
    α, ok = equilibrium_parameters(eq, Uw)
    ok || throw(ArgumentError("a conservative diffuse wall: the velocity grid has no discrete Maxwellian at the wall temperature $(wd.temperature)"))
    Mw = State{M, T}(ntuple(k -> equilibrium_component(eq, α, k), Val(M)))
    return α, HyperCloudCore.wall_half_fluxes(eq, Mw)
end
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKEquation{D, M, T}) where {D, M, T}
    _check_conservative(wd)
    α, half = _wall_maxwellian(wd, eq)
    return DiffuseFace{1, length(α), 2D, T}(SVector{1}(α), SVector{1}(half))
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

@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, half, c, dir) where {D, M, T}
    λ, _ = _face_density(half, (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return Ui                                   # no exchange
    α = @inbounds face.alpha[1]
    return State{M, T}(ntuple(k -> λ * equilibrium_component(eq, α, k), Val(M)))
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, half, c, dir, μ) where {D, M, T}
    λ, _ = _face_density(half, (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return zero(State{M, T})
    α = @inbounds face.alpha[1]
    s = λ * (@inbounds μ[1])
    return State{M, T}(ntuple(k -> s * equilibrium_component(eq, α, k), Val(M)))
end
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, half, c, dir) where {D, M, T} =
    SVector{1, T}(_face_density(half, (@inbounds face.half[1]), c, dir)[2])

# --- helpers shared by the forms ---------------------------------------------------------------------------------------
# The half fluxes of species `s` out of those of a mixture (species after species, 2 D each)
@inline _species_half(half::SVector{H, T}, s::Int, ::Val{D}) where {H, T, D} =
    SVector{2D, T}(ntuple(j -> (@inbounds half[(s - 1) * 2D + j]), Val(2D)))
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
# The half fluxes of a species from the block-major state array (its blocks start after `boff` blocks)
@inline function _species_half_from_blocks(sp::BGKEquation{D, Ms, T, NV1, NV}, Y, N::Int, p::Int, boff::Int, ::Val{W}) where {D, Ms, T, NV1, NV, W}
    acc = zero(SVector{2D, T})
    @inbounds for k in 1:NV
        v, w = velocity_node(sp, k)
        wf = w * Y[(boff + (k - 1) ÷ W) * N + p][(k - 1) % W + 1]
        acc += SVector{2D, T}(ntuple(j -> (isodd(j) ? max(v[(j + 1) ÷ 2], zero(T)) : min(v[j ÷ 2], zero(T))) * wf, Val(2D)))
    end
    return acc
end

# --- the single gas on blocks ------------------------------------------------------------------------------------------
HyperCloudCore.wall_species(::BGKBlocks) = 1
HyperCloudCore.wall_half_zero(bk::BGKBlocks) = HyperCloudCore.wall_half_zero(bk.eq)
HyperCloudCore.wall_face(wd::DiffuseWall, bk::BGKBlocks) = HyperCloudCore.wall_face(wd, bk.eq)
@inline HyperCloudCore.wall_half_fluxes(bk::BGKBlocks{D, W, T}, Y, N::Int, nb::Int, p::Int) where {D, W, T} =
    _species_half_from_blocks(bk.eq, Y, N, p, 0, Val(W))
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace{1}, bk::BGKBlocks{D, W, T}, half, c, dir) where {D, W, T} =
    SVector{1, T}(_face_density(half, (@inbounds face.half[1]), c, dir)[2])
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{1}, w::BlockOf{D, W, T, <:BGKBlocks}, Ui::State{W, T}, half, c, dir) where {D, W, T}
    λ, _ = _face_density(half, (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return Ui
    return _maxwellian_block(w.eq.eq, (@inbounds face.alpha[1]), λ, (w.b - 1) * W, Val(W))
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{1}, w::BlockOf{D, W, T, <:BGKBlocks}, Ui::State{W, T}, half, c, dir, μ) where {D, W, T}
    λ, _ = _face_density(half, (@inbounds face.half[1]), c, dir)
    λ < zero(T) && return zero(State{W, T})
    return _maxwellian_block(w.eq.eq, (@inbounds face.alpha[1]), λ * (@inbounds μ[1]), (w.b - 1) * W, Val(W))
end
@inline HyperCloudCore.wall_mass(w::BlockOf{D, W, T, <:BGKBlocks}, U::State{W, T}) where {D, W, T} = _block_mass(w.eq.eq, U, (w.b - 1) * W)

# --- the gas mixture: every species with its own Maxwellian and its own density ---------------------------------------
HyperCloudCore.wall_species(::BGKMixture{D, M, T, L}) where {D, M, T, L} = L
HyperCloudCore.wall_half_zero(::BGKMixture{D, M, T, L}) where {D, M, T, L} = zero(SVector{2D * L, T})
@inline HyperCloudCore.wall_half_fluxes(eq::BGKMixture{D, M, T}, f::State{M, T}) where {D, M, T} =
    _cat(map((s, b) -> HyperCloudCore.wall_half_fluxes(s, b), eq.species, _blocks(eq, f)))
@inline HyperCloudCore.wall_mass(eq::BGKMixture{D, M, T}, f::State{M, T}) where {D, M, T} =
    _cat(map((s, b) -> HyperCloudCore.wall_mass(s, b), eq.species, _blocks(eq, f)))
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKMixture{D, M, T, L}) where {D, M, T, L}
    _check_conservative(wd)
    parts = map((sp, m) -> _wall_maxwellian(_species_wall(wd, eq, m), sp), eq.species, Tuple(eq.masses))
    α = SVector{L}(map(first, parts)); half = SVector{L}(map(last, parts))
    return DiffuseFace{L, length(first(α)), 2D, T}(α, half)
end
@inline _mixture_outflow(face::DiffuseFace{L}, half, c::Space{D, T}, dir) where {L, D, T} =
    SVector{L, T}(ntuple(s -> _face_density(_species_half(half, s, Val(D)), (@inbounds face.half[s]), c, dir)[2], Val(L)))
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace, ::BGKMixture, half, c, dir) = _mixture_outflow(face, half, c, dir)
@inline HyperCloudCore.wall_pair_outflow(face::DiffuseFace, ::MixtureBlocks, half, c, dir) = _mixture_outflow(face, half, c, dir)
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, half, c, dir) where {D, M, T, L}
    return _cat(map(eq.species, _blocks(eq, Ui), Tuple(face.alpha), Tuple(face.half), ntuple(identity, Val(L))) do sp, b, α, hw, s
        λ, _ = _face_density(_species_half(half, s, Val(D)), hw, c, dir)
        λ < zero(T) ? b : _maxwellian_block(sp, α, λ, 0, Val(length(b)))
    end)
end
@inline function HyperCloudCore.wall_pair_emission(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, half, c, dir, μ) where {D, M, T, L}
    return _cat(map(eq.species, _blocks(eq, Ui), Tuple(face.alpha), Tuple(face.half), ntuple(identity, Val(L))) do sp, b, α, hw, s
        λ, _ = _face_density(_species_half(half, s, Val(D)), hw, c, dir)
        λ < zero(T) ? zero(b) : _maxwellian_block(sp, α, λ * (@inbounds μ[s]), 0, Val(length(b)))
    end)
end

# --- the mixture on blocks ---------------------------------------------------------------------------------------------
HyperCloudCore.wall_species(::MixtureBlocks{D, W, T, NB, L}) where {D, W, T, NB, L} = L
HyperCloudCore.wall_half_zero(mb::MixtureBlocks) = HyperCloudCore.wall_half_zero(mb.mix)
HyperCloudCore.wall_face(wd::DiffuseWall, mb::MixtureBlocks) = HyperCloudCore.wall_face(wd, mb.mix)
@inline HyperCloudCore.wall_block_species(mb::MixtureBlocks, b::Int) = species_of_block(mb, b)[1]
@inline function HyperCloudCore.wall_half_fluxes(mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, p::Int) where {D, W, T, NB, L}
    return _cat(ntuple(Val(L)) do s
        boff = @inbounds mb.block_offsets[s]
        _select(sp -> _species_half_from_blocks(sp, Y, N, p, boff, Val(W)), mb.mix.species, s)
    end)
end
@inline function HyperCloudCore.wall_pair_state(face::DiffuseFace{L}, w::BlockOf{D, W, T, <:MixtureBlocks}, Ui::State{W, T}, half, c, dir) where {L, D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    λ, _ = _face_density(_species_half(half, s, Val(D)), (@inbounds face.half[s]), c, dir)
    λ < zero(T) && return Ui
    α = @inbounds face.alpha[s]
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
