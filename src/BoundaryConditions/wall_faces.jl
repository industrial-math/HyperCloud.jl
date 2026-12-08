# =========================================================================
# The wall faces of a diffuse wall (`diffuse_wall(…; conservative = true)`, HyperCloudCore's `WallFaces`)
# =========================================================================
# HyperCloudCore closes every pair of an interior particle with a ghost of such a wall with the run's numerical flux:
# the ghost's side is the wall's emission E with the density λ = −a / b, a = mass[c ⋅ F*(f_i, 0)] what the particle
# sends through the pair, b = mass[c ⋅ F*(0, E)] what the wall sends. The transport of a kinetic model is diagonal and
# its numerical flux the exact upwind flux of every velocity (linear in the states), so a counts the velocities that
# leave the particle towards the ghost and b those that leave the wall. A moving wall is closed in its frame (the flux
# of `ALEFrame(eq, w)`, per velocity |v − w|): the velocities that hit the wall are those with (v − w) ⋅ n > 0.
#
# What HyperCloud supplies: the emission, the wall's discrete Maxwellian of unit density per species (at rest with the
# wall's temperature and sliding velocity, or per particle, `DiffuseLocal`, at the velocity of the wall's piece and for a
# wall at the temperature of the gas at the particle's temperature), the conserved quantities (the number density of
# every species) and the scaling of a mixture's state species by species.

HyperCloudCore.closes_wall_pairs(wd::DiffuseWall) = wd.conservative
HyperCloudCore.wall_face_local(wd::DiffuseWall) = _gas_wall(wd)

"""
    DiffuseFace{L, P, D, T}

The wall face of a conservative [`DiffuseWall`](@ref) (HyperCloudCore's `wall_face`). For a wall at rest with a
temperature of its own: per species the exponential parameters of the wall's Maxwellian of unit density (its
emission, `wall_emission`). For a moving wall and a wall at the temperature of the gas the Maxwellian is made per
particle ([`DiffuseLocal`](@ref)) from what the face holds of the wall: its temperature (`NaN`: the gas's), `k_B / m`
per species and its sliding velocity (the velocity of the wall's piece comes from HyperCloudCore).
"""
struct DiffuseFace{L, P, D, T}
    alpha::SVector{L, SVector{P, T}}
    temperature::T
    kbm::SVector{L, T}
    slip::Space{D, T}
end

"""
    DiffuseLocal{L, P, T}

The Maxwellian of unit density of a moving wall, or of a wall at the temperature of the gas, for the pairs of one
particle (HyperCloudCore's `wall_local_face`): per species its exponential parameters; `ok = false` where the velocity
grid has no such Maxwellian (the wall then emits nothing, and the pairs exchange nothing).
"""
struct DiffuseLocal{L, P, T}
    alpha::SVector{L, SVector{P, T}}
    ok::Bool
end

function _check_conservative(wd::DiffuseWall)
    wd.accommodation == 1 || throw(ArgumentError("a conservative diffuse wall needs full accommodation (got $(wd.accommodation))"))
    return nothing
end

# The number density carried by the components `off + 1 … off + W` of a species' state
@inline function _block_mass(sp::BGKEquation{D, M, T, NV1, NV}, U::State{W, T}, off::Int) where {D, M, T, NV1, NV, W}
    n = zero(T)
    @inbounds for j in 1:W
        k = off + j
        k <= NV && (n += velocity_node(sp, k)[2] * U[j])
    end
    return n
end
# The parameters of the Maxwellian of unit density of a species of the wall at the pairs of a particle: at the velocity
# `wv` of the wall's piece there (with the wall's sliding velocity) and at the thermal speed `θ`
@inline _species_local(sp::BGKEquation{D, M, T}, face::DiffuseFace, θ::T, wv) where {D, M, T} = _wall_parameters(sp, wv + face.slip, θ)
# The parameters of the emission of species `s`: the face's for a wall at rest, the particle's otherwise (`nothing`
# where the wall emits nothing)
@inline _emission_alpha(face::DiffuseFace, ::Nothing, s::Int) = @inbounds face.alpha[s]
@inline _emission_alpha(face::DiffuseFace, loc::DiffuseLocal, s::Int) = @inbounds loc.alpha[s]
@inline _emits(::Nothing) = true
@inline _emits(loc::DiffuseLocal) = loc.ok

# What the face holds of the wall besides its Maxwellian at rest (`temperature` the thermodynamic one of the mixture's wall)
_face_parts(wd::DiffuseWall, ::Val{D}, ::Type{T}, kbm) where {D, T} =
    (_gas_wall(wd) ? T(NaN) : T(wd.temperature), kbm, _slip_velocity(wd, Val(D), T))

# --- the single gas ------------------------------------------------------------------------------------------------
HyperCloudCore.wall_species(::BGKEquation) = 1

@inline function HyperCloudCore.wall_mass(eq::BGKEquation{D, M, T, NV1, NV}, f::State{M, T}) where {D, M, T, NV1, NV}
    n = zero(T)
    @inbounds for k in 1:NV
        n += velocity_node(eq, k)[2] * f[k]
    end
    return SVector{1, T}(n)
end

# The parameters of the wall's Maxwellian of unit density on the grid of `eq` (a wall at rest with a temperature of its
# own; the others have theirs per particle)
function _wall_maxwellian(wd::DiffuseWall, eq::BGKEquation{D, M, T}) where {D, M, T}
    _gas_wall(wd) && return zero(SVector{D + 2, T})
    α, ok = equilibrium_parameters(eq, _wall_state(eq, _slip_velocity(wd, Val(D), T), T(wd.temperature)))
    ok || throw(ArgumentError("a conservative diffuse wall: the velocity grid has no discrete Maxwellian at the wall temperature $(wd.temperature)"))
    return α
end
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKEquation{D, M, T}) where {D, M, T}
    _check_conservative(wd)
    α = _wall_maxwellian(wd, eq)
    return DiffuseFace{1, length(α), D, T}(SVector{1}(α), _face_parts(wd, Val(D), T, SVector{1, T}(one(T)))...)
end
@inline function HyperCloudCore.wall_local_face(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, Ui::State{M, T}, w) where {D, M, T}
    θ = isnan(face.temperature) ? _gas_theta(eq, moments(eq, Ui)) : face.temperature
    α, ok = _species_local(eq, face, θ, w)
    return DiffuseLocal{1, D + 2, T}(SVector{1}(α), ok)
end
@inline HyperCloudCore.wall_emission(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, loc) where {D, M, T} =
    _emits(loc) ? _maxwellian_block(eq, _emission_alpha(face, loc, 1), 0, Val(M)) : zero(State{M, T})

# --- the single gas on blocks ------------------------------------------------------------------------------------------
# (`wall_species` and `wall_face` are those of the BGK equation, HyperCloudCore's defaults through `parent_equation`)
@inline function HyperCloudCore.wall_local_face(face::DiffuseFace{1}, bk::BGKBlocks{D, W, T}, Y, N::Int, nb::Int, p::Int, w) where {D, W, T}
    θ = isnan(face.temperature) ? _gas_theta(bk.eq, block_moments(bk, Y, N, nb, p)) : face.temperature
    α, ok = _species_local(bk.eq, face, θ, w)
    return DiffuseLocal{1, D + 2, T}(SVector{1}(α), ok)
end
@inline HyperCloudCore.wall_emission(face::DiffuseFace{1}, w::BlockOf{D, W, T, <:BGKBlocks}, loc) where {D, W, T} =
    _emits(loc) ? _block_maxwellian(w.eq.eq, _emission_alpha(face, loc, 1), (w.b - 1) * W, w.speeds, Val(W)) : zero(State{W, T})
# The Maxwellian of a block from the velocities of its components: the block's row of the stepper's table of transport speeds
# where the block equation carries it (in the kernels of the flux pass and of the wall faces, `BlockOf(eq, b, speeds)`), the
# species' nodes otherwise. The same numbers (`equilibrium_component` with the node's velocity, which is the table's entry);
# a node looked up at a run-time index made a device kernel copy its whole argument tuple, the equation with it, to local
# memory (3.9 kB per work-item of the wall-pair and emission kernels of the He–Ar lid cavity).
@inline _block_maxwellian(sp::BGKEquation, α, off::Int, ::Nothing, ::Val{W}) where {W} = _maxwellian_block(sp, α, off, Val(W))
@inline function _block_maxwellian(sp::BGKEquation{D, M, T, NV1, NV}, α::SVector{P, T}, off::Int, a::SVector{D}, ::Val{W}) where {D, M, T, NV1, NV, P, W}
    return State{W, T}(ntuple(@inline(j -> _equilibrium_at(sp, α, off + j, Space{D, T}(ntuple(@inline(d -> (@inbounds a[d][j])), Val(D))))), Val(W)))
end
# (`equilibrium_component` / `_equilibrium_value` with the velocity `v` of component `k` given)
@inline function _equilibrium_at(eq::BGKEquation{D, M, T, NV1, NV}, α::SVector{P, T}, k::Int, v::Space{D, T}) where {D, M, T, NV1, NV, P}
    θh = -one(T) / α[P]
    c  = T(0.5) * eq.K
    G  = exp(dot(α, SVector{P, T}(one(T), v..., T(0.5) * sum(abs2, v))) + c * log(T(2π) * θh))
    return k > NV ? c * θh * G : G
end
@inline HyperCloudCore.wall_mass(w::BlockOf{D, W, T, <:BGKBlocks}, U::State{W, T}) where {D, W, T} = _block_mass(w.eq.eq, U, (w.b - 1) * W)

# --- the gas mixture: every species with its own Maxwellian and its own density ---------------------------------------
HyperCloudCore.wall_species(::BGKMixture{D, M, T, L}) where {D, M, T, L} = L
@inline HyperCloudCore.wall_mass(eq::BGKMixture{D, M, T}, f::State{M, T}) where {D, M, T} =
    _cat(map((s, b) -> HyperCloudCore.wall_mass(s, b), eq.species, _blocks(eq, f)))
@inline HyperCloudCore.wall_scale(eq::BGKMixture{D, M, T, L}, f::State{M, T}, s::SVector{L}) where {D, M, T, L} =
    _cat(map((b, x) -> x * b, _blocks(eq, f), Tuple(s)))
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKMixture{D, M, T, L}) where {D, M, T, L}
    _check_conservative(wd)
    α = SVector{L}(map((sp, m) -> _wall_maxwellian(_species_wall(wd, eq, m), sp), eq.species, Tuple(eq.masses)))
    kbm = SVector{L, T}(map(m -> eq.kB / m, Tuple(eq.masses)))
    return DiffuseFace{L, length(first(α)), D, T}(α, _face_parts(wd, Val(D), T, kbm)...)
end
# The wall's Maxwellians of the species for the pairs of a particle with the species moments `sm`
@inline function _mixture_local(face::DiffuseFace{L}, mix::BGKMixture{D, M, T, L}, sm, x) where {L, D, M, T}
    Tw = isnan(face.temperature) ? _mixture_temperature(mix, sm) : face.temperature
    parts = map((sp, k) -> _species_local(sp, face, k * Tw, x), mix.species, Tuple(face.kbm))
    return DiffuseLocal{L, D + 2, T}(SVector{L}(map(first, parts)), all(map(last, parts)))
end
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, x) where {L, D, M, T} =
    _mixture_local(face, eq, species_moments(eq, Ui), x)
@inline function HyperCloudCore.wall_emission(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, loc) where {L, D, M, T}
    _emits(loc) || return zero(State{M, T})
    return _cat(map(eq.species, _blocks(eq, zero(State{M, T})), ntuple(identity, Val(L))) do sp, b, s
        _maxwellian_block(sp, _emission_alpha(face, loc, s), 0, Val(length(b)))
    end)
end

# --- the mixture on blocks ---------------------------------------------------------------------------------------------
# (`@inline` closures: a closure the compiler does not inline is a call that takes the kernel's arguments by reference,
# and a device kernel then copies all of them to local memory: 3.8 kB per work-item of the wall kernels of the He–Ar lid
# cavity)
# (`wall_species` and `wall_face` are those of the mixture, through `parent_equation`)
@inline HyperCloudCore.wall_block_species(mb::MixtureBlocks, b::Int) = species_of_block(mb, b)[1]
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, p::Int, x) where {L, D, W, T, NB} =
    _mixture_local(face, mb.mix, species_block_moments(mb, Y, N, nb, p), x)
@inline function HyperCloudCore.wall_emission(face::DiffuseFace{L}, w::BlockOf{D, W, T, <:MixtureBlocks}, loc) where {L, D, W, T}
    _emits(loc) || return zero(State{W, T})
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    α = _emission_alpha(face, loc, s)
    return _select(@inline(sp -> _block_maxwellian(sp, α, (bl - 1) * W, w.speeds, Val(W))), mb.mix.species, s)
end
@inline function HyperCloudCore.wall_mass(w::BlockOf{D, W, T, <:MixtureBlocks}, U::State{W, T}) where {D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    off = (bl - 1) * W
    return _select(@inline(sp -> _block_mass(sp, U, off)), mb.mix.species, s)
end

# The run's numerical flux: with the wall faces of the grid's conditions that close their pairs
function _run_flux(flux_conf::Dict, context::Dict)
    flux = build_flux(flux_conf, context)
    (haskey(context, :Grid) && haskey(context, :Equation)) || return flux
    eq = context[:Equation]
    return HyperCloudCore.wall_faces(flux, eq, context[:Grid]; storage = storage_type(context), blocks = eq isa Union{BGKBlocks, MixtureBlocks})
end
