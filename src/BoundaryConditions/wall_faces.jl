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

HyperCloudCore.closes_wall_pairs(wd::DiffuseWall) = wd.policy === _Pairwise
_mirror_handback(wd::DiffuseWall) = wd.policy === _MirrorHandback

function _handback_wall_support(wd::DiffuseWall, eq)
    eq isa Union{BGKEquation, BGKBlocks} || return "requires single-gas BGK (:PDE_name => :bgk); mixtures are unsupported"
    wd.accommodation == 1 || return "requires full accommodation (accommodation = 1)"
    isfinite(wd.temperature) && wd.temperature > 0 || return "requires a fixed positive wall temperature (:gas is unsupported)"
    return true
end

# Keep the legacy modes usable with Core releases that predate the hook.
if isdefined(HyperCloudCore, :wall_closure_mode)
    HyperCloudCore.wall_closure_mode(wd::DiffuseWall) =
        _mirror_handback(wd) ? :mirror_handback : wd.conservative ? :pairwise : :none
    HyperCloudCore.mirror_handback_support(wd::DiffuseWall, eq) = _handback_wall_support(wd, eq)
    HyperCloudCore.mirror_handback_velocity(wd::DiffuseWall, ::HyperbolicPDE{D, M, T}) where {D, M, T} =
        _slip_velocity(wd, Val(D), T)
end
HyperCloudCore.wall_face_local(wd::DiffuseWall) = _gas_wall(wd)

"""
    DiffuseFace{L, P, D, T}

The wall face of a conservative [`DiffuseWall`](@ref) (HyperCloudCore's `wall_face`). For a wall at rest with a
prescribed temperature and constant velocity, it stores the exponential parameters of each species' unit-density
Maxwellian (`wall_emission`). For a velocity field the Maxwellian is made at each ghost's wall point. A moving or
gas-temperature face makes its Maxwellian per layer particle. The local fits use the temperature (`NaN` for `:gas`),
`k_B / m` per species and any constant sliding velocity stored in the face.
"""
struct DiffuseFace{L, P, D, T}
    alpha::SVector{L, SVector{P, T}}
    temperature::T
    kbm::SVector{L, T}
    slip::Space{D, T}
end

"""
    DiffuseLocal{L, P, T}

The exponential parameters of each species' unit-density Maxwellian (HyperCloudCore's `wall_local_face`).
For a prescribed velocity field these belong to a ghost's wall point. A moving wall or a wall at the gas
temperature fits them for a layer particle. An unrealizable fit has `ok = false` and emits zero mass.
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
    return _unrolled_fold(zero(T), Val(W)) do n, j
        @inline
        k = off + j
        k <= NV ? n + velocity_node(sp, k)[2] * (@inbounds U[j]) : n
    end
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
    (_gas_wall(wd) || HyperCloudCore.wall_velocity_field(wd) !== nothing) && return zero(SVector{D + 2, T})
    α, ok = _wall_parameters(eq, _slip_velocity(wd, Val(D), T), T(wd.temperature))
    ok || throw(ArgumentError("a conservative diffuse wall: the velocity grid has no discrete Maxwellian at the wall temperature $(wd.temperature)"))
    return α
end
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKEquation{D, M, T}) where {D, M, T}
    _check_conservative(wd)
    α = _wall_maxwellian(wd, eq)
    return DiffuseFace{1, length(α), D, T}(SVector{1}(α), _face_parts(wd, Val(D), T, SVector{1, T}(one(T)))...)
end
@inline function HyperCloudCore.wall_local_face(face::DiffuseFace{1}, eq::BGKEquation{D, M, T}, w::Space{D, T}) where {D, M, T}
    α, ok = _wall_parameters(eq, w, face.temperature)
    return DiffuseLocal{1, D + 2, T}(SVector{1}(α), ok)
end
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{1}, bk::BGKBlocks{D, W, T}, w::Space{D, T}) where {D, W, T} =
    HyperCloudCore.wall_local_face(face, bk.eq, w)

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
    _emits(loc) ? _maxwellian_block(w.eq.eq, _emission_alpha(face, loc, 1), (w.b - 1) * W, Val(W)) : zero(State{W, T})
@inline HyperCloudCore.wall_mass(w::BlockOf{D, W, T, <:BGKBlocks}, U::State{W, T}) where {D, W, T} = _block_mass(w.eq.eq, U, (w.b - 1) * W)

# --- the gas mixture: every species with its own Maxwellian and its own density ---------------------------------------
HyperCloudCore.wall_species(::BGKMixture{D, M, T, L}) where {D, M, T, L} = L
@inline HyperCloudCore.wall_mass(eq::BGKMixture{D, M, T}, f::State{M, T}) where {D, M, T} =
    _cat(map(@inline((s, b) -> HyperCloudCore.wall_mass(s, b)), eq.species, _blocks(eq, f)))
@inline HyperCloudCore.wall_scale(eq::BGKMixture{D, M, T, L}, f::State{M, T}, s::SVector{L}) where {D, M, T, L} =
    _cat(map(@inline((b, x) -> x * b), _blocks(eq, f), Tuple(s)))
# (one species: the method above and HyperCloudCore's default for one conserved quantity, `wall_scale(eq, U, s::SVector{1})`,
# were ambiguous, a MethodError of a standard run of a one-species mixture with conservative walls; the same numbers)
@inline HyperCloudCore.wall_scale(eq::BGKMixture{D, M, T, 1}, f::State{M, T}, s::SVector{1}) where {D, M, T} =
    _cat(map(@inline((b, x) -> x * b), _blocks(eq, f), Tuple(s)))
function HyperCloudCore.wall_face(wd::DiffuseWall, eq::BGKMixture{D, M, T, L}) where {D, M, T, L}
    _check_conservative(wd)
    α = SVector{L}(map((sp, m) -> _wall_maxwellian(_species_wall(wd, eq, m), sp), eq.species, Tuple(eq.masses)))
    kbm = SVector{L, T}(map(m -> eq.kB / m, Tuple(eq.masses)))
    return DiffuseFace{L, length(first(α)), D, T}(α, _face_parts(wd, Val(D), T, kbm)...)
end
# The wall's Maxwellians of the species for the pairs of a particle with the species moments `sm`
@inline function _mixture_local(face::DiffuseFace{L}, mix::BGKMixture{D, M, T, L}, sm, x) where {L, D, M, T}
    Tw = isnan(face.temperature) ? _mixture_temperature(mix, sm) : face.temperature
    return _mixture_emission(face, mix, Tw, x)
end
@inline function _mixture_emission(face::DiffuseFace{L}, mix::BGKMixture{D, M, T, L}, Tw::T, w) where {L, D, M, T}
    parts = map(@inline((sp, k) -> _species_local(sp, face, k * Tw, w)), mix.species, Tuple(face.kbm))
    return DiffuseLocal{L, D + 2, T}(SVector{L}(map(first, parts)), all(map(last, parts)))
end
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, w::Space{D, T}) where {L, D, M, T} =
    _mixture_emission(face, eq, face.temperature, w)
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, mb::MixtureBlocks{D, W, T, NB, L}, w::Space{D, T}) where {L, D, W, T, NB} =
    HyperCloudCore.wall_local_face(face, mb.mix, w)
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, Ui::State{M, T}, x) where {L, D, M, T} =
    _mixture_local(face, eq, species_moments(eq, Ui), x)
@inline function HyperCloudCore.wall_emission(face::DiffuseFace{L}, eq::BGKMixture{D, M, T, L}, loc) where {L, D, M, T}
    _emits(loc) || return zero(State{M, T})
    return _cat(map(eq.species, _blocks(eq, zero(State{M, T})), ntuple(identity, Val(L))) do sp, b, s
        @inline
        _maxwellian_block(sp, _emission_alpha(face, loc, s), 0, Val(length(b)))
    end)
end

# --- the mixture on blocks ---------------------------------------------------------------------------------------------
# (`wall_species` and `wall_face` are those of the mixture, through `parent_equation`)
@inline HyperCloudCore.wall_block_species(mb::MixtureBlocks, b::Int) = species_of_block(mb, b)[1]
@inline HyperCloudCore.wall_local_face(face::DiffuseFace{L}, mb::MixtureBlocks{D, W, T, NB, L}, Y, N::Int, nb::Int, p::Int, x) where {L, D, W, T, NB} =
    _mixture_local(face, mb.mix, species_block_moments(mb, Y, N, nb, p), x)
@inline function HyperCloudCore.wall_emission(face::DiffuseFace{L}, w::BlockOf{D, W, T, <:MixtureBlocks}, loc) where {L, D, W, T}
    _emits(loc) || return zero(State{W, T})
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    α = _emission_alpha(face, loc, s)
    return _select(@inline(sp -> _maxwellian_block(sp, α, (bl - 1) * W, Val(W))), mb.mix.species, s)
end
@inline function HyperCloudCore.wall_mass(w::BlockOf{D, W, T, <:MixtureBlocks}, U::State{W, T}) where {D, W, T}
    mb = w.eq
    s, bl = species_of_block(mb, w.b)
    off = (bl - 1) * W
    return _select(@inline(sp -> _block_mass(sp, U, off)), mb.mix.species, s)
end

# The run's numerical flux: with the wall faces of the grid's conditions that close their pairs
function _run_flux(flux_conf::Dict, context::Dict; first_block::Int = 1)
    flux = build_flux(flux_conf, context)
    shared = get(flux_conf, :shared_wall_tags, ())
    shared isa Tuple || throw(ArgumentError(":Flux_shared_wall_tags must be a tuple of face tags, e.g. (3, 4)"))
    if !(haskey(context, :Grid) && haskey(context, :Equation))
        shared === () || throw(ArgumentError(":Flux_shared_wall_tags requires a grid and an equation"))
        return flux
    end
    eq = context[:Equation]
    pg = context[:Grid]
    storage = storage_type(context)
    blocks = eq isa Union{BGKBlocks, MixtureBlocks}
    # (`:Wall_conservation => :auto` with hand-back and no plain-weight projection: HyperCloudCore's plain-pair tolerance)
    tolerance = get(context, :HandbackPlainTolerance, nothing)
    shared === () && tolerance !== nothing &&
        return HyperCloudCore.wall_faces(flux, eq, pg; storage, blocks, first_block, handback_plain_tolerance = tolerance)
    shared === () && return HyperCloudCore.wall_faces(flux, eq, pg; storage, blocks, first_block)
    walls = HyperCloudCore.wall_faces(flux, eq, pg; storage, blocks, first_block, shared_wall_tags = shared)
    for tag in shared
        wall = HyperCloudCore._wall_op(pg.geometry.bc_map[tag])
        velocity = wall isa DiffuseWall ? _constant_wall_velocity(wall) : nothing
        if velocity !== nothing
            iszero(velocity[cld(Int(tag), 2)]) ||
                throw(ArgumentError("With :Flux_shared_wall_tags, the velocity of diffuse wall tag $tag must be tangential to its face"))
        end
    end
    return walls
end

# --- Warnings about the wall closures of a run -----------------------------------------------------------------------
# Silent wrong or non-balancing set-ups of the diffuse walls (T213 §3): each warning is given once per run, from `_run`
# after the scheme and the stepper are set up (a run refused there gets none; `_solve` can still refuse it later), and
# only when the user has not already chosen the safe set-up. Only active tags count (tags of boundary particles of the
# cloud; a periodic axis has none).

# The active tags of the cloud's boundary particles; no scan (and no device transfer) without ghosts or without a
# diffuse wall in the conditions
function _active_wall_tags(pg)
    pg.meta.N_ghost == 0 && return Int[]
    any(bc -> HyperCloudCore._wall_op(bc) isa DiffuseWall, values(pg.geometry.bc_map)) || return Int[]
    N = pg.meta.N
    tags, boundary = map(a -> host_view(a, N), (pg.core.tags, pg.core.is_boundary))
    return unique(Int(tags[i]) for i in eachindex(tags) if boundary[i])
end

# The active tags of the diffuse walls by closure: `pair` (`conservative = true`), `handback`
# (`conservative = :mirror_handback`) and `mirror` (ghost states only, `conservative = false`). Other conditions (slip
# walls, open faces, periodic seams) belong to none of them.
function _diffuse_wall_closures(pg, active = _active_wall_tags(pg))
    pair, handback, mirror = Int[], Int[], Int[]
    for (tag, bc) in pg.geometry.bc_map
        Int(tag) in active || continue
        wall = HyperCloudCore._wall_op(bc)
        wall isa DiffuseWall || continue
        push!(HyperCloudCore.closes_wall_pairs(wall) ? pair : _mirror_handback(wall) ? handback : mirror, Int(tag))
    end
    return (; pair = sort!(pair), handback = sort!(handback), mirror = sort!(mirror))
end

# The first pair-closed tag (not in `shared`) whose wall has a tangential velocity, or `nothing`
function _sliding_pair_tag(pg::ParticleGrid{D, M, T}, pair_tags, shared) where {D, M, T}
    velocities = Dict{Int, Space{D, T}}()
    fields = Dict{Int, Any}()
    for tag in pair_tags
        tag in shared && continue
        wall = HyperCloudCore._wall_op(pg.geometry.bc_map[tag])
        field = HyperCloudCore.wall_velocity_field(wall)
        if field === nothing
            velocity = _slip_velocity(wall, Val(D), T)
            iszero(velocity) || (velocities[tag] = velocity)
        else
            fields[tag] = field
        end
    end
    isempty(velocities) && isempty(fields) && return nothing

    N = pg.meta.N
    on_host(a) = host_view(a, N)
    tags, normals = map(on_host, (pg.core.tags, pg.core.normals))
    field_geometry = isempty(fields) ? nothing : map(on_host, (pg.core.positions, pg.core.wall_distances, pg.core.is_boundary))
    for i in 1:N
        tag = tags[i]
        normal = normals[i]
        velocity = get(velocities, tag, nothing)
        if velocity === nothing
            field = get(fields, tag, nothing)
            field === nothing && continue
            positions, distances, is_boundary = field_geometry
            is_boundary[i] || continue
            # wall_faces has validated the field at these same ghost feet.
            foot = HyperCloudCore._wall_foot(positions[i], normal, distances[i])
            velocity = Space{D, T}(field(foot))
        end
        tangent = velocity - dot(velocity, normal) * normal
        maximum(abs, tangent) > 8 * eps(T) * maximum(abs, velocity) || continue
        return Int(tag)
    end
    return nothing
end

_tag_list(tags) = "[" * join(tags, ", ") * "]"

const _WALL_GUIDE = "See \"Which wall closure?\" in the HyperCloud wall guide."

# Whether a remedy can apply to this run, from what the run's set-up already shows (the guide lists every condition):
# hand-back needs single gas, static geometry, one device and walls it supports (full accommodation, a fixed
# temperature); shared faces need static flat faces of a Cuboid with its standard tags, one device, no wall velocity
# field and no `:gas` closing face anywhere in the conditions (HyperCloudCore's `shared_wall_tags` refuses the rest).
function _remedy_options(eq, pg::ParticleGrid{D}, pde_conf::Dict, tags) where {D}
    devices = get(pde_conf, :devices, nothing)
    split = (devices isa Integer && devices > 1) || (devices isa AbstractVector && length(devices) > 1)
    geom = pg.geometry
    static = !(HyperCloudCore.has_moving_pieces(geom) || HyperCloudCore.has_free_bodies(geom))
    ops = [HyperCloudCore._wall_op(bc) for bc in values(geom.bc_map)]
    walls = [HyperCloudCore._wall_op(geom.bc_map[tag]) for tag in tags]
    handback = static && !split && eq isa Union{BGKEquation, BGKBlocks} &&
               all(w -> !(w isa DiffuseWall) || _handback_wall_support(w, eq) === true, walls)
    shared = static && !split && geom isa HyperCloudCore.GeometricDomain && geom.shape isa HyperCloudCore.Cuboid &&
             geom.get_tag isa HyperCloudCore._ShapeTag{<:HyperCloudCore.Cuboid} && all(tag -> tag <= 2D, tags) &&
             !any(op -> HyperCloudCore.wall_velocity_field(op) !== nothing, ops) &&
             !any(op -> HyperCloudCore.closes_wall_pairs(op) && HyperCloudCore.wall_face_local(op), ops)
    return (; handback, shared)
end

const _HANDBACK_PREREQUISITE = "where it applies (open faces with `FixedDirichlet()` or `OutflowBC()` are fine; no " *
                                "`:Boundary_open_flow`, MLS volumes, MOOD off)"

# The remedies for the pair closure's tangential momentum that apply to this run
function _pair_remedies(eq, pg, pde_conf::Dict, tags)
    options = _remedy_options(eq, pg, pde_conf, tags)
    remedies = String[]
    options.handback &&
        push!(remedies, "`conservative = :mirror_handback` on every wall, $_HANDBACK_PREREQUISITE")
    options.shared && push!(remedies, "flat faces of a fixed box: `:Flux_shared_wall_tags`")
    push!(remedies, "no mass balance needed: mirror-only walls (`conservative = false`)")
    return "Remedy: " * join(remedies, "; ") * "."
end

"""
    _warn_wall_closures(pg, eq, context, conf, scheme_conf, shared)

Warn, once each, about the set-ups of the diffuse walls that run without an error and give a wrong result or no wall
mass balance: the pair closure in D ≥ 2 (wrong tangential wall momentum, also at walls at rest; a sliding wall is named in
the same message), plain weights without a wall that closes its pairs, the pair closure with Shepard volumes, and
pair-closed walls next to mirror-only diffuse walls. Only active tags count. The closure-dependent warnings need the
built scheme to carry wall faces (MUSCL with `WallFaces`: other schemes drop them, and HyperCloudCore says so).
`shared` are the tags of `:Flux_shared_wall_tags`, whose planar closure is not the pair closure. The cloud is not
scanned when no warning is possible (no ghosts; neither plain weights nor a closing wall with wall faces). Returns
the number of warnings.
"""
function _warn_wall_closures(pg::ParticleGrid{D, M, T}, eq, context::Dict, conf, scheme_conf::Dict, shared;
                             resolved = Int[]) where {D, M, T}
    faces = context[:Scheme] isa MUSCL && context[:Flux] isa HyperCloudCore.WallFaces
    plain = get(scheme_conf, :conservative_plain_weights, false) === true
    # Skip the scan of the cloud when no warning is possible: without wall faces only plain weights can warn, and with
    # them only a closing wall (pair or hand-back) in the conditions or plain weights
    closes(bc) = (w = HyperCloudCore._wall_op(bc); w isa DiffuseWall && (HyperCloudCore.closes_wall_pairs(w) || _mirror_handback(w)))
    plain || (faces && any(closes, values(pg.geometry.bc_map))) || return 0
    active = _active_wall_tags(pg)
    isempty(active) && return 0
    closures = _diffuse_wall_closures(pg, active)
    pair_faces = faces ? closures.pair : Int[]
    closing = !isempty(pair_faces) || (faces && !isempty(closures.handback))
    count = 0
    # (`resolved`: the tags `:Wall_conservation => :auto` closed with the pair closure; its own line said so)
    pair = filter(tag -> !(tag in shared) && !(tag in resolved), pair_faces)
    if D >= 2 && !isempty(pair)
        sliding = _sliding_pair_tag(pg, pair, shared)
        @warn "Diffuse wall tags $(_tag_list(pair)) use the pair closure (`conservative = true`): wrong tangential wall " *
              "momentum for gas flowing along a wall, also at a wall at rest; the closure enforces the local wall mass " *
              "balance subject to its assumptions, so the run can look healthy." *
              (sliding === nothing ? "" : " Tag $sliding has a tangential wall velocity: the pair closure can mispredict its wall shear.") *
              " " * _pair_remedies(eq, pg, conf.PDE, pair) * " " * _WALL_GUIDE
        count += 1
    end
    if plain && !closing && !isempty(closures.mirror)
        close = _remedy_options(eq, pg, conf.PDE, closures.mirror).handback ?
                "`conservative = :mirror_handback` $_HANDBACK_PREREQUISITE, or `true`" : "`conservative = true`"
        @warn "`:Scheme_conservative_plain_weights => true` with mirror-only diffuse wall tags $(_tag_list(closures.mirror)) " *
              "and no wall that closes its pairs: plain weights alone do not enforce the wall mass balance, and with " *
              "mirror-only walls they can make the inflow/outflow imbalance worse. Remedy: close the walls ($close) or " *
              "drop the key. " * _WALL_GUIDE
        count += 1
    end
    volumes = get(conf.Grid, :volumes, nothing)
    if !isempty(pair_faces) && (volumes === nothing || volumes === :shepard)
        how = volumes === nothing ? "`:Grid_volumes` omitted: Shepard volumes, the default" : "`:Grid_volumes => :shepard`"
        @warn "Pair-closed diffuse wall tags $(_tag_list(pair_faces)) with Shepard volumes ($how): the wall mass budget " *
              "uses the selected volumes, and a Shepard volume gives a wall particle a whole cell, so the balanced sum " *
              "is not the physical mass. Remedy: `:Grid_volumes => :mls`. " * _WALL_GUIDE
        count += 1
    end
    if closing && !isempty(closures.mirror)
        @warn "Diffuse wall tags $(_tag_list(closures.mirror)) are mirror-only while tags " *
              "$(_tag_list(sort!(vcat(pair_faces, faces ? closures.handback : Int[])))) close their pairs: mass can leave " *
              "or enter through the mirror-only walls, so a vessel bounded by them is not closed. Remedy: one closure on " *
              "every wall that bounds the gas. " * _WALL_GUIDE
        count += 1
    end
    return count
end
