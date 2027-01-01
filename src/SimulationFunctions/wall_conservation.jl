# =========================================================================
# `:Wall_conservation`: one switch for a closed-vessel mass balance at the diffuse walls
# =========================================================================
# `:off` (the value without the key: nothing here runs, no parameter, log, statistic or result changes), `:auto`,
# `:strict`. With `:auto` or `:strict`, every diffuse wall left at the default (`diffuse_wall(θ)`, `conservative =
# false`) is eligible and gets a closure; walls with an explicit closure (`true`, `:mirror_handback`, `:mirror_only`)
# stay as they are. All decisions are made once, on the host, before the first step (T213 §4, candidate C4):
#
#   1. mirror hand-back (`:mirror_handback`) when the run is in its scope (the global exclusions before the grid,
#      `_check_handback_options` and `_handback_blocker`; the walls themselves on the active tags after it,
#      `_check_resolved_grid!`: single-gas static BGK, fixed-temperature fully accommodating walls, open faces
#      `FixedDirichlet`/`OutflowBC`, streamed MUSCL2, Rusanov/AlignedRusanov, MLS volumes, MOOD off, one device, no
#      `:Boundary_open_flow`, no movers or adaptivity);
#   2. otherwise (`:auto` only) the pair closure (`conservative = true`) where HyperCloudCore accepts it, with one
#      log line that it biases the tangential wall momentum and why hand-back was not used;
#   3. otherwise mirror-only (the reason per tag in that line).
#
# `:strict`: for the eligible walls on active tags, hand-back with the plain-weight projection (no row limit), or an
# error naming the reason (no fallback). Eligible walls no boundary particle uses never decide (`:auto` and `:strict`):
# with none active there is nothing to close and the walls stay as given. With shared emission
# (`:Flux_shared_wall_tags`) the fallback leaves `:gas` walls mirror-only (HyperCloudCore refuses local closing faces
# there). Before the run the switch sets the keys hand-back needs where the user did not set them
# (`_WALL_CONSERVATION_DEFAULTS`); a user-set value that excludes hand-back makes `:auto` fall back and `:strict` fail.
# Plain weights
# (`:Scheme_conservative_plain_weights`) are projected up to `:Wall_conservation_max_rows` plain rows (counted before
# the flux is built, `_plain_rows`); above it `:auto` runs hand-back with HyperCloudCore's plain-pair tolerance and
# warns with the measured defect. With the switch the run also records the `:bgk_mass` statistic and logs the mass
# drift at its end (`_record_mass!`).

const _WALL_CONSERVATION_MODES = (:off, :auto, :strict)

"""
The default of `:Wall_conservation_max_rows`: the plain rows up to which `:Wall_conservation => :auto` projects the plain
weights. Measured on 25 % jittered 3-D clouds (HyperCloudCore's projection, 3 threads): 1.2 s at 9.3e3 rows, 36 s at
5.1e4, 311 s at 1.5e5; a least-squares fit of log time against log rows through these points has the exponent 2.0 and
extrapolates to about 550 s (nine minutes) at 2e5 rows. Lattice
clouds are much cheaper (their weights are already reciprocal: 0.9 s at 5.1e4 rows).
"""
const WALL_CONSERVATION_MAX_ROWS = 200_000

# The keys the switch sets when the user did not (hand-back's set-up; `:Scheme_streamed` is the block form's default
# already, `:Scheme_name`, `:Scheme_order` and `:Flux_name` have no default, `:MOOD_criterion` defaults to `:none`)
const _WALL_CONSERVATION_DEFAULTS = (:Grid_volumes => :mls, :Scheme_name => :MUSCL, :Scheme_order => 2,
                                     :Scheme_streamed => true, :Flux_name => :Rusanov)

# The resolution of the switch for one run (host state, filled in the order of `_run`)
mutable struct _WallConservation
    mode::Symbol
    max_rows::Float64
    set::Vector{Pair{Symbol, Any}}        # the keys the switch set
    candidates::Vector{Int}               # the tags of the eligible walls (diffuse, left at the default)
    unsupported::Vector{Pair{Int, String}}  # candidates hand-back cannot close (checked on the active tags after the grid)
    closure::Symbol                       # :handback, :fallback (pair and/or mirror per tag), :none (nothing to close),
                                          # :blocked (`:strict` with a global exclusion: an error if an eligible wall is active)
    reason::Union{Nothing, String}        # why hand-back was not used
    pair::Vector{Int}                     # candidates closed by the pair closure
    mirror::Vector{Pair{Int, String}}     # candidates left mirror-only, with the reason
    explicit_handback::Bool               # the user's own `:mirror_handback` walls
    mover::Symbol                         # `:Grid_mover` (`:none`: a static cloud)
    split::Bool                           # the state is split over devices (`:PDE_devices`)
    shared::Vector{Int}                   # `:Flux_shared_wall_tags`
    active::Vector{Int}                   # the tags of the boundary particles (after the grid)
    open::Bool                            # an active tag is not a wall (an open face), or `:Boundary_open_flow`
    walls::Bool                           # an active tag is a diffuse wall
    rows::Int                             # the plain rows (counted before the flux), -1: not counted
    projected::Bool                       # the plain weights are projected
    user_plain::Union{Nothing, Bool}      # `:Scheme_conservative_plain_weights` as the user set it (`nothing`: not set)
    plain_note::String                    # why the plain weights are not projected ("" when they are)
    seconds::Float64                      # the time of the geometry preparation (NaN: not measured)
end

"""
    _wall_conservation(params) -> (wc, params)

The switch of a run (`nothing` for `:off` or without the key, the parameters untouched) and the parameters the run is
built from: a copy with the keys of `_WALL_CONSERVATION_DEFAULTS` set where the user did not set them.
"""
function _wall_conservation(params::ParamDict)
    mode = get(params, :Wall_conservation, :off)
    mode in _WALL_CONSERVATION_MODES ||
        throw(ArgumentError(":Wall_conservation must be :off, :auto or :strict, got $(repr(mode))"))
    limit = get(params, :Wall_conservation_max_rows, WALL_CONSERVATION_MAX_ROWS)
    (limit isa Real && !isnan(limit) && limit >= 0) ||
        throw(ArgumentError(":Wall_conservation_max_rows must be a nonnegative number of plain rows (Inf: no limit), got $(repr(limit))"))
    if mode === :off
        haskey(params, :Wall_conservation_max_rows) &&
            throw(ArgumentError(":Wall_conservation_max_rows needs :Wall_conservation => :auto (it limits the automatic plain-weight projection)"))
        return nothing, params
    end
    _is_bgk(params) ||
        throw(ArgumentError(":Wall_conservation => $(repr(mode)) closes diffuse walls, which need a BGK run (:PDE_name => :bgk or :bgk_mixture)"))
    mode === :strict && get(params, :Scheme_conservative_plain_weights, nothing) === false &&
        throw(ArgumentError(":Wall_conservation => :strict projects the plain weights, which :Scheme_conservative_plain_weights => false " *
                            "turns off: remove that key, or use :Wall_conservation => :auto"))
    run_params = copy(params)
    set = Pair{Symbol, Any}[]
    for (key, value) in _WALL_CONSERVATION_DEFAULTS
        haskey(run_params, key) && continue
        run_params[key] = value
        push!(set, key => value)
    end
    wc = _WallConservation(mode, Float64(limit), set, Int[], Pair{Int, String}[], :none, nothing, Int[], Pair{Int, String}[],
                           false, :none, false, Int[], Int[], false, false, -1, false, nothing, "", NaN)
    return wc, run_params
end

# The domain with a `bc_map` of its own (the switch replaces walls in it; a pre-built domain of the parameters is not
# touched)
_own_bc_map(geom::GeometricDomain) =
    GeometricDomain(geom.label, geom.mins, geom.maxs, geom.is_periodic, geom.is_interior, geom.get_tag, copy(geom.bc_map),
                    geom.shape, geom.volume, geom.pieces, geom.piece_of_tag)

_default_diffuse(bc) = bc isa MirrorBC && bc.op isa DiffuseWall && bc.op.policy === _MirrorOnly
_with_policy(bc::MirrorBC{Q, F, B}, policy::_DiffuseWallPolicy) where {Q, F, B} =
    (w = bc.op; MirrorBC{Q, F, B}(typeof(w)(w.temperature, w.velocity, w.accommodation, _closes_pairs(policy), policy)))

_set_policy!(bc_map, tags, policy) = foreach(tag -> bc_map[tag] = _with_policy(bc_map[tag], policy), tags)

# The state is split over more than one device (`:PDE_devices`, as `_check_handback_options` reads it)
function _split_devices(conf)
    devices = get(conf.PDE, :devices, nothing)
    return (devices isa Integer && devices > 1) || (devices isa AbstractVector && length(devices) > 1)
end

# The scheme namespace the run builds its scheme from (the block form's defaults included)
_effective_scheme(conf, params::ParamDict) =
    _block_width(conf.PDE) > 0 ? _block_scheme_conf(params) : extract_namespace(params, :Scheme)

# Why mirror hand-back cannot close this run at all, from what is known before the grid (`nothing`: in scope so far):
# the global exclusions (the runner's own option checks name the key). The walls are checked on the active tags after
# the grid (`_check_resolved_grid!`).
function _handback_blocker(geom, eq, conf, params::ParamDict)
    try
        _check_handback_options(conf, params)
    catch e
        e isa ArgumentError || rethrow()
        return e.msg
    end
    eq isa BGKEquation || return "mirror_handback requires single-gas BGK (:PDE_name => :bgk)"
    (HyperCloudCore.has_moving_pieces(geom) || HyperCloudCore.has_free_bodies(geom)) &&
        return "mirror_handback requires static geometry (no moving pieces or free bodies)"
    return nothing
end

# Why the pair closure cannot close the eligible wall of `tag` (`nothing`: it can). What HyperCloudCore's `wall_faces`
# and its split stepper accept: no wall faces on a moving cloud; with shared emission (`:Flux_shared_wall_tags`) no local
# closing face anywhere (no `:gas` wall); on a state split over devices only prescribed static faces (no `:gas` wall, no
# wall on a moving piece: their emission is local).
function _pair_blocker(wc::_WallConservation, geom, tag, conf, params::ParamDict)
    wall = geom.bc_map[tag].op::DiffuseWall
    wc.mover === :none ||
        return "the cloud moves (:Grid_mover => $(repr(wc.mover))): HyperCloudCore has no wall faces on a moving cloud"
    wall.accommodation == 1 || return "accommodation $(wall.accommodation) < 1"
    gas, moving = _gas_wall(wall), HyperCloudCore._piece_of_tag(geom, Int(tag)) != 0
    gas && HyperCloudCore.wall_velocity_field(wall) !== nothing && return "a `:gas` wall with a velocity field"
    gas && !isempty(wc.shared) &&
        return "a `:gas` wall needs a local emission, which HyperCloudCore refuses with shared emission (:Flux_shared_wall_tags)"
    wc.split && (gas || moving) &&
        return "$(gas ? "a `:gas` wall" : "a wall on a moving piece") needs a local emission, which HyperCloudCore " *
               "refuses on a state split over devices (:PDE_devices)"
    name = get(_effective_scheme(conf, params), :name, nothing)
    name === :MUSCL || return "the scheme $(repr(name)) has no wall faces (they need :Scheme_name => :MUSCL)"
    flow = get(params, :Boundary_open_flow, nothing)
    flow isa AbstractDict && get(flow, :force_tag, nothing) == tag &&
        return "the :Boundary_open_flow force tag needs a ghost-state wall"
    return nothing
end

# The fallback of `:auto`: the pair closure on every eligible wall it applies to, mirror-only on the others
function _fall_back!(wc::_WallConservation, geom, reason::String, conf, params::ParamDict)
    wc.closure = :fallback
    wc.reason = reason
    empty!(wc.pair); empty!(wc.mirror)
    for tag in wc.candidates
        why = _pair_blocker(wc, geom, tag, conf, params)
        why === nothing ? push!(wc.pair, tag) : push!(wc.mirror, tag => why)
    end
    _set_policy!(geom.bc_map, wc.candidates, _MirrorOnly)       # (back from a tentative hand-back)
    _set_policy!(geom.bc_map, wc.pair, _Pairwise)
    return wc
end

_strict_error(reason) = ArgumentError(":Wall_conservation => :strict: mirror hand-back cannot close this run: $reason " *
                                      "(:Wall_conservation => :auto falls back to the pair closure or mirror-only walls)")

"""
    _resolve_walls!(wc, geom, eq, conf, params)

Before the grid: the candidates (the eligible walls: diffuse walls of the domain's conditions left at the default) and
the closure from what the configuration shows (the global exclusions). Hand-back is set tentatively on the candidates
whose walls it supports; the grid decides on the active tags (`_check_resolved_grid!`). `geom` has a `bc_map` of its
own (`_own_bc_map`).
"""
function _resolve_walls!(wc::_WallConservation, geom, eq, conf, params::ParamDict)
    bc_map = geom.bc_map
    wc.candidates = sort!([Int(tag) for (tag, bc) in bc_map if _default_diffuse(bc)])
    wc.explicit_handback = any(_handback_bc, values(bc_map))
    wc.mover = get(conf.Grid, :mover, :none)
    wc.split = _split_devices(conf)
    shared = get(conf.Flux, :shared_wall_tags, ())
    wc.shared = shared isa Tuple ? Int[Int(t) for t in shared] : Int[]
    if isempty(wc.candidates)
        wc.closure = :none
        return wc
    end
    reason = _handback_blocker(geom, eq, conf, params)
    if reason === nothing
        wc.closure = :handback
        for tag in wc.candidates
            support = _handback_wall_support(bc_map[tag].op, eq)
            support === true || push!(wc.unsupported, tag => "mirror_handback on tag $tag $support")
        end
        _set_policy!(bc_map, setdiff(wc.candidates, first.(wc.unsupported)), _MirrorHandback)
    elseif wc.mode === :strict
        # (the error after the grid, if an eligible wall is active: an unused wall never makes the run fail)
        wc.closure = :blocked
        wc.reason = reason
    else
        _fall_back!(wc, geom, reason, conf, params)
    end
    return wc
end

# The tags of the boundary particles of the grid (host copies of the tags and the boundary flags)
function _active_tags(pg)
    N = pg.meta.N
    tags, boundary = host_view(pg.core.tags, N), host_view(pg.core.is_boundary, N)
    active = Set{Int}()
    @inbounds for i in 1:N
        boundary[i] && push!(active, Int(tags[i]))
    end
    return sort!(collect(active))
end

"""
    _check_resolved_grid!(wc, pg, eq, conf, params) -> Bool

After the grid: the active tags, and hand-back's checks of the walls on them (the wall support of the eligible walls,
`_check_handback_grid`). A failed check is an error for `:strict` and for the user's own hand-back walls, and the
fallback for `:auto` (the walls are replaced in the grid's `bc_map`, which is the switch's own). Returns whether the
run uses hand-back.
"""
function _check_resolved_grid!(wc::_WallConservation, pg, eq, conf, params::ParamDict)
    bc_map = pg.geometry.bc_map
    wc.active = _active_tags(pg)
    wc.open = haskey(params, :Boundary_open_flow) || any(tag -> !(get(bc_map, tag, nothing) isa MirrorBC), wc.active)
    wc.walls = any(tag -> (bc = get(bc_map, tag, nothing); bc isa MirrorBC && bc.op isa DiffuseWall), wc.active)
    # the eligible walls without a boundary particle: as given (a tentative closure undone), and they decide nothing (no
    # fallback, projection or summary of theirs); none active: nothing to close
    inactive = filter(!in(wc.active), wc.candidates)
    if wc.closure !== :none && !isempty(inactive)
        _set_policy!(bc_map, inactive, _MirrorOnly)
        if length(inactive) == length(wc.candidates)
            wc.closure = :none
            empty!(wc.pair); empty!(wc.mirror)
        else
            filter!(in(wc.active), wc.candidates)
            filter!(((tag, _),) -> tag in wc.active, wc.unsupported)
            filter!(in(wc.active), wc.pair)
            filter!(((tag, _),) -> tag in wc.active, wc.mirror)
        end
    end
    wc.closure === :blocked && throw(_strict_error(wc.reason))
    # (the fallback again with the grid's geometry: the moving piece of each tag is known from the grid on)
    wc.closure === :fallback && _fall_back!(wc, pg.geometry, wc.reason, conf, params)
    if wc.closure !== :handback
        wc.explicit_handback && _check_handback_grid(pg, eq)      # (the user's own hand-back walls: their errors)
        return wc.explicit_handback
    end
    i = findfirst(((tag, _),) -> tag in wc.active, wc.unsupported)
    reason = i === nothing ? nothing : last(wc.unsupported[i])
    if reason === nothing
        try
            _check_handback_grid(pg, eq)
        catch e
            e isa ArgumentError || rethrow()
            reason = e.msg
        end
    end
    reason === nothing && return true
    wc.mode === :strict && throw(_strict_error(reason))
    wc.explicit_handback &&
        throw(ArgumentError(":Wall_conservation => :auto: the mirror_handback walls of :Grid_bc cannot close this run: $reason"))
    _fall_back!(wc, pg.geometry, reason, conf, params)
    return false
end

# The tags of the walls that close their pairs (hand-back or pair closure: the closing tags of HyperCloudCore's
# `WallFaces`)
_closing_tags(bc_map) = sort!([Int(tag) for (tag, bc) in bc_map
                               if bc isa MirrorBC && bc.op isa DiffuseWall && (bc.op.conservative)])

"""
    _plain_rows(pg, closing) -> Int

The plain rows of the plain-weight projection: the interior particles outside the three rings of `WallFaces` next to
the walls of the tags `closing` (layer: an interior particle with a ghost of a closing tag in its stencil; band and
outer ring: one and two stencil hops further in). This is HyperCloudCore's role assignment (`_wall_layer_body!`,
`_wall_ring_body!`) repeated on the host before the flux is built, so it counts the rows the projection solves for
exactly; it costs one pass over the neighbour lists (host copies of the tags, the boundary flags, the ranges and the
used neighbour slots on a device grid). Without a closing tag every interior particle is plain.
"""
function _plain_rows(pg, closing)
    N = pg.meta.N
    boundary, tags, ranges = host_view(pg.core.is_boundary, N), host_view(pg.core.tags, N), host_view(pg.neighbor.ranges, N)
    slots = 0
    @inbounds for r in ranges
        isempty(r) || (slots = max(slots, last(r)))
    end
    closes = zeros(Bool, maximum(closing; init = 0))
    foreach(tag -> tag >= 1 && (closes[tag] = true), closing)
    return _count_plain_rows(boundary, tags, ranges, host_view(pg.neighbor.indices, slots), closes)
end

# The counting of `_plain_rows` on host arrays (no allocation inside the loops: two role vectors)
function _count_plain_rows(boundary::AbstractVector{Bool}, tags::AbstractVector, ranges::AbstractVector,
                           indices::AbstractVector, closes::Vector{Bool})
    N = length(boundary)
    role = zeros(UInt8, N)
    @inbounds for p in 1:N
        boundary[p] && continue
        for k in ranges[p]
            j = indices[k]
            boundary[j] || continue
            t = Int(tags[j])
            if 1 <= t <= length(closes) && closes[t]
                role[p] = 0x02
                break
            end
        end
    end
    next = copy(role)
    _next_ring!(next, role, boundary, ranges, indices, 0x02, 0x01)
    copyto!(role, next)
    _next_ring!(next, role, boundary, ranges, indices, 0x01, 0x03)
    plain = 0
    @inbounds for p in 1:N
        (!boundary[p] && next[p] == 0x00) && (plain += 1)
    end
    return plain
end

# One ring further in: the unassigned interior particles with a neighbour of role `from` get `to` (in `next`)
function _next_ring!(next::Vector{UInt8}, role::Vector{UInt8}, boundary, ranges, indices, from::UInt8, to::UInt8)
    @inbounds for p in eachindex(role)
        (boundary[p] || role[p] != 0x00) && continue
        for k in ranges[p]
            if role[indices[k]] == from
                next[p] = to
                break
            end
        end
    end
    return next
end

# Why the plain weights cannot be projected for this run (`nothing`: they can; `_check_conservative_plain_weights`)
function _projection_blocker(params::ParamDict, run, pg, adaptivity)
    try
        _check_conservative_plain_weights(merge(_scheme_conf(run, params), Dict{Symbol, Any}(:conservative_plain_weights => true)),
                                          pg, adaptivity)
    catch e
        e isa ArgumentError || rethrow()
        return e.msg
    end
    return nothing
end

"""
    _plan_plain_weights!(wc, params, context, run, pg, adaptivity)

After the grid, before the flux: whether the plain weights are projected (the switch sets
`:Scheme_conservative_plain_weights => true` in `params`, the run's own copy; a user-set `true` is kept and counted)
and, for hand-back without the projection under `:auto`, HyperCloudCore's plain-pair tolerance
(`context[:HandbackPlainTolerance]`, read by `_run_flux`). A user-set `false` is kept under `:auto` (`:strict` refuses
it before the run).
"""
function _plan_plain_weights!(wc::_WallConservation, params::ParamDict, context::Dict, run, pg, adaptivity)
    closing = _closing_tags(pg.geometry.bc_map)
    (wc.closure === :none || isempty(closing)) && return wc
    handback = wc.closure === :handback
    user = get(params, :Scheme_conservative_plain_weights, nothing)
    wc.user_plain = user isa Bool ? user : nothing
    if user === true
        wc.rows = _plain_rows(pg, closing)
        wc.projected = true
    elseif user !== nothing
        wc.plain_note = "the projection is off (:Scheme_conservative_plain_weights => $(repr(user)), set by the user)"
    elseif (why = _projection_blocker(params, run, pg, adaptivity)) !== nothing
        wc.mode === :strict && throw(_strict_error(why))
        wc.plain_note = "no plain-weight projection: " * why
    else
        wc.rows = _plain_rows(pg, closing)
        if wc.mode === :strict || wc.rows <= wc.max_rows
            params[:Scheme_conservative_plain_weights] = true
            wc.projected = true
        else
            wc.plain_note = "plain-weight projection skipped: $(wc.rows) plain rows > the limit " *
                            "$(_count(wc.max_rows)) of :Wall_conservation_max_rows"
        end
    end
    # (hand-back without the projection under `:auto`: run on and report the measured defect)
    handback && !wc.projected && (context[:HandbackPlainTolerance] = Inf)
    return wc
end

_count(x::Real) = isfinite(x) ? string(round(Int, x)) : "Inf"
_tags(pairs::Vector{<:Pair}) = _tag_list(first.(pairs))
# `tag => reason` pairs grouped by the reason, in the order of the first tag of each reason
_by_reason(pairs) = [r => [t for (t, q) in pairs if q == r] for r in unique(last.(pairs))]
_seconds(s) = isnan(s) ? "" : ", geometry preparation $(round(s; sigdigits = 3)) s"

# The mass statement of a conserving closure: round-off in a closed domain; with open faces the wall balance only
_conserving(wc::_WallConservation) =
    wc.open ? "wall mass balance exact to round-off, the total mass follows the flux through the open faces" :
              "expected mass drift: round-off"

"""
    _report_wall_conservation(wc, context, run, pg)

After the stepper (the final sizes of the buffers, `_exact_sizes!` and `reserve!`): prepares the scheme's geometry once
when the plain weights are projected or hand-back runs (the projection and the plain-pair defect; the first step finds
them prepared), and logs the summary line of the switch: the closure per active tag, the projection (rows, seconds),
the expected mass behaviour, and the warnings of the fallbacks and of a skipped projection.
"""
function _report_wall_conservation(wc::_WallConservation, context::Dict, run, pg)
    head = "Wall conservation ($(repr(wc.mode)))"
    setkeys = isempty(wc.set) ? "" : " (set: " * join(("$(repr(k)) => $(repr(v))" for (k, v) in wc.set), ", ") * ")"
    if wc.closure === :none
        unused = isempty(wc.candidates) ? "" :
            " on an active tag (the default walls on tags $(_tag_list(wc.candidates)) have no boundary particle)"
        @info "$head: no diffuse wall left at the default closure$unused, nothing to close (walls with an explicit " *
              "closure keep it)$setkeys."
        return nothing
    end
    scheme = context[:Scheme]
    prepare = !(run isa _DeviceRun) && scheme isa MUSCL && (wc.projected || wc.closure === :handback)
    prepare && (wc.seconds = @elapsed HyperCloudCore.prepare_geometry!(scheme, pg))
    plain = wc.projected ?
        "plain weights projected ($(wc.rows) rows$(_seconds(wc.seconds))$(wc.user_plain === true ? ", :Scheme_conservative_plain_weights set by the user" : ""))" :
        wc.plain_note
    bc_map = pg.geometry.bc_map
    if wc.closure === :handback
        tags = filter(tag -> _handback_bc(get(bc_map, tag, nothing)), wc.active)
        # (HyperCloudCore >= 0.12.6)
        defect = prepare && isdefined(HyperCloudCore, :handback_plain_defect) ? HyperCloudCore.handback_plain_defect(scheme) : nothing
        line = "$head: hand-back on tags $(_tag_list(tags)), $plain"
        if wc.projected || defect === nothing || defect.defective == 0
            @info line * ", " * _conserving(wc) *
                  (defect === nothing || wc.projected ? "" : " (measured plain-pair defect $(_sci(defect.rel)): reciprocal plain pairs)") * "$setkeys."
        else
            lo, hi = 0.5e-4 * defect.rel, 2e-3 * defect.rel
            remedy = wc.user_plain === false ?
                "To project the plain weights, remove :Scheme_conservative_plain_weights => false" :
                "To project the plain weights, raise :Wall_conservation_max_rows above $(wc.rows) (the cost was " *
                "approximately quadratic in the rows on the sampled jittered 3-D clouds: 311 s at 1.5e5 rows), set :Scheme_conservative_plain_weights => true, or " *
                "use :Wall_conservation => :strict"
            @warn line * ". Measured plain-pair defect $(_sci(defect.rel)) ($(defect.defective) of $(defect.pairs) plain pairs " *
                  "not opposing): mass leaks through the plain pairs, not round-off (seen in a few jittered test cases: " *
                  "about $(_sci(lo))…$(_sci(hi)) relative drift per unit time, 0.5e-4…2e-3 × defect; it depends on the flow " *
                  "and is not a bound). $remedy$setkeys."
        end
        return nothing
    end
    # the fallback of `:auto` (the active tags per closure)
    D = get_D(run.eq)
    pair = filter(tag -> tag in wc.active && !(tag in wc.shared), wc.pair)
    shared = filter(tag -> tag in wc.active && tag in wc.shared, wc.pair)
    mirror = filter(((tag, _),) -> tag in wc.active, wc.mirror)
    # every active mirror-only diffuse wall, the user's own (`:mirror_only`, `false` on a non-eligible wall) included
    leaky = _diffuse_wall_closures(pg, wc.active).mirror
    explicit = setdiff(leaky, first.(mirror))
    parts = String[]
    isempty(pair) || push!(parts, "pair closure on tags $(_tag_list(pair))")
    isempty(shared) || push!(parts, "shared-emission closure (:Flux_shared_wall_tags) on tags $(_tag_list(shared))")
    isempty(pair) && isempty(shared) || (parts[end] *= " ($plain)")
    isempty(mirror) ||
        push!(parts, "mirror-only on tags $(_tags(mirror)) (" *
                     join(("$(length(ts) == 1 ? "tag $(only(ts))" : "tags $(_tag_list(ts))"): $r"
                           for (r, ts) in _by_reason(mirror)), "; ") * ")")
    isempty(parts) && push!(parts, "no eligible wall on an active tag")
    msg = "$head: " * join(parts, "; ") * ". Hand-back is not used: $(wc.reason)."
    if !isempty(pair) || !isempty(shared)
        static = !HyperCloudCore._is_moving(pg)
        msg *= wc.projected && static && isempty(leaky) ?
            " The closing walls balance their pairs: $(_conserving(wc))." :
            " The closing walls balance their pairs, but the total mass is not conserved to round-off here (" *
            join(filter(!isempty, [isempty(leaky) ? "" : "mirror-only walls on tags $(_tag_list(leaky))",
                                   wc.projected ? "" : "plain weights not projected",
                                   static ? "" : "moving geometry"]), ", ") * ")" *
            (wc.open ? "; the total mass also follows the flux through the open faces." : ".")
    end
    isempty(pair) || D < 2 ||
        (msg *= " The pair closure biases the tangential wall momentum (in an operator test at a wall at rest with gas " *
                "flowing along it, about +39 % wall drag; at a sliding lid it can also mispredict the wall shear).")
    isempty(leaky) ||
        (msg *= " Mirror-only walls do not conserve mass (1e-5…5e-4 relative drift per unit time measured in a closed box" *
                (isempty(explicit) ? "" : "; tags $(_tag_list(explicit)) are mirror-only as given in :Grid_bc") * ").")
    msg *= " " * _WALL_GUIDE * setkeys
    D < 2 && isempty(leaky) ? (@info msg) : (@warn msg)
    return nothing
end
# `x` with two significant digits in scientific notation (`2.7e-4`)
function _sci(x::Real)
    (iszero(x) || !isfinite(x)) && return string(x)
    e = floor(Int, log10(abs(x)))
    m = round(x / exp10(e); digits = 1)
    abs(m) >= 10 && (m /= 10; e += 1)
    return "$(m)e$(e)"
end

# =========================================================================
# The mass of a run with the switch: the `:bgk_mass` statistic and the line at the end of the run
# =========================================================================

# The mass density of a stored macroscopic state, in `W` (at least Float64)
_mass_density(eq::BGKEquation, u, ::Type{W}) where {W} = W(u[1])
function _mass_density(eq::BGKMixture{D, M, T, L}, u, ::Type{W}) where {D, M, T, L, W}
    return sum(s -> W(eq.masses[s]) * W(u[(s - 1) * (D + 2) + 1]), 1:L)
end

"""
    _mass_series(eq, volumes, states) -> Vector

`Σ V ρ` per snapshot (ρ: the mass density, `Σ_s m_s n_s` for a mixture) over the stored particles, with the products
and the sums in at least `Float64` (a `Float32` run's sum in its own precision drifts by more than the warning
threshold on a million particles).
"""
function _mass_series(eq, volumes, states)
    W = promote_type(Float64, eltype(eltype(eltype(states))))
    mass = Vector{W}(undef, length(states))
    for (k, (V, U)) in enumerate(zip(volumes, states))
        m = zero(W)
        @inbounds for i in eachindex(U)
            m += W(first(V[i])) * _mass_density(eq, U[i], W)
        end
        mass[k] = m
    end
    return mass
end

# A statistic name of the dataset that is neither registered (PDEStudioCore's statistics pass evaluates those, and
# `add_stat!` refuses them) nor stored already: `base`, else `base_2`, `base_3`, …
function _free_stat_name(sim, base::Symbol)
    taken(name) = haskey(get_stat_registry(), name) || haskey(sim.stats, name)
    taken(base) || return base
    k = 2
    while taken(Symbol(base, "_", k))
        k += 1
    end
    return Symbol(base, "_", k)
end

"""
    _record_mass!(sim, eq, params, wc)

With the switch: the `:bgk_mass` statistic, `Σ V ρ` over the stored particles per snapshot with the stored volumes (a
host reduction of the snapshots in at least `Float64`, no device work), and `:bgk_mass_drift`, the change relative to
the first snapshot (other names when these are registered or stored already, said in the log). Logs the relative
drift over the run with the simulated and the elapsed time, and warns above 1e-3 in a closed domain (every active tag
a wall; T213 threshold (a): at most 1e-3 over the run) and on a nonfinite mass. Skipped (nothing stored, no line) when
the snapshots are kinetic states (`:save_relax`), the volumes are not stored or the ghosts are kept.
"""
function _record_mass!(sim, eq, params::ParamDict, wc::_WallConservation)
    (eq isa Union{BGKEquation, BGKMixture}) || return nothing
    (_save_relax(params) || !get(params, :remove_ghosts, true)) && return nothing
    haskey(sim.stats, :volumes) || return nothing
    volumes = sim.stats[:volumes]
    length(volumes) == length(sim.u) || return nothing
    mass = _mass_series(eq, volumes, sim.u)
    m0 = first(mass)
    valid = isfinite(m0) && !iszero(m0)
    drift = valid ? (mass .- m0) ./ m0 : nothing
    # the line (independent of the storage below)
    span = "t = $(sim.t[1]) → $(sim.t[end])"
    runtime = get(sim.stats, :Runtime, nothing)
    runtime isa AbstractVector && !isempty(runtime) && isfinite(first(runtime)) &&
        (span *= ", $(round(first(runtime); digits = 2)) s")
    if !valid
        @warn "Mass over the run ($span): the initial mass Σ V ρ is $m0, no relative drift."
    elseif !(abs(last(drift)) <= 1e-3) && !wc.open
        @warn "Mass drift over the run ($span): relative change $(_sci(last(drift))) of Σ V ρ, above 1e-3 in a closed domain" *
              (wc.walls ? ": the run does not conserve mass (mirror-only diffuse walls leak; pair-closed walls need MLS volumes " *
                       "and, on non-lattice clouds, plain weights). " * _WALL_GUIDE : ".")
    else
        @info "Mass drift over the run ($span): relative change $(_sci(last(drift))) of Σ V ρ" *
              (wc.open ? " (open faces: the total mass follows their flux)." : ".")
    end
    # the statistics
    names = Symbol[]
    name = _free_stat_name(sim, :bgk_mass)
    add_stat!(sim, name, mass, :time); push!(names, name)
    if valid
        dname = _free_stat_name(sim, :bgk_mass_drift)
        add_stat!(sim, dname, drift, :time); push!(names, dname)
    end
    names == [:bgk_mass, :bgk_mass_drift][1:length(names)] ||
        @info "The mass statistics of :Wall_conservation are stored as $(join(repr.(names), ", ")) (the default names are taken)."
    return nothing
end
