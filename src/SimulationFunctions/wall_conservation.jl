# =========================================================================
# `:Wall_conservation`: one switch for a closed-vessel mass balance at the diffuse walls
# =========================================================================
# `:off` (the value without the key: nothing here runs, no parameter or result changes), `:auto`, `:strict`. With `:auto`
# or `:strict`, every diffuse wall left at the default (`diffuse_wall(θ)`, `conservative = false`) gets a closure; walls
# with an explicit closure (`true`, `:mirror_handback`, `:mirror_only`) stay as they are. All decisions are made once,
# on the host, before the first step (T213 §4, candidate C4):
#
#   1. mirror hand-back (`:mirror_handback`) when the run is in its scope (`_check_handback_options` before the grid,
#      `_check_handback_grid` after it: single-gas static BGK, fixed-temperature fully accommodating walls, open faces
#      `FixedDirichlet`/`OutflowBC`, streamed MUSCL2, Rusanov/AlignedRusanov, MLS volumes, MOOD off, one device, no
#      `:Boundary_open_flow`, no movers or adaptivity);
#   2. otherwise (`:auto` only) the pair closure (`conservative = true`) with plain weights where it applies, with one
#      warning that it biases the tangential wall momentum and why hand-back was not used;
#   3. otherwise mirror-only, with one warning.
#
# `:strict` is hand-back or an error naming the reason, and always projects the plain weights. Before the run the switch
# sets the keys hand-back needs where the user did not set them (`_WALL_CONSERVATION_DEFAULTS`); a user-set value that
# excludes hand-back makes `:auto` fall back and `:strict` fail. Plain weights (`:Scheme_conservative_plain_weights`) are
# projected up to `:Wall_conservation_max_rows` plain rows (estimated before the flux is built, `_plain_rows`); above
# it `:auto` runs hand-back with HyperCloudCore's plain-pair tolerance and warns with the measured defect.

const _WALL_CONSERVATION_MODES = (:off, :auto, :strict)

"""
The default of `:Wall_conservation_max_rows`: the plain rows up to which `:Wall_conservation => :auto` projects the plain
weights. Measured on 25 % jittered 3-D clouds (HyperCloudCore's projection, 3 threads): 1.2 s at 9.3e3 rows, 36 s at
5.1e4, 311 s at 1.5e5, growing like rows^1.8, so 2e5 rows is about ten minutes. Lattice clouds are much cheaper (their
weights are already reciprocal: 0.9 s at 5.1e4 rows).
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
    candidates::Vector{Int}               # the tags of the diffuse walls left at the default
    closure::Symbol                       # :handback, :fallback (pair and/or mirror per tag), :none (nothing to close)
    reason::Union{Nothing, String}        # why hand-back was not used
    pair::Vector{Int}                     # candidates closed by the pair closure
    mirror::Vector{Pair{Int, String}}     # candidates left mirror-only, with the reason
    explicit_handback::Bool               # the user's own `:mirror_handback` walls
    rows::Int                             # the plain rows (estimate, before the flux), -1: not estimated
    projected::Bool                       # the switch enabled the projection
    plain_note::String                    # why the plain weights are not projected ("" when they are)
    seconds::Float64                      # the time of the projection (NaN: not measured)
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
    run_params = copy(params)
    set = Pair{Symbol, Any}[]
    for (key, value) in _WALL_CONSERVATION_DEFAULTS
        haskey(run_params, key) && continue
        run_params[key] = value
        push!(set, key => value)
    end
    wc = _WallConservation(mode, Float64(limit), set, Int[], :none, nothing, Int[], Pair{Int, String}[], false, -1, false, "", NaN)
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

# Why mirror hand-back cannot close this run, from what is known before the grid (`nothing`: in scope so far). The
# runner's own checks name the key; what they leave to the grid or to HyperCloudCore is checked here.
function _handback_blocker(wc::_WallConservation, geom, eq, conf, params::ParamDict)
    try
        _check_handback_options(conf, params)
    catch e
        e isa ArgumentError || rethrow()
        return e.msg
    end
    eq isa BGKEquation || return "mirror_handback requires single-gas BGK (:PDE_name => :bgk)"
    (HyperCloudCore.has_moving_pieces(geom) || HyperCloudCore.has_free_bodies(geom)) &&
        return "mirror_handback requires static geometry (no moving pieces or free bodies)"
    get(extract_namespace(params, :Scheme), :moment_correction, false) === true &&
        return "mirror_handback requires MUSCL2 without :Scheme_moment_correction"
    for tag in wc.candidates
        support = _handback_wall_support(geom.bc_map[tag].op, eq)
        support === true || return "mirror_handback on tag $tag $support"
    end
    return nothing
end

# Why the pair closure cannot close the default wall of `tag` (`nothing`: it can)
function _pair_blocker(wall::DiffuseWall, tag, params::ParamDict)
    wall.accommodation == 1 || return "accommodation $(wall.accommodation) < 1"
    _gas_wall(wall) && HyperCloudCore.wall_velocity_field(wall) !== nothing &&
        return "a `:gas` wall with a velocity field"
    name = get(extract_namespace(params, :Scheme), :name, nothing)
    name === :MUSCL || return "the scheme $(repr(name)) has no wall faces (they need :Scheme_name => :MUSCL)"
    flow = get(params, :Boundary_open_flow, nothing)
    flow isa AbstractDict && get(flow, :force_tag, nothing) == tag &&
        return "the :Boundary_open_flow force tag needs a ghost-state wall"
    return nothing
end

# The fallback of `:auto`: the pair closure on every default wall it applies to, mirror-only on the others
function _fall_back!(wc::_WallConservation, bc_map, reason::String, params::ParamDict)
    wc.closure = :fallback
    wc.reason = reason
    empty!(wc.pair); empty!(wc.mirror)
    for tag in wc.candidates
        why = _pair_blocker(bc_map[tag].op, tag, params)
        why === nothing ? push!(wc.pair, tag) : push!(wc.mirror, tag => why)
    end
    _set_policy!(bc_map, wc.candidates, _MirrorOnly)       # (back from a tentative hand-back)
    _set_policy!(bc_map, wc.pair, _Pairwise)
    return wc
end

"""
    _resolve_walls!(wc, geom, eq, conf, params)

Before the grid: the candidates (the default diffuse walls of the domain's conditions) and the closure from what the
configuration shows. Hand-back is set on the candidates tentatively (the grid decides on the active tags,
`_check_resolved_grid!`). `geom` has a `bc_map` of its own (`_own_bc_map`).
"""
function _resolve_walls!(wc::_WallConservation, geom, eq, conf, params::ParamDict)
    bc_map = geom.bc_map
    wc.candidates = sort!([Int(tag) for (tag, bc) in bc_map if _default_diffuse(bc)])
    wc.explicit_handback = any(_handback_bc, values(bc_map))
    if isempty(wc.candidates)
        wc.closure = :none
        return wc
    end
    reason = _handback_blocker(wc, geom, eq, conf, params)
    if reason === nothing
        wc.closure = :handback
        _set_policy!(bc_map, wc.candidates, _MirrorHandback)
    else
        wc.mode === :strict &&
            throw(ArgumentError(":Wall_conservation => :strict: mirror hand-back cannot close this run: $reason " *
                                "(:Wall_conservation => :auto falls back to the pair closure)"))
        _fall_back!(wc, bc_map, reason, params)
    end
    return wc
end

"""
    _check_resolved_grid!(wc, pg, eq, params) -> Bool

After the grid: hand-back's checks on the active tags (`_check_handback_grid`). A failed check is an error for
`:strict` and for the user's own hand-back walls, and the fallback for `:auto` (the walls are replaced in the grid's
`bc_map`, which is the switch's own). Returns whether the run still uses hand-back.
"""
function _check_resolved_grid!(wc::_WallConservation, pg, eq, params::ParamDict)
    wc.closure === :handback || return wc.explicit_handback
    try
        _check_handback_grid(pg, eq)
    catch e
        e isa ArgumentError || rethrow()
        (wc.mode === :strict || wc.explicit_handback) &&
            throw(ArgumentError(":Wall_conservation => $(repr(wc.mode)): mirror hand-back cannot close this run: $(e.msg)"))
        _fall_back!(wc, pg.geometry.bc_map, e.msg, params)
        return false
    end
    return true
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
exactly; it costs one pass over the neighbour lists. Without a closing tag every interior particle is plain.
"""
function _plain_rows(pg, closing)
    N = pg.meta.N
    boundary, tags = host_view(pg.core.is_boundary, N), host_view(pg.core.tags, N)
    ranges = collect(host_view(pg.neighbor.ranges, N))
    slots = maximum(r -> isempty(r) ? 0 : last(r), ranges; init = 0)
    indices = host_view(pg.neighbor.indices, slots)
    role = zeros(UInt8, N)
    closes = Set{Int}(closing)
    for p in 1:N
        boundary[p] && continue
        any(k -> (j = indices[k]; boundary[j] && Int(tags[j]) in closes), ranges[p]) && (role[p] = 0x02)
    end
    for (from, to) in ((0x02, 0x01), (0x01, 0x03))
        next = copy(role)
        for p in 1:N
            (boundary[p] || role[p] != 0) && continue
            any(k -> role[indices[k]] == from, ranges[p]) && (next[p] = to)
        end
        role = next
    end
    return count(p -> !boundary[p] && role[p] == 0, 1:N)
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

After the grid, before the flux: whether the switch projects the plain weights (`params`, the run's own copy, gets
`:Scheme_conservative_plain_weights => true`) and, for hand-back without the projection under `:auto`, HyperCloudCore's
plain-pair tolerance (`context[:HandbackPlainTolerance]`, read by `_run_flux`). A user-set key is kept.
"""
function _plan_plain_weights!(wc::_WallConservation, params::ParamDict, context::Dict, run, pg, adaptivity)
    closing = _closing_tags(pg.geometry.bc_map)
    (wc.closure === :none || isempty(closing)) && return wc
    handback = wc.closure === :handback
    user = get(params, :Scheme_conservative_plain_weights, nothing)
    if user !== nothing
        user === true || (wc.plain_note = "the projection is off (:Scheme_conservative_plain_weights => $(repr(user)))")
    elseif (why = _projection_blocker(params, run, pg, adaptivity)) !== nothing
        wc.plain_note = "no plain-weight projection: " * why
    else
        wc.rows = _plain_rows(pg, closing)
        if wc.mode === :strict || wc.rows <= wc.max_rows
            params[:Scheme_conservative_plain_weights] = true
            wc.projected = true
        else
            wc.plain_note = "plain-weight projection skipped: $(wc.rows) plain rows (estimate) > the limit " *
                            "$(_count(wc.max_rows)) of :Wall_conservation_max_rows"
        end
    end
    # (hand-back without the projection: `:strict` keeps HyperCloudCore's error for non-opposing plain pairs, `:auto`
    # runs on and reports the measured defect)
    handback && !wc.projected && user !== true && wc.mode === :auto && (context[:HandbackPlainTolerance] = Inf)
    return wc
end

_count(x::Real) = isfinite(x) ? string(round(Int, x)) : "Inf"
_tags(pairs::Vector{<:Pair}) = _tag_list(first.(pairs))

"""
    _report_wall_conservation(wc, context, run, pg)

After the scheme: prepares the scheme's geometry once when the switch projects or hand-back runs (the projection and
the plain-pair defect; the first step finds them prepared), and logs the summary line of the switch: the closure per tag,
the projection (rows, seconds), the expected mass drift, and the warnings of the fallbacks and of a skipped projection.
"""
function _report_wall_conservation(wc::_WallConservation, context::Dict, run, pg)
    head = "Wall conservation ($(repr(wc.mode)))"
    setkeys = isempty(wc.set) ? "" : " (set: " * join(("$(repr(k)) => $(repr(v))" for (k, v) in wc.set), ", ") * ")"
    if wc.closure === :none
        @info "$head: no diffuse wall left at the default closure; nothing to close$setkeys."
        return nothing
    end
    scheme = context[:Scheme]
    prepare = !(run isa _DeviceRun) && scheme isa MUSCL && (wc.projected || wc.closure === :handback)
    prepare && (wc.seconds = @elapsed HyperCloudCore.prepare_geometry!(scheme, pg))
    plain = wc.projected ? "plain weights projected ($(wc.rows) rows, $(round(wc.seconds; sigdigits = 3)) s)" : wc.plain_note
    if wc.closure === :handback
        tags = sort!(filter(tag -> _handback_bc(pg.geometry.bc_map[tag]), collect(keys(pg.geometry.bc_map))))
        defect = isdefined(HyperCloudCore, :handback_plain_defect) ? HyperCloudCore.handback_plain_defect(scheme) : nothing
        line = "$head: hand-back on tags $(_tag_list(tags)), $plain"
        if wc.projected || defect === nothing || defect.defective == 0
            @info line * ", expected mass drift: round-off" *
                  (defect === nothing || wc.projected ? "" : " (measured plain-pair defect $(_sci(defect.rel)): reciprocal plain pairs)") * "$setkeys."
        else
            lo, hi = 0.5e-4 * defect.rel, 2e-3 * defect.rel
            @warn line * ". Measured plain-pair defect $(_sci(defect.rel)) ($(defect.defective) of $(defect.pairs) plain pairs " *
                  "not opposing): mass leaks through the plain pairs, expected drift about $(_sci(lo))…$(_sci(hi)) per unit " *
                  "time (0.5e-4…2e-3 × defect, measured on jittered clouds), not round-off. To project the plain weights, " *
                  "raise :Wall_conservation_max_rows above the estimated rows (cost grows like rows^1.8: ~5 min at 1.5e5 " *
                  "jittered 3-D rows), set :Scheme_conservative_plain_weights => true, or use :Wall_conservation => :strict$setkeys."
        end
        return nothing
    end
    # the fallback of `:auto`
    D = get_D(run.eq)
    parts = String[]
    isempty(wc.pair) || push!(parts, "pair closure on tags $(_tag_list(wc.pair)) ($plain)")
    isempty(wc.mirror) ||
        push!(parts, "mirror-only on tags $(_tags(wc.mirror)) (" * join(("tag $t: $r" for (t, r) in wc.mirror), "; ") * ")")
    msg = "$head: " * join(parts, "; ") * ". Hand-back is not used: $(wc.reason)."
    isempty(wc.pair) || D < 2 ||
        (msg *= " The pair closure conserves mass but biases the tangential wall momentum (about +39 % wall drag at walls " *
                "at rest with gas flowing along them; also at a sliding lid).")
    isempty(wc.mirror) ||
        (msg *= " Mirror-only walls do not conserve mass (1e-5…5e-4 relative drift per unit time measured in a closed box).")
    msg *= " " * _WALL_GUIDE * setkeys
    D < 2 && isempty(wc.mirror) ? (@info msg) : (@warn msg)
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
# The mass of a BGK run: the `:mass` statistic and the line at the end of the run
# =========================================================================

# The mass density of a stored macroscopic state
_mass_density(eq::BGKEquation, u) = u[1]
function _mass_density(eq::BGKMixture{D, M, T, L}, u) where {D, M, T, L}
    return sum(s -> eq.masses[s] * u[(s - 1) * (D + 2) + 1], 1:L)
end

"""
    _record_mass!(sim, eq, params, pg)

The `:mass` statistic of a BGK run, `Σ V ρ` over the stored particles per snapshot with the stored volumes (a host
reduction of the snapshots, no device work), and `:mass_drift`, the change relative to the first snapshot. Logs the
relative drift over the run with the simulated and the elapsed time, and warns above 1e-3 in a closed domain (every
active tag a wall; T213 threshold (a): at most 1e-3 over the run). Skipped (nothing stored) when the snapshots are
kinetic states (`:save_relax`), the volumes are not stored or the ghosts are kept.
"""
function _record_mass!(sim, eq, params::ParamDict, pg)
    (eq isa Union{BGKEquation, BGKMixture}) || return nothing
    (_save_relax(params) || !get(params, :remove_ghosts, true)) && return nothing
    haskey(sim.stats, :volumes) || return nothing
    volumes = sim.stats[:volumes]
    length(volumes) == length(sim.u) || return nothing
    T = eltype(sim.t)
    mass = T[sum(i -> first(V[i]) * _mass_density(eq, U[i]), eachindex(U); init = zero(T)) for (V, U) in zip(volumes, sim.u)]
    drift = (mass .- mass[1]) ./ mass[1]
    add_stat!(sim, :mass, mass, :time)
    add_stat!(sim, :mass_drift, drift, :time)
    d = last(drift)
    span = "t = $(sim.t[1]) → $(sim.t[end]), $(round(sim.stats[:Runtime][1]; digits = 2)) s"
    if abs(d) > 1e-3 && _closed_domain(pg, params)
        @warn "Mass drift over the run ($span): relative change $(_sci(d)) of Σ V ρ, above 1e-3 in a closed domain: " *
              "the run does not conserve mass (mirror-only diffuse walls leak; pair-closed walls need MLS volumes and, on non-lattice " *
              "clouds, plain weights). :Wall_conservation => :auto sets up a conserving closure. " * _WALL_GUIDE
    else
        @info "Mass drift over the run ($span): relative change $(_sci(d)) of Σ V ρ."
    end
    return nothing
end

# Whether no mass crosses the boundary: every active tag (of a boundary particle) is a wall (`MirrorBC`), no open flow
function _closed_domain(pg, params::ParamDict)
    haskey(params, :Boundary_open_flow) && return false
    N = pg.meta.N
    pg.meta.N_ghost == 0 && return true
    tags, boundary = host_view(pg.core.tags, N), host_view(pg.core.is_boundary, N)
    return all(i -> !boundary[i] || get(pg.geometry.bc_map, Int(tags[i]), nothing) isa MirrorBC, 1:N)
end
