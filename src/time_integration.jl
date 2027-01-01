export solve_equation, snapshot_field, DEFAULT_SNAPSHOT_FIELDS

"""
    NoFallbackGrad <: DivergenceInterpolator

Placeholder used by [`solve_equation`](@ref) when the time stepper exposes no
`divergence_interpolator`: the CFL estimate falls back to a first-order MLS fit and the
maximum consistency order is 1.
"""
struct NoFallbackGrad <: DivergenceInterpolator end
HyperCloudCore.scheme_order(::NoFallbackGrad) = 1          # (the CFL degree defaults to it, `update_size!` to a no-op)

# =========================================================================
# WHAT A RUN STORES BESIDES THE STATES: PER-PARTICLE ARRAYS OF THE GRID
# =========================================================================
"""
    snapshot_field(::Val{name}, pg::ParticleGrid) -> AbstractVector

The per-particle array of the grid that [`solve_equation`](@ref) stores with every snapshot for `name` in its
`snapshot_fields` (as a statistic that keeps all dimensions, converted to the run's float type; the ghosts are left out
with the positions when `remove_ghosts` is set). The array may live on a device and be longer than the particle count
(the first `pg.meta.N` entries are read). Defined names:

- `:volumes`: the particle volumes (`Σ V u` is the discrete mass of a moving or adapted cloud);
- `:particle_orders`: the consistency order of every particle after the last step (lowered by MOOD);
- `:neighbor_counts`: the number of neighbours;
- `:is_boundary`: 1 for a ghost (boundary) particle, 0 for an interior one;
- `:tags`: the boundary tag (0 for an interior particle);
- `:wall_distances`: the distance of a ghost to its wall.

A method for another `name` makes it available (`HyperCloud.snapshot_field(::Val{:my_field}, pg) = …`).
"""
snapshot_field(::Val{name}, pg::ParticleGrid) where {name} =
    throw(ArgumentError("no snapshot field :$name (defined: :volumes, :particle_orders, :neighbor_counts, :is_boundary, :tags, " *
                        ":wall_distances; add a method of HyperCloud.snapshot_field for another one)"))
snapshot_field(::Val{:volumes}, pg::ParticleGrid) = pg.core.volumes
snapshot_field(::Val{:particle_orders}, pg::ParticleGrid) = pg.core.particle_orders
snapshot_field(::Val{:neighbor_counts}, pg::ParticleGrid) = pg.neighbor.counts
snapshot_field(::Val{:is_boundary}, pg::ParticleGrid) = pg.core.is_boundary
snapshot_field(::Val{:tags}, pg::ParticleGrid) = pg.core.tags
snapshot_field(::Val{:wall_distances}, pg::ParticleGrid) = pg.core.wall_distances

"The per-particle arrays [`solve_equation`](@ref) stores with every snapshot by default: `(:volumes, :particle_orders)`."
const DEFAULT_SNAPSHOT_FIELDS = (:volumes, :particle_orders)

"""
    MOOD_DIAGNOSTIC_FIELDS

The per-particle fields [`solve_equation`](@ref) stores with every snapshot when the stepper records MOOD diagnostics
(`:MOOD_diagnostics => true`; HyperCloudCore's `MOODDiagnostics`). Each holds what happened in the steps **since the
previous snapshot** (the first snapshot, `t = 0`, holds zeros): the record is reset after every snapshot.

- `:mood_steps`: the number of those steps (the same value for every particle: `mood_dropped_steps ./ mood_steps` is the
  share of the interval a particle spent below the order of the scheme);
- `:mood_rejections`, `:mood_reasons`: rejected candidates and the OR of their reason bits (`mood_reasons()`, stored as
  a number; `mood_reason_names(Int(x))` names them);
- `:mood_component`, `:mood_violation`, `:mood_range`, `:mood_scale`, `:mood_tolerance`, `:mood_relative_violation`,
  `:mood_transport`: the worst rejection of the particle (the component counts through the blocks of a block state;
  `:mood_transport` is `NaN` where the candidate had no implicit part);
- `:mood_drops`, `:mood_floor_rejections`: order decrements and rejections at order 1;
- `:mood_dropped_steps`, `:mood_lowered_steps`, `:mood_lowered_edges`: steps below the order of the scheme, steps with
  an edge below it, the summed share of such edges (with `EPD2` edges two hops from a drop run lowered).

All of them are stored unless `snapshot_fields` names some (then only those, e.g. `(:volumes, :mood_drops,
:mood_reasons)`): a field costs one value per particle, stored component and snapshot.

A method without MOOD (`:MOOD_criterion => :none`: an unlimited scheme, a limiter) has nothing to record: its run stores
none of the fields and no metadata entry, also when `:MOOD_diagnostics` is set and `snapshot_fields` names some (an
`@info` line says so), so the methods of a sweep can share the key. Naming a diagnostic field without
`:MOOD_diagnostics => true` is an error before the run.

The rejections per component of every interval are in the run's metadata, `sim.metadata[:mood_diagnostics]`
(`:component_rejections`, one vector per stored snapshot; with `:reasons`, the bits by name, `:components` and
`:blocks`). A run resumed from a checkpoint starts its record at the resume: the interval it resumed in is partial, and
the per-component vectors of the snapshots before it are zero.
"""
const MOOD_DIAGNOSTIC_FIELDS = (:mood_steps, :mood_rejections, :mood_reasons, :mood_component, :mood_violation, :mood_range, :mood_scale,
                                :mood_tolerance, :mood_relative_violation, :mood_transport, :mood_drops, :mood_floor_rejections,
                                :mood_dropped_steps, :mood_lowered_steps, :mood_lowered_edges)

# The MOOD diagnostics of a run: the stepper's record and, per snapshot slot, the rejections per component
struct _MoodRecorder{DG}
    d::DG
    components::Vector{Vector{Int}}
end
_mood_recorder(timestepper, nslots::Int) = _recorder_of(mood_diagnostics(timestepper), nslots)
# Whether the run asked for the diagnostics: the key of its parameters, or a hand-built MOOD object with the flag. (A
# method without MOOD gets `MOOD()` from the builder, and its stepper holds no record whatever was asked.)
_mood_requested(timestepper, params) = get(params, :MOOD_diagnostics, false) === true || _mood_flag(timestepper)
_mood_flag(ts) = hasproperty(ts, :mood) ? ts.mood.diagnostics : (hasproperty(ts, :stages) && _mood_flag(ts.stages))
_recorder_of(::Nothing, nslots::Int) = nothing
_recorder_of(d, nslots::Int) = _MoodRecorder(d, [Int[] for _ in 1:nslots])
# The fields of the interval since the last snapshot, by name (host vectors over the `N` particles of the grid; the
# record holds the particles of the last step: after a change of the particle count the new ones have no record)
function _mood_fields(rec::_MoodRecorder, N::Int)
    f = mood_diagnostic_fields(rec.d)
    # (before the first step the record is empty: zeros, and no transport value)
    function fit(k, v)
        length(v) == N && return v
        w = fill(k === :transport ? eltype(v)(NaN) : zero(eltype(v)), N)
        copyto!(w, 1, v, 1, min(N, length(v)))
        return w
    end
    return (; mood_steps = fill(rec.d.steps[], N), (Symbol(:mood_, k) => fit(k, v) for (k, v) in pairs(f))...)
end
# After a snapshot: the per-component rejections of its interval, and the record starts again
function _mood_snapshot!(rec::_MoodRecorder, k::Int)
    rec.components[k] = mood_component_rejections(rec.d)
    reset_mood_diagnostics!(rec.d)
    return nothing
end
_mood_snapshot!(::Nothing, k::Int) = nothing
_mood_metadata!(meta, ::Nothing, taken) = meta
function _mood_metadata!(meta, rec::_MoodRecorder, taken)
    # (a slot without a record, the first snapshot or one before a resume: zeros)
    n = rec.d.W * max(rec.d.nb[], 1)
    meta[:mood_diagnostics] = Dict{Symbol, Any}(
        :component_rejections => [length(c) == n ? c : zeros(Int, n) for c in rec.components[taken]],
        :reasons    => Dict{Symbol, Int}(k => Int(v) for (k, v) in pairs(mood_reasons())),
        :components => rec.d.W,
        :blocks     => rec.d.nb[])
    return meta
end

# `:snapshot_fields` of a runner's parameters (a name, or a tuple or vector of names; `default` without the key)
function _snapshot_fields(params::AbstractDict, default = DEFAULT_SNAPSHOT_FIELDS)
    f = get(params, :snapshot_fields, default)
    f isa Symbol && (f = (f,))
    (f isa Union{Tuple, AbstractVector} && all(x -> x isa Symbol, f)) ||
        throw(ArgumentError(":snapshot_fields must be a field name or a tuple or vector of names (Symbols), got $(repr(f))"))
    return Tuple(f)
end

# The storage of the snapshot fields, one slot per snapshot (in the order of `names`; an unknown name fails here, before
# the run). With the MOOD diagnostics of the stepper (`recorder`) their fields are stored as well. Without a record:
# a run that asked for the diagnostics (`requested`) but whose method has no MOOD stores none of them, also not the
# ones `names` picks (there is nothing to record: a sweep over methods with and without MOOD shares the key); naming
# one without asking for the diagnostics is an error.
function _field_storage(names, pg::ParticleGrid{D, M, T}, nslots::Int, recorder = nothing; requested::Bool = false) where {D, M, T}
    all(n -> n isa Symbol, names) || throw(ArgumentError("snapshot_fields must be field names (Symbols), got $(repr(names))"))
    allunique(names) || throw(ArgumentError("snapshot_fields names a field twice: $(repr(names))"))
    if recorder === nothing
        picked = filter(n -> n in MOOD_DIAGNOSTIC_FIELDS, collect(names))
        if requested
            @info ":MOOD_diagnostics is set, but this method has no MOOD (`:MOOD_criterion => :none`): there is nothing to " *
                  "record, and the run stores no MOOD diagnostic fields" * (isempty(picked) ? "." : " ($(join(repr.(picked), ", ")) of :snapshot_fields are left out).")
            names = filter(n -> !(n in MOOD_DIAGNOSTIC_FIELDS), collect(names))
        elseif !isempty(picked)
            throw(ArgumentError("snapshot field$(length(picked) == 1 ? "" : "s") $(join(repr.(picked), ", ")): MOOD diagnostics are stored only for a run " *
                                "with `:MOOD_diagnostics => true` and a method with MOOD (`:MOOD_criterion`), i.e. a stepper whose " *
                                "`MOOD` object was built with `diagnostics = true`"))
        end
    end
    for n in names
        n in MOOD_DIAGNOSTIC_FIELDS || snapshot_field(Val(n), pg)
    end
    # (all diagnostic fields, unless `names` picks some of them)
    all_names = (recorder === nothing || any(n -> n in MOOD_DIAGNOSTIC_FIELDS, names)) ? Tuple(names) : (Tuple(names)..., MOOD_DIAGNOSTIC_FIELDS...)
    return [n => Vector{Vector{T}}(undef, nslots) for n in all_names]
end
# Stores the snapshot fields of slot `k`: the particles `idx` of every field (the same as the positions); the MOOD
# diagnostics of the interval since the last snapshot, whose record starts again
function _save_fields!(fields, k::Int, pg::ParticleGrid{D, M, T}, idx, recorder = nothing) where {D, M, T}
    mood = recorder === nothing ? nothing : _mood_fields(recorder, pg.meta.N)
    for (name, store) in fields
        a = name in MOOD_DIAGNOSTIC_FIELDS ? getproperty(mood, name) : host_view(snapshot_field(Val(name), pg), pg.meta.N)
        store[k] = T[T(a[i]) for i in idx]
    end
    _mood_snapshot!(recorder, k)
    return nothing
end
# Literal runner parameters can be stored in a config and hashed by the same rules as other parameters.
_patch_objects(p::PatchLoad) = (p,)
function _patch_objects(specs::AbstractDict)
    return Tuple(map(sort!(collect(keys(specs)))) do tag
        spec = specs[tag]
        PatchLoad(tag, spec[:facets]; center = get(spec, :center, nothing), fit_degree = get(spec, :fit_degree, 1),
                  reference_pressure = get(spec, :reference_pressure, 0))
    end)
end
function _patch_objects(specs::Union{Tuple, AbstractVector})
    all(p -> p isa PatchLoad, specs) || throw(ArgumentError("patch_loads needs PatchLoad objects or a dictionary keyed by tag"))
    return Tuple(specs)
end

_prepare_patch_load_budget!(eq, pg, params) =
    prepare_patch_loads!(eq, pg, _patch_objects(get(params, :patch_loads, ())))

_patch_components(D) = D == 1 ? (:fx,) : D == 2 ? (:fx, :fy, :torque) : (:fx, :fy, :fz, :tx, :ty, :tz)
_patch_name(tag, component) = Symbol(:patch_, tag, :_, component)

function _patch_storage(patches, fields, pg::ParticleGrid{D, M, T}, slots) where {D, M, T}
    allunique(p.tag for p in patches) || throw(ArgumentError("patch_loads repeats a boundary tag"))
    names = _patch_components(D)
    return map(patches) do p
        for component in names
            name = _patch_name(p.tag, component)
            any(f -> first(f) === name, fields) &&
                throw(ArgumentError("snapshot field :$name collides with a patch load statistic"))
        end
        # Save the definition in the solver's precision, in quadrature order.
        quad = HyperCloudCore._patch_quadrature(pg, p)
        definition = (; points = copy(quad.points), normals = copy(quad.normals), weights = copy(quad.weights),
                      quad.center, quad.degree, quad.reference_pressure)
        (; p.tag, definition, width = length(names), samples = Vector{Vector{T}}(undef, slots))
    end
end

function _save_patch_loads!(evaluate, patches, data, k)
    for (p, record) in zip(patches, data)
        load = evaluate(p)
        record.samples[k] = [load.force..., load.torque...]
    end
    return nothing
end

function _patch_statistics!(sim, pg::ParticleGrid{D, M, T}, data, taken) where {D, M, T}
    for record in data, (j, name) in enumerate(_patch_components(D))
        add_stat!(sim, _patch_name(record.tag, name), T[record.samples[k][j] for k in taken], :time)
    end
    return sim
end

# The dataset of a run (PDEStudioCore's `LSimData`): the stored snapshots (the slots that were reached), the run's
# metadata and its statistics with the dimensions each keeps
function _run_result(xs, us, ts, fields, k_step::Int, elapsed::Real, pg::ParticleGrid, tmax::Real, params, checkpoint, xmins, xmaxs,
                     recorder = nothing; patch_data = ())
    taken = findall(k -> isassigned(us, k), eachindex(us))
    xs, us, ts = xs[taken], us[taken], ts[taken]
    T = eltype(ts)
    mins = something(xmins, _domain_bounds(pg)[1])
    maxs = something(xmaxs, _domain_bounds(pg)[2])
    meta = _mood_metadata!(run_metadata(T, k_step, last(ts), tmax; final_state = last(us), checkpoint = checkpoint), recorder, taken)
    sim = create_sim_data(xs, us, ts, params; xmins = Tuple(mins), xmaxs = Tuple(maxs), tmin = zero(T), tmax = tmax, metadata = meta)
    add_stat!(sim, :Runtime, Float64(elapsed), Symbol[])
    add_stat!(sim, :k_step, k_step, Symbol[])
    add_stat!(sim, :final_particle_count, pg.meta.N, Symbol[])
    add_stat!(sim, :particle_count, [length(x) for x in xs], :time)
    for (name, store) in fields
        add_stat!(sim, name, store[taken], :all)
    end
    _body_statistics!(sim, pg, ts)
    return _patch_statistics!(sim, pg, patch_data, taken)
end

"""
    BODY_STATISTICS

The statistics a run stores for a free body of its domain (HyperCloudCore's `free_body`), one value per snapshot:
`:body_x`, `:body_y`, `:body_z` (the centre of mass), `:body_angle` (2-D: the angle the body has turned by, not
wrapped), `:body_vx`, …, `:body_omega` (2-D), `:body_fx`, …, `:body_force` (the size of the fluid's force),
`:body_torque` (2-D, about the centre of mass), `:body_wx`, `:body_wy`, `:body_wz` (3-D: the angular velocity), `:body_tx`,
`:body_ty`, `:body_tz` (3-D: the torque of the fluid about the centre of mass) and `:body_contact` (the size of the
contact force). A second body's are `:body2_x`, … The trajectory of every time step is in the run's metadata, `sim.metadata[:bodies]` (a vector with
one `Dict` per body: `:time`, `:center`, `:angle`, `:velocity`, `:angular_velocity`, `:force`, `:torque`,
`:contact_force`, and the body's `:mass`, `:inertia` and `:center_of_mass` in its own frame).
"""
const BODY_STATISTICS = (:body_x, :body_y, :body_z, :body_angle, :body_vx, :body_vy, :body_vz, :body_omega, :body_fx, :body_fy, :body_fz,
                         :body_force, :body_torque, :body_wx, :body_wy, :body_wz, :body_tx, :body_ty, :body_tz, :body_contact)

# The free bodies of the run: their states at the snapshot times as statistics, their trajectories in the metadata
function _body_statistics!(sim, pg::ParticleGrid{D, M, T}, ts) where {D, M, T}
    geom = pg.geometry
    (hasproperty(geom, :pieces) && has_free_bodies(geom)) || return sim
    axes = (:x, :y, :z)
    records = Dict{Symbol, Any}[]
    for (j, b) in enumerate(free_bodies(geom))
        name(s) = j == 1 ? Symbol(:body_, s) : Symbol(:body, j, :_, s)
        st = [body_state(b, t) for t in ts]
        for d in 1:D
            add_stat!(sim, name(axes[d]), T[s.center[d] for s in st], :time)
            add_stat!(sim, name(Symbol(:v, axes[d])), T[s.velocity[d] for s in st], :time)
            add_stat!(sim, name(Symbol(:f, axes[d])), T[s.force[d] for s in st], :time)
        end
        add_stat!(sim, name(:force), T[sqrt(sum(abs2, s.force)) for s in st], :time)
        add_stat!(sim, name(:contact), T[sqrt(sum(abs2, s.contact_force)) for s in st], :time)
        if D == 3
            for d in 1:3
                add_stat!(sim, name(Symbol(:w, axes[d])), T[s.angular_velocity[d] for s in st], :time)
                add_stat!(sim, name(Symbol(:t, axes[d])), T[s.torque[d] for s in st], :time)
            end
        elseif D == 2
            add_stat!(sim, name(:angle), T[s.angle for s in st], :time)
            add_stat!(sim, name(:omega), T[s.angular_velocity for s in st], :time)
            add_stat!(sim, name(:torque), T[s.torque for s in st], :time)
        end
        h = body_history(b)
        push!(records, Dict{Symbol, Any}(:time => h.time, :center => h.center, :angle => h.angle, :velocity => h.velocity,
                                         :angular_velocity => h.angular_velocity, :force => h.force, :torque => h.torque,
                                         :contact_force => h.contact_force, :mass => b.mass, :inertia => b.inertia,
                                         :center_of_mass => b.com))
    end
    sim.metadata[:bodies] = records
    return sim
end
# The bounds of the domain (the dataset's extent): the geometry's box, else the canvas of the computational domain
_domain_bounds(pg::ParticleGrid) = hasproperty(pg.geometry, :mins) ? (pg.geometry.mins, pg.geometry.maxs) :
                                                                      (pg.domain.canvas_mins, pg.domain.canvas_maxs)

# Largest absolute component of a stored state (NaN or Inf if any component is not finite).
function _max_abs(states::AbstractVector)
    m = zero(eltype(eltype(states)))
    for u in states, c in u
        isfinite(c) || return oftype(m, Inf)
        m = max(m, abs(c))
    end
    return m
end

# The step does not see every blow-up (fixed steps, constant wave speeds, CFL estimates that skip NaN
# particles), so every stored state is checked as well. Returns `(blown_up, growth_warned)`.
function _check_snapshot(state, t, tmax, k_step, u0_scale, growth_warned::Bool; final::Bool = false)
    scale = _max_abs(state)
    if !isfinite(scale)
        @warn "solve_equation: the state at t = $t is not finite (blown up)" *
              (final ? "." : "; the run stopped before tmax = $tmax after $k_step steps. The data end at t = $t.")
        return true, growth_warned
    elseif !growth_warned && u0_scale > 0 && scale > 1e8 * u0_scale
        @warn "solve_equation: at t = $t the state is $(scale / u0_scale) times larger than at t = 0; " *
              "the run is probably unstable."
        return false, true
    end
    return false, growth_warned
end

"""
    saveData!(xs_storage, us_storage, ts_storage, snap_idx, pg, current_t, remove_ghosts; fields = (), snapshot_state = identity, diagnostics = nothing)

Extracts and archives the simulation state at a specific snapshot index.

# Details
- Records the current time into `ts_storage`.
- If `remove_ghosts` is true, it filters out boundary particles and saves only the active domain core. Otherwise, it copies the entire grid.
- Allocates new state and position vectors for the targeted snapshot and copies the corresponding views from the particle grid.
- `fields`: `name => storage` pairs; slot `snap_idx` of each storage gets the grid's [`snapshot_field`](@ref) `name` of the
  same particles.
- `snapshot_state`: the stored value of a particle's state `u` is `snapshot_state(u)` (e.g. the macroscopic moments of
  a kinetic state); `identity` stores the state.
- `diagnostics`: the recorder of the stepper's MOOD diagnostics, whose fields ([`MOOD_DIAGNOSTIC_FIELDS`](@ref)) are
  among `fields` (set by `solve_equation`).
"""
function saveData!(
    xs_storage::AbstractVector, 
    us_storage::AbstractVector, 
    ts_storage::AbstractVector, 
    snap_idx::Int, 
    pg::ParticleGrid{D, M, T}, 
    current_t::Real, 
    remove_ghosts::Bool;
    fields = (),
    snapshot_state::F = identity,
    diagnostics = nothing
) where {D, M, T, F}
    
    rho_array = host_view(pg.rhos, pg.meta.N)
    _save_snapshot!(idx -> _stored_states(snapshot_state, view(rho_array, idx)), xs_storage, us_storage, ts_storage, fields, snap_idx,
                    pg, current_t, remove_ghosts, diagnostics)
    return nothing
end

# Stores snapshot `k`: the time, the positions and `stored(idx)`, the stored values of the particles `idx` (the interior
# ones with `remove_ghosts`, else all), and the snapshot fields of the same particles
function _save_snapshot!(stored::F, xs, us, ts, fields, k::Int, pg::ParticleGrid{D, M, T}, t, remove_ghosts::Bool, recorder = nothing) where {F, D, M, T}
    N  = pg.meta.N
    ts[k] = T(t)
    idx = remove_ghosts ? findall(!, host_view(pg.core.is_boundary, N)) : (1:N)
    xs[k] = Vector{Space{D, T}}(view(host_view(get_positions(pg), N), idx))
    us[k] = stored(idx)
    _save_fields!(fields, k, pg, idx, recorder)
    return nothing
end

# The stored values of a snapshot's states: a copy of the states, or `f` of each
_stored_states(::typeof(identity), states) = collect(states)
_stored_states(f::F, states) where {F} = [f(u) for u in states]

"""
    solve_equation(timestepper, eq, pg, tmax, dt; kwargs...) -> LSimData

The primary simulation orchestrator governing the main time-stepping loop. 

# Arguments
- `timestepper::TimeStepper`: The selected Runge-Kutta or IMEX time integrator.
- `eq::HyperbolicPDE`: The physical equation system.
- `pg::ParticleGrid`: The active mesh-free domain configuration.
- `tmax::Real`: The final simulation time.
- `dt::Real`: The baseline time step.

# Keyword Arguments
- `is_cfl::Bool`: If true, `dt` is treated as a CFL number, and the physical time step is dynamically computed at each iteration using the grid and interpolator properties.
- `snapshots::Integer`: The number of output intervals (at least 1); `snapshots + 1` states are stored, including `t = 0`.
- `remove_ghosts::Bool`: Strips boundary/ghost particles from the returned snapshot data if true.
- `show_progress::Bool`: Toggles visual progress tracking.
- `progress_interval::Real`: Sets the refresh rate (in seconds) for logging the simulation's progress and calculating the ETA.
- `adaptivity`: a `ParticleAdaptivity` applied between steps (particle insertion/merging on moving grids), or `nothing`.
- `checkpoint`: a [`Checkpointing`](@ref) (or `nothing`): the state of the run is saved to its file every `every` seconds
  of wall time, and a run that finds the file resumes from it (the grid, the states and the snapshots stored so far are
  restored before the first step; the initial conditions set before are overwritten) and continues bit for bit as the
  run that wrote it would have. The file stays after the run (`remove_checkpoint`).
- `snapshot_fields`: the per-particle arrays of the grid stored with every snapshot ([`snapshot_field`](@ref) names,
  default [`DEFAULT_SNAPSHOT_FIELDS`](@ref) `= (:volumes, :particle_orders)`; `()` stores none). A stepper that records
  MOOD diagnostics (a `MOOD` object with `diagnostics = true`, `:MOOD_diagnostics => true`) adds
  [`MOOD_DIAGNOSTIC_FIELDS`](@ref): what MOOD rejected and why in the steps since the previous snapshot.
- `snapshot_state`: what is stored of a particle's state `u`: `snapshot_state(u)` (default `identity`, the state; e.g.
  `u -> moments(eq, u)` stores the macroscopic moments of a kinetic state). The blow-up check runs on the stored values.
- `params`: the parameters of the run, the dataset's `params` (they name its cache file in PDEStudioCore's pipeline).
- `xmins`, `xmaxs`: the extent of the dataset (default: the box of the grid's geometry).

# Returns
- The run as a PDEStudioCore `LSimData`: `sim.x[k]`, `sim.u[k]`, `sim.t[k]` of the stored snapshots (the ones reached: a
  run that stopped early has fewer than `snapshots + 1`), the metadata of the run (`run_metadata`: versions, backend,
  steps, the time reached, `:stopped_early`, `:finite`, `:restarts`) and its statistics, each registered with the
  dimensions it keeps: `:Runtime` (wall time of the loop in seconds) and `:k_step` (steps), both over all attempts of a
  resumed run, `:final_particle_count` (numbers), `:particle_count` (the particles stored per snapshot) and every name
  of `snapshot_fields` (one value per particle and snapshot, aligned with `sim.x[k]`).
- With `patch_loads` (a `PatchLoad` or collection), snapshot force components `:patch_<tag>_fx`, etc.,
  a scalar `:patch_<tag>_torque` in 2-D, and torque components `:patch_<tag>_tx`, etc. in 3-D.
  Loads use the stored state and its ghosts even when `remove_ghosts = true`. Every facet requires
  ghost support from the specified tag. A manual checkpoint resume must use the same patch
  definitions. For an explicit memory reservation, call `prepare_patch_loads!` before `reserve!`.

The loop stops early with a warning that gives the time reached if the time step collapses (below `max(1e-12, 4 eps(T)) tmax`)
or is not finite, or if a stored snapshot is not finite (a blown-up state; this also covers fixed time steps
and equations with constant wave speeds, whose step never collapses). Every stored snapshot is checked,
the final one included. The last stored state is the one at that time, and the snapshots that were not
reached are not part of the dataset. Each blow-up is reported once (the final slot of a stopped run is not checked again).
A snapshot that grew by more than a factor `1e8` over the initial state gives a warning (once) but does not stop
the run. An infinite CFL step with a finite state and a finite CFL number (no wave moves) advances straight to
`tmax`; an infinite CFL number (or fixed step) stops at once.
"""
function solve_equation(
    timestepper::TimeStepper,
    eq::HyperbolicPDE{D, M, T},
    pg::ParticleGrid{D, M, T},
    tmax::Real,
    dt::Real;
    is_cfl::Bool = false,
    snapshots::Integer = 10,
    remove_ghosts::Bool = false,
    show_progress::Bool = true,
    progress_interval::Real = 1.0,
    adaptivity::Union{Nothing, ParticleAdaptivity} = nothing,
    checkpoint::Union{Nothing, Checkpointing} = nothing,
    snapshot_fields = DEFAULT_SNAPSHOT_FIELDS,
    snapshot_state::F = identity,
    params::AbstractDict = ParamDict(),
    patch_loads = get(params, :patch_loads, ()),
    xmins = nothing,
    xmaxs = nothing
) where {D, M, T, F}
    # the stored value of a state (the state, or `snapshot_state` of it: e.g. the moments of a kinetic state)
    R  = snapshot_state === identity ? State{M, T} : Base.promote_op(snapshot_state, State{M, T})
    isconcretetype(R) || (R = typeof(snapshot_state(zero(State{M, T}))))
    xs, us, ts = _snapshot_slots(Space{D, T}, R, T, snapshots)
    recorder = _mood_recorder(timestepper, snapshots + 1)
    fields = _field_storage(snapshot_fields, pg, snapshots + 1, recorder; requested = _mood_requested(timestepper, params))
    patches = _patch_objects(patch_loads)
    patch_data = _patch_storage(patches, fields, pg, snapshots + 1)
    div_interp = hasproperty(timestepper, :divergence_interpolator) ? timestepper.divergence_interpolator : NoFallbackGrad()

    # (the content form of the Lagrangian movers keeps the scheme's volumes between the steps: the management must not
    # replace them all with the estimator's)
    own_volumes = adaptivity !== nothing && keeps_own_volumes(timestepper, pg)
    step!(t, d) = (timestepper(eq, pg, t, d);
                   adaptivity === nothing || adapt_particles!(pg, adaptivity, scheme_order(div_interp); own_volumes = own_volumes); nothing)
    function save!(k, t)
        _save_patch_loads!(p -> patch_load(eq, pg, p), patches, patch_data, k)
        saveData!(xs, us, ts, k, pg, t, remove_ghosts; fields, snapshot_state, diagnostics = recorder)
        return us[k]
    end
    resume = _resume!(ck -> restore_checkpoint!(pg, ck), checkpoint, xs, us, ts, fields; patch_data)
    k_step, elapsed_time = _time_loop(step!, () -> get_time_step(pg, eq, div_interp), save!,
                                      () -> isfinite(_max_abs(host_view(pg.rhos, pg.meta.N))),
                                      T(tmax), T(dt), is_cfl, Int(snapshots), show_progress, progress_interval;
                                      _checkpoint_kw(checkpoint, () -> checkpoint_state(pg), xs, us, ts, fields, patch_data, resume)...)
    return _run_result(xs, us, ts, fields, k_step, elapsed_time, pg, tmax, params, checkpoint, xmins, xmaxs, recorder; patch_data)
end

# The `snapshots + 1` slots of the stored positions, values and times
function _snapshot_slots(::Type{X}, ::Type{R}, ::Type{T}, snapshots::Integer) where {X, R, T}
    snapshots >= 1 || throw(ArgumentError("snapshots must be ≥ 1 (the number of output intervals), got $snapshots"))
    return Vector{Vector{X}}(undef, snapshots + 1), Vector{Vector{R}}(undef, snapshots + 1), Vector{T}(undef, snapshots + 1)
end

# The checkpoint keywords of `_time_loop`: the resumed loop state, the writer of a checkpoint (the solver state from
# `state()`) and its interval
_checkpoint_kw(::Nothing, state, xs, us, ts, fields, patch_data, resume) = (; resume)
_checkpoint_kw(ck::Checkpointing, state, xs, us, ts, fields, patch_data, resume) =
    (; resume, checkpoint! = loop -> _write_checkpoint(ck, state(), loop, xs, us, ts, fields; patch_data), every = ck.every)

"""
    solve_equation(timestepper::BlockTimeStepper, eq, pg, bs::BlockState, tmax, dt; reduce, kwargs...)

The time loop of [`solve_equation`](@ref) for the block pipeline: the block state `bs` is advanced, and the
stored snapshots hold `reduce(Y, N, nb, i)` per particle (the macroscopic moments, e.g.
`(Y, N, nb, i) -> block_moments(bk, Y, N, nb, i)`; a kernel function, run on the storage of the state and copied to the
host), never the full distribution; `adaptivity` is applied between steps on every block. The other keywords and the
returned `LSimData` as for the standard pipeline (a `checkpoint` saves and restores the block state with the
grid).
"""
function solve_equation(
    timestepper::BlockTimeStepper,
    eq::HyperbolicPDE{D, W, T},
    pg::ParticleGrid{D, W, T},
    bs::BlockState{W, T},
    tmax::Real,
    dt::Real;
    reduce,
    is_cfl::Bool = false,
    snapshots::Integer = 10,
    remove_ghosts::Bool = false,
    show_progress::Bool = true,
    progress_interval::Real = 1.0,
    adaptivity::Union{Nothing, ParticleAdaptivity} = nothing,
    checkpoint::Union{Nothing, Checkpointing} = nothing,
    snapshot_fields = DEFAULT_SNAPSHOT_FIELDS,
    params::AbstractDict = ParamDict(),
    patch_loads = get(params, :patch_loads, ()),
    xmins = nothing,
    xmaxs = nothing,
    open_flow = nothing
) where {D, W, T}
    # the type of the reduction from particle 1's blocks (a host copy of nb states, not of the state)
    R = open_flow === nothing ? typeof(reduce(Array(copy(view(parent(bs.data), 1:bs.N[]:(bs.nb * bs.N[])))), 1, bs.nb, 1)) :
                                SVector{D + 2, T}
    xs, us, ts = _snapshot_slots(Space{D, T}, R, T, snapshots)
    recorder = _mood_recorder(timestepper, snapshots + 1)
    fields = _field_storage(snapshot_fields, pg, snapshots + 1, recorder; requested = _mood_requested(timestepper, params))
    patches = _patch_objects(patch_loads)
    patch_data = _patch_storage(patches, fields, pg, snapshots + 1)
    div_interp = timestepper.stages.divergence_interpolator
    # the reduction of every particle on the storage of the state (a kernel), copied to the host: a snapshot moves
    # (D + 2) N values, not the state
    moments = HyperCloudCore.Growable{R}(typeof(parent(bs.data)).name.wrapper)
    function reduce_all!()
        N = pg.meta.N
        HyperCloudCore.ensure_capacity!(moments, N)
        foreach_particle(_block_reduce_all!, get_backend(), N, (moments, bs.data, bs.N[], bs.nb, reduce))
        return host_view(parent(moments), N)
    end

    step!(t, d) = (timestepper(eq, pg, bs, t, d);
                   adaptivity === nothing || adapt_particles!(pg, adaptivity, scheme_order(div_interp), bs); nothing)
    function save!(k, t)
        _save_patch_loads!(p -> patch_load(eq, pg, p, bs; timestepper), patches, patch_data, k)
        _save_block_data!(xs, us, ts, fields, k, pg, t, remove_ghosts, reduce_all!(), recorder)
        return us[k]
    end
    finite()    = all(m -> all(isfinite, m), reduce_all!())
    restore!(ck) = _open_restore!(s -> restore_checkpoint!(pg, bs, s), open_flow, ck, pg, (timestepper, bs))
    resume = _resume!(restore!, checkpoint, xs, us, ts, fields; patch_data)
    k_step, elapsed_time = _time_loop(step!, () -> get_time_step(pg, eq, div_interp, bs), save!, finite,
                                      T(tmax), T(dt), is_cfl, Int(snapshots), show_progress, progress_interval;
                                      open_flow, _checkpoint_kw(checkpoint, () -> _open_checkpoint(open_flow, checkpoint_state(pg, bs)),
                                                                xs, us, ts, fields, patch_data, resume)...)
    sim = _run_result(xs, us, ts, fields, k_step, elapsed_time, pg, tmax, params, checkpoint, xmins, xmaxs, recorder; patch_data)
    return _open_metadata!(sim, open_flow)
end

"""
    solve_equation(devs::BlockDevices, eq, tmax, dt; reduce_partial, kwargs...)

The time loop of a block state split over devices: `devs(t, dt)` advances, and the stored snapshots hold the sum
over all blocks of the per-block contribution `reduce_partial(U, b)` (a kernel function of the state `U` of block `b`
of a particle, the moments: `(U, b) -> block_moments(bk, U, b)`), summed over every device's blocks and then on the host
(HyperCloudCore's `host_reduction`). The split stepper supports fixed and moving boundary pieces, including free bodies.
It supports pairwise conservative faces on static walls with prescribed temperatures, including velocity fields.
It excludes particle adaptivity and MOOD diagnostics. The other keywords and the returned
`LSimData` as for the block state (a `checkpoint` holds the blocks of all parts: it resumes on any split, or on
a single block state; the snapshot fields are those of the first part's grid, the same cloud on every part).
"""
function solve_equation(devs::BlockDevices{D, W, T}, eq, tmax::Real, dt::Real; reduce_partial, is_cfl::Bool = false,
                        snapshots::Integer = 10, remove_ghosts::Bool = false, show_progress::Bool = true, progress_interval::Real = 1.0,
                        checkpoint::Union{Nothing, Checkpointing} = nothing, snapshot_fields = DEFAULT_SNAPSHOT_FIELDS,
                        params::AbstractDict = ParamDict(), patch_loads = get(params, :patch_loads, ()),
                        xmins = nothing, xmaxs = nothing, open_flow = nothing) where {D, W, T}
    pg = first(devs.parts).pg                         # (every part holds the same cloud: the fields are read from the first)
    P  = typeof(reduce_partial(zero(State{W, T}), 1)) # (the type of the reduction, from the zero state)
    xs, us, ts = _snapshot_slots(Space{D, T}, P, T, snapshots)
    # Core refuses a split stepper with a MOOD recorder. With MOOD disabled, the diagnostic request is ignored as usual.
    fields = _field_storage(snapshot_fields, pg, snapshots + 1; requested = get(params, :MOOD_diagnostics, false) === true)
    patches = _patch_objects(patch_loads)
    patch_data = _patch_storage(patches, fields, pg, snapshots + 1)
    moments()   = open_flow === nothing ? host_reduction(reduce_partial, devs) : _open_snapshot_moments(devs)
    step!(t, d) = (devs(t, d); nothing)
    function save!(k, t)
        _save_patch_loads!(p -> patch_load(devs, p), patches, patch_data, k)
        _save_block_data!(xs, us, ts, fields, k, pg, t, remove_ghosts, moments())
        return us[k]
    end
    finite()    = all(m -> all(isfinite, m), moments())
    restore!(ck) = _open_restore!(s -> restore_checkpoint!(devs, s), open_flow, ck, pg, devs)
    resume = _resume!(restore!, checkpoint, xs, us, ts, fields; patch_data)
    k_step, elapsed_time = _time_loop(step!, () -> get_time_step(devs), save!, finite,
                                      T(tmax), T(dt), is_cfl, Int(snapshots), show_progress, progress_interval;
                                      open_flow, open_devices = devs,
                                      _checkpoint_kw(checkpoint, () -> _open_checkpoint(open_flow, checkpoint_state(devs)),
                                                     xs, us, ts, fields, patch_data, resume)...)
    sim = _run_result(xs, us, ts, fields, k_step, elapsed_time, pg, tmax, params, checkpoint, xmins, xmaxs; patch_data)
    return _open_metadata!(sim, open_flow)
end

# Kernel body (see HyperCloudCore's Backend.jl): the reduction of particle `i` over its blocks
@inline function _block_reduce_all!(i, out, Y, N, nb, reduce)
    @inbounds out[i] = reduce(Y, N, nb, i)
    return nothing
end
# The stored data of a block state: positions, the per-particle reductions (`moments`, on the host) and the snapshot fields
_save_block_data!(xs, us, ts, fields, k::Int, pg::ParticleGrid, t, remove_ghosts::Bool, moments, recorder = nothing) =
    _save_snapshot!(idx -> moments[idx], xs, us, ts, fields, k, pg, t, remove_ghosts, recorder)

# A test hook: the time loop throws right after the step with this number (counted over all attempts of a resumed run),
# before that step's snapshot and checkpoint, as a run that is killed there (0: never). What it throws: an error the
# runners catch (they return `nothing`, as for a failed run) unless a test sets an `InterruptException`, which they pass on.
const _INTERRUPT_AT_STEP = Ref(0)
const _INTERRUPT_EXCEPTION = Ref{Exception}(ErrorException("the run was killed (test hook _INTERRUPT_AT_STEP)"))

# The time loop itself: `step!(t, dt)` advances, `cfl_step()` is the CFL step, `save!(k, t)` stores snapshot `k` and
# returns the stored states, `state_finite()` says whether the current state is finite. Returns `(k_step, elapsed)`.
# Checkpoints: `resume` is the loop state of a checkpoint (`_resume!`; the solver state and the snapshots are restored
# already), `checkpoint!(loop)` writes one with the loop state `loop`, every `every` seconds of wall time at the end of a
# step (not after a stop). `elapsed` includes the wall time of the attempts before a resume.
function _time_loop(step!, cfl_step, save!, state_finite, tmax_val::T, dt_inp::T, is_cfl::Bool, snapshots::Int,
                    show_progress::Bool, progress_interval::Real; resume = nothing, checkpoint! = nothing,
                    every::Real = Inf, open_flow = nothing, open_devices = nothing) where {T}
    t_snap = range(zero(T), tmax_val, length=snapshots+1)
    if resume === nothing
        snap_counter = 1
        t = zero(T)
        k_step = 0

        u0_scale = _max_abs(save!(snap_counter, t))
        snap_counter += 1
        growth_warned = false
        elapsed_before, restarts = 0.0, 0
    else
        t, k_step, snap_counter = T(resume.t), Int(resume.k_step), Int(resume.snap_counter)
        u0_scale, growth_warned = resume.u0_scale, Bool(resume.growth_warned)
        elapsed_before, restarts = Float64(resume.elapsed), Int(resume.restarts) + 1
    end
    t_start = time()
    last_checkpoint = t_start

    @info "Using $(nameof(typeof(get_backend()))) for parallel runs!"

    p = Progress(10000, desc="Running Simulation...", dt=progress_interval, enabled=show_progress)
    
    # Initialize trackers for the interval-based ETA
    last_log_time = time()
    last_sim_time = t
    stopped = false      # stopped early: the stop has been reported, the final slot is not checked again
    saved_final = false  # steady stop on a step that already has a scheduled snapshot

    min_step = max(T(1e-12), 4 * eps(T)) * tmax_val
    _open_check_interval(open_flow, tmax_val)
    elapsed_time = @elapsed while t < tmax_val
        dt_step = is_cfl ? dt_inp * cfl_step() : dt_inp
        # A collapsed or non-finite step (NaN states, unbounded wave speeds) ends the run early, so no NaN
        # time is ever recorded. An infinite CFL step means that no wave moves, and the run goes straight to
        # tmax, unless the state is not finite (the CFL estimate skips particles with NaN wave speeds).
        # An infinite CFL number is a configuration error, not a field at rest: it stops below.
        if is_cfl && isfinite(dt_inp) && dt_step == T(Inf)
            if !state_finite()
                @warn "solve_equation stopped at t = $t before tmax = $tmax_val after $k_step steps: the state " *
                      "is not finite (blown up). The data end at t = $t."
                stopped = true
                break
            end
        # (relative: no fixed time scale; and not below the resolution of the time itself, 4 eps(T) tmax: a Float32 run
        # whose CFL step fell into (1e-12, 4 eps] tmax used to leave through the end-of-run test below, without a message)
        elseif !(isfinite(dt_step) && dt_step > min_step)
            @warn "solve_equation stopped at t = $t before tmax = $tmax_val after $k_step steps: the time step " *
                  "is $(isfinite(dt_step) ? "collapsed" : "not finite") (dt = $dt_step" *
                  (isfinite(dt_inp) && dt_inp > zero(T) ? "); the state has probably blown up." :
                   ", from $(is_cfl ? "the CFL number" : "the fixed step") $dt_inp, which must be positive and finite).") *
                  " The data end at t = $t."
            stopped = true
            break
        end
        target = _open_next_time(open_flow, tmax_val)
        remaining = target - t
        # Absorb a rounding-sized remainder into the last step. Also bound the adjustment relative
        # to the proposed step so that a very small CFL step cannot be appreciably enlarged.
        last_step = remaining - dt_step <= min(min_step, dt_step / 1000)
        dt_val = last_step ? remaining : dt_step

        step!(t, dt_val)

        t = last_step ? target : t + dt_val
        k_step += 1
        k_step == _INTERRUPT_AT_STEP[] && throw(_INTERRUPT_EXCEPTION[])    # (tests: killed before the snapshot and checkpoint)

        # Update before checkpointing so the stored distribution and the update counter refer to the same time.
        converged = last_step && _open_update!(open_flow, open_devices, t)
        blown_up = false
        # (a snapshot time counts as reached up to round-off of the summed steps: within a thousandth of the step, and
        # the resolution of the time. Without it a run with a fixed step that divides the snapshot interval stored a
        # snapshot one step late whenever the sum fell an ulp short: 8 steps of 0.1 are 0.7999999999999999)
        snap_tol = max(4 * eps(T) * tmax_val, dt_val / 1000)
        while snap_counter <= snapshots && t >= t_snap[snap_counter] - snap_tol
            state = save!(snap_counter, t)
            blown_up, growth_warned = _check_snapshot(state, t, tmax_val, k_step, u0_scale, growth_warned)
            snap_counter += 1
            saved_final = converged
            (blown_up || saved_final) && break
        end
        (blown_up || converged) && (stopped = true; break)

        if checkpoint! !== nothing && time() - last_checkpoint >= every
            checkpoint!((; t, k_step, snap_counter, u0_scale, growth_warned, elapsed = elapsed_before + (time() - t_start), restarts))
            last_checkpoint = time()
        end

        if show_progress
            current_progress = ceil(Int, (t / tmax_val) * 10000)
            update!(p, min(current_progress, 10000))
        else
            current_time = time()
            wall_dt = current_time - last_log_time
            
            if wall_dt > progress_interval
                sim_dt = t - last_sim_time
                pct = round((t / tmax_val) * 100, digits=1)
                
                # Calculate ETA only if simulation has advanced
                if sim_dt > 0
                    eta_seconds = (tmax_val - t) * (wall_dt / sim_dt)
                    eta_secs_int = round(Int, eta_seconds)
                    
                    # Format as HH:MM:SS
                    h = eta_secs_int ÷ 3600
                    m = (eta_secs_int % 3600) ÷ 60
                    s = eta_secs_int % 60
                    eta_str = string(lpad(h, 2, '0'), ":", lpad(m, 2, '0'), ":", lpad(s, 2, '0'))
                    
                    @info "Simulation Progress: $pct% | ETA: $eta_str"
                else
                    @info "Simulation Progress: $pct% | ETA: Calculating..."
                end
                
                # Reset interval trackers
                last_log_time = current_time
                last_sim_time = t
            end
        end
    end
    
    show_progress && finish!(p)

    if !saved_final && snap_counter <= snapshots + 1
        state = save!(snapshots + 1, t)
        # The final slot is checked too (with one snapshot it is the only one after t = 0), unless the run stopped:
        # then it holds the state whose stop was just reported
        stopped || _check_snapshot(state, t, tmax_val, k_step, u0_scale, growth_warned; final = true)
    end

    return k_step, elapsed_before + elapsed_time
end
