# =========================================================================
# THE RUN RECIPE
#
# `run_simulation` (and its aliases `run_direct_simulation`, `run_kinetic_simulation`, `run_bgk_simulation`, the names
# stored parameter sets carry) is one recipe, `_run(params, physics)`: read the namespaces, build the equation, the
# initial condition, the grid, the scheme and the time stepper, set the initial state, run `solve_equation`, record the
# memory reservation. The physics (`_Direct`, `_Kinetic`, `_BGK`) follows from the parameters (`_physics`) and answers
# what differs before the grid (`_setup!`: its checks of the configuration, the initial condition, the equation that is
# stepped and its sources) and returns the form of the run, which answers the rest:
#
#   _build_grid      the particle grid (default `build_run_grid`)
#   _scheme_conf     the `Scheme` namespace (default as given)
#   _build_stepper!  the time stepper and the initial state
#   _solve           `solve_equation` for the stepper (the snapshot state, the reductions of a block state)
#   _finished        the name of the run in the closing log line
#
# The forms: one `SVector` state per particle (`_DirectRun`, `_KineticRun`, `_BGKRun`, this file), the block state of
# the BGK models (`_BlockRun`) and the block state split over devices (`_DeviceRun`, both in bgk.jl).
# =========================================================================

export run_simulation

"""
    run_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

Runs the simulation that the flat parameter dictionary `params` describes (the keys are listed in the configuration
reference) and returns it as a dataset: the snapshots, the metadata and the
statistics of the run (`solve_equation`). The physics follows from the parameters:

- `:PDE_name => :bgk` or `:bgk_mixture`: the discrete-velocity BGK model or gas mixture with its collision term
  ([`run_bgk_simulation`](@ref) describes the run);
- otherwise a `Kinetic` namespace (`:Kinetic_velocities`): the kinetic relaxation system of the macroscopic equation
  ([`run_kinetic_simulation`](@ref)), unless the run is named `run_direct_simulation` (see below);
- otherwise the equation itself ([`run_direct_simulation`](@ref)).

Setup and integration errors are logged and the run returns `nothing`. Keyboard interrupts are rethrown.

# `:sim_func_name`

PDEStudioCore finds the solver of a parameter set by its name `:sim_func_name`, and the name is part of the parameter
hash. New configurations name `:run_simulation`. `run_direct_simulation`, `run_kinetic_simulation` and
`run_bgk_simulation`, the names of existing parameter sets (and of [`create_method`](@ref)'s guess), are aliases of
this function: the name does not choose the physics, the parameters do (a BGK configuration named
`:run_kinetic_simulation` runs the BGK model, an IMEX method without a `Kinetic` namespace the equation itself). The
one exception keeps what that runner always did: a run named `run_direct_simulation` (by `:sim_func_name`, or called
by that name) ignores the `Kinetic` namespace and runs the macroscopic equation, so a direct method merged onto shared
parameters with `Kinetic` keys stays the direct run its stored results are.
"""
run_simulation(params::ParamDict)::Union{AbstractSimData, Nothing} = _run(params, _physics(params))

abstract type _Physics end

# The physics of a run's parameters (see `run_simulation`; `called`: the name the run was called by)
function _physics(params::ParamDict, called::Symbol = :run_simulation)
    _is_bgk(params) && return _BGK()
    # (`run_direct_simulation` always ran the macroscopic equation and ignored the Kinetic namespace)
    direct_named = called === :run_direct_simulation || get(params, :sim_func_name, nothing) === :run_direct_simulation
    return haskey(params, :Kinetic_velocities) && !direct_named ? _Kinetic() : _Direct()
end
function _is_bgk(params::ParamDict)
    name = get(params, :PDE_name, nothing)
    return name === :bgk || name === :bgk_mixture
end

# Shared namespaces. The run form reads the Scheme namespace through `_scheme_conf`.
const _NAMESPACES = (:PDE, :Kinetic, :Grid, :Weight, :Flux, :Limiter, :MOOD, :IC, :Time, :Adapt)
_namespaces(params::ParamDict) = NamedTuple{_NAMESPACES}(map(n -> extract_namespace(params, n), _NAMESPACES))

function _run(params::ParamDict, physics::_Physics)::Union{AbstractSimData, Nothing}
    T = get(params, :T, Float64)
    Threads.atomic_add!(_SURFACE_GUARDS, 1)
    try
        @info "--- Running $(_banner(physics)) ---"
        # `:Wall_conservation` (`nothing` for `:off`): the run is built from a copy of the parameters with the keys the
        # switch sets; the dataset and the checkpoint keep the user's (`user_params`, their hash)
        user_params = params
        wc, params = _wall_conservation(params)
        conf = _namespaces(params)
        handback_requested = _handback_requested(conf.Grid)
        handback_requested && _check_handback_options(conf, params)
        context = Dict{Symbol, Any}()
        context[:T] = T
        context[:Storage] = storage_for(get_backend())   # a GPU backend runs on its device
        apply_memory_limit!(context)                      # set_memory_limit!: reserve the buffers once

        # 1. Equation, initial condition, the stepped equation and its sources (see `_setup!`)
        eq = build_equation(conf.PDE, context)
        context[:D] = get_D(eq)
        context[:Tableau] = build_tableau(conf.Time, context)
        configured_run, IC = _setup!(context, physics, eq, conf, params)

        # 2. Geometry & Grid
        return _build_run_domain(conf.Grid, context) do geom
            if wc !== nothing
                geom = _own_bc_map(geom)
                _resolve_walls!(wc, geom, configured_run isa _DeviceRun ? configured_run.eq : eq, conf, params)
            end
            handback = any(_handback_bc, values(geom.bc_map))
            if handback
                # String BC specifications become inspectable when the domain builder resolves them.
                handback_requested || _check_handback_options(conf, params)
                eq isa BGKEquation ||
                    throw(ArgumentError("mirror_handback requires single-gas BGK (:PDE_name => :bgk)"))
                (HyperCloudCore.has_moving_pieces(geom) || HyperCloudCore.has_free_bodies(geom)) &&
                    throw(ArgumentError("mirror_handback requires static :Grid_shape geometry or a static :Grid_domain"))
            end
            run = handback && configured_run isa _DeviceRun ? _whole_device_run(configured_run, context) : configured_run
            if haskey(params, :Boundary_open_flow)
                run isa _BlockForm && run.bk isa BGKBlocks{2} ||
                    throw(ArgumentError(":Boundary_open_flow requires a 2-D single-gas BGK run with :PDE_block_width"))
                haskey(context, :MemoryLimit) &&
                    throw(ArgumentError(":Boundary_open_flow buffers are not included in the reserved-memory budget"))
            end
            handback || _check_wall_ops(run.eq, geom)
            context[:Domain] = geom
            context[:WeightConf] = conf.Weight
            pg = _build_grid(run, conf.Grid, context)    # also sets context[:Grid]
            if wc !== nothing
                # (the switch: the active tags, hand-back's checks on them, its fallback when they exclude hand-back)
                checked = handback
                handback = _check_resolved_grid!(wc, pg, run.eq, conf, params)
                checked && _check_wall_ops(run.eq, geom)
            elseif handback
                _check_handback_grid(pg, run.eq)
                _check_wall_ops(run.eq, geom)
            end
            adaptivity = build_adaptivity(conf.Adapt, context)
            wc === nothing || _plan_plain_weights!(wc, params, context, run, pg, adaptivity)

            # 3. Spatial Schemes
            scheme_conf = _scheme_conf(run, params)
            shared = get(conf.Flux, :shared_wall_tags, ())
            if shared isa Tuple && !isempty(shared) && get(scheme_conf, :name, nothing) !== :MUSCL
                throw(ArgumentError(":Flux_shared_wall_tags requires :Scheme_name => :MUSCL. Use MUSCL or remove the selection"))
            end
            _check_conservative_plain_weights(scheme_conf, pg, adaptivity)
            context[:Flux]    = _run_flux(conf.Flux, context)
            context[:Limiter] = build_limiter(conf.Limiter, context)
            context[:MOOD]    = build_mood(conf.MOOD, context)
            handback && !(context[:MOOD].criterion isa HyperCloudCore.NoMOOD) &&
                throw(ArgumentError("mirror_handback requires disabled MOOD (:MOOD_criterion => :none)"))
            context[:Scheme]  = build_scheme(scheme_conf, context)

            # 4. Time Stepper and initial state
            # (`run`, `pg`, … are not inferred here: the stepper and the solve are called through an inference barrier, so
            # that they compile for the run's concrete types when called. Without it inference walked the few methods of
            # `_build_stepper!` and `_solve` with abstract arguments, down through `solve_equation`: ~190 s of compilation
            # at the first run of a session, ~300 GiB allocated, whatever the run.)
            stepper = Base.inferencebarrier(_build_stepper!)(context, run, conf, params, pg, IC, adaptivity)
            # (the switch's summary, after the final buffer sizes: its geometry preparation is the first step's)
            wc === nothing || _report_wall_conservation(wc, context, run, pg)
            _log_memory(context)

            # 5. Time Settings
            is_cfl = haskey(conf.Time, :CFL)
            dt = is_cfl ? T(conf.Time[:CFL]) : T(conf.Time[:dt])
            tmax = T(_tmax(conf.Time, params))
            is_cfl && _check_cfl(run, context, pg, conf.Time[:CFL])   # kinetic runs: warn above the measured limit
            # Scheme and stepper are set up: warn about wall closures that run but give a wrong or non-balancing result
            # (`_solve` can still refuse the run: snapshot fields, the open-flow plan, a checkpoint restore)
            _warn_wall_closures(pg, eq, context, conf, scheme_conf, shared; resolved = wc === nothing ? Int[] : wc.pair)

            # 6. Execution (the run as a dataset: the snapshots, the metadata and the statistics of the run, see `solve_equation`)
            ck = run_checkpoint(user_params)                  # set_checkpointing!: resume, save every `every` s
            sim_data = Base.inferencebarrier(_solve)(run, stepper, pg, adaptivity, tmax, dt;
                is_cfl = is_cfl, snapshots = params[:snapshots],
                remove_ghosts = get(params, :remove_ghosts, true),
                show_progress = _PROGRESS_BAR[], progress_interval = _PROGRESS_INTERVAL[],
                checkpoint = ck, params = user_params, xmins = geom.mins, xmaxs = geom.maxs)
            @info "$(_finished(run)) finished in $(round(sim_data.stats[:Runtime][1], digits=2)) seconds."
            wc === nothing || _record_mass!(sim_data, run.eq, user_params, wc)
            record_memory!(sim_data, context)
            _collision_statistics!(sim_data, run)

            remove_checkpoint(ck)                              # the run is done
            return sim_data
        end

    catch e
        e isa InterruptException && rethrow()             # Ctrl-C ends the session's work, it is not a failed run
        @error "Error during $(_label(physics)) Simulation!" exception=(e, catch_backtrace())
        return nothing
    finally
        Threads.atomic_sub!(_SURFACE_GUARDS, 1)
    end
end

# Mixture runs: the statistic `:collisions_skipped` (see `_collision_statistics!` in bgk.jl). Other runs: nothing.
_collision_statistics!(sim, run) = sim

# The equation and the state length the builders see: the initial condition's (`build_ic`), then the stepped one's
function _set_equation!(context::Dict, eq, M::Int = get_M(eq))
    context[:Equation] = eq
    context[:M] = M
    return context
end

# The run's sources, `(explicit, implicit)`
_set_sources!(context::Dict, (explicit, implicit)) = (context[:ExplicitSources] = explicit; context[:ImplicitSources] = implicit; context)

# Defaults of the forms
_build_grid(run, grid_conf::Dict, context::Dict) = build_run_grid(grid_conf, context)
_scheme_conf(run, params::ParamDict) = extract_namespace(params, :Scheme)

# =========================================================================
# ONE STATE PER PARTICLE
# =========================================================================

"The direct run of an equation: the state is stepped as the initial condition gives it."
struct _DirectRun{E}
    eq::E
end

"The kinetic relaxation of a macroscopic equation `eq_macro`: the kinetic system `eq` with its relaxation `source`."
struct _KineticRun{E, S, M}
    eq::E
    source::S
    eq_macro::M
end

"The BGK models' standard form: the distribution at the velocity nodes as one state."
struct _BGKRun{E}
    eq::E
end

const _PointRun = Union{_DirectRun, _KineticRun, _BGKRun}

_finished(run::_DirectRun)  = "Direct Simulation (D=$(get_D(run.eq)))"
_finished(run::_KineticRun) = "Kinetic Simulation (D=$(get_D(run.eq)))"
_finished(run::_BGKRun)     = "BGK Simulation (D=$(get_D(run.eq)))"

function _build_stepper!(context::Dict, run::_PointRun, conf, params::ParamDict, pg, IC, adaptivity)
    haskey(context, :MemoryLimit) && _prepare_patch_load_budget!(run.eq, pg, params)
    method = build_run_timestepper(context; time_conf = conf.Time)
    _initialize!(run, pg, IC)
    return method
end

function _solve(run::_PointRun, method, pg, adaptivity, tmax, dt; params::ParamDict, kwargs...)
    state, fields = _snapshot(run, params)
    return solve_equation(method, run.eq, pg, tmax, dt; adaptivity = adaptivity, snapshot_state = state,
                          snapshot_fields = fields, params = params, kwargs...)
end

# The initial state of every particle
_initialize!(run::Union{_DirectRun, _BGKRun}, pg, IC) = set_initial_conditions!(pg, run.eq, IC)
_initialize!(run::_KineticRun, pg, IC) = set_initial_conditions!(pg, run.source, IC, run.eq_macro)

# What a snapshot stores (the state, or the macroscopic state of a kinetic one unless the kinetic states are asked
# for), and the per-particle fields (stored with the dataset's component count: none by default for kinetic states)
_snapshot(run::_DirectRun, params::ParamDict) = (identity, _snapshot_fields(params))
_snapshot(run::_KineticRun, params::ParamDict) = _kinetic_snapshot(run.source.km, params)
_snapshot(run::_BGKRun, params::ParamDict) = (eq = run.eq; _kinetic_snapshot(u -> moments(eq, u), params))
_kinetic_snapshot(macroscopic, params::ParamDict) =
    _save_relax(params) ? (identity, _snapshot_fields(params, ())) : (macroscopic, _snapshot_fields(params, DEFAULT_SNAPSHOT_FIELDS))

# `:save_relax`: the snapshots of a kinetic run keep the kinetic states
_save_relax(params::ParamDict) = get(params, :save_relax, false)

# =========================================================================
# CONFIGURATION CHECKS
# =========================================================================

_handback_bc(bc) = bc isa MirrorBC && bc.op isa DiffuseWall && _mirror_handback(bc.op)
# Open faces that hand-back walls may border (the same set as HyperCloudCore's hand-back selection)
_handback_open_bc(bc) = bc isa Union{FixedDirichlet, OutflowBC}
_handback_bc_kind(::Nothing) = "no boundary condition"
function _handback_bc_kind(bc)
    bc isa MirrorBC || return "the unsupported condition $(nameof(typeof(bc)))"
    bc.op isa DiffuseWall && return bc.op.conservative ? "a pairwise-closure wall" : "a mirror-only wall"
    return "a mirror wall with $(bc.op === nothing ? "no operator" : nameof(typeof(bc.op)))"
end

# Match the domain builder's precedence for pre-built domains and the two BC keys.
function _handback_requested(grid_conf)
    for value in values(grid_conf)
        value isa GeometricDomain && return any(_handback_bc, values(value.bc_map))
    end
    raw = get(grid_conf, :bc, get(grid_conf, :bc_map, nothing))
    return raw isa AbstractDict && any(_handback_bc, values(raw))
end

function _check_handback_options(conf, params)
    get(conf.PDE, :name, nothing) === :bgk ||
        throw(ArgumentError("mirror_handback requires single-gas BGK (:PDE_name => :bgk); mixtures are unsupported"))
    get(conf.Flux, :shared_wall_tags, ()) === () ||
        throw(ArgumentError("mirror_handback requires :Flux_shared_wall_tags to be an empty tuple"))
    haskey(params, :Boundary_open_flow) &&
        throw(ArgumentError("mirror_handback is incompatible with :Boundary_open_flow"))
    get(conf.Adapt, :enabled, false) &&
        throw(ArgumentError("mirror_handback requires :Adapt_enabled => false"))
    devices = get(conf.PDE, :devices, nothing)
    ((devices isa Integer && devices > 1) || (devices isa AbstractVector && length(devices) > 1)) &&
        throw(ArgumentError("mirror_handback requires one whole block state on one device; remove the :PDE_devices split"))
    get(conf.MOOD, :criterion, :none) === :none ||
        throw(ArgumentError("mirror_handback requires :MOOD_criterion => :none"))
    if get(conf.MOOD, :strategy, :none) !== :none
        get(conf.MOOD, :components, nothing) === nothing ||
            throw(ArgumentError("mirror_handback requires disabled MOOD; remove :MOOD_components"))
        Bool(get(conf.MOOD, :shock_only, false)) &&
            throw(ArgumentError("mirror_handback requires disabled MOOD; remove :MOOD_shock_only"))
        Bool(get(conf.MOOD, :before_implicit, false)) &&
            throw(ArgumentError("mirror_handback requires disabled MOOD; remove :MOOD_before_implicit"))
    end
    get(conf.Grid, :mover, :none) === :none ||
        throw(ArgumentError("mirror_handback requires :Grid_mover => :none"))
    get(conf.Grid, :volumes, :shepard) === :mls ||
        throw(ArgumentError("mirror_handback requires :Grid_volumes => :mls"))
    flux_name = get(conf.Flux, :name, nothing)
    (flux_name === :Rusanov || flux_name === :AlignedRusanov) ||
        throw(ArgumentError("mirror_handback requires :Flux_name => :Rusanov or :Flux_name => :AlignedRusanov"))
    scheme = _block_width(conf.PDE) > 0 ? _block_scheme_conf(params) : extract_namespace(params, :Scheme)
    get(scheme, :name, nothing) === :MUSCL ||
        throw(ArgumentError("mirror_handback requires :Scheme_name => :MUSCL"))
    get(scheme, :order, nothing) === 2 ||
        throw(ArgumentError("mirror_handback requires :Scheme_order => 2"))
    get(scheme, :streamed, false) === true ||
        throw(ArgumentError("mirror_handback requires :Scheme_streamed => true"))
    return nothing
end

function _check_handback_grid(pg::ParticleGrid{D, M, T}, eq) where {D, M, T}
    pg.mover isa NoGridMover ||
        throw(ArgumentError("mirror_handback requires :Grid_mover => :none"))
    N = pg.meta.N
    tags, boundary, normals = map(a -> host_view(a, N), (pg.core.tags, pg.core.is_boundary, pg.core.normals))
    active = unique(tags[boundary])
    isempty(active) && throw(ArgumentError("mirror_handback requires active physical wall tags in :Grid_bc"))
    any(tag -> _handback_bc(get(pg.geometry.bc_map, tag, nothing)), active) ||
        throw(ArgumentError("mirror_handback requires active physical wall tags in :Grid_bc"))
    for tag in active
        bc = get(pg.geometry.bc_map, tag, nothing)
        _handback_open_bc(bc) && continue     # open faces: their ghost slots stay boundary fluxes
        _handback_bc(bc) ||
            throw(ArgumentError("mirror_handback requires all active physical tags to opt in or to be open faces " *
                                "(FixedDirichlet or OutflowBC); check :Grid_bc tag $tag, which has $(_handback_bc_kind(bc)). " *
                                "Pairwise closure (conservative = true), mirror-only (conservative = false) and gas-temperature " *
                                "walls cannot be mixed with hand-back walls"))
        support = _handback_wall_support(bc.op, eq)
        support === true || throw(ArgumentError("mirror_handback on physical tag $tag $support"))
        constant = _constant_wall_velocity(bc.op)
        constant === nothing && continue
        length(constant) == D && all(isfinite, constant) ||
            throw(ArgumentError("mirror_handback on physical tag $tag requires a finite $D-component velocity"))
        velocity = Space{D, T}(constant)
        iszero(velocity) && continue
        tolerance = 64eps(T) * maximum(abs, velocity)
        for i in eachindex(tags)
            boundary[i] && tags[i] == tag || continue
            abs(dot(normals[i], velocity)) <= tolerance ||
                throw(ArgumentError("mirror_handback on physical tag $tag requires tangential velocity; use velocity_field for curved walls"))
        end
    end
    return nothing
end

function _check_conservative_plain_weights(conf::Dict, pg, adaptivity)
    enabled = get(conf, :conservative_plain_weights, false)
    enabled isa Bool || throw(ArgumentError(":Scheme_conservative_plain_weights must be a Bool"))
    enabled || return nothing
    get(conf, :name, nothing) === :MUSCL ||
        throw(ArgumentError(":Scheme_conservative_plain_weights requires :Scheme_name => :MUSCL"))
    order = get(conf, :order, nothing)
    (order === 1 || order === 2) ||
        throw(ArgumentError(":Scheme_conservative_plain_weights requires MUSCL1 or MUSCL2 with a linear divergence fit"))
    get(conf, :streamed, false) === true ||
        throw(ArgumentError(":Scheme_conservative_plain_weights requires :Scheme_streamed => true"))
    adaptivity === nothing ||
        throw(ArgumentError(":Scheme_conservative_plain_weights requires particle adaptivity to be disabled (:Adapt_enabled => false)"))
    !HyperCloudCore._is_moving(pg) ||
        throw(ArgumentError(":Scheme_conservative_plain_weights requires a static grid (:Grid_mover => :none) and stationary wall geometry"))
    !(order == 1 && get(conf, :moment_correction, false) === true) ||
        throw(ArgumentError(":Scheme_conservative_plain_weights cannot be combined with first-order :Scheme_moment_correction"))
    return nothing
end

# The final time of a run: `:Time_tmax`, or the plain `:tmax` (looked up only when the namespaced key is absent, so a
# configuration with `:Time_tmax` alone runs)
function _tmax(time_conf::Dict, params::Dict)
    haskey(time_conf, :tmax) && return time_conf[:tmax]
    haskey(params, :tmax) || throw(ArgumentError("the final time is missing: set :tmax (or :Time_tmax)"))
    return params[:tmax]
end

# `:PDE_block_width`: absent or 0 is the standard form, a positive integer the block form
function _block_width(pde_conf::Dict)
    w = get(pde_conf, :block_width, 0)
    (w isa Integer && w >= 0) ||
        throw(ArgumentError(":PDE_block_width must be a non-negative integer (0: the standard form), got $(repr(w))"))
    return Int(w)
end

# The block form is refused for the equations that have none (`what`: the run), and the keys of the block form without a
# block width (they were ignored: one device, the standard form)
function _refuse_block_form(pde_conf::Dict, what::String)
    get(pde_conf, :block_width, 0) == 0 ||
        error(":PDE_block_width runs the block form of the BGK models (:PDE_name => :bgk or :bgk_mixture); it has no effect on $what")
    return _refuse_block_keys(pde_conf)
end
function _refuse_block_keys(pde_conf::Dict)
    for k in (:devices, :blocks_per_launch)
        haskey(pde_conf, k) && throw(ArgumentError(":PDE_$k needs the block form of the BGK models (:PDE_block_width)"))
    end
    return nothing
end
