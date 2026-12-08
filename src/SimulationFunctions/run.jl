# =========================================================================
# THE RUN RECIPE
#
# `run_direct_simulation`, `run_kinetic_simulation` and `run_bgk_simulation` are one recipe, `_run(params, physics)`:
# read the namespaces, build the equation, the initial condition, the grid, the scheme and the time stepper, set the
# initial state, run `solve_equation`, record the memory reservation. The physics (`_Direct`, `_Kinetic`, `_BGK`)
# answers what differs before the grid (`_setup!`: its checks of the configuration, the initial condition, the equation
# that is stepped and its sources) and returns the form of the run, which answers the rest:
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

abstract type _Physics end

# The namespaces of a run's parameters, each read once (`Grid` configures the domain and the particle grid)
const _NAMESPACES = (:PDE, :Kinetic, :Grid, :Weight, :Flux, :Limiter, :MOOD, :Scheme, :IC, :Time, :Adapt)
_namespaces(params::ParamDict) = NamedTuple{_NAMESPACES}(map(n -> extract_namespace(params, n), _NAMESPACES))

function _run(params::ParamDict, physics::_Physics)::Union{AbstractSimData, Nothing}
    T = get(params, :T, Float64)
    try
        @info "--- Running $(_banner(physics)) ---"
        context = Dict{Symbol, Any}()
        context[:T] = T
        context[:Storage] = storage_for(get_backend())   # a GPU backend runs on its device
        apply_memory_limit!(context)                      # set_memory_limit!: reserve the buffers once
        conf = _namespaces(params)

        # 1. Equation, initial condition, the stepped equation and its sources (see `_setup!`)
        eq = build_equation(conf.PDE, context)
        context[:D] = get_D(eq)
        context[:Tableau] = build_tableau(conf.Time, context)
        run, IC = _setup!(context, physics, eq, conf, params)

        # 2. Geometry & Grid
        geom = build_domain(conf.Grid, context)
        _check_wall_ops(run.eq, geom)
        context[:Domain] = geom
        context[:WeightConf] = conf.Weight
        pg = _build_grid(run, conf.Grid, context)         # also sets context[:Grid]
        adaptivity = build_adaptivity(conf.Adapt, context)

        # 3. Spatial Schemes
        context[:Flux]    = _run_flux(conf.Flux, context)
        context[:Limiter] = build_limiter(conf.Limiter, context)
        context[:MOOD]    = build_mood(conf.MOOD, context)
        context[:Scheme]  = build_scheme(_scheme_conf(run, params), context)

        # 4. Time Stepper and initial state
        # (`run`, `pg`, … are not inferred here: the stepper and the solve are called through an inference barrier, so
        # that they compile for the run's concrete types when called. Without it inference walked the few methods of
        # `_build_stepper!` and `_solve` with abstract arguments, down through `solve_equation`: ~190 s of compilation
        # at the first run of a session, ~300 GiB allocated, whatever the run.)
        stepper = Base.inferencebarrier(_build_stepper!)(context, run, conf, params, pg, IC, adaptivity)
        _log_memory(context)

        # 5. Time Settings
        is_cfl = haskey(conf.Time, :CFL)
        dt = is_cfl ? T(conf.Time[:CFL]) : T(conf.Time[:dt])
        tmax = T(_tmax(conf.Time, params))

        # 6. Execution (the run as a dataset: the snapshots, the metadata and the statistics of the run, see `solve_equation`)
        ck = run_checkpoint(params)                       # set_checkpointing!: resume, save every `every` s
        sim_data = Base.inferencebarrier(_solve)(run, stepper, pg, adaptivity, tmax, dt;
            is_cfl = is_cfl, snapshots = params[:snapshots],
            remove_ghosts = get(params, :remove_ghosts, true),
            show_progress = _PROGRESS_BAR[], progress_interval = _PROGRESS_INTERVAL[],
            checkpoint = ck, params = params, xmins = geom.mins, xmaxs = geom.maxs)
        @info "$(_finished(run)) finished in $(round(sim_data.stats[:Runtime][1], digits=2)) seconds."
        record_memory!(sim_data, context)

        remove_checkpoint(ck)                              # the run is done
        return sim_data

    catch e
        e isa InterruptException && rethrow()             # Ctrl-C ends the session's work, it is not a failed run
        @error "Error during $(_label(physics)) Simulation!" exception=(e, catch_backtrace())
        return nothing
    end
end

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

# `:save_relax` (or `:Kinetic_save_relax`): the snapshots of a kinetic run keep the kinetic states
_save_relax(params::ParamDict) = get(params, :save_relax, false) || get(params, :Kinetic_save_relax, false)

# =========================================================================
# CONFIGURATION CHECKS
# =========================================================================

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
        error(":PDE_block_width runs the block form of the BGK models (run_bgk_simulation); it has no effect on $what")
    return _refuse_block_keys(pde_conf)
end
function _refuse_block_keys(pde_conf::Dict)
    for k in (:devices, :blocks_per_launch)
        haskey(pde_conf, k) && throw(ArgumentError(":PDE_$k needs the block form of the BGK models (:PDE_block_width)"))
    end
    return nothing
end
