
export run_bgk_simulation

"""
    run_bgk_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

Runs the discrete-velocity BGK model (`:PDE_name => :bgk`, see [`BGKEquation`](@ref)) or a gas mixture
(`:PDE_name => :bgk_mixture`, [`BGKMixture`](@ref)). The particle
state is the distribution at the velocity nodes; the `IC` namespace gives the macroscopic state
`(ρ, ρu..., E)` (initial conditions are built with `M = D + 2`, like an Euler run with the same `γ`; for a
mixture the species' number moments `(n_s, n_s u_s..., e_s)`, `M = L (D + 2)`, see [`mixture_state`](@ref)), and
every particle starts in its discrete Maxwellian. The collision term is implicit for an IMEX tableau
([`BGKRelaxation`](@ref)), explicit for an explicit one ([`ExplicitBGKRelaxation`](@ref)) and dropped in
the collisionless limit (`:PDE_tau => Inf`). Schemes, fluxes, limiters, MOOD and the grid are configured
exactly as for the other equations.

The returned snapshots hold the macroscopic moments `(ρ, ρu..., E)`, directly comparable with Euler
runs (for a mixture the species' number moments, see [`species_primitives`](@ref)); with `:save_relax => true` (or `:Kinetic_save_relax => true`, as for `run_kinetic_simulation`) they keep the
full distributions instead.
`run_direct_simulation` and `run_kinetic_simulation` forward BGK configurations here, so the method
dictionaries work unchanged.
"""
function run_bgk_simulation(params::ParamDict)::Union{AbstractSimData, Nothing}
    T = get(params, :T, Float64)

    try
        @info "--- Running BGK Simulation ---"
        context = Dict{Symbol, Any}()
        context[:T] = T
        context[:Storage] = storage_for(get_backend())   # a GPU backend runs on its device
        apply_memory_limit!(context)                      # set_memory_limit!: reserve the buffers once

        # 1. Extract Config Namespaces
        pde_conf    = extract_namespace(params, :PDE)
        domain_conf = extract_namespace(params, :Grid)
        grid_conf   = extract_namespace(params, :Grid)
        weight_conf = extract_namespace(params, :Weight)
        flux_conf   = extract_namespace(params, :Flux)
        lim_conf    = extract_namespace(params, :Limiter)
        mood_conf   = extract_namespace(params, :MOOD)
        scheme_conf = extract_namespace(params, :Scheme)
        ic_conf     = extract_namespace(params, :IC)
        time_conf   = extract_namespace(params, :Time)
        adapt_conf  = extract_namespace(params, :Adapt)

        # 2. Equation; the initial condition lives in the macroscopic (Euler) variables
        eq = build_equation(pde_conf, context)
        eq isa DiscreteVelocityEquation ||
            error("run_bgk_simulation needs a BGK equation (:PDE_name => :bgk or :bgk_mixture), got $(typeof(eq))")
        D = get_D(eq)
        W = _block_width(pde_conf)
        W > 0 && return _run_bgk_blocks(params, context, eq, W)
        _refuse_block_keys(pde_conf)

        context[:Equation] = _ic_equation(eq)
        context[:D] = D
        context[:M] = _ic_length(eq)
        IC = build_ic(ic_conf, context)

        context[:Equation] = eq
        context[:M] = get_M(eq)

        # 3. Collision term: implicit for IMEX tableaus, explicit otherwise
        context[:Tableau] = build_tableau(time_conf, context)
        context[:ExplicitSources], context[:ImplicitSources] = bgk_sources(eq, context[:Tableau])
        collision = _is_collisionless(eq) ? "none (collisionless)" :
                    isempty(context[:ImplicitSources]) ? "explicit" : "implicit"
        @info "$(_describe(eq)), collision: $collision"

        # 4. Geometry & Grid
        geom = build_domain(domain_conf, context)
        _check_wall_ops(eq, geom)
        context[:Domain] = geom
        context[:WeightConf] = weight_conf

        pg = build_run_grid(grid_conf, context)           # also sets context[:Grid]
        adaptivity = build_adaptivity(adapt_conf, context)

        # 5. Spatial Schemes
        context[:Flux]    = _run_flux(flux_conf, context)
        context[:Limiter] = build_limiter(lim_conf, context)
        context[:MOOD]    = build_mood(mood_conf, context)
        context[:Scheme]  = build_scheme(scheme_conf, context)

        # 6. Time Stepper
        method = build_run_timestepper(context; time_conf = time_conf)
        _log_memory(context)

        # 7. Initialization (discrete Maxwellian of the macroscopic initial state)
        set_initial_conditions!(pg, eq, IC)

        # 8. Time Settings
        is_cfl = haskey(time_conf, :CFL)
        dt = is_cfl ? T(time_conf[:CFL]) : T(time_conf[:dt])
        tmax = T(_tmax(time_conf, params))

        # 9. Execution
        ck = run_checkpoint(params)                       # set_checkpointing!: resume, save every `every` s
        save_relax = get(params, :save_relax, false) || get(params, :Kinetic_save_relax, false)
        # (the run as a dataset, see `solve_equation`: a snapshot stores the macroscopic moments unless the distributions
        # are asked for, as the kinetic runner)
        sim_data = solve_equation(
            method, eq, pg, tmax, dt;
            is_cfl = is_cfl, snapshots = params[:snapshots],
            remove_ghosts = get(params, :remove_ghosts, true),
            show_progress = _PROGRESS_BAR[], progress_interval = _PROGRESS_INTERVAL[],
            adaptivity = adaptivity, checkpoint = ck,
            snapshot_state = save_relax ? identity : (u -> moments(eq, u)),
            # (a per-particle statistic is stored with the dataset's component count: none by default for the distributions)
            snapshot_fields = _snapshot_fields(params, save_relax ? () : DEFAULT_SNAPSHOT_FIELDS),
            params = params, xmins = geom.mins, xmaxs = geom.maxs
        )
        @info "BGK Simulation (D=$D) finished in $(round(sim_data.stats[:Runtime][1], digits=2)) seconds."
        record_memory!(sim_data, context)

        remove_checkpoint(ck)                              # the run is done
        return sim_data

    catch e
        e isa InterruptException && rethrow()             # Ctrl-C ends the session's work, it is not a failed run
        @error "Error during BGK Simulation!" exception=(e, catch_backtrace())
        return nothing
    end
end

# BGK configurations carry their own collision term, so the direct and kinetic runners hand them over.
_is_bgk(params) = get(params, :PDE_name, nothing) in (:bgk, :bgk_mixture)

"""
    run_bgk_simulation with `:PDE_block_width => W`

The BGK model or the mixture on HyperCloudCore's block pipeline ([`BGKBlocks`](@ref), [`BGKBlockRelaxation`](@ref);
[`MixtureBlocks`](@ref), [`MixtureBlockRelaxation`](@ref)): the state of `W` components per particle and block,
`M / W` blocks (`W` must divide the state length of every species), the collision in two passes. Every particle starts in the
discrete Maxwellian of the `IC` state, and the snapshots hold the macroscopic moments (`:save_relax` is refused:
the full distribution is never assembled). `:PDE_devices => n` (or a vector of device ids) splits the blocks over the
devices of one node (HyperCloudCore's `BlockDevices`; `set_device_selector!(CUDA.device!)` first; on the `Array` storage
host parts), without the particle adaptivity and a memory limit. MOOD works with every criterion (the admissibility
across the blocks is the positivity of the moments). Moving grids run in the ALE frame
with the mean velocity of the moments as the particle velocity (the Lagrangian movers; no conservative Lagrangian
frame on blocks), the kinetic walls (`SlipWall`, `DiffuseWall`) act in two passes (the specular reflection as the exact
node flip where it applies, the reflection off the node grid otherwise). Moving boundary pieces are swept with every
block remapped, the particle adaptivity acts on every block (host grids); the storage follows the backend as for the
standard form; the other keys as for the standard form.
"""
function _run_bgk_blocks(params::ParamDict, context::Dict, eq, W::Int)
    T = context[:T]
    pde_conf    = extract_namespace(params, :PDE)
    domain_conf = extract_namespace(params, :Grid)
    grid_conf   = extract_namespace(params, :Grid)
    weight_conf = extract_namespace(params, :Weight)
    flux_conf   = extract_namespace(params, :Flux)
    lim_conf    = extract_namespace(params, :Limiter)
    mood_conf   = extract_namespace(params, :MOOD)
    scheme_conf = _block_scheme_conf(params)
    ic_conf     = extract_namespace(params, :IC)
    time_conf   = extract_namespace(params, :Time)
    adapt_conf  = extract_namespace(params, :Adapt)
    D = get_D(eq)

    (get(params, :save_relax, false) || get(params, :Kinetic_save_relax, false)) &&
        error("the block form stores the macroscopic moments only (:save_relax is not available)")

    bk = _block_form(eq, W)
    context[:Equation] = _ic_equation(eq)
    context[:D] = D
    context[:M] = _ic_length(eq)
    IC = build_ic(ic_conf, context)
    context[:Equation] = bk
    context[:M] = W

    context[:Tableau] = build_tableau(time_conf, context)
    # a split state builds the grid and the scheme of the setup on the host (every part copies the grid to its device and
    # builds its own scheme there): built on the device storage they stayed on the default device for the whole run
    devices = _block_devices(pde_conf)
    device_storage = context[:Storage]
    devices === nothing || (context[:Storage] = Array)
    sources = _block_sources(bk, context[:Tableau], storage_type(context))
    @info "$(_describe(eq)), block form: $(HyperCloudCore.num_blocks(bk)) blocks of $W, collision: " *
          (isempty(sources) ? "none (collisionless)" : HyperCloudCore._is_implicit(sources[1]) ? "implicit" : "explicit")

    geom = build_domain(domain_conf, context)
    _check_wall_ops(eq, geom)
    context[:Domain] = geom
    context[:WeightConf] = weight_conf
    # (the host grid of a split state on a device storage is built on a CPU backend, as `build_run_grid` builds any device
    # grid: the run's backend is the device's, which refuses the host arrays)
    pg = devices !== nothing && device_storage !== Array ? with_backend(() -> build_run_grid(grid_conf, context), PolyesterBackend()) :
                                                           build_run_grid(grid_conf, context)
    adaptivity = build_adaptivity(adapt_conf, context)
    context[:Flux]    = _run_flux(flux_conf, context)
    context[:Limiter] = build_limiter(lim_conf, context)
    context[:MOOD]    = build_mood(mood_conf, context)
    context[:Scheme]  = build_scheme(scheme_conf, context)
    # the standard stepper for one block carries the options (the volume estimator of a moving grid, the MOOD substeps, …)
    context[:Equation] = BlockOf(bk, 1)
    context[:ExplicitSources], context[:ImplicitSources] = (), ()
    # (a memory limit reserves the block stepper and the block state below: the inner stepper alone, reserved for one
    # block, failed at the first step)
    limit = pop!(context, :MemoryLimit, nothing)
    if devices !== nothing
        context[:Storage] = device_storage
        return _run_bgk_devices(params, context, eq, bk, IC, pg, geom, adaptivity, devices, limit, time_conf, pde_conf)
    end
    inner = build_run_timestepper(context; time_conf = time_conf)
    context[:Equation] = bk
    method = BlockTimeStepper(bk, inner, sources; blocks_per_launch = _blocks_per_launch(pde_conf))

    bs = BlockState(bk, pg; storage = context[:Storage])
    if limit !== nothing
        context[:MemoryLimit] = limit
        rkw = (; limit = limit::Integer)
        haskey(context, :MemoryTolerance)  && (rkw = (; rkw..., tolerance = context[:MemoryTolerance]::Real))
        haskey(context, :SlotsPerParticle) && (rkw = (; rkw..., slots_per_particle = context[:SlotsPerParticle]::Real))
        context[:Memory] = reserve!(pg, method, bs, context[:Scheme]; rkw...)
    end
    set_initial_conditions!(bs, bk, pg, IC)

    is_cfl = haskey(time_conf, :CFL)
    dt = is_cfl ? T(time_conf[:CFL]) : T(time_conf[:dt])
    tmax = T(_tmax(time_conf, params))
    ck = run_checkpoint(params)                       # set_checkpointing!: resume, save every `every` s
    sim_data = solve_equation(                        # (the run as a dataset, see `solve_equation`)
        method, bk, pg, bs, tmax, dt;
        reduce = (Y, N, nb, i) -> block_moments(bk, Y, N, nb, i),
        is_cfl = is_cfl, snapshots = params[:snapshots], remove_ghosts = get(params, :remove_ghosts, true),
        show_progress = _PROGRESS_BAR[], progress_interval = _PROGRESS_INTERVAL[], adaptivity = adaptivity, checkpoint = ck,
        snapshot_fields = _snapshot_fields(params), params = params, xmins = geom.mins, xmaxs = geom.maxs)
    @info "BGK Simulation (block form, D=$D) finished in $(round(sim_data.stats[:Runtime][1], digits=2)) seconds."
    record_memory!(sim_data, context)
    remove_checkpoint(ck)                              # the run is done
    return sim_data
end

# The block form split over devices (`:PDE_devices`, HyperCloudCore's `BlockDevices`): a part per device with a copy of
# the cloud, its own stepper, sources and state over its block range; the snapshots reduce the moments on every part
# and sum them on the host
function _run_bgk_devices(params::ParamDict, context::Dict, eq, bk, IC, pg, geom, adaptivity, devices::Vector{Int}, limit, time_conf::Dict, pde_conf::Dict)
    T = context[:T]
    D = get_D(eq)
    storage = storage_type(context)
    adaptivity === nothing || error("the particle adaptivity is not available on a state split over devices")
    context[:Flux] isa HyperCloudCore.WallFaces &&
        error("conservative walls (`diffuse_wall(…; conservative = true)`) are not available on a state split over devices yet")
    limit === nothing || error("a memory limit is not available on a state split over devices yet (set_memory_limit!(nothing))")
    nb = HyperCloudCore.num_blocks(bk)
    length(devices) <= nb || error(":PDE_devices names $(length(devices)) devices for $nb blocks")
    ranges  = _device_ranges(nb, length(devices))
    pg_host = pg                                                   # (built on the host, see `_run_bgk_blocks`)
    bpl     = _blocks_per_launch(pde_conf)
    scheme_conf = _block_scheme_conf(params)
    parts = map(zip(devices, ranges)) do (dev, r)
        activate = _device_activator(dev, storage)
        activate === nothing || activate()
        pg_d = storage === Array ? deepcopy(pg_host) : HyperCloudCore.device_grid(storage, pg_host)
        context[:Grid] = pg_d
        # a scheme per part, built on its device: the scheme's caches (the MLS and slot weights) are device arrays, and
        # the one built before the split lives on the default device (every other part's kernels read it there)
        context[:Scheme] = build_scheme(scheme_conf, context)
        context[:Equation] = BlockOf(bk, 1)
        context[:ExplicitSources], context[:ImplicitSources] = (), ()
        inner = build_run_timestepper(context; time_conf = time_conf)
        context[:Equation] = bk
        ts = BlockTimeStepper(bk, inner, _block_sources(bk, context[:Tableau], storage); blocks_per_launch = bpl, blocks = r)
        bs = BlockState(bk, pg_d; storage = storage, blocks = r)
        set_initial_conditions!(bs, bk, pg_d, IC)
        BlockPart(pg_d, ts, bs; activate = activate)
    end
    devs = BlockDevices(bk, parts)
    @info "$(length(devices)) part(s) on the devices $devices: the blocks $(join(string.(ranges), ", "))"
    context[:Grid] = first(parts).pg

    is_cfl = haskey(time_conf, :CFL)
    dt = is_cfl ? T(time_conf[:CFL]) : T(time_conf[:dt])
    tmax = T(_tmax(time_conf, params))
    ck = run_checkpoint(params)                       # set_checkpointing!: resume, save every `every` s
    sim_data = solve_equation(                        # (the run as a dataset, see `solve_equation`)
        devs, bk, tmax, dt;
        reduce_partial = (Y, N, nb, blocks, i) -> block_moments(bk, Y, N, nb, i, blocks),
        partial_type = HyperCloudCore.fluid_velocity_partial_type(bk),
        is_cfl = is_cfl, snapshots = params[:snapshots], remove_ghosts = get(params, :remove_ghosts, true),
        show_progress = _PROGRESS_BAR[], progress_interval = _PROGRESS_INTERVAL[], checkpoint = ck,
        snapshot_fields = _snapshot_fields(params), params = params, xmins = geom.mins, xmaxs = geom.maxs)
    @info "BGK Simulation (block form on $(length(devices)) device part(s), D=$D) finished in $(round(sim_data.stats[:Runtime][1], digits=2)) seconds."
    record_memory!(sim_data, context)
    remove_checkpoint(ck)                              # the run is done
    return sim_data
end

_block_form(eq::BGKEquation, W::Int) = BGKBlocks(eq, Val(W))
_block_form(eq::BGKMixture, W::Int) = MixtureBlocks(eq, Val(W))

# The scheme namespace of the block form: MUSCL streams its divergence (`:Scheme_streamed`, HyperCloudCore's `streamed`)
# unless the configuration says otherwise. The buffered divergence keeps a flux difference per neighbour slot for every
# block of a launch, which dominated the memory of a block state (the 2-D orifice: 4.6 GB against 2.8 GB streamed, a
# periodic wave 3.1 GB against 0.6 GB), and the streamed pass was 16–23 % faster on V100 and A30 GPUs. The same scheme
# up to round-off; the default is applied here, not written into the parameters (the run's hash is unchanged).
function _block_scheme_conf(params::ParamDict)
    conf = extract_namespace(params, :Scheme)
    haskey(conf, :streamed) || (conf[:streamed] = true)
    return conf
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

# The keys of the block form are refused without a block width (they were ignored: one device, the standard form)
function _refuse_block_keys(pde_conf::Dict)
    for k in (:devices, :blocks_per_launch)
        haskey(pde_conf, k) && throw(ArgumentError(":PDE_$k needs the block form of the BGK models (:PDE_block_width)"))
    end
    return nothing
end

# `:PDE_blocks_per_launch`: the blocks one launch of the passes with per-particle scratch covers (HyperCloudCore's
# `blocks_per_launch`; `:auto`, the default: 256 ÷ W; 0: all blocks at once)
function _blocks_per_launch(pde_conf::Dict)
    n = get(pde_conf, :blocks_per_launch, :auto)
    n === :auto && return :auto
    (n isa Integer && n >= 0) ||
        throw(ArgumentError(":PDE_blocks_per_launch must be :auto, 0 (all blocks in one launch) or a positive integer, got $(repr(n))"))
    return Int(n)
end

# The block sources of a run: implicit for an IMEX tableau, explicit otherwise, none when collisionless (the parameter
# arrays on the run's storage)
function _block_sources(bk::BGKBlocks, tableau::IMEXButcherTableau, storage::Type = Array)
    eq = bk.eq
    _is_collisionless(eq.relaxation) && return ()
    all(iszero, tableau.a) || return (BlockSourceTerm(BGKBlockRelaxation(bk); storage = storage),)
    _is_zero_relaxation(eq.relaxation) && throw(ArgumentError(
        "BGK: the relaxation time is zero, which the explicit collision term (M[f] - f) / τ cannot handle; " *
        "use an IMEX time stepper (e.g. :ARS222) for τ = 0"))
    return (BlockSourceTerm(ExplicitBGKBlockRelaxation(bk); storage = storage),)
end
function _block_sources(mb::MixtureBlocks, tableau::IMEXButcherTableau, storage::Type = Array)
    _is_collisionless(mb.mix) && return ()
    all(iszero, tableau.a) || return (BlockSourceTerm(MixtureBlockRelaxation(mb); storage = storage),)
    return (BlockSourceTerm(ExplicitMixtureBlockRelaxation(mb); storage = storage),)
end

# The equation and state length the initial conditions are built for, and the log line of the run
_ic_equation(eq::BGKEquation) = euler_limit(eq)
_ic_equation(eq::BGKMixture) = eq
_ic_length(eq::BGKEquation) = get_D(eq) + 2
_ic_length(eq::BGKMixture) = num_species(eq) * (get_D(eq) + 2)
_describe(eq::BGKEquation) = "BGK: D = $(get_D(eq)), $(num_velocities(eq)) velocities, $(get_M(eq)) equations, " *
                             "γ = $(round(eq.gamma; digits = 4))"
_describe(eq::BGKMixture) = "BGK mixture: D = $(get_D(eq)), $(num_species(eq)) species, $(num_velocities(eq)) velocities, " *
                            "$(get_M(eq)) equations, ε = $(eq.epsilon), κ = $(eq.kappa)"
