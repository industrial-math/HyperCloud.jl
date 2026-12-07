
export run_direct_simulation

"""
    run_direct_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

Orchestrates the standard execution pipeline for explicit macroscopic PDEs. 
Extracts configuration namespaces, builds the mathematical equation system, continuous domain, and particle grid, and instantiates the spatial numerical schemes. Applies the initial condition directly to the particle grid and executes the main solver loop, packaging the raw conservative state vectors into an `AbstractSimData` object. BGK configurations
(`:PDE_name => :bgk`) are handed to [`run_bgk_simulation`](@ref), which attaches their collision term.
"""
function run_direct_simulation(params::ParamDict)::Union{AbstractSimData, Nothing}
    _is_bgk(params) && return run_bgk_simulation(params)   # BGK brings its own collision term
    T = get(params, :T, Float64) 
    
    try
        @info "--- Running Direct N-Dimensional Simulation ---"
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
        
        # 2. Base Equation & Dimensions
        eq = build_equation(pde_conf, context)
        get(pde_conf, :block_width, 0) == 0 ||
            error(":PDE_block_width runs the block form of the BGK models (run_bgk_simulation); it has no effect on $(nameof(typeof(eq)))")
        _refuse_block_keys(pde_conf)
        D = get_D(eq)
        
        context[:Equation] = eq
        context[:D] = D
        context[:M] = get_M(eq)
        context[:ExplicitSources] = ()
        context[:ImplicitSources] = ()
        
        # 3. Geometry & Grid
        geom = build_domain(domain_conf, context)
        _check_wall_ops(eq, geom)
        context[:Domain] = geom
        context[:WeightConf] = weight_conf
        
        pg = build_run_grid(grid_conf, context)           # also sets context[:Grid]
        adaptivity = build_adaptivity(adapt_conf, context)
        
        # 4. Spatial Schemes
        context[:Flux]    = _run_flux(flux_conf, context)
        context[:Limiter] = build_limiter(lim_conf, context)
        context[:MOOD]    = build_mood(mood_conf, context)
        context[:Scheme]  = build_scheme(scheme_conf, context)
        
        # 5. Time Stepper
        context[:Tableau] = build_tableau(time_conf, context)
        method = build_run_timestepper(context; time_conf = time_conf)
        _log_memory(context)
        
        # 6. Initialization
        IC = build_ic(ic_conf, context)
        set_initial_conditions!(pg, eq, IC)
        
        # 7. Time Settings
        is_cfl = haskey(time_conf, :CFL)
        dt = is_cfl ? T(time_conf[:CFL]) : T(time_conf[:dt])
        tmax = T(_tmax(time_conf, params))
        
        # 8. Execution
        ck = run_checkpoint(params)                       # set_checkpointing!: resume, save every `every` s
        # (the run as a dataset: the snapshots, the metadata and the statistics of the run, see `solve_equation`)
        sim_data = solve_equation(
            method, eq, pg, tmax, dt; 
            is_cfl = is_cfl, snapshots = params[:snapshots], 
            remove_ghosts = get(params, :remove_ghosts, true), 
            show_progress = _PROGRESS_BAR[], progress_interval = _PROGRESS_INTERVAL[],
            adaptivity = adaptivity, checkpoint = ck, snapshot_fields = _snapshot_fields(params),
            params = params, xmins = geom.mins, xmaxs = geom.maxs
        )
        @info "Direct Simulation (D=$D) finished in $(round(sim_data.stats[:Runtime][1], digits=2)) seconds."
        record_memory!(sim_data, context)
        
        remove_checkpoint(ck)                              # the run is done        
        return sim_data

    catch e
        e isa InterruptException && rethrow()             # Ctrl-C ends the session's work, it is not a failed run
        @error "Error during Direct Simulation!" exception=(e, catch_backtrace())
        return nothing
    end
end