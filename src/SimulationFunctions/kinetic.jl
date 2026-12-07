
export  run_kinetic_simulation

"""
    run_kinetic_simulation(params::ParamDict) -> Union{AbstractSimData, Nothing}

Manages the execution pipeline for highly coupled kinetic relaxation systems. 
Builds a two-tier equation architecture by first constructing the base macroscopic equation, then constructing the kinetic system and its associated `RelaxationSourceTerm`. Dynamically overwrites the execution context to operate in the higher `NK`-dimensional space during integration. Automatically collapses the `NK`-dimensional kinetic data back into the macroscopic state before returning the output, unless `save_relax` is set to true. BGK configurations (`:PDE_name => :bgk`), which are kinetic already,
are handed to [`run_bgk_simulation`](@ref).
"""
function run_kinetic_simulation(params::ParamDict)::Union{AbstractSimData, Nothing}
    _is_bgk(params) && return run_bgk_simulation(params)   # BGK brings its own collision term
    T = get(params, :T, Float64) 
    
    try
        @info "--- Running Kinetic N-Dimensional Simulation ---"
        context = Dict{Symbol, Any}()
        context[:T] = T
        context[:Storage] = storage_for(get_backend())   # a GPU backend runs on its device
        apply_memory_limit!(context)                      # set_memory_limit!: reserve the buffers once
        
        # 1. Extract Config Namespaces
        pde_conf    = extract_namespace(params, :PDE)
        kin_conf    = extract_namespace(params, :Kinetic)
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
        
        # 2. Base Macroscopic Equation
        eq_macro = build_equation(pde_conf, context)
        get(pde_conf, :block_width, 0) == 0 ||
            error(":PDE_block_width runs the block form of the BGK models (run_bgk_simulation); it has no effect on the " *
                  "kinetic relaxation of $(nameof(typeof(eq_macro)))")
        _refuse_block_keys(pde_conf)
        D = get_D(eq_macro)
        
        context[:Equation] = eq_macro 
        context[:D] = D
        context[:M] = get_M(eq_macro)

        IC = build_ic(ic_conf, context)
        
        # 3. Build Kinetic System
        eq_kin, source_term = build_kinetic_system(kin_conf, context)
        
        # Overwrite Context for downstream components to scale to NK dimensions
        context[:Equation] = eq_kin
        context[:M] = get_M(eq_kin)
        context[:ExplicitSources] = ()
        context[:ImplicitSources] = (source_term,)
        
        # 4. Geometry & Grid
        geom = build_domain(domain_conf, context)
        _check_wall_ops(eq_kin, geom)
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
        context[:Tableau] = build_tableau(time_conf, context)
        method = build_run_timestepper(context; time_conf = time_conf)
        _log_memory(context)
        
        # 7. Initialization
        set_initial_conditions!(pg, source_term, IC, eq_macro)
        
        # 8. Time Settings
        is_cfl = haskey(time_conf, :CFL)
        dt = is_cfl ? T(time_conf[:CFL]) : T(time_conf[:dt])
        tmax = T(_tmax(time_conf, params))
        
        # 9. Execution
        ck = run_checkpoint(params)                       # set_checkpointing!: resume, save every `every` s
        save_relax = get(params, :save_relax, false) || get(kin_conf, :save_relax, false)
        # (the run as a dataset, see `solve_equation`; a snapshot stores the macroscopic state `km(u)` of every particle
        # unless the kinetic states are asked for)
        sim_data = solve_equation(
            method, eq_kin, pg, tmax, dt; 
            is_cfl = is_cfl, snapshots = params[:snapshots], 
            remove_ghosts = get(params, :remove_ghosts, true), 
            show_progress = _PROGRESS_BAR[], progress_interval = _PROGRESS_INTERVAL[],
            adaptivity = adaptivity, checkpoint = ck,
            snapshot_state = save_relax ? identity : source_term.km,
            # (a per-particle statistic is stored with the dataset's component count: none by default for the kinetic states)
            snapshot_fields = _snapshot_fields(params, save_relax ? () : DEFAULT_SNAPSHOT_FIELDS),
            params = params, xmins = geom.mins, xmaxs = geom.maxs
        )
        @info "Kinetic Simulation (D=$D) finished in $(round(sim_data.stats[:Runtime][1], digits=2)) seconds."
        record_memory!(sim_data, context)
        
        remove_checkpoint(ck)                              # the run is done
        return sim_data

    catch e
        e isa InterruptException && rethrow()             # Ctrl-C ends the session's work, it is not a failed run
        @error "Error during Kinetic Simulation!" exception=(e, catch_backtrace())
        return nothing
    end
end