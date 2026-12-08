# =========================================================================
# PRECOMPILE WORKLOAD
#
# The first run of a session compiled ~20-35 s of code that every run shares (the namespaces and builders, the grid and
# its neighbour search, the time loop, the snapshots and the dataset, logging) before its own scheme and stepper. Tiny
# runs during precompilation move that into HyperCloud's package image: a direct run (1-D linear advection, Upwind1,
# RK2), a BGK run (1-D Sod, ARS222, MUSCL2 with the VK limiter, walls by `FixedDirichlet`/`OutflowBC`) and the same in
# the block form. Other type combinations (equation, state length, scheme, stepper, D) still compile their own stepper
# at their first run, on top of the shared code.
#
# The runs write no files (no checkpointing, no PDEStudioCore store), show no progress bar, log nothing and run on the
# default backend with the threads of the precompiling process (one), offline.
# =========================================================================

PrecompileTools.@setup_workload begin
    _linear = Dict{Symbol, Any}(
        :PDE_name => :linear, :PDE_velocities => ((1.0,),), :sim_func_name => :run_simulation, :tmax => 0.02, :snapshots => 1,
        :Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,), :Grid_Ns => (12,), :Grid_periodic => true,
        :Grid_randomness_factor => (0.0,), :Grid_seed => 1, :Grid_mover => :none,
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 5.5,
        :IC_name => :gauss, :IC_a => (1.0,), :IC_b => (0.5,), :IC_width => 0.1, :Time_CFL => 0.2,
        :Time_stepper => :RK2, :Scheme_name => :Upwind, :Scheme_order => 1, :Scheme_MLS_order => 1,
        :Scheme_upwind_alg_nd => :Classic, :Flux_name => :Upwind, :MOOD_criterion => :none)
    _bgk = Dict{Symbol, Any}(
        :PDE_name => :bgk, :PDE_D => 1, :PDE_gamma => 1.4, :PDE_Nv => 16, :PDE_vmax => 6.0, :PDE_tau => 1e-3,
        :sim_func_name => :run_simulation, :tmax => 0.01, :snapshots => 1,
        :Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,), :Grid_Ns => (12,), :Grid_periodic => false,
        :Grid_bc => Dict{Int, AbstractBoundaryCondition}(1 => FixedDirichlet(), 2 => OutflowBC()),
        :Grid_randomness_factor => (0.0,), :Grid_seed => 1, :Grid_mover => :none,
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
        :IC_name => :riemann, :IC_uL => (1.0, 0.0, 2.5), :IC_uR => (0.125, 0.0, 0.25), :IC_p0 => (0.5,), :IC_n => (1.0,),
        :Time_CFL => 0.2, :Time_stepper => :ARS222, :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov,
        :Limiter_name => :VK, :Limiter_mode => :hard, :MOOD_criterion => :none)
    _block = merge(_bgk, Dict{Symbol, Any}(:PDE_block_width => 8))
    PrecompileTools.@compile_workload begin
        progress = _PROGRESS_BAR[]
        _PROGRESS_BAR[] = false
        failed = try
            Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                [name for (name, p) in ("direct" => _linear, "BGK" => _bgk, "block BGK" => _block) if run_simulation(p) === nothing]
            end
        finally
            _PROGRESS_BAR[] = progress
        end
        # (a failed run only costs compilation at the user's first run; run it by hand to see the error)
        isempty(failed) || @warn "HyperCloud's precompile workload: the $(join(failed, ", ")) run(s) failed"
    end
end
