# Group `examples`: the exported examples, and the plotter when the GUI tests are on.
#
# Every example runs through the pipeline (`run_all_simulations`, as `@sim` does) with a short `tmax`, in a
# temporary save directory: results cached in the working directory would otherwise be reused, so the examples
# would never run again. Every task must store data that reaches `tmax` and stays close to the reference.

# (example, tmax, overrides of the shared parameters, bound on the mean error of component 1 vs the reference).
# Measured: advection 0.0175, Burgers 4.3e-4 (direct) / 9.1e-4 (kinetic), Sod 0.006-0.012, BGK 0.011-0.015.
const EXAMPLE_CHECKS = [
    (advection_2d,    0.5,  Dict{Symbol, Any}(:Grid_Ns => (30, 30)), 0.035),
    (burgers_kinetic, 0.5,  Dict{Symbol, Any}(),                     0.003),
    (euler_1d_sod,    0.05, Dict{Symbol, Any}(),                     0.025),
    (bgk_1d_sod,      0.05, Dict{Symbol, Any}(:Grid_Ns => (165,)),   0.03),
    (euler_1d_piston, 0.1,  Dict{Symbol, Any}(:Grid_Ns => (150,)),   0.03),   # the shock is smeared over a few particles
]

set_save_path!(mktempdir())    # not restored: the plotter below may still be running from it
enable_progress_bar!(false)

@testset "Examples" begin
    @testset "$(nameof(example))" for (example, tmax, overrides, bound) in EXAMPLE_CHECKS
        conf = example()
        # Every active method is defined (or is a reference method, which the pipeline skips)
        @test all(m -> haskey(conf.methods, m) || is_reference_method(m), conf.defaults)
        merge!(conf.shared, Dict{Symbol, Any}(:tmax => tmax), overrides)
        tasks = generate_tasks(conf)
        @test !isempty(tasks)
        @test all(p -> haskey(p, :sim_func_name) && haskey(p, :Time_stepper), tasks)

        summary = run_all_simulations(conf; force_overwrite = true, calculate_stats = true)
        @test isempty(summary.failed) && isempty(summary.empty) && isempty(summary.stats_failed)   # nothing silently lost

        reference = conf.reference === nothing ? nothing : getfield(HyperCloud, conf.reference)
        for p in tasks
            exists = does_sim_data_exist(p)
            @test exists
            exists || continue
            sim = load_sim_data(p, Val(:lagrangian))
            @test sim.t[end] ≈ tmax
            if reference !== nothing
                err = final_error(reference(p), sim)
                @info "$(nameof(example)): error vs $(conf.reference)" p[:Time_stepper] p[:Scheme_order] err
                @test err < bound
            end
        end
    end

    # The wall-conservation examples: `:Wall_conservation => :auto` resolves to hand-back, no clipping stage.
    # Measured (2027-01-01, one thread): cavity drift 7.6e-14 (16², t = 0.5); reservoir channel |dM/dt| / inlet flux
    # 1.62e-4 at t = 4 (bound 5e-4, about 3x; 1.3e-5 at t = 10).
    @testset "$(nameof(example))" for (example, overrides) in (
            (bgk_2d_cavity, Dict{Symbol, Any}(:Grid_Ns => (16, 16), :tmax => 0.5, :snapshots => 2)),
            (bgk_2d_reservoir_channel, Dict{Symbol, Any}()))    # as given: the balance needs the flow to settle
        conf = example()
        @test all(m -> haskey(conf.methods, m), conf.defaults)
        merge!(conf.shared, overrides)
        p = only(generate_tasks(conf))
        logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
        summary = Base.CoreLogging.with_logger(logger) do
            run_all_simulations(conf; force_overwrite = true, calculate_stats = true)
        end
        @test isempty(summary.failed) && isempty(summary.empty) && isempty(summary.stats_failed)
        messages = [string(l.message) for l in logger.logs]
        @test !any(m -> occursin("would clip", m), messages)
        @test !any(l -> haskey(l.kwargs, :exception), logger.logs)
        line = only(filter(m -> startswith(m, "Wall conservation (:auto)"), messages))
        @test occursin("hand-back on tags", line)
        @test does_sim_data_exist(p)
        does_sim_data_exist(p) || continue
        sim = load_sim_data(p, Val(:lagrangian))
        @test sim.t[end] ≈ p[:tmax]
        M = [first(m) for m in sim.stats[:bgk_mass]]
        if example === bgk_2d_cavity
            @test occursin("expected mass drift: round-off", line)
            drift = first(last(sim.stats[:bgk_mass_drift]))
            @info "bgk_2d_cavity: relative mass drift" drift
            @test abs(drift) < 1e-12
        else
            @test occursin("hand-back on tags [3, 4, 5]", line) && occursin("the total mass follows the flux through the open faces", line)
            # in − out: the walls balance exactly, so dM/dt is the net flux through the open faces (last snapshot
            # interval); the inlet flux ∫ ρu dy averaged over the five particle columns around x = 0.4
            rate = (M[end] - M[end - 1]) / (sim.t[end] - sim.t[end - 1])
            h = 0.08
            inflow = sum(first(V) * u[2] for (x, u, V) in zip(sim.x[end], sim.u[end], sim.stats[:volumes][end])
                         if abs(x[1] - 0.4) < 2.5h) / 5h
            @info "bgk_2d_reservoir_channel: net open-face flux / inlet flux" rate inflow rate / inflow
            @test inflow > 1e-3
            @test abs(rate) / inflow < 5e-4
        end
    end

    if RUN_GUI_TESTS
        @plot euler_1d_sod
        reset_plotter!()
    end
end
