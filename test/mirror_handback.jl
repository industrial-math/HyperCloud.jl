# The same periodic cloud and wall conditions are used by the short integration
# checks and the free-molecular sliding-lid benchmark.
function handback_channel(conservative; field = nothing, Nv = 6, tmax = 0.02)
    rest = (1.0, 0.0, 0.0, 1.0)
    lid = field === nothing ? diffuse_wall(1.0; velocity = (0.04, 0.0), conservative) :
                              diffuse_wall(1.0; velocity_field = field, conservative)
    return merge(bgk_wall_base(; tau = Inf, tmax), Dict{Symbol, Any}(
        :sim_func_name => :run_simulation, :PDE_D => 2, :PDE_gamma => 2.0, :PDE_Nv => Nv, :PDE_vmax => 5.0,
        :Grid_maxs => (1/3, 0.5), :Grid_mins => (0.0, 0.0), :Grid_periodic => (true, false),
        :Grid_Ns => (8, 12), :Grid_volumes => :mls, :Grid_randomness_factor => (0.0, 0.0),
        :Grid_bc => BCD(3 => diffuse_wall(1.0; conservative), 4 => lid),
        :IC_uL => rest, :IC_uR => rest, :IC_p0 => (0.0, 0.0), :IC_n => (1.0, 0.0),
        :Time_stepper => :RK2, :Time_CFL => 0.35, :Scheme_streamed => true,
        :Scheme_conservative_plain_weights => conservative === :mirror_handback))
end

function handback_mass(sim)
    return [sum(first(v) * u[1] for (v, u) in zip(V, U)) for (V, U) in zip(sim.stats[:volumes], sim.u)]
end

function test_handback_rejection(params, messages...)
    logger = Test.TestLogger(; min_level = Base.CoreLogging.Error)
    result = Base.CoreLogging.with_logger(logger) do
        run_simulation(params)
    end
    @test result === nothing
    @test length(logger.logs) == 1
    if length(logger.logs) == 1
        e = first(only(logger.logs).kwargs[:exception])
        @test e isa ArgumentError
        @test all(message -> occursin(message, sprint(showerror, e)), messages)
    end
end

@testset "Mirror hand-back diffuse walls" begin
    bottom = diffuse_wall(1.0; conservative = :mirror_handback)
    legacy = diffuse_wall(1.0; conservative = true)
    mirror = diffuse_wall(1.0)
    @test bottom.op.conservative isa Bool && bottom.op.conservative
    @test DiffuseWall(1.0, nothing, 1.0, true).conservative
    @test DiffuseWall{Float64, Nothing}(1, nothing, 1, true).conservative
    @test_throws "unknown conservative mode :other" diffuse_wall(1.0; conservative = :other)

    if isdefined(HC.PDEStudioCore, :param_identity)
        field = RigidWallRotation((0.0, 0.0), 0.04)
        id = HC.PDEStudioCore.param_identity
        for mode in (false, true, :mirror_handback)
            bc = diffuse_wall(1.0; conservative = mode, velocity_field = field)
            expected = (; temperature = 1.0, velocity = Nothing, accommodation = 1.0)
            mode === false || (expected = (; expected..., conservative = mode))
            @test id(bc.op) === (; expected..., velocity_field = field)
        end
        @test allunique(calculate_hash(Dict(:Grid_bc => BCD(4 => bc))) for bc in (bottom, legacy, mirror))
    end

    p = handback_channel(:mirror_handback)
    if !isdefined(HyperCloudCore, :wall_closure_mode)
        test_handback_rejection(p, "requires HyperCloudCore with wall_closure_mode")
    else
        @test HyperCloudCore.wall_closure_mode.((mirror, legacy, bottom)) === (:none, :pairwise, :mirror_handback)
        @test !HyperCloudCore.closes_wall_pairs(bottom)
        @testset "Runner capability checks" begin
            for other in (legacy, mirror, slip_wall(), OutflowBC(), FixedDirichlet())
                test_handback_rejection(merge(p, Dict(:Grid_bc => BCD(3 => bottom, 4 => other))), "physical tags to opt in; check :Grid_bc tag 4")
            end
            for (other, reason) in (
                    (diffuse_wall(1.0; conservative = :mirror_handback, accommodation = 0.5), "full accommodation"),
                    (diffuse_wall(:gas; conservative = :mirror_handback), "fixed positive wall temperature"),
                    (diffuse_wall(1.0; conservative = :mirror_handback, velocity = (0.04, 0.02)), "use velocity_field for curved walls"))
                test_handback_rejection(merge(p, Dict(:Grid_bc => BCD(3 => bottom, 4 => other))),
                                        "physical tag 4 requires", reason)
            end
            for (options, reason) in (
                    ((:Flux_shared_wall_tags => (3,),), ":Flux_shared_wall_tags"),
                    ((:MOOD_criterion => :PAD, :MOOD_strategy => :EPD0), ":MOOD_criterion"),
                    ((:Boundary_open_flow => (),), ":Boundary_open_flow"),
                    ((:Grid_mover => :lagrangian,), ":Grid_mover"),
                    ((:Adapt_enabled => true,), ":Adapt_enabled"),
                    ((:PDE_block_width => 4, :PDE_devices => 2), ":PDE_devices"))
                test_handback_rejection(merge(p, Dict(options...)), reason)
            end
            for L in (1, 2)
                mix = mixture_wave_params(8; masses = ntuple(Float64, L), lambda = ones(L, L),
                                           Nv = ntuple(_ -> 6, L), vmax = ntuple(_ -> 5.0, L),
                                           a = ntuple(_ -> 0.1, 3L), c = ntuple(_ -> 0.0, 3L))
                mix[:Grid_periodic] = false
                mix[:Grid_bc] = BCD(1 => bottom, 2 => bottom)
                test_handback_rejection(mix, "requires single-gas BGK (:PDE_name => :bgk)")
            end
            direct = merge(linear_1d_gauss(8), Dict(:Grid_periodic => false, :Time_stepper => :RK2,
                                                      :Grid_bc => BCD(1 => bottom, 2 => bottom)))
            test_handback_rejection(direct, "requires single-gas BGK (:PDE_name => :bgk)")

            for body in ("Moving(Tagged(Cuboid((T(0.9),), (T(1.1),)), 3), translating((T(0.02),)))",
                         "free_body(Tagged(Cuboid((T(0.9),), (T(1.1),)), 3); density = 5)")
                moving = merge(bgk_wall_base(), Dict{Symbol, Any}(
                    :Grid_domain => :shape, :Grid_shape => "Cuboid((T(0),), (T(2),)) - " * body,
                    :Grid_mins => (0.0,), :Grid_maxs => (2.0,), :Grid_bc => BCD(1 => bottom, 2 => bottom, 3 => bottom)))
                test_handback_rejection(moving, "requires static :Grid_shape geometry")
            end
        end

        @testset "Standard and block runners conserve mass and resume" begin
            @test_logs min_level = Base.CoreLogging.Warn begin
                sim = run_simulation(p)
                @test sim !== nothing
                @test sim.t[end] == p[:tmax]
                m = handback_mass(sim)
                @test maximum(abs.(m .- first(m))) <= 5e-13 * first(m)
                @test maximum(u -> abs(u[2]), sim.u[end]) > 1e-4
            end
            mktempdir() do dir
                file = annulus_surface(joinpath(dir, "annulus.msh"), (40, 60))
                annulus = annulus_params(file; gap_cells = 3, Nv = 6, conservative = :mirror_handback)
                annulus[:Scheme_streamed] = true
                annulus[:Scheme_conservative_plain_weights] = true
                annulus[:PDE_block_width] = 4
                annulus[:PDE_blocks_per_launch] = 2
                curved_constant = diffuse_wall(1.0; conservative = :mirror_handback, velocity = (0.04, 0.0))
                wrong_walls = merge(annulus[:Grid_bc], Dict("annulus/inner" => curved_constant))
                test_handback_rejection(merge(annulus, Dict(:Grid_bc => wrong_walls)), "physical tag 1", "use velocity_field")
                straight = @test_logs min_level = Base.CoreLogging.Warn run_simulation(annulus)
                @test straight !== nothing
                @test straight.t[end] == annulus[:tmax]
                mass = handback_mass(straight)
                @test maximum(abs.(mass .- first(mass))) <= 5e-13 * first(mass)

                selected = @test_logs min_level = Base.CoreLogging.Warn run_simulation(merge(annulus, Dict(:PDE_devices => [0])))
                @test selected !== nothing
                @test isequal(selected.u, straight.u)

                try
                    set_checkpointing!(dir; every = 1e-9)
                    path = HC.run_checkpoint(annulus).path
                    HC._INTERRUPT_AT_STEP[] = 5
                    @test (@test_logs (:error, r"Error during BGK") match_mode = :any run_simulation(annulus)) === nothing
                    @test isfile(path)
                    HC._INTERRUPT_AT_STEP[] = 0
                    resumed = run_simulation(annulus)
                    @test resumed !== nothing
                    @test resumed.metadata[:restarts] == 1
                    @test isequal((resumed.x, resumed.u, resumed.t, resumed.stats[:volumes]),
                                  (straight.x, straight.u, straight.t, straight.stats[:volumes]))
                    @test !isfile(path)
                finally
                    HC._INTERRUPT_AT_STEP[] = 0
                    set_checkpointing!(nothing)
                end
            end
        end
    end
end
