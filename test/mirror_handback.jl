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

function handback_reservoirs(wall, left, right; block = false, a = 0.4, Nv = 6)
    baffles = "Cuboid((T(0), T(-1)), (T(3.2), T(1))) - Tagged(Cuboid((T(1.4), T(-1.5)), (T($(1.4 + a)), T($(-a/2)))), 5) - " *
              "Tagged(Cuboid((T(1.4), T($(a/2))), (T($(1.4 + a)), T(1.5))), 5)"
    p = merge(bgk_wall_base(; tau = Inf, tmax = 0.03), Dict{Symbol, Any}(
        :sim_func_name => :run_simulation, :PDE_D => 2, :PDE_gamma => 2.0, :PDE_Nv => Nv, :PDE_vmax => 5.0,
        :Grid_domain => :shape, :Grid_shape => baffles, :Grid_mins => (0.0, -1.0), :Grid_maxs => (3.2, 1.0),
        :Grid_periodic => false, :Grid_Ns => round.(Int, (3.2, 2.0) ./ (a / 5)), :Grid_volumes => :mls,
        :Grid_randomness_factor => (0.0, 0.0),
        :Grid_bc => BCD(1 => left, 2 => right, 3 => wall, 4 => wall, 5 => wall), :snapshots => 2,
        :IC_uL => (0.6, 0.0, 0.0, 0.6), :IC_uR => (0.5, 0.0, 0.0, 0.5), :IC_p0 => (0.01, 0.0), :IC_n => (1.0, 0.0),
        :Time_stepper => :RK2, :Time_CFL => 0.35, :Scheme_streamed => true, :Scheme_conservative_plain_weights => true))
    block && (p[:PDE_block_width] = 4)
    return p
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
    legacy = diffuse_wall(1.0; conservative = true)
    mirror = diffuse_wall(1.0)
    @testset "Positional constructors" begin
        @test DiffuseWall(1.0, nothing, 1.0, true).conservative
        @test DiffuseWall{Float64, Nothing}(1, nothing, 1, true).conservative
        @test DiffuseWall{Float64, Nothing}(1, nothing, 1, 1).conservative
        @test !DiffuseWall{Float64, Nothing}(1, nothing, 1, 0).conservative
        @test_throws InexactError DiffuseWall{Float64, Nothing}(1, nothing, 1, 2)
    end
    @test_throws "unknown conservative mode :other" diffuse_wall(1.0; conservative = :other)

    if !isdefined(HyperCloudCore, :wall_closure_mode)
        @testset "Direct construction requires the Core hook" begin
            message = "conservative = :mirror_handback requires HyperCloudCore with wall_closure_mode"
            @test_throws message DiffuseWall(1.0; conservative = :mirror_handback)
            @test_throws message diffuse_wall(1.0; conservative = :mirror_handback)
            @test_throws message MirrorBC(DiffuseWall(1.0, nothing, 1.0, true, HC._MirrorHandback))
            @test_throws message DiffuseWall{Float64, Nothing}(1, nothing, 1, true, HC._MirrorHandback)
            @test !HyperCloudCore.closes_wall_pairs(mirror.op)
            @test HyperCloudCore.closes_wall_pairs(legacy.op)
        end
    else
        bottom = diffuse_wall(1.0; conservative = :mirror_handback)
        @test bottom.op.conservative isa Bool && bottom.op.conservative
        @testset "Consistent closure policy" begin
            for (enabled, policy) in ((false, bottom.op.policy), (false, legacy.op.policy), (true, mirror.op.policy))
                message = "conservative must agree with the wall closure policy"
                @test_throws message DiffuseWall(1.0, nothing, 1.0, enabled, policy)
                @test_throws message DiffuseWall{Float64, Nothing}(1, nothing, 1, enabled, policy)
            end
        end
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
        @test HyperCloudCore.wall_closure_mode.((mirror, legacy, bottom)) === (:none, :pairwise, :mirror_handback)
        @test !HyperCloudCore.closes_wall_pairs(bottom)
        @testset "Runner capability checks" begin
            for (other, kind) in ((legacy, "a pairwise-closure wall"), (mirror, "a mirror-only wall"),
                                  (slip_wall(), "a mirror wall with SlipWall"), (ExtrapolationBC(), "the unsupported condition ExtrapolationBC"))
                test_handback_rejection(merge(p, Dict(:Grid_bc => BCD(3 => bottom, 4 => other))),
                                        "physical tags to opt in or to be open faces (FixedDirichlet or OutflowBC); check :Grid_bc tag 4, which has $kind",
                                        "Pairwise closure (conservative = true), mirror-only (conservative = false) and gas-temperature walls")
            end
            for (other, reason) in (
                    (diffuse_wall(1.0; conservative = :mirror_handback, accommodation = 0.5), "full accommodation"),
                    (diffuse_wall(:gas; conservative = :mirror_handback), "fixed positive wall temperature"),
                    (diffuse_wall(1.0; conservative = :mirror_handback, velocity = (0.04, 0.02)), "use velocity_field for curved walls"))
                test_handback_rejection(merge(p, Dict(:Grid_bc => BCD(3 => bottom, 4 => other))),
                                        "physical tag 4 requires", reason)
            end
            @testset "Static options before setup" begin
                # Invalid equation and grid values expose checks that run too late.
                setup_sentinel = merge(p, Dict(:PDE_Nv => nothing, :Grid_Ns => nothing))
                for (options, reason) in (
                        ((:Flux_shared_wall_tags => (3,),), ":Flux_shared_wall_tags"),
                        ((:MOOD_criterion => :PAD,), ":MOOD_criterion"),
                        ((:MOOD_criterion => :PAD, :MOOD_strategy => :EPD0), ":MOOD_criterion"),
                        ((:MOOD_strategy => :EPD0, :MOOD_components => (1,)), ":MOOD_components"),
                        ((:MOOD_strategy => :EPD0, :MOOD_shock_only => true), ":MOOD_shock_only"),
                        ((:MOOD_strategy => :EPD0, :MOOD_before_implicit => true), ":MOOD_before_implicit"),
                        ((:Grid_mover => :lagrangian,), ":Grid_mover"),
                        ((:Adapt_enabled => true,), ":Adapt_enabled"),
                        ((:PDE_block_width => 4, :PDE_devices => 2), ":PDE_devices"),
                        ((:PDE_block_width => 4, :PDE_devices => [0, 1]), ":PDE_devices"),
                        ((:Scheme_order => 1,), ":Scheme_order"),
                        ((:Scheme_streamed => false,), ":Scheme_streamed"),
                        ((:Scheme_name => :Central,), ":Scheme_name"),
                        ((:Flux_name => :Upwind,), ":Flux_name => :Rusanov or :Flux_name => :AlignedRusanov"),
                        ((:Grid_volumes => :shepard,), ":Grid_volumes"))
                    test_handback_rejection(merge(setup_sentinel, Dict(options...)), "mirror_handback", reason)
                end

                alias = copy(setup_sentinel)
                alias[:Grid_bc_map] = pop!(alias, :Grid_bc)
                test_handback_rejection(merge(alias, Dict(:Grid_volumes => :shepard)), "mirror_handback", ":Grid_volumes")
                named = merge(setup_sentinel, Dict(:Grid_bc => Dict("annulus/inner" => bottom), :Scheme_order => 1))
                test_handback_rejection(named, "mirror_handback", ":Scheme_order")
                domain = HC._build_run_domain(HC.extract_namespace(p, :Grid), Dict{Symbol, Any}(:D => 2, :T => Float64))
                prebuilt = merge(setup_sentinel, Dict(:Grid_domain => domain, :Grid_bc => BCD(), :Flux_name => :Upwind))
                test_handback_rejection(prebuilt, "mirror_handback", ":Flux_name => :Rusanov or :Flux_name => :AlignedRusanov")
            end

            @testset "Open flow rejected before parsing" begin
                # A valid block form bypasses the ordinary open-flow guard.
                test_handback_rejection(merge(p, Dict(:PDE_block_width => 4, :Boundary_open_flow => ())),
                                        "mirror_handback is incompatible with :Boundary_open_flow")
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
                    :Grid_mins => (0.0,), :Grid_maxs => (2.0,), :Grid_bc => BCD(1 => bottom, 2 => bottom, 3 => bottom),
                    :Grid_volumes => :mls, :Scheme_streamed => true))
                test_handback_rejection(moving, "requires static :Grid_shape geometry")
            end
        end

        @testset "Channel between reservoirs with open far faces" begin
            # Two reservoirs joined by a channel of width a = 0.4 (a/h = 5) through a wall of baffles (tag 5); the
            # reservoirs' far faces (tags 1, 2) are open, the other faces hand-back walls. The ghosts of tag 1 hold
            # a denser gas (0.6 against 0.5): it enters there, while the right reservoir is at rest.
            for (right, block) in ((FixedDirichlet(), false), (OutflowBC(), false), (FixedDirichlet(), true))
                open = handback_reservoirs(bottom, FixedDirichlet(), right; block)
                sim = @test_logs min_level = Base.CoreLogging.Warn run_simulation(open)
                @test sim !== nothing
                sim === nothing && continue
                @test sim.t[end] == open[:tmax]
                m = handback_mass(sim)
                @test m[end] - m[1] > 1e-4 * m[1]
                # With hand-back walls in place of the open faces the same cloud keeps its mass.
                closed = run_simulation(handback_reservoirs(bottom, bottom, bottom; block))
                mc = handback_mass(closed)
                @test maximum(abs.(mc .- first(mc))) <= 5e-13 * first(mc)
                @test sim.x[end] == closed.x[end]
            end
        end

        @testset "AlignedRusanov through the runner" begin
            aligned = merge(p, Dict(:Flux_name => :AlignedRusanov))
            domain = HC._build_run_domain(HC.extract_namespace(p, :Grid), Dict{Symbol, Any}(:D => 2, :T => Float64))
            block = merge(aligned, Dict(:Grid_domain => domain, :Grid_bc => BCD(),
                                        :PDE_block_width => 4, :PDE_blocks_per_launch => 2))
            for params in (aligned, block)
                sim = @test_logs min_level = Base.CoreLogging.Warn run_simulation(params)
                @test sim !== nothing
                sim === nothing && continue
                @test sim.t[end] == p[:tmax]
                @test sim.params[:Flux_name] === :AlignedRusanov
                @test calculate_hash(sim.params) == calculate_hash(params)
                @test calculate_hash(sim.params) != calculate_hash(merge(params, Dict(:Flux_name => :Rusanov)))
                m = handback_mass(sim)
                @test maximum(abs.(m .- first(m))) <= 64eps(Float64) * first(m)
                @test maximum(u -> abs(u[2]), sim.u[end]) > 1e-4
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
                pop!(annulus, :Scheme_streamed, nothing) # exercise the block streaming default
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
                    for mode in (false, true)
                        legacy_walls = Dict(tag => diffuse_wall(bc.op.temperature; conservative = mode,
                                                               velocity_field = HyperCloudCore.wall_velocity_field(bc.op))
                                            for (tag, bc) in annulus[:Grid_bc])
                        legacy_ck = HC.run_checkpoint(merge(annulus, Dict(:Grid_bc => legacy_walls)))
                        @test !isfile(legacy_ck.path)
                        cp(path, legacy_ck.path)
                        @test_throws "belongs to another run" HC._read_checkpoint(legacy_ck)
                    end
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

@testset "Named field example device support" begin
    guide = read(joinpath(@__DIR__, "..", "docs", "src", "walls.md"), String)
    field_section = split(split(guide, "### Prescribed sliding velocity on a named patch"; limit = 2)[2],
                          "\n### "; limit = 2)[1]
    @test count("conservative = :mirror_handback", field_section) == 2
    @test occursin(r"splitting blocks over multiple\s+`:PDE_devices` requires pairwise closure", field_section)
end
