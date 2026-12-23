# Checkpoints: a run killed in the middle (the test hook `_INTERRUPT_AT_STEP`, as a preempted cluster job) and run again
# resumes from its checkpoint file and ends with the result of the run that went through, bit for bit.

# The run of `params` straight, then killed after step `kills...` (one attempt per kill) and finished by one more attempt,
# with checkpoints every step in `dir`; returns both results and what the attempts returned
function killed_and_resumed(params, dir; kills = (7,))
    set_checkpointing!(nothing)
    straight = run_sim(params)
    set_checkpointing!(dir; every = 1e-9)                         # (every step)
    attempts = Any[]
    try
        for k in kills
            HC._INTERRUPT_AT_STEP[] = k
            push!(attempts, run_sim(params))                       # the runner catches the interrupt: `nothing`
        end
        HC._INTERRUPT_AT_STEP[] = 0
        resumed = run_sim(params)
        return straight, resumed, attempts
    finally
        HC._INTERRUPT_AT_STEP[] = 0
        set_checkpointing!(nothing)
    end
end
# (with the run's per-snapshot statistics: the snapshot fields are restored from the checkpoint with the snapshots)
same_stats(a, b) = all(n -> haskey(a.stats, n) == haskey(b.stats, n) && (!haskey(a.stats, n) || isequal(a.stats[n], b.stats[n])),
                       (:volumes, :particle_orders, :particle_count))
same_result(a, b) = a !== nothing && b !== nothing && isequal(a.x, b.x) && isequal(a.u, b.u) && isequal(a.t, b.t) && same_stats(a, b)
stat(sim, name) = sim.stats[name][1]

# Prescribe a spatially constant but changing pressure to give both tags a known force and torque
# at every snapshot, including the saved prefix.
struct _CheckpointPressureStep <: HyperCloudCore.TimeStepper end
function (::_CheckpointPressureStep)(eq, pg, t, dt)
    view(pg.rhos, 1:pg.meta.N) .+= Ref(SVector(0.0, 0.0, 0.0, 2.5dt))
    return nothing
end
HyperCloud.snapshot_field(::Val{:patch_1_load}, pg::ParticleGrid) = pg.core.volumes
HyperCloud.snapshot_field(::Val{:patch_1_fx}, pg::ParticleGrid) = pg.core.volumes

@testset "Checkpoints" begin
    @testset "Settings and the Checkpointing handle" begin
        @test get_checkpointing() === nothing
        set_checkpointing!("ckdir"; every = 60)
        @test get_checkpointing() == (; dir = "ckdir", every = 60.0)
        ck = HC.run_checkpoint(linear_1d_gauss(20))
        @test ck.path == joinpath("ckdir", calculate_hash(linear_1d_gauss(20)) * ".jld2") && ck.every == 60.0 && HC.restarts(ck) == 0
        set_checkpointing!(nothing)
        @test get_checkpointing() === nothing && HC.run_checkpoint(linear_1d_gauss(20)) === nothing
        @test_throws ArgumentError set_checkpointing!("ckdir"; every = 0)
        @test_throws ArgumentError Checkpointing("x.jld2"; every = -1)
        @test_throws ArgumentError Checkpointing("")
        @test remove_checkpoint(nothing) === nothing
    end

    mktempdir() do dir
        @testset "Direct runner: killed twice, resumed, the same result (static cloud, Float32 too)" begin
            p = merge(linear_1d_gauss(40; tmax = 0.2), UPWIND1, Dict{Symbol, Any}(:snapshots => 4))
            straight, resumed, attempts = killed_and_resumed(p, dir; kills = (5, 11))
            @test stat(straight, :k_step) > 11                                             # (both kills happen before the end)
            @test all(isnothing, attempts)
            @test same_result(straight, resumed)
            @test resumed.metadata[:restarts] == 2 && !haskey(straight.metadata, :restarts)
            @test stat(resumed, :k_step) == stat(straight, :k_step)
            @test isempty(readdir(dir))                                                     # the finished run removed its file
            p32 = merge(p, Dict{Symbol, Any}(:T => Float32))
            straight, resumed, _ = killed_and_resumed(p32, dir; kills = (12,))
            @test same_result(straight, resumed) && eltype(resumed.t) == Float32
        end

        @testset "Tagged patch forces survive a restart and agree on split blocks" begin
            p = merge(bgk_wall_base(; Ns = 40, tmax = 0.02), Dict{Symbol, Any}(
                :PDE_block_width => 8, :snapshots => 4, :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0)),
                :patch_loads => Dict(1 => Dict(:facets => [((0.0,), (-1.0,), 1.0)]))))
            straight, resumed, attempts = killed_and_resumed(p, dir; kills = (7,))
            @test only(attempts) === nothing
            @test same_result(straight, resumed)
            @test get(resumed.metadata, :restarts, 0) == 1
            @test resumed.domain.stat_registry[:patch_1_fx] == :time
            @test straight.stats[:patch_1_fx] == resumed.stats[:patch_1_fx]
            @test all(f -> isapprox(first(f), -1.0; atol = 2e-6), straight.stats[:patch_1_fx])
            set_memory_limit!(2^20)
            reserved = try
                run_sim(p)
            finally
                set_memory_limit!(nothing)
            end
            @test reserved !== nothing && reserved.stats[:patch_1_fx] == straight.stats[:patch_1_fx]
            split = run_sim(merge(p, Dict(:PDE_devices => 2)))
            @test split !== nothing
            @test split.stats[:patch_1_fx] ≈ straight.stats[:patch_1_fx]
        end

        @testset "Manual patch restart preserves a changing 2-D load on two tags" begin
            eq = HC.EulerEquation(Val(2), Float64)
            bc = BCD(t => FixedDirichlet() for t in 1:4)
            geom = get_rectangular_domain(Float64, (0.0, 0.0), (1.0, 1.0); bc_map = bc)
            function grid()
                pg = ParticleGrid(geom, (0.1, 0.1), ExponentialWeightFunction(1.0, 0.25), 4)
                fill!(pg.rhos, SVector(1.0, 0.0, 0.0, 2.5))
                return pg
            end
            facet1, facet2 = ((0.0, 0.25), (-1.0, 0.0), 1.0), ((1.0, 0.75), (1.0, 0.0), 1.0)
            left = PatchLoad(1, [facet1])
            right = PatchLoad(2, [facet2])
            patches = (left, right)
            ck = Checkpointing(joinpath(dir, "manual-patch.jld2"); every = 1e-9)
            run(pg = grid(); checkpoint = nothing, patch_loads = patches, snapshot_fields = (:patch_1_load,)) =
                solve_equation(_CheckpointPressureStep(), eq, pg, 1.0, 0.125; snapshots = 4, show_progress = false,
                               remove_ghosts = true, checkpoint, patch_loads, snapshot_fields)

            straight = run()
            HC._INTERRUPT_AT_STEP[] = 6
            try
                @test_throws ["the run was killed"] run(; checkpoint = ck)
            finally
                HC._INTERRUPT_AT_STEP[] = 0
            end
            data = HC.JLD2.load(ck.path)
            @test data["loop"].k_step == 5 && data["snapshot_slots"] == [1, 2, 3]
            @test first.(data["patch_loads"][1].samples) ≈ [-1.0, -1.25, -1.5]
            @test all(length(v) == length(x) for (v, x) in zip(data["fields"][:patch_1_load], data["xs"]))

            fresh = grid()
            @test_throws ["different patch load definition", "tag 1"] run(fresh; checkpoint = ck,
                patch_loads = (PatchLoad(1, [facet1]; reference_pressure = 1.0), right))
            @test fresh.rhos[1] == SVector(1.0, 0.0, 0.0, 2.5)  # validation precedes solver restoration
            @test_throws ["different patch load tags"] run(; checkpoint = ck, patch_loads = (right,))
            @test_throws ["snapshot field :patch_1_fx", "collides"] run(; snapshot_fields = (:patch_1_fx,))

            samples = data["patch_loads"][2].samples
            valid = samples[2]
            for bad in (valid[1:2], [valid; 0.0])
                samples[2] = bad
                HC.JLD2.jldsave(ck.path; (Symbol(k) => v for (k, v) in data)...)
                @test_throws ["width 3", "tag 2"] run(fresh; checkpoint = ck)
                @test fresh.rhos[1] == SVector(1.0, 0.0, 0.0, 2.5)
            end
            samples[2] = valid
            HC.JLD2.jldsave(ck.path; (Symbol(k) => v for (k, v) in data)...)
            resumed = run(; checkpoint = ck, patch_loads = reverse(patches))
            @test same_result(straight, resumed) && get(resumed.metadata, :restarts, 0) == 1
            @test resumed.stats[:patch_1_load] == straight.stats[:patch_1_load]
            for (name, factor) in ((:patch_1_fx, -1.0), (:patch_1_torque, 0.25), (:patch_2_fx, 1.0), (:patch_2_torque, -0.75))
                @test resumed.stats[name] == straight.stats[name]
                @test first.(resumed.stats[name]) ≈ factor .* (1 .+ resumed.t)
            end
            remove_checkpoint(ck)

            fixed = grid()
            reserve!(fixed; limit = 2 * memory_estimate(fixed).bytes, tolerance = 0)
            @test_throws CapacityError run(fixed)
        end

        @testset "A moving cloud with adaptivity: the Lagrangian Sod, the particle count changes" begin
            config = euler_1d_sod()
            p = merge(config.shared, config.methods[:RK2MUSCL2_U1_EPD1],
                      Dict{Symbol, Any}(:Grid_mover => :lagrangian, :Adapt_enabled => true, :snapshots => 3))
            straight, resumed, _ = killed_and_resumed(p, dir; kills = (40,))
            @test same_result(straight, resumed)
            @test haskey(resumed.stats, :volumes) && length(resumed.stats[:volumes][end]) == length(resumed.x[end])
            @test stat(resumed, :final_particle_count) == stat(straight, :final_particle_count)
            @test straight.x[end] != straight.x[1]
        end

        @testset "Block form: one state and a split over host parts" begin
            p = merge(bgk_sod_params(80), Dict{Symbol, Any}(:PDE_block_width => 8, :snapshots => 3))
            straight, resumed, _ = killed_and_resumed(p, dir; kills = (15,))
            @test same_result(straight, resumed) && resumed.metadata[:restarts] == 1
            pd = merge(p, Dict{Symbol, Any}(:PDE_devices => 2))
            straight, resumed, _ = killed_and_resumed(pd, dir; kills = (15,))
            @test same_result(straight, resumed)
            # with a moving piece (a piston driven into the gas: the swept cloud, the pieces' times) and with a free body (its
            # record) on a split state
            for piece in ("Moving(Tagged(HalfSpace((T(1),), (T(1),)), 2), translating((-0.5,)))",
                          "free_body(Tagged(HalfSpace((T(1),), (T(1),)), 2); mass = 4, center = (1,))")
                pm = merge(bgk_wall_base(; Ns = 60, tmax = 0.1), Dict{Symbol, Any}(:PDE_block_width => 8, :PDE_devices => 2, :snapshots => 3,
                           :Grid_domain => :shape, :Grid_shape => "intersect(Tagged(Cuboid((T(0),), (T(1.5),)), 1), $piece)",
                           :Grid_mins => (0.0,), :Grid_maxs => (1.5,), :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0))))
                straight, resumed, attempts = killed_and_resumed(pm, dir; kills = (15,))
                @test all(isnothing, attempts)
                @test same_result(straight, resumed) && resumed.metadata[:restarts] == 1
                occursin("free_body", piece) ? (@test straight.metadata[:bodies] == resumed.metadata[:bodies]) :
                                               (@test length(straight.x[end]) < length(straight.x[1]))
            end
        end

        @testset "The file: complete, of this run, set aside when unreadable" begin
            p = merge(linear_1d_gauss(40; tmax = 0.2), UPWIND1, Dict{Symbol, Any}(:snapshots => 4))
            set_checkpointing!(dir; every = 1e-9)
            HC._INTERRUPT_AT_STEP[] = 10
            try
                @test run_sim(p) === nothing
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
            path = joinpath(dir, calculate_hash(p) * ".jld2")
            @test isfile(path) && !isfile(path * ".tmp")
            data = HC.JLD2.load(path)
            @test data["key"] == calculate_hash(p) && data["loop"].k_step == 9 && data["state"].N == 40
            slots = data["snapshot_slots"]                                                 # t = 0 and those reached by step 9
            @test length(slots) >= 2 && slots == collect(1:length(slots)) && data["loop"].snap_counter == length(slots) + 1
            @test issorted(data["ts"]) && data["ts"][end] <= data["loop"].t && length(data["xs"][1]) == 40
            @test data["hypercloud"] == string(pkgversion(HyperCloud))
            # another run's key: refused
            @test_throws ArgumentError HC._read_checkpoint(Checkpointing(path; key = "another run"))
            # unreadable: moved aside, the run starts from t = 0
            write(path, "not a JLD2 file")
            @test (@test_logs (:warn, r"not resumed") match_mode = :any HC._read_checkpoint(Checkpointing(path; key = calculate_hash(p)))) === nothing
            @test !isfile(path) && isfile(path * ".unreadable")
            rm(path * ".unreadable")
        end
    end
end
