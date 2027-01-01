@testset "Shared walls and conservative plain weights" begin
    lid_speed = 0.1
    rest = (1.0, 0.0, 0.0, 1.0)
    walls = BCD(3 => diffuse_wall(1.0; conservative = true),
                4 => diffuse_wall(1.0; velocity = (lid_speed, 0.0), conservative = true))
    params = merge(bgk_wall_base(; tmax = 15.0), Dict{Symbol, Any}(
        :PDE_D => 2, :PDE_gamma => 2.0, :PDE_Nv => 8, :PDE_vmax => 4.1445,
        :PDE_velocity_grid => :gauss_hermite,
        :Grid_mins => (0.0, 0.0), :Grid_maxs => (0.5, 1.0), :Grid_Ns => (8, 16),
        :Grid_periodic => (true, false), :Grid_bc => walls, :Grid_volumes => :mls,
        :Grid_randomness_factor => (0.2, 0.2), :Grid_seed => 42,
        :Flux_name => :AlignedRusanov, :Scheme_streamed => true,
        :IC_uL => rest, :IC_uR => rest, :IC_p0 => (0.125, 0.5), :IC_n => (1.0, 0.0),
        :Time_CFL => 2.5, :snapshot_fields => (:volumes,)))
    shared = :Flux_shared_wall_tags => (3, 4)
    projected = :Scheme_conservative_plain_weights => true
    selected = merge(params, Dict(shared, projected))
    @test calculate_hash(params) != calculate_hash(merge(params, Dict(shared)))
    @test calculate_hash(params) != calculate_hash(merge(params, Dict(projected)))

    @testset "Invalid parameters name the incompatible setting" begin
        normal_lid = merge(walls, BCD(4 => diffuse_wall(1.0; velocity = (lid_speed, 0.01), conservative = true)))
        for (changes, message) in (
            ((:Flux_shared_wall_tags => [3, 4],), ":Flux_shared_wall_tags must be a tuple"),
            ((:Flux_shared_wall_tags => (3, 3),), "distinct positive integer face tags"),
            ((:Flux_shared_wall_tags => (1,),), "belongs to a periodic or open axis"),
            ((:Flux_shared_wall_tags => (5,),), "outside the Cuboid's range"),
            ((:Grid_bc => normal_lid,), "velocity of diffuse wall tag 4 must be tangential"),
            ((:Scheme_name => :Central,), ":Flux_shared_wall_tags requires :Scheme_name => :MUSCL"),
            ((:Scheme_conservative_plain_weights => 1,), ":Scheme_conservative_plain_weights must be a Bool"),
            ((:Flux_shared_wall_tags => (), :Scheme_name => :Central), ":Scheme_conservative_plain_weights requires :Scheme_name => :MUSCL"),
            ((:Scheme_order => 3,), ":Scheme_conservative_plain_weights requires MUSCL1 or MUSCL2"),
            ((:Scheme_streamed => false,), ":Scheme_conservative_plain_weights requires :Scheme_streamed => true"),
            ((:Grid_mover => :lagrangian,), ":Scheme_conservative_plain_weights requires a static grid"),
            ((:Adapt_enabled => true,), ":Scheme_conservative_plain_weights requires particle adaptivity to be disabled"),
            ((:Scheme_order => 1, :Scheme_moment_correction => true), "cannot be combined with first-order :Scheme_moment_correction"),
        )
            # (Warn and Error together: a refused run gives no wall-closure warning before its error)
            logger = Test.TestLogger(min_level = Base.CoreLogging.Warn)
            rejected = Base.CoreLogging.with_logger(logger) do
                run_bgk_simulation(merge(selected, Dict(changes)))
            end
            @test rejected === nothing
            @test only(logger.logs).level == Base.CoreLogging.Error
            err, _ = only(logger.logs).kwargs[:exception]
            @test err isa ArgumentError && occursin(message, sprint(showerror, err))
        end
    end

    function lid_ratio(sim)
        near_lid = findall(x -> x[2] > 1 - 1 / params[:Grid_Ns][2], sim.x[end])
        return sum(i -> sim.u[end][i][2] / sim.u[end][i][1], near_lid) / (length(near_lid) * lid_speed)
    end
    mass(sim, k) = dot(first.(sim.stats[:volumes][k]), first.(sim.u[k]))
    # (the pair closure without plain weights on this jittered cloud: +2.2e-3 of the mass by t = 15, above the runner's 1e-3)
    off = @test_logs (:warn, r"use the pair closure.*Tag 4 has a tangential wall velocity") (:warn, r"^Mass drift over the run .* above 1e-3 in a closed domain") min_level = Base.CoreLogging.Warn run_bgk_simulation(params)
    on = run_bgk_simulation(selected)
    @test off !== nothing && on !== nothing
    if off !== nothing && on !== nothing
        @test off.t[end] == on.t[end] == params[:tmax]
        @test lid_ratio(off) ≈ 0.70 atol = 0.04
        @test lid_ratio(on) > 0.95
        @test abs(mass(on, lastindex(on.t)) / mass(on, 1) - 1) < 1e-9
    end
end
