# Group `units`: moving pieces and free bodies on a state split over host parts, split from sims_walls.jl (group
# `walls`) so that the two run in parallel. `BCD` and `bgk_wall_base` are in runtests.jl.

@testset "Walls" begin
    @testset "Moving pieces and free bodies on a state split over host parts (`:PDE_devices`): the block run to round-off" begin
        # every part sweeps its own copy of the cloud in lockstep (HyperCloudCore's `BlockDevices`): the swept cloud is that
        # of the block run, the states agree to round-off (the collision's moments and a body's load are summed over the
        # parts in part order), and so do a body's trajectory and statistics
        function split_vs_block(p; nds = (2,), tol = 1e-12)
            sim_b = run_bgk_simulation(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8)))
            @test sim_b !== nothing
            sim_b === nothing && return nothing
            body = haskey(sim_b.metadata, :bodies)
            for nd in nds
                sim_d = run_bgk_simulation(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8, :PDE_devices => nd)))
                @test sim_d !== nothing
                sim_d === nothing && continue
                @test sim_d.t == sim_b.t && length.(sim_d.x) == length.(sim_b.x) && sim_d.stats[:particle_count] == sim_b.stats[:particle_count]
                # (a body's ghosts follow its trajectory: within round-off of the block run's, bitwise for a prescribed piece)
                body || @test sim_d.x == sim_b.x
                @test maximum(maximum(norm(a - b) for (a, b) in zip(xd, xb)) for (xd, xb) in zip(sim_d.x, sim_b.x)) <= tol
                @test maximum(maximum(maximum(abs.(a - b)) for (a, b) in zip(ud, ub)) for (ud, ub) in zip(sim_d.u, sim_b.u)) <= tol
                if body
                    bd, bb = only(sim_d.metadata[:bodies]), only(sim_b.metadata[:bodies])
                    @test bd[:time] == bb[:time]
                    @test maximum(norm(a - b) for (a, b) in zip(bd[:center], bb[:center])) <= tol
                    @test maximum(norm(a - b) for (a, b) in zip(bd[:force], bb[:force])) <= tol
                    @test all(k -> !haskey(sim_b.stats, k) || isapprox(sim_d.stats[k], sim_b.stats[k]; atol = tol), HC.BODY_STATISTICS)
                end
            end
            return sim_b
        end
        # 1-D: a piston driven in (removals), pulled out (insertions), oscillating (both; the face at the gas temperature),
        # 4 blocks of 8 velocities
        I1, Z1 = SMatrix{1, 1, Float64, 1}(1.0), zero(SMatrix{1, 1, Float64, 1})
        osc(t) = RigidMotion(SVector(-0.03 * (1 - cos(2π * t / 0.1))), I1, SVector(-0.03 * (2π / 0.1) * sin(2π * t / 0.1)), Z1)
        for (motion, face) in ((translating((-0.5,)), diffuse_wall(1.0)), (translating((0.5,)), diffuse_wall(1.0)), (osc, diffuse_wall(:gas)))
            tube = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), motion))
            p = merge(bgk_wall_base(; Ns = 100, tau = 1e-3, tmax = 0.1), Dict{Symbol, Any}(:PDE_Nv => 32, :Grid_domain => :shape, :Grid_shape => tube,
                      :Grid_mins => (0.0,), :Grid_maxs => (1.5,), :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => face),
                      :Limiter_name => :VK, :Limiter_mode => :hard, :IC_uR => (0.8, 0.0, 2.0)))
            sim_b = split_vs_block(p)
            sim_b === nothing || motion === osc || @test length(sim_b.x[end]) != length(sim_b.x[1])
        end
        # 1-D: a free slab between two gases, the faces at the gas temperature
        cons(ρ, u, pr) = (ρ, ρ * u, pr / 2 + 0.5ρ * u^2)
        p = merge(bgk_wall_base(; Ns = 100, tau = 1e-3, tmax = 0.1), Dict{Symbol, Any}(:PDE_gamma => 3.0, :PDE_Nv => 32, :PDE_vmax => 8.0,
                  :Grid_domain => :shape, :Grid_shape => "Cuboid((T(0),), (T(2),)) - free_body(Tagged(Cuboid((T(0.9),), (T(1.1),)), 3); density = 1)",
                  :Grid_mins => (0.0,), :Grid_maxs => (2.0,), :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0), 3 => diffuse_wall(:gas)),
                  :IC_uL => cons(1.0, 0.0, 1.0), :IC_uR => cons(0.2, 0.0, 0.1), :IC_p0 => (1.0,), :Limiter_name => :VK, :Limiter_mode => :hard))
        sim_b = split_vs_block(p)
        sim_b === nothing || @test first(sim_b.stats[:body_x][end]) > 1.003
        # 2-D: the He–Ar mixture in a cavity with diffuse walls (32 blocks), a bar translating and one rotating, and a free ball
        # thrown sideways with its faces at the gas temperature
        lam = [19.96 1.153; 1.153 17.52]
        eqm = BGKMixture(Val(2), (1.0, 10.0), lam, (velocity_grid(:uniform, 8, 6.0), velocity_grid(:uniform, 8, 3.0)); epsilon = 1e-2)
        Um  = mixture_state(eqm, (1.0, 0.3), ((0.0, 0.0), (0.0, 0.0)), (1.2, 1.2))
        wall = diffuse_wall(1.2)
        pm = Dict{Symbol, Any}(
            :PDE_name => :bgk_mixture, :PDE_D => 2, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam, :PDE_epsilon => 1e-2,
            :PDE_Nv => (8, 8), :PDE_vmax => (6.0, 3.0),
            :sim_func_name => :run_bgk_simulation, :tmax => 0.1, :snapshots => 2,
            :Grid_domain => :shape, :Grid_periodic => false, :Grid_randomness_factor => (0.1, 0.1), :Grid_seed => 3, :Grid_mover => :none,
            :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (16, 16),
            :Grid_bc => BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => wall),
            :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 3.5,
            :IC_name => :riemann, :IC_uL => Tuple(Um), :IC_uR => Tuple(Um), :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 0.0),
            :Time_CFL => 0.3, :Time_stepper => :ARS222, :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov,
            :Limiter_name => :VK, :Limiter_mode => :hard, :MOOD_criterion => :none)
        for bar in (Moving(Tagged(Cuboid((0.2, 0.4), (0.4, 0.6)), 5), translating((1.0, 0.0))),
                    Moving(Tagged(Cuboid((0.3, 0.45), (0.7, 0.55)), 5), rotating(3.0; center = (0.5, 0.5))))
            split_vs_block(merge(pm, Dict{Symbol, Any}(:Grid_shape => Cuboid((0.0, 0.0), (1.0, 1.0)) - bar)))
        end
        sim_b = split_vs_block(merge(pm, Dict{Symbol, Any}(
            :Grid_shape => "Cuboid((T(0), T(0)), (T(1), T(1))) - free_body(Tagged(Ball((T(0.45), T(0.55)), T(0.2)), 5); density = 10, " *
                           "velocity = (1, 0), gravity = (0, -5), clearance = 0.05, contact = PointRepulsion(2e-4, 0.1; range = 0.1))",
            :Grid_bc => BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => diffuse_wall(:gas)))))
        sim_b === nothing || @test first(sim_b.stats[:body_x][end]) > 0.5 && first(sim_b.stats[:body_y][end]) < 0.55
    end
end
