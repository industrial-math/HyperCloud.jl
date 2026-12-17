# A two-species wall reduction with several blocks per species and more than one launch chunk.
@testset "Shared wall mixture in standard and block form" begin
    mass = (1.0, 4.0)
    λ = [19.96 1.153; 1.153 17.52]
    vmax = (2.334414, 1.167207)
    grids = map(v -> velocity_grid(:gauss_hermite, 4, v), vmax)
    mix = BGKMixture(Val(2), mass, λ, grids; epsilon = 1e-2)
    left = mixture_state(mix, (1.0, 0.3), ((0.1, 0.0), (0.04, 0.0)), (1.0, 1.0))
    right = mixture_state(mix, (1.2, 0.2), ((0.05, 0.0), (0.09, 0.0)), (1.1, 0.9))
    bc = BCD(3 => diffuse_wall(1.0; conservative = true),
             4 => diffuse_wall(1.0; velocity = (0.06, 0.0), conservative = true))
    p = merge(bgk_wall_base(; tmax = 3 / 256), Dict{Symbol, Any}(
        :PDE_name => :bgk_mixture, :PDE_D => 2, :PDE_masses => mass, :PDE_lambda => λ, :PDE_epsilon => 1e-2,
        :PDE_Nv => 4, :PDE_vmax => vmax, :PDE_velocity_grid => :gauss_hermite,
        :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (6, 6), :Grid_periodic => (true, false),
        :Grid_randomness_factor => (0.1, 0.1), :Grid_bc => bc, :Grid_volumes => :mls, :Flux_name => :AlignedRusanov,
        :Flux_shared_wall_tags => (3, 4), :Scheme_order => 1, :Time_dt => 1 / 256,
        :IC_uL => Tuple(left), :IC_uR => Tuple(right), :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 0.0)))
    for key in (:PDE_tau, :PDE_gamma, :Time_CFL)
        delete!(p, key)
    end
    standard = run_bgk_simulation(p)
    block = run_bgk_simulation(merge(p, Dict(:PDE_block_width => 8, :PDE_blocks_per_launch => 3)))
    @test standard !== nothing && block !== nothing
    @test standard.stats[:k_step][1] == block.stats[:k_step][1] == 3
    @test block.x == standard.x && block.t == standard.t
    @test maximum(norm(u - v, Inf) for (a, b) in zip(block.u, standard.u) for (u, v) in zip(a, b)) <= 128eps(Float64)
end
