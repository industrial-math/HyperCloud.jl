@testset "The last fixed step reaches tmax exactly" begin
    for (T, dt, steps) in ((Float32, 0.02f0, 50), (Float64, 0.1, 10))
        params = merge(linear_1d_gauss(20; tmax = 1.0), UPWIND1,
                       Dict{Symbol, Any}(:T => T, :PDE_velocities => ((0.1,),), :Weight_range => 2.5,
                                         :Time_dt => dt, :snapshots => 10))
        delete!(params, :Time_CFL)
        data = run_simulation(params)
        @test data !== nothing
        @test length(data.t) == 11
        @test data.t[end] === one(T)
        @test data.metadata[:t_final] == 1.0
        @test data.metadata[:steps] == steps
    end
end
