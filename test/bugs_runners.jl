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

@testset "Burgers rarefaction is invariant to the scale of its normal" begin
    geom = test_domain((-2.0,), (2.0,), false)
    eq = BurgersEquation{1, Float64}()
    for normal in (1.0, 1e-15)
        ic = Riemann(SVector(0.0), SVector(1.0), SVector(0.0), SVector(normal))
        exact = analytic_closure(eq, ic, geom)
        @test exact(SVector(0.5, 1.0)) == SVector(0.5)
    end
end

@testset "Namespace extraction supports UTF-8 prefixes and separators" begin
    params = Dict(Symbol("Grid→Ns") => (20,), Symbol("État→ρ") => 1.0, :Other => 42)
    @test extract_namespace(params, :Grid; separator = "→") == Dict(:Ns => (20,))
    @test extract_namespace(params, :État; separator = "→") == Dict(:ρ => 1.0)
end
