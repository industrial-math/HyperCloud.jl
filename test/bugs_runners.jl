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

@testset "A reused checkpoint handle starts with zero restarts" begin
    mktempdir() do dir
        ck = Checkpointing(joinpath(dir, "run.jld2"))
        xs, us, ts = [[SVector(0.0)]], [[SVector(1.0)]], [0.0]
        loop = (; t = 0.0, k_step = 0, restarts = 0)
        HC._write_checkpoint(ck, nothing, loop, xs, us, ts)
        @test HC._resume!(identity, ck, xs, us, ts) == loop
        @test HC.restarts(ck) == 1
        remove_checkpoint(ck)
        @test HC._resume!(identity, ck, xs, us, ts) === nothing
        @test HC.restarts(ck) == 0
    end
end

@testset "Subnormal relaxation time preserves a finite equilibrium" begin
    vels, edges = generate_relax_params(2.0, 1, 1)
    eq = BurgersEquation{1, Float32}()
    ctx = Dict{Symbol, Any}(:T => Float32, :D => 1, :M => 1, :Equation => eq)
    _, source = build_kinetic_system(Dict(:velocities => vels, :indices => edges, :epsilon => 1f-39), ctx)
    pg, _ = test_grid((0.0,), (1.0,), (20,); M = 2)
    equilibrium = SVector(0.625f0, 0.375f0)
    @test HyperCloud.evaluate_source(source, equilibrium, 1, pg, 0f0) == zero(equilibrium)
    @test HyperCloud.implicit_solve(source, SVector(0.5f0, 0.5f0), 0.005f0, 1, pg, 0f0) ≈ equilibrium
    @test HyperCloud.implicit_solve(source, equilibrium, 1f0, 1, pg, 0f0) == equilibrium
end

@testset "All runners log an invalid PDE name and return nothing" begin
    params = ParamDict(:PDE_name => missing)
    for run in (run_simulation, run_direct_simulation, run_kinetic_simulation, run_bgk_simulation)
        result = @test_logs (:error, r"Error during Direct Simulation") match_mode = :any run(params)
        @test result === nothing
    end
end

@testset "Euler pressure and wave speed stay finite at large Float32 scales" begin
    for D in 1:3
        eq = EulerEquation(Val(D), Float32)
        velocity = ntuple(d -> d == 1 ? 1f0 : 0f0, D)
        prim = SVector(1f20, velocity..., 1f20)
        cons = prim2cons(eq, prim)
        @test is_admissible(eq, cons)
        @test cons2prim(eq, cons) ≈ prim
        @test flux(eq, cons)[1][2] ≈ 2f20
        @test max_eigenvalue(eq, cons, 1, 1f0) ≈ sqrt(eq.gamma)
    end
end
