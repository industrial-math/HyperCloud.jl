@testset "High-energy BGK equilibrium without Chu reduction" begin
    for T in (Float32, Float64)
        nodes = SVector{3, T}(-1, 0, 1)
        eq = BGKEquation(Val(1), nodes, ones(SVector{3, T}), T(3), ConstantRelaxationTime(one(T)))
        # The exact exponential equilibrium has alpha_E > 0 on this finite grid.
        f = SVector{3, T}(1, 0.25, 1)
        U = moments(eq, f)
        for gas in (eq, HyperCloudCore.kernel_tables(Array, eq))
            a, ok = equilibrium_parameters(gas, U)
            @test ok && a[end] > 0
            g, ok = equilibrium(gas, U)
            @test ok
            @test g ≈ f rtol = 16eps(T)
            @test SVector(ntuple(k -> equilibrium_component(gas, a, k), 3)) == g
            @test maximum(abs, moments(gas, evaluate_source(ExplicitBGKRelaxation(gas), f, 1, nothing, 0))) <= 32eps(T)
        end
        bk = HyperCloudCore.kernel_tables(Array, BGKBlocks(eq, Val(1)))
        wall = WallPoint(SVector(zero(T)), SVector(one(T)), zero(T), SVector(zero(T)))
        wd = HyperCloudCore.kernel_tables(Array, DiffuseWall(2U[3] / U[1]))
        blocks = [SVector(x) for x in f]
        prm = HyperCloudCore.block_wall_reduce(wd, bk, blocks, 1, 3, 1, wall, blocks)
        @test HyperCloudCore.block_wall_apply(wd, bk, blocks[1], 1, prm, wall, blocks, 1, 3, 1) ≈ blocks[1] rtol = 16eps(T)
    end
end
