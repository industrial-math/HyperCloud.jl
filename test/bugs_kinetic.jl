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

@testset "Float32 monatomic gamma in three resolved dimensions" begin
    nodes, weights = velocity_grid(:uniform, 4, 3, Float32)
    gamma = Float32(5 / 3)
    eq = BGKEquation(Val(3), nodes, weights, gamma, ConstantRelaxationTime(1f0))
    @test iszero(eq.K)
    @test num_blocks(BGKBlocks(eq, Val(8))) == 8
    polyatomic = BGKEquation(Val(3), nodes, weights, prevfloat(gamma), ConstantRelaxationTime(1f0))
    @test num_blocks(BGKBlocks(polyatomic, Val(8))) == 16
end

struct DensityRelaxationForTest <: RelaxationTimeModel end
HyperCloud.relaxation_time(::DensityRelaxationForTest, ρ, θ) = inv(Float64(ρ))

@testset "Custom BGK relaxation model" begin
    for T in (Float32, Float64)
        nodes, weights = velocity_grid(:uniform, 8, 5, T)
        eq = BGKEquation(Val(1), nodes, weights, 1.4, DensityRelaxationForTest())
        U = SVector{3, T}(2, 0, 5)
        @test relaxation_time(eq, U) === T(0.5)
        gas = HyperCloudCore.kernel_tables(Array, eq)
        @test relaxation_time(gas, U) === T(0.5)
    end
end

@testset "Gauss–Hermite quadrature supports specular walls" begin
    nodes, weights = velocity_grid(:gauss_hermite, 9, 6)
    @test nodes == -reverse(nodes)
    @test weights == reverse(weights)
    eq = BGKEquation(Val(1), nodes, weights, 1.4, ConstantRelaxationTime(1.0))
    @test HyperCloud._check_wall_op(SlipWall(), eq, 1) === nothing
end
