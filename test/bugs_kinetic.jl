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

# Pair the incident distribution with the outgoing part of the ghost at the wall.
function kinetic_wall_flux(eq, incident, ghost, wall)
    return sum(1:num_velocities(eq)) do k
        v, w = velocity_node(eq, k)
        c = dot(v - wall.velocity, wall.normal)
        w * c * (c > 0 ? incident[k] : ghost[k])
    end
end

@testset "Specular reflection at a nearly axis-aligned wall" begin
    for T in (Float32, Float64)
        nodes, weights = velocity_grid(:uniform, 7, 4, T)
        eq = BGKEquation(Val(2), nodes, weights, 5 / 3, ConstantRelaxationTime(one(T)))
        n = normalize(SVector{2, T}(1, 0.001))
        wall = WallPoint(zero(n), n, zero(T), zero(n))
        f, ok = equilibrium(eq, SVector{4, T}(1, 0.3, 0.4, 1.625))
        @test ok
        op = SlipWall()
        ghost = op(eq, f, wall)
        @test abs(kinetic_wall_flux(eq, f, ghost, wall)) <= 16eps(T)
        # With seven nodes per direction some blocks straddle the f/h boundary.
        Y = [SVector(f[k], f[k + 1]) for k in 1:2:length(f)]
        bk = HyperCloudCore.kernel_tables(Array, BGKBlocks(eq, Val(2)))
        prm = HyperCloudCore.block_wall_reduce(op, bk, Y, 1, length(Y), 1, wall)
        @test !prm.flip
        g = vcat((HyperCloudCore.block_wall_apply(op, bk, Y[b], b, prm, wall, Y, 1, length(Y), 1)
                  for b in eachindex(Y))...)
        @test g ≈ ghost rtol = 32eps(T)
        @test abs(kinetic_wall_flux(eq, f, g, wall)) <= 16eps(T)
    end
end

@testset "Mixture collision skips a pair target beyond its velocity grid" begin
    grids = (velocity_grid(:uniform, 16, 5), (SVector(-0.2, 0.0, 0.2), SVector(0.2, 0.2, 0.2)))
    eq = BGKMixture(Val(1), (1, 5), [0 1; 1 0], grids; epsilon = Inf)
    U = mixture_state(eq, (1, 1), (2.0, 0.0), (0.5, 0.1))
    f = vcat(first(equilibrium(eq.species[1], U[SVector(1, 2, 3)])),
             first(equilibrium(eq.species[2], U[SVector(4, 5, 6)])))
    @test moments(eq, f) ≈ U atol = 2e-14
    @test iszero(evaluate_source(ExplicitMixtureRelaxation(eq), f, 1, nothing, 0))
    @test implicit_solve(MixtureRelaxation(eq), f, 0.01, 1, nothing, 0) == f
    bk = HyperCloudCore.kernel_tables(Array, MixtureBlocks(eq, Val(2)))
    Y = [SVector(f[k], f[k + 1]) for k in 1:2:length(f)]
    moms = block_moments(bk, Y, 1, length(Y), 1)
    expl, impl = ExplicitMixtureBlockRelaxation(bk), MixtureBlockRelaxation(bk)
    pe = HyperCloudCore.finalize_reduction(expl, moms, 0.0, 1, nothing, 0)
    pi = HyperCloudCore.finalize_reduction(impl, moms, 0.01, 1, nothing, 0)
    for (b, Fb) in enumerate(Y)
        @test iszero(HyperCloudCore.block_source(expl, Fb, b, pe, 1, nothing, 0))
        @test HyperCloudCore.block_implicit_solve(impl, Fb, b, pi, 0.01, 1, nothing, 0) == Fb
    end
end
