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
        @test iszero(HyperCloud._axis_of(n))
        ghost = op(eq, f, wall)
        @test abs(kinetic_wall_flux(eq, f, ghost, wall)) <= 16eps(T)
        # With seven nodes per direction some blocks straddle the f/h boundary.
        Y = [SVector(f[k], f[k + 1]) for k in 1:2:length(f)]
        bk = HyperCloudCore.kernel_tables(Array, BGKBlocks(eq, Val(2)))
        partial = HyperCloudCore.kernel_tables(Array, DiffuseWall(one(T); accommodation = T(0.5)))
        prm = HyperCloudCore.block_wall_reduce(op, bk, Y, 1, length(Y), 1, wall)
        @test !prm.flip
        @test !HyperCloudCore.block_wall_reduce(partial, bk, Y, 1, length(Y), 1, wall, Y).spec[1].flip
        g = vcat((HyperCloudCore.block_wall_apply(op, bk, Y[b], b, prm, wall, Y, 1, length(Y), 1)
                  for b in eachindex(Y))...)
        @test g ≈ ghost rtol = 32eps(T)
        @test abs(kinetic_wall_flux(eq, f, g, wall)) <= 16eps(T)

        axis = SVector{2, T}(0, -1)
        axis_wall = WallPoint(zero(axis), axis, zero(T), zero(axis))
        axis_ghost = op(eq, f, axis_wall)
        box = Rotated(Cuboid((zero(T), zero(T)), (one(T), one(T))), T(π / 2))
        rotated = boundary_normal(box, SVector{2, T}(-0.5, 0))
        # Cover the reviewer's 4e-11 normal and the fallback's larger error scale in Float32.
        fallback = normalize(SVector{2, T}(cbrt(eps(T))^2, -1))
        for near_axis in (rotated, SVector{2, T}(4e-11, -1), fallback)
            near_wall = WallPoint(zero(axis), near_axis, zero(T), zero(axis))
            @test HyperCloud._axis_of(near_axis) == 2
            @test op(eq, f, near_wall) == axis_ghost
            @test op(bk.eq, f, near_wall) == axis_ghost
            prm = HyperCloudCore.block_wall_reduce(op, bk, Y, 1, length(Y), 1, near_wall)
            @test prm.flip
            @test HyperCloudCore.block_wall_reduce(partial, bk, Y, 1, length(Y), 1, near_wall, Y).spec[1].flip
            g = vcat((HyperCloudCore.block_wall_apply(op, bk, Y[b], b, prm, near_wall, Y, 1, length(Y), 1)
                      for b in eachindex(Y))...)
            @test g == axis_ghost
            @test abs(kinetic_wall_flux(eq, f, g, near_wall)) <= abs(near_axis[1]) + 16eps(T)
        end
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
