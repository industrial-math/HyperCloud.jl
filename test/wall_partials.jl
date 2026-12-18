# The split reduction uses the global block index and the interior fit at the wall point.
function check_wall_partials(bk, Y, Yw, wall, op, tolerance)
    nb = length(Y)
    S = HyperCloudCore.wall_partial_type(op, bk)
    @test isbitstype(S) && !HyperCloudCore.wall_apply_reads_blocks(op, bk)
    partial(b) = HyperCloudCore.block_wall_partial(op, bk, Y[b], b, wall, Yw[b])
    @test (@inferred partial(1)) isa S
    @test (@allocated partial(1)) == 0
    finalize(s) = HyperCloudCore.block_wall_finalize(op, bk, s, wall)
    ref = HyperCloudCore.block_wall_reduce(op, bk, Y, 1, nb, 1, wall, Yw)
    @test typeof(ref) === HyperCloudCore.wall_reduction_type(op, bk)
    @test all(ref.ok) && all(isfinite, ref.rho_w) && all(>(0), ref.rho_w)
    αerr = 0.0
    ρerr = 0.0
    gerr = 0.0
    for parts in 1:nb
        s = zero(S)
        for r in HC._device_ranges(nb, parts)
            s += foldl(+, (partial(b) for b in r))
        end
        params = @inferred finalize(s)
        @test (@allocated finalize(s)) == 0
        @test params.ok == ref.ok
        αerr = max(αerr, maximum(norm(a - b, Inf) / norm(b, Inf) for (a, b) in zip(params.alpha, ref.alpha)))
        ρerr = max(ρerr, maximum(abs.(params.rho_w ./ ref.rho_w .- 1)))
        applied = [HyperCloudCore.block_wall_apply(op, bk, Y[b], b, params, wall, nothing, 1, nb, 1) for b in 1:nb]
        expected = [HyperCloudCore.block_wall_apply(op, bk, Y[b], b, ref, wall, Y, 1, nb, 1) for b in 1:nb]
        gerr = max(gerr, maximum(norm(a - b, Inf) for (a, b) in zip(applied, expected)) / maximum(x -> norm(x, Inf), expected))
    end
    @test max(αerr, ρerr, gerr) <= tolerance
    return (; alpha = αerr, density = ρerr, ghost = gerr)
end

function wall_test_blocks(bk, f, ::Val{W}, ::Type{T}) where {W, T}
    return [State{W, T}(ntuple(j -> f[(b - 1) * W + j], Val(W))) for b in 1:HyperCloudCore.num_blocks(bk)]
end

@testset "Fully diffuse wall partial sums" begin
    for T in (Float32, Float64)
        nodes, weights = velocity_grid(:uniform, 12, T(6), T)
        eq = BGKEquation(Val(2), nodes, weights, T(2), ConstantRelaxationTime(T(1e-2)))
        bk = BGKBlocks(eq, Val(16))
        f = first(equilibrium(eq, SVector{4, T}(1.2, 0.3, -0.2, 2.4)))
        nodes1, weights1 = velocity_grid(:uniform, 16, T(6), T)
        eq1 = BGKEquation(Val(1), nodes1, weights1, T(1.4), ConstantRelaxationTime(T(1e-2)))
        bk1 = BGKBlocks(eq1, Val(8))
        f1 = first(equilibrium(eq1, SVector{3, T}(1, 0.1, 2.5)))
        mix = BGKMixture(Val(1), (T(1), T(10)), T[19.96 1.153; 1.153 17.52],
            (velocity_grid(:uniform, 16, T(8), T), velocity_grid(:uniform, 12, T(4), T)); epsilon = T(1e-2), kappa = T(2e-2))
        mb = MixtureBlocks(mix, Val(8))
        U = mixture_state(mix, (T(1), T(0.3)), (T(0.5), T(-0.2)), (T(1), T(2)))
        fm = HC._cat(ntuple(s -> first(equilibrium(mix.species[s], SVector{3}(U[(3s - 2):(3s)]))), 2))

        wall2 = WallPoint(SVector{2, T}(0, 0), SVector{2, T}(0.6, 0.8), T(0.02), SVector{2, T}(0.1, -0.2))
        wall1 = WallPoint(SVector{1, T}(0), SVector{1, T}(1), T(0.02), SVector{1, T}(-0.3))
        for (blocks, distribution, width, wall, cold, slip) in (
            (bk, f, Val(16), wall2, T(0.4), (T(0.16), T(-0.12))),
            (bk1, f1, Val(8), wall1, T(0.12), nothing),
            (mb, fm, Val(8), wall1, T(0.35), nothing),
        )
            # Perturb the fit at the wall independently of the mirrored state, then scale it
            # to a dilute gas. The cold fit is close to the discrete velocity grid's limit.
            for (temperature, density, velocity) in ((T(1.2), one(T), slip), (:gas, one(T), slip),
                                                     (cold, T(1e-18), slip), (:gas, T(1e-18), slip))
                fd = distribution .* density
                Y = wall_test_blocks(blocks, fd, width, T)
                fw = fd .* (1 .+ T(0.03) .* cos.(T.(eachindex(distribution))))
                Yw = wall_test_blocks(blocks, fw, width, T)
                op = HyperCloudCore.kernel_tables(Array, DiffuseWall(temperature; velocity))
                if temperature === :gas
                    @test !HyperCloudCore.wall_apply_reads_blocks(op, blocks)
                    @test HyperCloudCore.wall_partial_type(op, blocks) === nothing
                else
                    check_wall_partials(blocks, Y, Yw, wall, op, 64 * eps(T))
                end
            end
        end
    end
end

@testset "Cold gas-temperature wall on split blocks" begin
    for T in (Float32, Float64)
        nodes, weights = velocity_grid(:uniform, 32, T(6), T)
        eq = BGKEquation(Val(1), nodes, weights, T(3), ConstantRelaxationTime(T(1e-2)))
        bk = HyperCloudCore.kernel_tables(Array, BGKBlocks(eq, Val(8)))
        wall = WallPoint(SVector{1, T}(0), SVector{1, T}(1), T(0.02), SVector{1, T}(0))
        op = HyperCloudCore.kernel_tables(Array, DiffuseWall(:gas))
        # Two equal parts regrouping the moments can change the fit decision for
        # this distribution. Feed the exact fitted rows to avoid interpolation
        # round-off moving the test away from the acceptance boundary.
        offset = T === Float32 ? 1.1231044f-5 : 1.1234698540647516e-5
        f = exp.(-(nodes .- T(0.04)).^2 ./ T(0.035)) .+ offset
        Y = wall_test_blocks(bk, f, Val(8), T)
        nb = length(Y)
        reduce_rows(rows) = HyperCloudCore.block_wall_reduce(op, bk, rows, 1, nb, 1, wall, rows)
        ref = reduce_rows(Y)

        parts = (Y[1:2], Y[3:4])
        S = HyperCloudCore.wall_partial_type(op, bk)
        split = if S === nothing
            reduce_rows(vcat(parts...))
        else
            a, b = ntuple(2) do i
                rows = parts[i]
                HyperCloudCore._sum_wall_partial(op, bk, rows, rows, 1, 2, 2(i - 1), 1, wall)
            end
            HyperCloudCore.block_wall_finalize(op, bk, a + b, wall)
        end
        ghosts(prm) = [HyperCloudCore.block_wall_apply(op, bk, Y[b], b, prm, wall, nothing, 1, nb, 1) for b in 1:nb]
        @test split.ok == ref.ok
        @test ghosts(split) == ghosts(ref)
        @test S === nothing
    end
end
