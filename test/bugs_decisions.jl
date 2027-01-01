@testset "BGK velocity nodes must be strictly increasing" begin
    weights = SVector(1.0, 1.0, 1.0, 1.0)
    rel = ConstantRelaxationTime(1.0)
    for nodes in (SVector(-1.0, 4.0, 0.0, 1.0), SVector(-1.0, 0.0, 0.0, 1.0))
        @test_throws ArgumentError("BGKEquation: nodes must be strictly increasing") BGKEquation(Val(1), nodes, weights, 3.0, rel)
    end
    for kind in (:uniform, :gauss_hermite)
        nodes, weights = velocity_grid(kind, 4, 6.0)
        eq = BGKEquation(Val(1), nodes, weights, 3.0, rel)
        @test max_eigenvalue(eq, ones(SVector{4, Float64}), 1, 0.2) == maximum(abs, nodes .- 0.2)
    end
end

@testset "BGK mixture collision constants match the number of species" begin
    ctx = Dict{Symbol, Any}(:T => Float64)
    conf = Dict{Symbol, Any}(:name => :bgk_mixture, :D => 1, :masses => (1.0, 2.0),
                            :epsilon => Inf, :Nv => 8, :vmax => 6.0)
    for rows in (((1.0, 2.0, 99.0), (2.0, 1.0, 99.0)), ((1.0, 2.0), (2.0, 1.0), (3.0, 4.0)),
                 ((1.0,), (2.0, 1.0)), ((1.0, 2.0),))
        @test_throws ArgumentError("BGK mixture: :lambda must have 2 rows of length 2 for 2 species") build_equation(merge(conf, Dict(:lambda => rows)), ctx)
    end
    eq = build_equation(merge(conf, Dict(:lambda => ((1.0, 2.0), (2.0, 1.0)))), ctx)
    @test eq.lambda == [1.0 2.0; 2.0 1.0]
end

@testset "Kinetic velocity sets reproduce the conserved state and flux" begin
    for T in (Float32, Float64)
        macro_eq = BurgersEquation{1, T}()
        ctx = Dict{Symbol, Any}(:T => T, :D => 1, :M => 1, :Equation => macro_eq)
        conf = Dict{Symbol, Any}(:indices => (1, 3), :epsilon => 1e-4)
        @test_throws "flux of component 1 in direction 1" build_kinetic_system(merge(conf, Dict(:velocities => ((2.0, -3.0),))), ctx)
        @test_throws "conserved moment of component 1" build_kinetic_system(merge(conf, Dict(:velocities => ((1.0, 1.0, -2.0),), :indices => (1, 4))), ctx)
        conf[:velocities] = ((2.0, -2.0),)
        @test_throws "flux of component 1 in direction 1" build_kinetic_system(merge(conf, Dict(:interior_factor => 2)), ctx)
        eq, st = build_kinetic_system(conf, ctx)
        u = SVector(one(T))
        F = flux(macro_eq, u)
        f = SVector(ntuple(k -> HC._kinetic_maxwellian(st, u, F, k), 2))
        @test st.km(f) == u
        @test st.km(only(flux(eq, f))) == only(F)
    end
    # Burgers has identical fluxes along both axes, so paired diagonal speeds can also reproduce them.
    ctx = Dict{Symbol, Any}(:T => Float64, :D => 2, :M => 1, :Equation => BurgersEquation{2, Float64}())
    conf = Dict{Symbol, Any}(:indices => (1, 3), :epsilon => 1e-4, :velocities => ((2.0, -2.0), (2.0, -2.0)),
                            :interior_factor => 0.5)
    _, st = build_kinetic_system(conf, ctx)
    @test st.km(SVector(0.625, 0.375)) == SVector(1.0)
end

@testset "Kinetic relaxation times are checked in the precision of the run" begin
    pg, _ = test_grid((0.0,), (1.0,), (10,))
    for T in (Float32, Float64)
        ctx = Dict{Symbol, Any}(:T => T, :D => 1, :M => 1, :Equation => BurgersEquation{1, T}())
        build(e) = build_kinetic_system(Dict{Symbol, Any}(:indices => (1, 3), :epsilon => e, :velocities => ((2.0, -2.0),)), ctx)[2]
        for e in (-1.0, -1e-50, -Inf, NaN, NaN32)
            @test_throws ArgumentError(":Kinetic_epsilon must be a relaxation time >= 0 (0: the stiff limit, Inf: no relaxation); got $e") build(e)
        end
        # a positive value that is zero in `T` would silently be the stiff limit
        tiny = T == Float32 ? 1e-50 : big"1e-400"
        @test_throws ArgumentError(":Kinetic_epsilon = $tiny is positive but underflows to zero in $T, which would be the stiff " *
                                   "limit; pass 0 for the stiff limit or a value representable in $T") build(tiny)
        @test build(1e-6).epsilon === T(1e-6) && build(nextfloat(zero(T))).epsilon === nextfloat(zero(T))
        f = SVector{2, T}(0.7, 0.1)
        M = SVector{2, T}(0.48, 0.32)          # the Maxwellian of u = 0.8 with these speeds
        # 0 (also -0.0) is the stiff limit: the implicit solve returns the Maxwellian
        for e in (0, 0.0, -0.0)
            st = build(e)
            @test st.epsilon === zero(T) && st.inv_epsilon === T(Inf)
            @test implicit_solve(st, f, 0.01, 1, pg, 0.0) ≈ M rtol = 4eps(T)
        end
        # Inf is the collisionless limit: no relaxation, and no NaN from the reciprocal 0
        st = build(Inf)
        @test st.epsilon === T(Inf) && iszero(st.inv_epsilon)
        @test iszero(evaluate_source(st, f, 1, pg, 0.0))
        @test implicit_solve(st, f, 0.01, 1, pg, 0.0) === f
        @test implicit_solve(st, f, 1e30, 1, pg, 0.0) === f
    end
end

@testset "The planar Burgers reference keeps the side of the plane of its initial condition" begin
    # A stationary oblique shock (uL = 1, uR = -1) is an exact solution: the reference equals the sharp initial
    # condition for every t, also at points on the plane and a few ulps off it (`dot` with its fused multiply-add
    # gave the left state to points the initial condition puts on the plane, i.e. on the right).
    for T in (Float32, Float64), D in (2, 3)
        n = D == 2 ? Space{D, T}(0.6, 0.8) : Space{D, T}(0.3, 0.5, 0.7)
        p0 = D == 2 ? Space{D, T}(0.31, 0.47) : Space{D, T}(0.31, 0.47, 0.13)
        ic = Riemann(State{1, T}(1), State{1, T}(-1), p0, n)
        exact = analytic_closure(BurgersEquation{D, T}(), ic, test_domain(ntuple(_ -> 0.0, D), ntuple(_ -> 1.0, D), true))
        on_plane = mismatches = 0
        for i in 1:200
            x = ntuple(d -> T(mod(0.6180339887 * i * d, 1)), D - 1)
            y = p0[D] - sum(ntuple(d -> (x[d] - p0[d]) * n[d], D - 1)) / n[D]
            for k in -3:3
                pos = Space{D, T}(x..., k < 0 ? prevfloat(y, -k) : nextfloat(y, k))
                on_plane += iszero(HC._plane_distance(ic, pos))
                mismatches += count(t -> exact(SVector{D + 1, T}(pos..., t)) != ic(pos), (zero(T), T(0.25), one(T)))
            end
        end
        @test on_plane > 0 && mismatches == 0
    end
end

@testset "The Euler examples get their own RK2MUSCL2_VK dictionaries" begin
    sod, piston, sod2 = euler_1d_sod(), euler_1d_piston(), euler_1d_sod()
    @test sod.methods[:RK2MUSCL2_VK] == piston.methods[:RK2MUSCL2_VK] == sod2.methods[:RK2MUSCL2_VK]
    sod.methods[:RK2MUSCL2_VK][:Limiter_mode] = :soft
    piston.methods[:RK2MUSCL2_VK][:Scheme_order] = 3
    @test sod2.methods[:RK2MUSCL2_VK][:Limiter_mode] == :hard && sod2.methods[:RK2MUSCL2_VK][:Scheme_order] == 2
    @test piston.methods[:RK2MUSCL2_VK][:Limiter_mode] == :hard && sod.methods[:RK2MUSCL2_VK][:Scheme_order] == 2
    @test euler_1d_piston().methods[:RK2MUSCL2_VK] == euler_1d_sod().methods[:RK2MUSCL2_VK] == sod2.methods[:RK2MUSCL2_VK]
end

@testset "Gas-temperature diffuse walls can transfer heat" begin
    nodes, weights = velocity_grid(:uniform, 40, 8.0)
    eq = BGKEquation(Val(1), nodes, weights, 5 / 3, ConstantRelaxationTime(1.0))
    left, ok1 = equilibrium(eq, SVector(0.5, 0.2, 0.64))
    right, ok2 = equilibrium(eq, SVector(0.5, -0.2, 0.64))
    @test ok1 && ok2
    f = left + right
    wall = WallPoint(SVector(0.0), SVector(1.0), 0.0, SVector(0.0))
    ghost = DiffuseWall(:gas)(eq, f, wall)
    nv = num_velocities(eq)
    mass, energy = sum(1:nv) do i
        (v,), w = velocity_node(eq, i)
        g = v > 0 ? f : ghost
        w * v * SVector(g[i], v^2 / 2 * g[i] + g[i + nv])
    end
    @test abs(mass) <= 8eps(Float64)
    @test energy ≈ 0.01736 atol = 1e-5

    @test DiffuseWall(1.0; accommodation = 0)(eq, left, wall) != SlipWall()(eq, left, wall)
end

@testset "Finite-grid BGK collision fits with a positive energy multiplier" begin
    for T in (Float32, Float64)
        nodes = SVector{3, T}(-1, 0, 1)
        eq = BGKEquation(Val(1), nodes, ones(SVector{3, T}), T(3), ConstantRelaxationTime(one(T)))
        f = SVector{3, T}(1, 0.25, 1)
        U = moments(eq, f)
        for gas in (eq, HyperCloudCore.kernel_tables(Array, eq))
            α, ok = equilibrium_parameters(gas, U)
            @test ok && α[end] > 0
            g, ok = equilibrium(gas, U)
            @test ok
            @test g ≈ f rtol = 16eps(T)
            @test SVector(ntuple(k -> equilibrium_component(gas, α, k), 3)) == g
            @test maximum(abs, moments(gas, evaluate_source(ExplicitBGKRelaxation(gas), f, 1, nothing, 0))) <= 32eps(T)
            bk = BGKBlocks(gas, Val(1))
            source = BGKBlockRelaxation(bk)
            prm = finalize_reduction(source, U, one(T), 1, nothing, zero(T))
            @test prm.ok && prm.alpha[end] > 0
            @test SVector(ntuple(b -> only(block_implicit_solve(source, SVector(f[b]), b, prm, one(T), 1, nothing, zero(T))), 3)) ≈ f
        end
    end

    nodes, weights = velocity_grid(:uniform, 16, 6.0)
    eq = BGKEquation(Val(1), nodes, weights, 3.0, ConstantRelaxationTime(1.0))
    U = SVector(1.0, 5.5, 5.5^2 / 2 + 0.5)
    α, ok = equilibrium_parameters(eq, U)
    @test ok && α[end] > 0
    @test moments(eq, first(equilibrium(eq, U))) ≈ U
    ic = Riemann(U, U, SVector(0.5), SVector(1.0))
    pg, _ = test_grid((0.0,), (1.0,), (8,); M = HC.get_M(eq))
    @test_logs (:warn, r"cannot represent the macroscopic state") set_initial_conditions!(pg, eq, ic)
    bk = BGKBlocks(eq, Val(8))
    pg, _ = test_grid((0.0,), (1.0,), (8,); M = 8)
    @test_logs (:warn, r"cannot represent the macroscopic state") set_initial_conditions!(BlockState(bk, pg), bk, pg, ic)

    @test_throws "has no discrete Maxwellian" HC._check_wall_op(DiffuseWall(20.0), eq, 1)
    @test first(equilibrium_parameters(eq, SVector(1.0, 0.0, 10.0)))[end] > 0
    @test first(HC._wall_parameters(eq, SVector(0.0), 20.0))[end] < 0
end

@testset "BGK Newton reports fit failures and callers use their fallbacks" begin
    nodes = SVector(-1.0, 0.0, 1.0)
    cold = BGKEquation(Val(1), nodes, ones(SVector{3, Float64}), 1.4, ConstantRelaxationTime(1.0))
    θ = 1e-4
    f = SVector(0.0, 1.0, 0.0, 0.0, 2θ, 0.0)
    U = moments(cold, f)
    g, ok = equilibrium(cold, U)
    α, params_ok = equilibrium_parameters(cold, U)
    @test !ok && !params_ok
    @test g == SVector(ntuple(k -> equilibrium_component(cold, α, k), 6))
    @test abs(moments(cold, g)[1] - U[1]) > 1

    @test evaluate_source(ExplicitBGKRelaxation(cold), f, 1, nothing, 0.0) == zero(f)
    @test implicit_solve(BGKRelaxation(cold), f, 0.1, 1, nothing, 0.0) == f
    bk = BGKBlocks(cold, Val(2))
    source = BGKBlockRelaxation(bk)
    prm = finalize_reduction(source, U, 0.1, 1, nothing, 0.0)
    b = SVector(f[1], f[2])
    @test !prm.ok
    @test block_source(source, b, 1, prm, 1, nothing, 0.0) == zero(b)
    @test block_implicit_solve(source, b, 1, prm, 0.1, 1, nothing, 0.0) == b

    pg, _ = test_grid((0.0,), (1.0,), (8,); M = HC.get_M(cold))
    ic = Riemann(U, U, SVector(0.5), SVector(1.0))
    @test_logs (:warn, r"cannot represent the macroscopic state") set_initial_conditions!(pg, cold, ic)
    @test pg.rhos[1] == g

    wall = WallPoint(SVector(0.0), SVector(1.0), 0.0, SVector(0.0))
    gas_wall = DiffuseWall(:gas)
    @test gas_wall(cold, f, wall) == f
    blocks = [SVector(f[k], f[k + 1]) for k in 1:2:6]
    prm_wall = HyperCloudCore.block_wall_reduce(gas_wall, bk, blocks, 1, 3, 1, wall, blocks)
    @test !only(prm_wall.ok)
    @test HyperCloudCore.block_wall_apply(gas_wall, bk, b, 1, prm_wall, wall, blocks, 1, 3, 1) == b
    face = HyperCloudCore.wall_face(DiffuseWall(:gas; conservative = true), cold)
    local_face = HyperCloudCore.wall_local_face(face, cold, f, wall.velocity)
    @test HyperCloudCore.wall_emission(face, cold, local_face) == zero(f)

    for T in (Float32, Float64)
        two = SVector{2, T}(-1, 1)
        eq = BGKEquation(Val(1), two, ones(SVector{2, T}), T(3), ConstantRelaxationTime(one(T)))
        f2 = SVector{2, T}(0.75, 0.25)
        @test !last(equilibrium(eq, moments(eq, f2)))
        @test evaluate_source(ExplicitBGKRelaxation(eq), f2, 1, nothing, zero(T)) == zero(f2)
    end
end

@testset "Factored block fit accepts a positive multiplier and falls back on a failed cold fit" begin
    for T in (Float32, Float64), D in (2, 3)
        nodes = SVector{3, T}(-1, 0, 1)
        eq = BGKEquation(Val(D), nodes, ones(SVector{3, T}), T(D + 2) / T(D), ConstantRelaxationTime(one(T)))
        α0 = SVector{D + 2, T}(-1, ntuple(_ -> T(0.1), D)..., T(0.4))
        f = SVector(ntuple(k -> equilibrium_component(eq, α0, k), HC.get_M(eq)))
        U = moments(eq, f)
        gas = HyperCloudCore.kernel_tables(Array, eq)
        αf, residual, physical = HC._fit_equilibrium(HC._tensor_newton_eq(gas), U, Val(true), HC._TensorEquilibrium(gas.center))
        @test physical && HC._moment_fit_ok(residual) && αf[end] > 0
        prm = HyperCloudCore.finalize_reduction(BGKBlockRelaxation(BGKBlocks(gas, Val(1))), U, one(T), 1, nothing, zero(T))
        α, ok = equilibrium_parameters(gas, U)
        @test prm.ok && ok
        @test prm.alpha ≈ α rtol = 64eps(T)

        cold = HyperCloudCore.kernel_tables(Array, BGKEquation(Val(D), nodes, ones(SVector{3, T}), T(1.4), ConstantRelaxationTime(one(T))))
        Uc = SVector{D + 2, T}(1, ntuple(_ -> zero(T), D)..., T(1e-4))
        prm = HyperCloudCore.finalize_reduction(BGKBlockRelaxation(BGKBlocks(cold, Val(1))), Uc, one(T), 1, nothing, zero(T))
        α, ok = equilibrium_parameters(cold, Uc)
        @test !prm.ok && !ok
        @test prm.alpha == α
    end
end

@testset "Factored block collision fit is accepted on the emitted moments" begin
    # Review of T-20261211-13: on a cold, drifting state of a shifted Gauss–Hermite grid the factored sums met 64 eps
    # while the Maxwellian the collision emits (in basis order) missed mass, momentum and energy by up to ~290 eps; the
    # full fit refuses that state, and so must the block collision. For the deterministic sample below, check that
    # accepted fits pass the full quadrature test and every refusal also fails the full iteration.
    for (T, U) in ((Float32, SVector(0.34987137f0, 1.2009614f0, 1.4194002f0, 5.000907f0)),
                   (Float64, SVector(0.34987137326691103, 1.2009625554960757, 1.4194008569340784, 5.000906901873068)))
        nodes, weights = velocity_grid(:gauss_hermite, 12, 5, T)
        gas = HyperCloudCore.kernel_tables(Array, BGKEquation(Val(2), nodes, weights, T(1.4), ConstantRelaxationTime(zero(T));
                                                              center = (2, -0.75)))
        src = BGKBlockRelaxation(BGKBlocks(gas, Val(8)))
        prm = HyperCloudCore.finalize_reduction(src, U, one(T), 1, nothing, zero(T))
        @test !last(equilibrium_parameters(gas, U))
        @test !prm.ok
        f = SVector{8, T}(ntuple(j -> T(j), 8))
        @test HyperCloudCore.block_implicit_solve(src, f, 1, prm, one(T), 1, nothing, zero(T)) == f
    end
    unit(k, j) = mod(k * sqrt((2.0, 3.0, 5.0, 7.0, 11.0, 13.0)[j]), 1.0)   # a fixed equidistributed sample in [0, 1)
    for (T, D, Nv, center) in ((Float32, 2, 12, (2, -0.75)), (Float64, 2, 12, (2, -0.75)), (Float32, 3, 6, (3, -0.75, 1)))
        nodes, weights = velocity_grid(:gauss_hermite, Nv, 5, T)
        gas = HyperCloudCore.kernel_tables(Array, BGKEquation(Val(D), nodes, weights, T(1.4), ConstantRelaxationTime(one(T)); center))
        full = HC._newton_eq(gas)
        accepted = 0
        for k in 1:300
            θ = T(10.0^(-2.2 + 3.0 * unit(k, 1)))
            u = gas.center + SVector{D, T}(ntuple(d -> T((2 * unit(k, d + 2) - 1) * 0.97 * maximum(nodes)), D))
            ρ = T(10.0^(-1.5 + 3 * unit(k, 2)))
            U = SVector{D + 2, T}(ρ, (ρ * u)..., ρ * (sum(abs2, u) + (T(D) + gas.K) * θ) / 2)
            α, ok = HC._block_equilibrium_parameters(gas, U)
            okm = last(equilibrium_parameters(gas, U))
            okm && @test ok
            if ok
                accepted += 1
                ρ_, u_, θ_ = HC._primitives(full, U)
                r = HC._scaled_residual(HC._equilibrium_moments(full, α) - U, HC._residual_scale(full, U, ρ_, u_, θ_))
                @test r <= 64eps(T)
            end
        end
        @test accepted > 50
    end
end

@testset "Block BGK collision keeps the mass to a few eps in both precisions (Float32 is not a mass leak)" begin
    # Follow-up of a Float32 vessel run that lost 3.4e-5 of its mass in the implicit collision: the same run in Float64
    # lost 6.2e-14. Both are about 280 eps of their precision, and one collision changes the mass by at most a few eps in
    # both (measured ≤ 5.3 eps in Float32, ≤ 15 eps in Float64 on the 12³ grid), so the Float32 drift is the accumulated
    # round-off of the fit and the relaxation, not a bug. A fit that stopped early (Newton tolerance 4096 eps) gave up to
    # 620 eps on the shifted grid below. λ = 1000 relaxes far-from-equilibrium states (half of each of two Maxwellians)
    # nearly onto the Maxwellian.
    for T in (Float32, Float64), (D, Nv, γ, grid, c) in ((1, 16, 1.4, :uniform, 0), (2, 16, 1.4, :uniform, 0),
                                                       (3, 12, 5 / 3, :uniform, 0), (2, 12, 1.4, :gauss_hermite, 0.5))
        nodes, w = velocity_grid(grid, Nv, grid === :uniform ? 5.0 : 3, T)
        host = BGKEquation(Val(D), nodes, w, T(γ), ConstantRelaxationTime(T(0.05)); center = ntuple(d -> c * (-1)^d, D))
        bk = BGKBlocks(HyperCloudCore.kernel_tables(Array, host), Val(8))
        st = BGKBlockRelaxation(bk)
        NV, NB = Nv^D, HC.get_M(host) ÷ 8
        mass(f) = sum(Float64(velocity_node(host, k)[2]) * Float64(f[k]) for k in 1:NV)
        state(ρ, u, θ) = SVector{D + 2, T}(ρ, (ρ .* u)..., ρ * sum(abs2, u) / 2 + ρ * θ * (D + host.K) / 2)
        worst = 0.0
        for s in 0:0.125:1
            fa = first(equilibrium(host, state(T(1 + 0.3s), ntuple(d -> T(0.2s * d), D), one(T))))
            fb = first(equilibrium(host, state(T(0.5), ntuple(d -> T(-0.1d), D), T(0.8 + 0.2s))))
            f = (fa + fb) / 2
            blocks = [SVector{8, T}(ntuple(j -> f[(b - 1) * 8 + j], 8)) for b in 1:NB]
            U = sum(block_moments(bk, blocks[b], b) for b in 1:NB)
            prm = HyperCloudCore.finalize_reduction(st, U, T(50), 1, nothing, zero(T))
            @test prm.ok
            g = reduce(vcat, [collect(HyperCloudCore.block_implicit_solve(st, blocks[b], b, prm, T(50), 1, nothing, zero(T))) for b in 1:NB])
            worst = max(worst, abs(mass(g) / mass(f) - 1) / eps(T))
        end
        @test worst <= 32
    end
end
