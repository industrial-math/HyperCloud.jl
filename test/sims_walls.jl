# Group `walls`: the wall operators for MirrorBC (SlipWall for Euler and BGK, DiffuseWall for BGK) on static and
# moving boundaries, against exact Rankine–Hugoniot states and the kinetic flux balance. The conservative diffuse walls
# are the group `walls-conservative` (walls_conservative.jl); `BCD`, `bgk_wall_base` and `mass_change` are in runtests.jl.

euler_wall_base(; Ns = 200, tmax = 0.3) = Dict{Symbol, Any}(
    :PDE_name => :euler, :PDE_D => 1, :PDE_gamma => 1.4,
    :sim_func_name => :run_direct_simulation, :tmax => tmax, :snapshots => 1,
    :Grid_Ns => (Ns,), :Grid_periodic => false, :Grid_randomness_factor => (0.0,), :Grid_seed => 1, :Grid_mover => :none,
    :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
    :Time_CFL => 0.2, :Time_stepper => :RK3,
    :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov, :Limiter_name => :VK, :Limiter_mode => :hard,
    :MOOD_criterion => :none)

# Net mass flux through a wall (normal n into the wall, velocity w) of a BGK ghost state g for the mirrored interior
# state f: the incident half (c > 0) from f, the emitted half from g. Zero for a wall that holds the gas.
function wall_mass_flux(eq, f, g, n, w)
    Φ = 0.0
    for k in 1:HyperCloud.num_velocities(eq)
        v, wk = velocity_node(eq, k)
        c = sum((v - w) .* n)
        Φ += wk * c * (c > 0 ? f[k] : g[k])
    end
    return Φ
end

# Mean of (ρ, u, p) over the particles with x in (lo, hi)
function plateau(sim, lo, hi)
    xs, us = [x[1] for x in sim.x[end]], sim.u[end]
    idx = [i for i in eachindex(xs) if lo < xs[i] < hi]
    @test length(idx) >= 10
    ρ = sum(us[i][1] for i in idx) / length(idx)
    u = sum(us[i][2] / us[i][1] for i in idx) / length(idx)
    p = sum(0.4 * (us[i][3] - 0.5 * us[i][2]^2 / us[i][1]) for i in idx) / length(idx)
    return ρ, u, p
end

@testset "Walls" begin
    @testset "Operators" begin
        eq = EulerEquation(Val(2), Float64)
        wall = WallPoint(SVector(0.0, 0.0), SVector(0.0, 1.0), 0.1, SVector(0.0, 0.0))
        U = prim2cons(eq, State{4, Float64}(2.0, 0.3, -0.4, 1.5))
        V = cons2prim(eq, SlipWall()(eq, U, wall))
        @test V ≈ State{4, Float64}(2.0, 0.3, 0.4, 1.5)                        # the normal velocity flips, the rest stays
        moving = WallPoint(SVector(0.0, 0.0), SVector(0.0, 1.0), 0.1, SVector(0.0, 0.2))
        V = cons2prim(eq, SlipWall()(eq, U, moving))
        @test V ≈ State{4, Float64}(2.0, 0.3, 0.8, 1.5)                        # relative to the wall: -0.4 - 0.2 -> +0.6, plus 0.2
        accel = WallPoint(SVector(0.0, 0.0), SVector(0.0, 1.0), 0.1, SVector(0.0, 0.2), SVector(0.5, -1.0))
        V = cons2prim(eq, SlipWall()(eq, U, accel))
        p2 = 1.5 * exp(2 * 0.1 * 2.0 * 1.0 / 1.5)                                # p' = p exp(-2 d ρ n⋅a / p), n⋅a = -1
        ρ2 = 2.0 * (p2 / 1.5)^(1 / 1.4)                                          # isentropic
        @test V[4] ≈ p2 && V[1] ≈ ρ2 && V[3] ≈ 0.8                               # normal velocity as before
        @test V[2] ≈ 0.3                                                         # a flat wall: the tangential speed stays
        # a disc spinning about its centre (ω = 2, r = 0.15) in a gas at rest: acceleration, spin and curvature cancel,
        # the ghost is the gas at rest (the acceleration alone stirred it)
        ω, r = 2.0, 0.15
        Ω = SMatrix{2, 2}(0.0, ω, -ω, 0.0)
        xw, nw = SVector(r, 0.0), SVector(-1.0, 0.0)                              # outward of the gas: into the disc
        spin = WallPoint{2, Float64, 4}(xw, nw, 0.02, Ω * xw, Ω * Ω * xw, Ω, -(I - SVector(1.0, 0.0) * SVector(1.0, 0.0)') / r)
        rest = prim2cons(eq, State{4, Float64}(1.0, 0.0, 0.0, 1.0))
        @test SlipWall()(eq, rest, spin) ≈ rest atol = 1e-14
        # ... also when round-off leaves a pressure term (the curvature correction acts on the lab-frame velocity,
        # irrotational here, not on the velocity relative to the spinning wall)
        spin2 = WallPoint{2, Float64, 4}(xw, nw, 0.02, Ω * xw, Ω * Ω * xw * (1 + 1e-6), Ω, spin.hessian)
        @test SlipWall()(eq, rest, spin2) ≈ rest atol = 1e-6
        # a vortex along a static concave wall (inside the circle r = 1): ∂p/∂n = ρ u_t² / r, the pressure grows outward
        conc = WallPoint{2, Float64, 4}(SVector(1.0, 0.0), SVector(1.0, 0.0), 0.05, zero(SVector{2}), zero(SVector{2}),
                                        zero(SMatrix{2, 2}), SMatrix{2, 2}(0.0, 0.0, 0.0, 1.0))
        Vc = cons2prim(eq, SlipWall()(eq, prim2cons(eq, State{4, Float64}(1.0, 0.0, 0.5, 1.0)), conc))
        @test Vc[4] ≈ exp(2 * 0.05 * 0.25) && abs(Vc[2]) < 1e-15
        @test Vc[3] ≈ 0.5 * (1 - 2 * 0.05)                                       # the irrotational vortex slows outward
        # Galilean invariance: the same wall and flow seen from a frame moving at V (the wall moves at V) give the same
        # ghost relative to the wall (the lab-frame correction of the tangential velocity was not invariant)
        V0 = SVector(0.3, 0.2)
        convV = WallPoint{2, Float64, 4}(conc.position, conc.normal, conc.distance, V0, zero(SVector{2}), zero(SMatrix{2, 2}), conc.hessian)
        Vv = cons2prim(eq, SlipWall()(eq, prim2cons(eq, State{4, Float64}(1.0, V0[1], 0.5 + V0[2], 1.0)), convV))
        @test Vv ≈ State{4, Float64}(Vc[1], Vc[2] + V0[1], Vc[3] + V0[2], Vc[4])
        # a supersonic flow along a convex wall: the ghost pressure stays positive (log-linear, bounded)
        cvx = WallPoint{2, Float64, 4}(SVector(0.15, 0.0), SVector(-1.0, 0.0), 0.04, zero(SVector{2}), zero(SVector{2}),
                                       zero(SMatrix{2, 2}), SMatrix{2, 2}(0.0, 0.0, 0.0, -1 / 0.15))
        Vs = cons2prim(eq, SlipWall()(eq, prim2cons(eq, State{4, Float64}(1.0, 0.0, 4.0, 1.0)), cvx))
        @test Vs[4] ≈ exp(-0.5) && Vs[1] > 0
        @test 4.0 < Vs[3] <= 6.0 + 1e-12                                         # the tangential correction is bounded too
        # a concave wall of radius below 2d: the tangential velocity keeps its direction
        tight = WallPoint{2, Float64, 4}(SVector(0.05, 0.0), SVector(1.0, 0.0), 0.04, zero(SVector{2}), zero(SVector{2}),
                                         zero(SMatrix{2, 2}), SMatrix{2, 2}(0.0, 0.0, 0.0, 1 / 0.05))
        Vt = cons2prim(eq, SlipWall()(eq, prim2cons(eq, State{4, Float64}(1.0, 0.0, 0.5, 1.0)), tight))
        @test 0.25 - 1e-12 <= Vt[3] < 0.5
        @test_throws ArgumentError DiffuseWall(0.0)
        @test_throws ArgumentError DiffuseWall(1.0; accommodation = 2)
        @test slip_wall() isa MirrorBC{1, SlipWall, true} && diffuse_wall(1.5; degree = 2) isa MirrorBC{2, <:DiffuseWall, true}
        # the runners check the operators before the first step (inside the kernel a MethodError, or no wall at all)
        box1 = get_rectangular_domain(Float64, (0.0,), (1.0,); bc_map = BCD(1 => slip_wall(), 2 => slip_wall()))
        lin  = LinearAdvection(((1.0,),), Float64)
        @test_throws ArgumentError HyperCloud._check_wall_ops(lin, box1)
        @test HyperCloud._check_wall_ops(EulerEquation(Val(1), Float64), box1) === nothing
        # BGK: specular reflection flips the node index along the wall axis; the diffuse wall returns an
        # equilibrium at its own temperature into itself (exact discrete flux balance)
        nodes, weights = velocity_grid(:uniform, 8, 6.0)
        bgk = BGKEquation(Val(1), nodes, weights, 1.4, ConstantRelaxationTime(1e-2))
        f, _ = equilibrium(bgk, SVector(1.0, 0.3, 2.5 + 0.5 * 0.09))
        w1 = WallPoint(SVector(1.0), SVector(1.0), 0.05, SVector(0.0))
        g = SlipWall()(bgk, f, w1)
        @test all(k -> g[k] == f[9 - k] && g[8 + k] == f[17 - k], 1:8)
        feq, _ = equilibrium(bgk, SVector(1.0, 0.0, 2.5))
        @test DiffuseWall(1.0)(bgk, feq, w1) ≈ feq atol = 1e-13
        @test DiffuseWall(1.0; accommodation = 0.3)(bgk, feq, w1) ≈ feq atol = 1e-13
        # a hotter wall emits a hotter half: the outgoing (v < 0, into the fluid at x < 1) components change
        boxd(op) = get_rectangular_domain(Float64, (0.0,), (1.0,); bc_map = BCD(1 => MirrorBC(op), 2 => MirrorBC(op)))
        @test HyperCloud._check_wall_ops(bgk, boxd(DiffuseWall(2.0))) === nothing
        @test_throws ArgumentError HyperCloud._check_wall_ops(bgk, boxd(DiffuseWall(1.0; velocity = (0.1, 0.2))))
        @test_throws ArgumentError HyperCloud._check_wall_ops(bgk, boxd(DiffuseWall(1.0; velocity = (NaN,))))   # no Maxwellian
        @test_throws ArgumentError HyperCloud._check_wall_ops(bgk, boxd(DiffuseWall(1e-4)))    # too cold for 8 nodes: emits nothing
        @test_throws ArgumentError HyperCloud._check_wall_ops(EulerEquation(Val(1), Float64), boxd(DiffuseWall(1.0)))
        hot = DiffuseWall(2.0)(bgk, feq, w1)
        @test all(k -> (velocity_node(bgk, k)[1][1] > 0) == (hot[k] == feq[k]), 1:8)
        @test moments(bgk, hot)[1] > 0
        # Off the node grid (a shifted grid, an oblique normal, a moving wall) the specular reflection keeps the mass
        # flux through the wall at zero and reflects an equilibrium into the equilibrium of the reflected state.
        # A drifting gas, so that the identity or an even reflection would fail.
        reflected(eq, f, n, w) = (U = moments(eq, f); u = SVector(U[2:end-1]...) / U[1];
                                  ur = u - 2 * sum((u - w) .* n) * n; (U[1], ur, U[end] - 0.5 * U[1] * sum(abs2, u)))
        function check_reflection(eq, f, n, w; tol = 1e-3)
            g = SlipWall()(eq, f, WallPoint(zero(n), n, 0.05, w))
            @test abs(wall_mass_flux(eq, f, g, n, w)) < 1e-13
            ρ, ur, ei = reflected(eq, f, n, w)
            G = moments(eq, g)
            @test abs(G[1] - ρ) < tol && maximum(abs.(SVector(G[2:end-1]...) / G[1] - ur)) < tol &&
                  abs(G[end] - 0.5 * G[1] * sum(abs2, SVector(G[2:end-1]...) / G[1]) - ei) < tol
        end
        nodes16, weights16 = velocity_grid(:uniform, 16, 6.0)
        shifted = BGKEquation(Val(1), nodes16, weights16, 1.4, ConstantRelaxationTime(1e-2); center = (0.5,))
        fs, _ = equilibrium(shifted, SVector(1.0, 0.2, 2.5 + 0.5 * 0.04))
        # (16 nodes: the scaled emitted half is off by 2e-3 in 1-D, 2e-5 with 64 nodes)
        check_reflection(shifted, fs, SVector(1.0), SVector(0.0); tol = 5e-3)   # used to reflect about the grid centre 0.5
        bgk16 = BGKEquation(Val(1), nodes16, weights16, 1.4, ConstantRelaxationTime(1e-2))
        f16, _ = equilibrium(bgk16, SVector(1.0, 0.3, 2.5 + 0.5 * 0.09))
        check_reflection(bgk16, f16, SVector(1.0), SVector(0.5); tol = 5e-3)    # moving wall: u' = 2w - u = 0.7
        nodes12, weights12 = velocity_grid(:uniform, 12, 6.0)
        bgk2 = BGKEquation(Val(2), nodes12, weights12, 1.4, ConstantRelaxationTime(1e-2))
        f2, _ = equilibrium(bgk2, SVector(1.0, 0.2, -0.1, 2.5 + 0.5 * 0.05))
        for θ in (0.3, π / 4)                                                # oblique; the diagonal is a node permutation
            check_reflection(bgk2, f2, SVector(cos(θ), sin(θ)), SVector(0.0, 0.0))
        end
    end

    @testset "Euler: an oscillating piston radiates the acoustic wave (wall acceleration in the ghost pressure)" begin
        # A face at x_f - a (1 - cos ωt) with a ω ≪ c₀ and a ≪ h on a gas at rest radiates u(x, t) = v_p(t - (x_f - x)/c₀)
        # (linear acoustics). With the even pressure mirror the error next to the face was first order (3.3 / 2.0 / 0.8 %
        # of the amplitude for 300 / 600 / 1200 particles); with ∂p/∂n = -ρ n⋅a in the ghost pressure 0.3 / 0.7 / 0.1 %.
        γ = 1.4; c₀ = sqrt(γ); ω = 8π; a = 1e-4 * c₀ / ω
        I1, Z1 = SMatrix{1, 1, Float64, 1}(1.0), zero(SMatrix{1, 1, Float64, 1})
        osc(t) = RigidMotion(SVector(-a * (1 - cos(ω * t))), I1, SVector(-a * ω * sin(ω * t)), Z1)
        tube = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), osc))
        p = merge(euler_wall_base(; Ns = 300, tmax = 0.5), Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => tube, :Grid_mins => (0.0,), :Grid_maxs => (1.5,),
                  :Grid_bc => BCD(1 => slip_wall(), 2 => slip_wall()), :Scheme_order => 3, :Limiter_name => :none,
                  :IC_name => :riemann, :IC_uL => (1.0, 0.0, 2.5), :IC_uR => (1.0, 0.0, 2.5), :IC_p0 => (0.5,), :IC_n => (1.0,)))
        sim = run_direct_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            t = sim.t[end]; h = 1.5 / 300
            face = 1 - a * (1 - cos(ω * t))
            err_near, err_bulk = 0.0, 0.0
            for (x, U) in zip(sim.x[end], sim.u[end])
                x[1] < face || continue                                            # (the ghosts of the face)
                τ = t - (1 - x[1]) / c₀
                ue = τ > 0 ? -a * ω * sin(ω * τ) : 0.0
                e = abs(U[2] / U[1] - ue) / (a * ω)
                face - x[1] < 3h ? (err_near = max(err_near, e)) : (err_bulk = max(err_bulk, e))
            end
            @test err_near < 0.01                                                  # measured 0.0032 (even mirror 0.033)
            @test err_bulk < 0.15                                                  # measured 0.097 (the scheme's dispersion)
        end
    end

    @testset "Euler: a uniform flow along slip walls, with an inflow and an outflow, stays uniform" begin
        # The ghosts behind the corners of the box carried the diagonal normal to the corner, and SlipWall reflected the
        # velocity about it: a flow along the floor became a jet into it at the inflow corner, and the free stream broke
        # down (2-D 100 x 25, t = 0.5: density off by 3.2 everywhere, blow-up at 400 x 100). They now carry their own
        # face's normal (HyperCloudCore's ghost geometry).
        E = 1 / 0.4 + 0.5
        p = merge(euler_wall_base(), Dict{Symbol, Any}(:PDE_D => 2, :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 0.25),
                  :Grid_Ns => (60, 15), :Grid_randomness_factor => (0.2, 0.2), :Grid_seed => 7, :tmax => 0.3,
                  :Grid_bc => BCD(1 => FixedDirichlet(), 2 => ExtrapolationBC(1), 3 => slip_wall(), 4 => slip_wall()),
                  :IC_name => :riemann, :IC_uL => (1.0, 1.0, 0.0, E), :IC_uR => (1.0, 1.0, 0.0, E), :IC_p0 => (0.0, 0.0), :IC_n => (1.0, 0.0)))
        sim = run_direct_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            us = sim.u[end]
            pr(U) = 0.4 * (U[4] - 0.5 * (U[2]^2 + U[3]^2) / U[1])
            @test maximum(abs(U[1] - 1) for U in us) < 1e-6
            @test maximum(abs(pr(U) - 1) for U in us) < 1e-6
            @test maximum(abs(U[3]) for U in us) < 1e-6
        end
    end

    @testset "Euler: a gas at u = 1 reflected by a slip wall reaches the Rankine–Hugoniot state" begin
        ρ₂, p₂, S = HyperCloud.piston_state(1.0, 1.0, 1.0, 1.4)
        E₁ = 2.5 + 0.5
        p = merge(euler_wall_base(), Dict{Symbol, Any}(:Grid_domain => :rectangular, :Grid_mins => (0.0,), :Grid_maxs => (1.0,),
                  :Grid_bc => BCD(1 => FixedDirichlet(), 2 => slip_wall()),
                  :IC_name => :riemann, :IC_uL => (1.0, 1.0, E₁), :IC_uR => (1.0, 1.0, E₁), :IC_p0 => (0.5,), :IC_n => (1.0,)))
        sim = run_direct_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            t = sim.t[end]
            ρ, u, pr = plateau(sim, 1 - (S - 1) * t + 0.08, 0.98)
            @test abs(ρ - ρ₂) < 0.01 && abs(pr - p₂) < 0.01 && abs(u) < 0.01   # measured 2.0774 / 2.9267 / 4e-4 (exact 2.0792 / 2.9266 / 0)
        end
    end

    @testset "Euler: a piston driven into a gas at rest (moving slip wall) matches Rankine–Hugoniot" begin
        w = 0.5
        ρ₂, p₂, S = HyperCloud.piston_state(1.0, 1.0, w, 1.4)
        piston = Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), translating((-w,)))
        tube   = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), piston)
        p = merge(euler_wall_base(; Ns = 300), Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => tube, :Grid_mins => (0.0,), :Grid_maxs => (1.5,),
                  :Grid_bc => BCD(1 => slip_wall(), 2 => slip_wall()),
                  :IC_name => :riemann, :IC_uL => (1.0, 0.0, 2.5), :IC_uR => (1.0, 0.0, 2.5), :IC_p0 => (0.5,), :IC_n => (1.0,)))
        sim = run_direct_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            t = sim.t[end]
            face = 1 - w * t
            xs = [x[1] for x in sim.x[end]]
            @test face - 0.01 < maximum(xs) < face                                # the cloud follows the piston
            ρ, u, pr = plateau(sim, 1 - S * t + 0.06, face - 0.03)
            @test abs(ρ - ρ₂) < 0.01 && abs(pr - p₂) < 0.01 && abs(u + w) < 0.005   # measured 1.4895 / 1.7602 / -0.5000
            @test all(u -> u[1] > 0.99, sim.u[end])
        end
        # the example wraps this set-up; its reference is the exact plateau solution
        conf = euler_1d_piston()
        @test conf.reference == :exact_piston
        ex = exact_piston(conf.shared)
        @test ex(SVector(0.2, 0.3))[1] == 1.0 && ex(SVector(0.8, 0.3))[1] ≈ ρ₂
        # its shape is a string, so the piston speed is in the parameter hash (a Moving instance's motion is a
        # closure, which the hash does not see), and it builds in the run's float type
        @test euler_1d_piston(speed = 0.4).shared[:Grid_shape] != conf.shared[:Grid_shape]
        @test euler_1d_piston(speed = 0.4).shared[:piston_speed] == 0.4
        @test_throws ArgumentError euler_1d_piston(speed = -0.5)
        @test_throws ArgumentError euler_1d_piston(face = 0.3)
        p32 = merge(conf.shared, conf.methods[:RK2MUSCL2_VK], Dict{Symbol, Any}(:T => Float32, :Grid_Ns => (60,), :tmax => 0.05, :snapshots => 1))
        sim32 = run_direct_simulation(p32)
        @test sim32 !== nothing && eltype(sim32.u[end][1]) == Float32
        @test HyperCloud.piston_state(1.0, 1.0, 50.0, 1.4)[2] > 1000      # a fast piston is bracketed (capped at 1000 p₁)
        # a piston face on the end of the canvas has no ghosts of its own: refused
        bad = intersect(Tagged(Cuboid((0.0,), (1.0,)), 1), piston)
        @test_throws ArgumentError ParticleGrid(GeometricDomain(bad; mins = (0.0,), maxs = (1.0,)), (0.01,), ExponentialWeightFunction(1.0, 0.025), 3)
    end

    # (a smoke test of the runs: an equilibrium at rest is even in v, so any even reflection keeps it; the operator
    # checks above discriminate)
    @testset "BGK: an equilibrium gas between walls at its temperature stays in equilibrium" begin
        for bc in (diffuse_wall(1.0), slip_wall(), diffuse_wall(1.0; accommodation = 0.5))
            sim = run_bgk_simulation(merge(bgk_wall_base(), Dict{Symbol, Any}(:Grid_bc => BCD(1 => bc, 2 => bc))))
            @test sim !== nothing
            sim !== nothing && @test maximum(maximum(abs.(u - SVector(1.0, 0.0, 2.5))) for u in sim.u[end]) < 1e-12
        end
    end

    @testset "BGK mixture: an equilibrium mixture between walls at its temperature stays in equilibrium" begin
        lam = [19.96 1.153; 1.153 17.52]
        eqm = BGKMixture(Val(1), (1.0, 10.0), lam, (velocity_grid(:uniform, 16, 6.0), velocity_grid(:uniform, 16, 3.0)); epsilon = 1e-2)
        U = mixture_state(eqm, (1.0, 0.3), (0.0, 0.0), (1.0, 1.0))
        base = merge(bgk_wall_base(), Dict{Symbol, Any}(:PDE_name => :bgk_mixture, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam,
                                                         :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0, 3.0),
                                                         :IC_uL => Tuple(U), :IC_uR => Tuple(U)))
        delete!(base, :PDE_tau)
        delete!(base, :PDE_gamma)
        for bc in (diffuse_wall(1.0), slip_wall(), diffuse_wall(1.0; accommodation = 0.5))
            sim = run_bgk_simulation(merge(base, Dict{Symbol, Any}(:Grid_bc => BCD(1 => bc, 2 => bc))))
            @test sim !== nothing
            sim !== nothing && @test maximum(maximum(abs.(u - U)) for u in sim.u[end]) < 1e-12
        end
        # a wall too cold for the Ar grid is refused before the run (the runner returns nothing and logs the error)
        @test (@test_logs (:info, r"Running BGK") (:error, r"Error during BGK") match_mode = :any run_bgk_simulation(
            merge(base, Dict{Symbol, Any}(:Grid_bc => BCD(1 => diffuse_wall(1e-3), 2 => diffuse_wall(1.0)))))) === nothing
    end

    @testset "BGK on blocks: the kinetic walls in two passes (equilibrium kept, the hot wall as the standard run, the mixture)" begin
        for bc in (diffuse_wall(1.0), slip_wall(), diffuse_wall(1.0; accommodation = 0.5))
            sim = run_bgk_simulation(merge(bgk_wall_base(), Dict{Symbol, Any}(:Grid_bc => BCD(1 => bc, 2 => bc), :PDE_block_width => 8)))
            @test sim !== nothing
            sim !== nothing && @test maximum(maximum(abs.(u - SVector(1.0, 0.0, 2.5))) for u in sim.u[end]) < 1e-12
        end
        # the hot diffuse wall, fully diffuse and with a specular share (the node flip across the blocks), as the standard run
        for acc in (1.0, 0.5)
            p = merge(bgk_wall_base(; Ns = 50, tmax = 0.2), Dict{Symbol, Any}(:Grid_bc => BCD(1 => diffuse_wall(1.0; accommodation = acc),
                                                                                             2 => diffuse_wall(2.0; accommodation = acc))))
            sim_s = run_bgk_simulation(p)
            sim_b = run_bgk_simulation(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8)))
            @test sim_s !== nothing && sim_b !== nothing
            if sim_s !== nothing && sim_b !== nothing
                @test maximum(maximum(abs.(ub - us)) for (ub, us) in zip(sim_b.u[end], sim_s.u[end])) < 1e-9
                @test maximum(u -> 2 * (u[3] - 0.5 * u[2]^2 / u[1]) / (5 * u[1]), sim_b.u[end]) > 1.2       # heated next to the hot wall
            end
        end
        # the mixture between walls at its temperature
        lam = [19.96 1.153; 1.153 17.52]
        eqm = BGKMixture(Val(1), (1.0, 10.0), lam, (velocity_grid(:uniform, 16, 6.0), velocity_grid(:uniform, 16, 3.0)); epsilon = 1e-2)
        U = mixture_state(eqm, (1.0, 0.3), (0.0, 0.0), (1.0, 1.0))
        base = merge(bgk_wall_base(), Dict{Symbol, Any}(:PDE_name => :bgk_mixture, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam,
                                                         :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0, 3.0), :PDE_block_width => 8,
                                                         :IC_uL => Tuple(U), :IC_uR => Tuple(U)))
        delete!(base, :PDE_tau)
        delete!(base, :PDE_gamma)
        for bc in (diffuse_wall(1.0), slip_wall(), diffuse_wall(1.0; accommodation = 0.5))
            sim = run_bgk_simulation(merge(base, Dict{Symbol, Any}(:Grid_bc => BCD(1 => bc, 2 => bc))))
            @test sim !== nothing
            sim !== nothing && @test maximum(maximum(abs.(u - U)) for u in sim.u[end]) < 1e-12
        end
    end

    @testset "BGK on blocks: the piston (moving piece) reproduces the standard run, diffuse and specular face" begin
        w = 0.5
        ρ₂, p₂, S = HyperCloud.piston_state(1.0, 1.0, w, 1.4)
        piston = Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), translating((-w,)))
        tube   = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), piston)
        for (bc2, Ns) in ((diffuse_wall(1.0), 200), (slip_wall(), 200))
            p = merge(bgk_wall_base(; Ns = Ns, tau = 1e-4, tmax = 0.3), Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => tube,
                      :Grid_mins => (0.0,), :Grid_maxs => (1.5,), :Grid_bc => BCD(1 => slip_wall(), 2 => bc2),
                      :Limiter_name => :VK, :Limiter_mode => :hard))
            sim_s = run_bgk_simulation(p)
            sim_b = run_bgk_simulation(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8)))
            @test sim_s !== nothing && sim_b !== nothing
            if sim_s !== nothing && sim_b !== nothing
                @test length(sim_b.x[end]) == length(sim_s.x[end]) && sim_b.x[end] == sim_s.x[end]      # the same swept cloud
                @test maximum(maximum(abs.(ub - us)) for (ub, us) in zip(sim_b.u[end], sim_s.u[end])) < 1e-8
                t = sim_b.t[end]
                ρ, u, pr = plateau(sim_b, 1 - S * t + 0.06, 1 - w * t - 0.08)
                @test abs(ρ - ρ₂) / ρ₂ < 0.02 && abs(pr - p₂) / p₂ < 0.02 && abs(u + w) < 0.02
            end
        end
    end

    @testset "BGK: a hot diffuse wall heats the gas, the mass error shrinks with the resolution" begin
        # control: specular walls with a pressure jump in the gas conserve the mass to second order (measured
        # -3.9e-5 at N = 100), so the drift below is the diffuse wall's
        simc = run_bgk_simulation(merge(bgk_wall_base(; Ns = 100, tmax = 0.5), Dict{Symbol, Any}(:Grid_bc => BCD(1 => slip_wall(), 2 => slip_wall()),
                                  :IC_uR => (0.5, 0.0, 1.0))))
        @test simc !== nothing
        simc !== nothing && @test abs(mass_change(simc)) < 2e-4
        θ(u) = 2 * (u[3] - 0.5 * u[2]^2 / u[1]) / (5 * u[1])                  # D + K = 5 for γ = 1.4 in 1-D
        drift = Float64[]
        for N in (50, 100)
            sim = run_bgk_simulation(merge(bgk_wall_base(; Ns = N, tmax = 0.5), Dict{Symbol, Any}(:Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(2.0)))))
            @test sim !== nothing
            sim === nothing && continue
            us = sim.u[end]
            @test 1.7 < θ(us[end]) < 2.0 && abs(θ(us[1]) - 1) < 0.01            # measured 1.823 / 1.850 next to the hot wall
            @test all(x -> 0.99 < x < 2.0, θ.(us)) && θ(us[end - 5]) > θ(us[5])    # (the profile is not strictly monotone: 1e-3 ripples at the cold wall)
            push!(drift, abs(mass_change(sim)))
        end
        # measured 7.0e-3 / 3.6e-3 / 1.9e-3 / 9.8e-4 (N = 50 / 100 / 200 / 400) with the balance at the wall point, twice that
        # (1.15e-2 / 7.1e-3 / 4.2e-3 / 2.4e-3) at the mirror point: first order either way
        length(drift) == 2 && @test drift[2] < 0.6 * drift[1] && drift[2] < 5e-3
    end

    @testset "BGK: a piston (τ = 1e-4, isothermal diffuse wall) reproduces the Euler plateau within 1 %" begin
        w = 0.5
        ρ₂, p₂, S = HyperCloud.piston_state(1.0, 1.0, w, 1.4)
        piston = Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), translating((-w,)))
        tube   = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), piston)
        p = merge(bgk_wall_base(; Ns = 300, tau = 1e-4, tmax = 0.3), Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => tube,
                  :Grid_mins => (0.0,), :Grid_maxs => (1.5,), :Grid_bc => BCD(1 => slip_wall(), 2 => diffuse_wall(1.0)),
                  :Limiter_name => :VK, :Limiter_mode => :hard))
        sim = run_bgk_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            t = sim.t[end]
            ρ, u, pr = plateau(sim, 1 - S * t + 0.06, 1 - w * t - 0.08)
            @test abs(ρ - ρ₂) / ρ₂ < 0.012 && abs(pr - p₂) / p₂ < 0.012 && abs(u + w) < 0.012   # measured 1.482 / 1.747 / -0.493
        end
        # (the same with a specular face, where a moving wall takes the reflection off the node grid inside the kernel: the
        # nearest-node reflection was 9 % low in ρ and 13 % in p. The run is the standard run of the block test above,
        # which checks its plateau within 2 %.)
    end

    @testset "Free bodies: the load of the gas (stress moments, traction), Euler, BGK, mixture, blocks" begin
        # Euler: the conserved state; the traction is the pressure along the normal, whatever the wall does
        eqe = EulerEquation(Val(2), Float64)
        Ue  = prim2cons(eqe, State{4, Float64}(2.0, 0.3, -0.4, 1.5))
        wall(n, w) = WallPoint(SVector(0.0, 0.0), SVector(n...), 0.0, SVector(w...))
        @test HyperCloudCore.stress_moments_type(eqe) === SVector{4, Float64} && HyperCloudCore.stress_moments(eqe, Ue) == Ue
        @test HyperCloudCore.wall_traction(eqe, Ue, wall((0.6, 0.8), (0.0, 0.0))) ≈ 1.5 * SVector(0.6, 0.8)
        @test HyperCloudCore.stress_moments_type(LinearAdvection(((1.0,),), Float64)) === nothing
        # BGK: (ρ, ρu, Π) of an equilibrium is (ρ, ρu, ρ u⊗u + p I); the traction is the momentum flux in the wall's frame
        nodes, wq = velocity_grid(:uniform, 24, 7.0)
        eq = BGKEquation(Val(2), nodes, wq, 5 / 3, ConstantRelaxationTime(1e-2))
        ρ, u, θ = 1.3, SVector(0.4, -0.2), 0.9
        U = SVector(ρ, (ρ * u)..., 0.5ρ * sum(abs2, u) + 0.5 * (2 + eq.K) * ρ * θ)
        f, ok = equilibrium(eq, U)
        m = @inferred HyperCloudCore.stress_moments(eq, f)
        @test ok && HyperCloudCore.stress_moments_type(eq) === SVector{6, Float64} === typeof(m)
        @test m[1] ≈ ρ && SVector(m[2], m[3]) ≈ ρ * u
        @test isapprox(SVector(m[4], m[5], m[6]), SVector(ρ * u[1]^2 + ρ * θ, ρ * u[1] * u[2], ρ * u[2]^2 + ρ * θ); rtol = 1e-8)
        # a wall moving with the gas feels its pressure; a wall at rest also the momentum the gas carries into it
        n = SVector(0.6, 0.8)
        @test isapprox(HyperCloudCore.wall_traction(eq, m, wall(n, u)), ρ * θ * n; rtol = 1e-8)
        @test isapprox(HyperCloudCore.wall_traction(eq, m, wall(n, (0.0, 0.0))), ρ * θ * n + ρ * u * sum(u .* n); rtol = 1e-8)
        # linear in the distribution
        g, _ = equilibrium(eq, SVector(0.7, 0.0, 0.0, 0.5 * (2 + eq.K) * 0.7 * 1.2))
        @test HyperCloudCore.stress_moments(eq, 2f - 0.5g) ≈ 2m - 0.5 * HyperCloudCore.stress_moments(eq, g)
        # 1-D and 3-D, single precision
        for D in (1, 3)
            nd, wd = velocity_grid(:uniform, 8, 5.0, Float32)
            eqD = BGKEquation(Val(D), nd, wd, D == 1 ? 3.0 : 5 / 3, ConstantRelaxationTime(1f-2))
            UD = SVector{D + 2, Float32}(1, ntuple(_ -> 0, D)..., 0.5f0 * (D + eqD.K) * 1.1f0)
            fD, _ = equilibrium(eqD, UD)
            mD = @inferred HyperCloudCore.stress_moments(eqD, fD)
            @test mD isa SVector{1 + D + (D * (D + 1)) ÷ 2, Float32} && mD[1] ≈ 1
            nD = SVector{D, Float32}(ntuple(d -> d == 1 ? 1 : 0, D))
            tD = HyperCloudCore.wall_traction(eqD, mD, WallPoint(zero(SVector{D, Float32}), nD, 0f0, zero(SVector{D, Float32})))
            @test tD isa SVector{D, Float32} && isapprox(tD, 1.1f0 * nD; rtol = 1e-3)
        end
        # the block form gives the moments per block, which HyperCloudCore adds up over the blocks to the same moments; the
        # traction is the BGK equation's (`parent_equation`)
        bk = BGKBlocks(eq, Val(8))
        Y  = [State{8, Float64}(ntuple(j -> f[(b - 1) * 8 + j], 8)) for b in 1:HyperCloudCore.num_blocks(bk)]
        stress_sum(eqb, Yb) = HyperCloudCore._sum_blocks(HyperCloudCore.block_stress_moments, (eqb,), Yb, 1, length(Yb), 0, 1)
        @test HyperCloudCore.stress_moments_type(bk) === SVector{6, Float64}
        @test (@inferred stress_sum(bk, Y)) ≈ m
        @test HyperCloudCore.parent_equation(bk) === eq
        @test HyperCloudCore.wall_traction(bk, m, wall(n, u)) == HyperCloudCore.wall_traction(eq, m, wall(n, u))
        # the mixture: the mass-weighted sum of the species; two identical species are the single gas
        lam = [19.96 1.153; 1.153 17.52]
        mix = BGKMixture(Val(2), (1.0, 10.0), lam, (velocity_grid(:uniform, 16, 6.0), velocity_grid(:uniform, 16, 3.0)); epsilon = 1e-2)
        Um  = mixture_state(mix, (1.0, 0.3), ((0.2, 0.1), (0.2, 0.1)), (1.0, 1.0))
        fm  = HyperCloud._cat(ntuple(s -> first(equilibrium(mix.species[s], SVector{4}(Um[(4s - 3):(4s)]))), 2))
        mm  = @inferred HyperCloudCore.stress_moments(mix, fm)
        ρm  = 1.0 * 1.0 + 10.0 * 0.3
        @test mm[1] ≈ ρm && SVector(mm[2], mm[3]) ≈ ρm * SVector(0.2, 0.1)
        # (the pressure of the mixture: Σ n_s k_B T_s with k_B = 1)
        @test isapprox(HyperCloudCore.wall_traction(mix, mm, wall(n, (0.2, 0.1))), (1.0 + 0.3) * 1.0 * n; rtol = 1e-4)   # (the discrete Maxwellians carry the second moments to 1e-5 on 16 nodes)
        mb = MixtureBlocks(mix, Val(8))
        Ym = [State{8, Float64}(ntuple(j -> fm[(b - 1) * 8 + j], 8)) for b in 1:HyperCloudCore.num_blocks(mb)]
        @test (@inferred stress_sum(mb, Ym)) ≈ mm
        @test HyperCloudCore.wall_traction(mb, mm, wall(n, (0.2, 0.1))) == HyperCloudCore.wall_traction(mix, mm, wall(n, (0.2, 0.1)))
        @test (@inferred HyperCloud._mixture_temperature(mix, species_moments(mix, fm))) ≈ 1.0 atol = 1e-8
        # The walls' reductions on blocks run in device kernels: nothing in them may be left to run time. (In 0.8.6 a
        # boxed variable in the mixture's temperature left the wall temperature untyped, and no diffuse wall of a
        # mixture on blocks compiled for a GPU. `@inferred` of the reduction alone does not see that, its result is
        # converted: the allocation does.)
        wp = wall(n, (0.2, 0.1))
        # (the call the pipeline makes: with the wall-point blocks for an operator with `uses_wall_state`, here the same)
        wreduce(op, eqb, Yb, wp) = HyperCloudCore.uses_wall_state(op) ? HyperCloudCore.block_wall_reduce(op, eqb, Yb, 1, length(Yb), 1, wp, Yb) :
                                                                        HyperCloudCore.block_wall_reduce(op, eqb, Yb, 1, length(Yb), 1, wp)
        reduce_allocs(op, eqb, Yb, wp) = (wreduce(op, eqb, Yb, wp); @allocated wreduce(op, eqb, Yb, wp))
        for op in (DiffuseWall(1.0), DiffuseWall(:gas), DiffuseWall(1.0; accommodation = 0.5), DiffuseWall(1.0; velocity = (0.3, 0.0)), SlipWall()),
            (eqb, Yb) in ((bk, Y), (mb, Ym))
            @test (@inferred wreduce(op, eqb, Yb, wp)) isa HyperCloudCore.wall_reduction_type(op, eqb)
            @test reduce_allocs(op, eqb, Yb, wp) == 0
        end
        # (the operators of the standard form: 0.8.6 allocated 36 kB per ghost of a mixture)
        op_allocs(op, e, g, wp) = (op(e, g, wp, g); @allocated op(e, g, wp, g))
        for op in (DiffuseWall(1.0), DiffuseWall(:gas), DiffuseWall(1.0; accommodation = 0.5)), (e, g) in ((eq, f), (mix, fm))
            @test op_allocs(op, e, g, wp) == 0
        end
        # (the same for the load's moments, which the stepper gathers in a kernel)
        moments_allocs(eqb, Yb) = (stress_sum(eqb, Yb); @allocated stress_sum(eqb, Yb))
        @test moments_allocs(bk, Y) == 0 && moments_allocs(mb, Ym) == 0
    end

    @testset "A diffuse wall at the temperature of the gas (`diffuse_wall(:gas)`)" begin
        @test_throws ArgumentError DiffuseWall(:wall)
        @test HyperCloud._gas_wall(DiffuseWall(:gas)) && !HyperCloud._gas_wall(DiffuseWall(1.0))
        @test diffuse_wall(:gas; accommodation = 0.5).op.accommodation == 0.5
        # the operator: an equilibrium at any temperature is reflected into itself; a wall with its own temperature
        # emits another distribution
        nodes, wq = velocity_grid(:uniform, 16, 6.0)
        eq = BGKEquation(Val(1), nodes, wq, 1.4, ConstantRelaxationTime(1e-2))
        f, _ = equilibrium(eq, SVector(1.0, 0.0, 0.5 * (1 + eq.K) * 1.7))
        wp = WallPoint(SVector(1.0), SVector(1.0), 0.1, SVector(0.0))
        @test maximum(abs.(DiffuseWall(:gas)(eq, f, wp, f) - f)) < 1e-12
        @test maximum(abs.(DiffuseWall(1.0)(eq, f, wp, f) - f)) > 1e-2
        # through the runner: a gas at θ = 1.7 between such walls stays as it is (standard and block form), between
        # walls at θ = 1 it does not
        hot = (1.0, 0.0, 0.5 * 5 * 1.7)                                      # (ρ, ρu, E) with θ = 1.7, γ = 1.4: E = 5/2 ρ θ
        base = merge(bgk_wall_base(; tmax = 0.05), Dict{Symbol, Any}(:IC_uL => hot, :IC_uR => hot))
        for extra in ((), (:PDE_block_width => 8,))
            sim = run_bgk_simulation(merge(base, Dict{Symbol, Any}(:Grid_bc => BCD(1 => diffuse_wall(:gas), 2 => diffuse_wall(:gas)), extra...)))
            @test sim !== nothing
            sim !== nothing && @test maximum(maximum(abs.(u - SVector(hot...))) for u in sim.u[end]) < 1e-11
        end
        cold = run_bgk_simulation(merge(base, Dict{Symbol, Any}(:Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0)))))
        @test cold !== nothing && maximum(maximum(abs.(u - SVector(hot...))) for u in cold.u[end]) > 1e-2
        # the mixture: the temperature of the mixture for every species
        lam = [19.96 1.153; 1.153 17.52]
        eqm = BGKMixture(Val(1), (1.0, 10.0), lam, (velocity_grid(:uniform, 16, 6.0), velocity_grid(:uniform, 16, 3.0)); epsilon = 1e-2)
        Um = mixture_state(eqm, (1.0, 0.3), (0.0, 0.0), (1.4, 1.4))
        mbase = merge(bgk_wall_base(; tmax = 0.05), Dict{Symbol, Any}(:PDE_name => :bgk_mixture, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam,
                                                                      :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0, 3.0),
                                                                      :IC_uL => Tuple(Um), :IC_uR => Tuple(Um),
                                                                      :Grid_bc => BCD(1 => diffuse_wall(:gas), 2 => diffuse_wall(:gas))))
        delete!(mbase, :PDE_tau); delete!(mbase, :PDE_gamma)
        for extra in ((), (:PDE_block_width => 8,))
            sim = run_bgk_simulation(merge(mbase, Dict{Symbol, Any}(extra...)))
            @test sim !== nothing
            sim !== nothing && @test maximum(maximum(abs.(u - Um)) for u in sim.u[end]) < 1e-11
        end
    end

    @testset "A free body between two BGK gases: the pressure difference moves it, momentum and energy balance" begin
        # a tube [0, 2] with a slab [0.9, 1.1] of mass 1 (density 5), gas at rest with the pressure 1 on the left and 0.5 on
        # the right, slip walls; γ = 3 (no internal energy in 1-D)
        cons(ρ, u, p) = (ρ, ρ * u, p / 2 + 0.5ρ * u^2)
        p = Dict{Symbol, Any}(
            :PDE_name => :bgk, :PDE_D => 1, :PDE_gamma => 3.0, :PDE_Nv => 32, :PDE_vmax => 8.0, :PDE_tau => 1e-3,
            :sim_func_name => :run_bgk_simulation, :tmax => 0.15, :snapshots => 4,
            :Grid_domain => :shape, :Grid_periodic => false, :Grid_randomness_factor => (0.0,), :Grid_seed => 1, :Grid_mover => :none,
            :Grid_shape => "Cuboid((T(0),), (T(2),)) - free_body(Tagged(Cuboid((T(0.9),), (T(1.1),)), 3); density = 5)",
            :Grid_mins => (0.0,), :Grid_maxs => (2.0,), :Grid_Ns => (100,),
            :Grid_bc => BCD(1 => slip_wall(), 2 => slip_wall(), 3 => slip_wall()),
            :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
            :IC_name => :riemann, :IC_uL => cons(1.0, 0.0, 1.0), :IC_uR => cons(0.5, 0.0, 0.5), :IC_p0 => (1.0,), :IC_n => (1.0,),
            :Time_CFL => 0.3, :Time_stepper => :ARS222, :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov,
            :Limiter_name => :VK, :Limiter_mode => :hard, :MOOD_criterion => :none, :snapshot_fields => (:volumes,))
        sim = run_bgk_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            b = only(sim.metadata[:bodies])
            st(n, k) = first(sim.stats[n][k])
            @test b[:mass] ≈ 1.0 && b[:center_of_mass][1] ≈ 1.0
            # the first load is the pressure difference exactly (the fit of a uniform gas), the first step Δt F / M
            @test b[:force][1][1] ≈ 0.5 atol = 1e-10
            @test b[:velocity][1][1] ≈ 0.5 * b[:time][2] rtol = 1e-9
            @test length(b[:time]) == first(sim.stats[:k_step]) && all(k -> haskey(sim.stats, k), (:body_x, :body_vx, :body_fx, :body_force, :body_contact))
            @test !haskey(sim.stats, :body_angle) && !haskey(sim.stats, :body_y)
            # the body is pushed towards the low pressure and the load falls as it gives way
            k = lastindex(sim.t)
            @test st(:body_x, k) > 1.004 && 0.05 < st(:body_vx, k) < 0.075 && 0.25 < st(:body_fx, k) < 0.45
            @test b[:center][1][1] ≈ 1.0 && b[:center][end][1] <= st(:body_x, k)     # (the last knot starts the last step)
            # the end walls hold the gas with p_L − p_R = 0.5 until the waves reach them: the momentum of gas and body
            # grows at that rate; their energy stays
            V   = [v[1] for v in sim.stats[:volumes][k]]
            tot(c, kk) = sum(first(sim.stats[:volumes][kk][i]) * sim.u[kk][i][c] for i in eachindex(sim.u[kk]))
            P   = tot(2, k) + b[:mass] * st(:body_vx, k)
            E0  = tot(3, 1)
            E   = tot(3, k) + 0.5 * b[:mass] * st(:body_vx, k)^2
            @test isapprox(P, 0.5 * sim.t[k]; rtol = 0.03)
            @test abs(E - E0) < 2e-3 * E0
            # the block form: the same trajectory
            simb = run_bgk_simulation(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8)))
            @test simb !== nothing
            if simb !== nothing
                bb = only(simb.metadata[:bodies])
                @test length(bb[:time]) == length(b[:time])
                @test maximum(abs(x[1] - y[1]) for (x, y) in zip(bb[:center], b[:center])) < 1e-10
                @test maximum(abs(x[1] - y[1]) for (x, y) in zip(bb[:force], b[:force])) < 1e-8
            end
        end
    end

    @testset "A free piston closing an Euler tube: the first load is the pressure" begin
        # the half space the tube is cut with as a free body of mass 4 (no volume of its own: mass and centre given)
        p = merge(euler_wall_base(; Ns = 60, tmax = 0.05), Dict{Symbol, Any}(
            :Grid_domain => :shape, :Grid_mins => (0.0,), :Grid_maxs => (1.5,),
            :Grid_shape => "intersect(Tagged(Cuboid((T(0),), (T(1.5),)), 1), free_body(Tagged(HalfSpace((T(1),), (T(1),)), 2); mass = 4, center = (1,)))",
            :Grid_bc => BCD(1 => slip_wall(), 2 => slip_wall()),
            :IC_name => :riemann, :IC_uL => (1.0, 0.0, 2.5), :IC_uR => (1.0, 0.0, 2.5), :IC_p0 => (0.5,), :IC_n => (1.0,)))
        sim = run_direct_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            b = only(sim.metadata[:bodies])
            @test b[:force][1][1] ≈ 1.0 atol = 1e-10                      # p = (γ − 1)(E − …) = 0.4 · 2.5
            @test b[:velocity][1][1] ≈ b[:time][2] / 4 rtol = 1e-9
            @test first(sim.stats[:body_x][end]) > 1.0 && 0 < first(sim.stats[:body_vx][end]) < 0.05 / 4 + 1e-6
            @test all(f -> 0 < f[1] <= 1.0 + 1e-9, b[:force])              # the gas expands behind the receding piston
        end
    end

    @testset "A body in a mixture at rest stays at rest (2-D, blocks, the wall at the gas temperature)" begin
        lam = [19.96 1.153; 1.153 17.52]
        eqm = BGKMixture(Val(2), (1.0, 10.0), lam, (velocity_grid(:uniform, 8, 6.0), velocity_grid(:uniform, 8, 3.0)); epsilon = 1e-2)
        Um  = mixture_state(eqm, (1.0, 0.3), ((0.0, 0.0), (0.0, 0.0)), (1.2, 1.2))
        wall = diffuse_wall(1.2)
        p = Dict{Symbol, Any}(
            :PDE_name => :bgk_mixture, :PDE_D => 2, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam, :PDE_epsilon => 1e-2,
            :PDE_Nv => (8, 8), :PDE_vmax => (6.0, 3.0), :PDE_block_width => 8,
            :sim_func_name => :run_bgk_simulation, :tmax => 0.02, :snapshots => 2,
            :Grid_domain => :shape, :Grid_periodic => false, :Grid_randomness_factor => (0.1, 0.1), :Grid_seed => 3, :Grid_mover => :none,
            :Grid_shape => "Cuboid((T(0), T(0)), (T(1), T(1))) - free_body(Tagged(Ball((T(0.45), T(0.55)), T(0.2)), 5); density = 10, " *
                           "clearance = 0.05, contact = PointRepulsion(2e-4, 0.1; range = 0.1))",
            :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (16, 16),
            :Grid_bc => BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => diffuse_wall(:gas)),
            :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 3.5,
            :IC_name => :riemann, :IC_uL => Tuple(Um), :IC_uR => Tuple(Um), :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 0.0),
            :Time_CFL => 0.3, :Time_stepper => :ARS222, :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov,
            :Limiter_name => :VK, :Limiter_mode => :hard, :MOOD_criterion => :none)
        sim = run_bgk_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            b = only(sim.metadata[:bodies])
            pgas = 1.3 * 1.2                                               # Σ n_s k_B T
            @test isapprox(b[:mass], 10 * π * 0.04; rtol = 1e-3) && b[:inertia] > 0
            @test maximum(norm, b[:force]) < 1e-9 * pgas && maximum(abs, b[:torque]) < 1e-10 * pgas
            @test norm(b[:center][end] - SVector(0.45, 0.55)) < 1e-10 && abs(b[:angle][end]) < 1e-9
            @test all(k -> haskey(sim.stats, k), (:body_x, :body_y, :body_angle, :body_omega, :body_torque, :body_force))
            @test maximum(maximum(abs.(u - Um)) for u in sim.u[end]) < 1e-9
        end
    end

    @testset "Moving pieces and free bodies on a state split over host parts (`:PDE_devices`): the block run to round-off" begin
        # every part sweeps its own copy of the cloud in lockstep (HyperCloudCore's `BlockDevices`): the swept cloud is that
        # of the block run, the states agree to round-off (the collision's moments and a body's load are summed over the
        # parts in part order), and so do a body's trajectory and statistics
        function split_vs_block(p; nds = (2, 4), tol = 1e-12)
            sim_b = run_bgk_simulation(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8)))
            @test sim_b !== nothing
            sim_b === nothing && return nothing
            body = haskey(sim_b.metadata, :bodies)
            for nd in nds
                sim_d = run_bgk_simulation(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8, :PDE_devices => nd)))
                @test sim_d !== nothing
                sim_d === nothing && continue
                @test sim_d.t == sim_b.t && length.(sim_d.x) == length.(sim_b.x) && sim_d.stats[:particle_count] == sim_b.stats[:particle_count]
                # (a body's ghosts follow its trajectory: within round-off of the block run's, bitwise for a prescribed piece)
                body || @test sim_d.x == sim_b.x
                @test maximum(maximum(norm(a - b) for (a, b) in zip(xd, xb)) for (xd, xb) in zip(sim_d.x, sim_b.x)) <= tol
                @test maximum(maximum(maximum(abs.(a - b)) for (a, b) in zip(ud, ub)) for (ud, ub) in zip(sim_d.u, sim_b.u)) <= tol
                if body
                    bd, bb = only(sim_d.metadata[:bodies]), only(sim_b.metadata[:bodies])
                    @test bd[:time] == bb[:time]
                    @test maximum(norm(a - b) for (a, b) in zip(bd[:center], bb[:center])) <= tol
                    @test maximum(norm(a - b) for (a, b) in zip(bd[:force], bb[:force])) <= tol
                    @test all(k -> !haskey(sim_b.stats, k) || isapprox(sim_d.stats[k], sim_b.stats[k]; atol = tol), HC.BODY_STATISTICS)
                end
            end
            return sim_b
        end
        # 1-D: a piston driven in (removals), pulled out (insertions), oscillating (both; the face at the gas temperature),
        # 4 blocks of 8 velocities
        I1, Z1 = SMatrix{1, 1, Float64, 1}(1.0), zero(SMatrix{1, 1, Float64, 1})
        osc(t) = RigidMotion(SVector(-0.03 * (1 - cos(2π * t / 0.1))), I1, SVector(-0.03 * (2π / 0.1) * sin(2π * t / 0.1)), Z1)
        for (motion, face) in ((translating((-0.5,)), diffuse_wall(1.0)), (translating((0.5,)), diffuse_wall(1.0)), (osc, diffuse_wall(:gas)))
            tube = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), motion))
            p = merge(bgk_wall_base(; Ns = 100, tau = 1e-3, tmax = 0.1), Dict{Symbol, Any}(:PDE_Nv => 32, :Grid_domain => :shape, :Grid_shape => tube,
                      :Grid_mins => (0.0,), :Grid_maxs => (1.5,), :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => face),
                      :Limiter_name => :VK, :Limiter_mode => :hard, :IC_uR => (0.8, 0.0, 2.0)))
            sim_b = split_vs_block(p)
            sim_b === nothing || motion === osc || @test length(sim_b.x[end]) != length(sim_b.x[1])
        end
        # 1-D: a free slab between two gases, the faces at the gas temperature
        cons(ρ, u, pr) = (ρ, ρ * u, pr / 2 + 0.5ρ * u^2)
        p = merge(bgk_wall_base(; Ns = 100, tau = 1e-3, tmax = 0.1), Dict{Symbol, Any}(:PDE_gamma => 3.0, :PDE_Nv => 32, :PDE_vmax => 8.0,
                  :Grid_domain => :shape, :Grid_shape => "Cuboid((T(0),), (T(2),)) - free_body(Tagged(Cuboid((T(0.9),), (T(1.1),)), 3); density = 1)",
                  :Grid_mins => (0.0,), :Grid_maxs => (2.0,), :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0), 3 => diffuse_wall(:gas)),
                  :IC_uL => cons(1.0, 0.0, 1.0), :IC_uR => cons(0.2, 0.0, 0.1), :IC_p0 => (1.0,), :Limiter_name => :VK, :Limiter_mode => :hard))
        sim_b = split_vs_block(p)
        sim_b === nothing || @test first(sim_b.stats[:body_x][end]) > 1.003
        # 2-D: the He–Ar mixture in a cavity with diffuse walls (16 blocks), a bar translating and one rotating, and a free ball
        # thrown sideways with its faces at the gas temperature
        lam = [19.96 1.153; 1.153 17.52]
        eqm = BGKMixture(Val(2), (1.0, 10.0), lam, (velocity_grid(:uniform, 8, 6.0), velocity_grid(:uniform, 8, 3.0)); epsilon = 1e-2)
        Um  = mixture_state(eqm, (1.0, 0.3), ((0.0, 0.0), (0.0, 0.0)), (1.2, 1.2))
        wall = diffuse_wall(1.2)
        pm = Dict{Symbol, Any}(
            :PDE_name => :bgk_mixture, :PDE_D => 2, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam, :PDE_epsilon => 1e-2,
            :PDE_Nv => (8, 8), :PDE_vmax => (6.0, 3.0),
            :sim_func_name => :run_bgk_simulation, :tmax => 0.1, :snapshots => 2,
            :Grid_domain => :shape, :Grid_periodic => false, :Grid_randomness_factor => (0.1, 0.1), :Grid_seed => 3, :Grid_mover => :none,
            :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (16, 16),
            :Grid_bc => BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => wall),
            :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 3.5,
            :IC_name => :riemann, :IC_uL => Tuple(Um), :IC_uR => Tuple(Um), :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 0.0),
            :Time_CFL => 0.3, :Time_stepper => :ARS222, :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov,
            :Limiter_name => :VK, :Limiter_mode => :hard, :MOOD_criterion => :none)
        for bar in (Moving(Tagged(Cuboid((0.2, 0.4), (0.4, 0.6)), 5), translating((1.0, 0.0))),
                    Moving(Tagged(Cuboid((0.3, 0.45), (0.7, 0.55)), 5), rotating(3.0; center = (0.5, 0.5))))
            split_vs_block(merge(pm, Dict{Symbol, Any}(:Grid_shape => Cuboid((0.0, 0.0), (1.0, 1.0)) - bar)))
        end
        sim_b = split_vs_block(merge(pm, Dict{Symbol, Any}(
            :Grid_shape => "Cuboid((T(0), T(0)), (T(1), T(1))) - free_body(Tagged(Ball((T(0.45), T(0.55)), T(0.2)), 5); density = 10, " *
                           "velocity = (1, 0), gravity = (0, -5), clearance = 0.05, contact = PointRepulsion(2e-4, 0.1; range = 0.1))",
            :Grid_bc => BCD(1 => wall, 2 => wall, 3 => wall, 4 => wall, 5 => diffuse_wall(:gas)))))
        sim_b === nothing || @test first(sim_b.stats[:body_x][end]) > 0.5 && first(sim_b.stats[:body_y][end]) < 0.55
    end
end
