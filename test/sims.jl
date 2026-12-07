# Group `sims`: initial conditions, snapshots, convergence orders, Burgers, the Sod sweep, Float32, movers,
# backend helpers, the memory limit, spherical WENO, the run_all_simulations driver.

@testset "Simulations" begin
    @testset "The run as a dataset: solve_equation's statistics and metadata, the snapshot fields (:snapshot_fields)" begin
        params = merge(linear_2d_base(true), Dict{Symbol, Any}(:IC_name => :gauss, :IC_a => (1.0,), :IC_b => (0.5, 0.5), :IC_width => 0.1),
                       UPWIND1)
        sim = run_direct_simulation(params)
        @test sim !== nothing
        reg = sim.domain.stat_registry
        @test reg[:Runtime] == Symbol[] && reg[:k_step] == Symbol[] && reg[:final_particle_count] == Symbol[]
        @test reg[:particle_count] == :time && reg[:volumes] == :all && reg[:particle_orders] == :all
        @test sim.stats[:k_step][1] > 0 && sim.stats[:final_particle_count][1] >= length(sim.x[end])
        @test all(k -> sim.stats[:particle_count][k][1] == length(sim.x[k]), eachindex(sim.t))
        @test length(sim.stats[:volumes]) == length(sim.t)
        @test all(k -> length(sim.stats[:volumes][k]) == length(sim.x[k]) == length(sim.stats[:particle_orders][k]), eachindex(sim.t))
        @test sum(v[1] for v in sim.stats[:volumes][end]) ≈ 1.0 rtol = 1e-2         # (the unit square, periodic)
        @test all(o -> o[1] >= 1 && isinteger(o[1]), sim.stats[:particle_orders][end])
        @test calculate_hash(params) == calculate_hash(merge(params, Dict{Symbol, Any}()))   # (the default enters no parameter)
        # the fields named by the key (a name, a tuple, none); an unknown one fails the run
        sim2 = run_direct_simulation(merge(params, Dict{Symbol, Any}(:snapshot_fields => (:neighbor_counts, :tags))))
        @test sim2 !== nothing && !haskey(sim2.stats, :volumes) && haskey(sim2.stats, :tags)
        @test all(c -> c[1] > 0, sim2.stats[:neighbor_counts][1]) && all(t -> t[1] == 0, sim2.stats[:tags][1])   # (interior only)
        sim3 = run_direct_simulation(merge(params, Dict{Symbol, Any}(:snapshot_fields => ())))
        @test sim3 !== nothing && !haskey(sim3.stats, :volumes) && !haskey(sim3.stats, :particle_orders) && haskey(sim3.stats, :Runtime)
        sim4 = run_direct_simulation(merge(params, Dict{Symbol, Any}(:snapshot_fields => :volumes, :remove_ghosts => false)))
        @test sim4 !== nothing && haskey(sim4.stats, :volumes) && length(sim4.stats[:volumes][1]) == length(sim4.x[1])
        bad = @test_logs (:error,) match_mode = :any run_direct_simulation(merge(params, Dict{Symbol, Any}(:snapshot_fields => (:nope,))))
        @test bad === nothing
        @test_throws ArgumentError HC._snapshot_fields(Dict{Symbol, Any}(:snapshot_fields => "volumes"))
        # a field of one's own: a method of `snapshot_field` (here the first coordinate, aligned with the stored positions)
        @eval HC.snapshot_field(::Val{:x1_test}, pg::ParticleGrid) = [p[1] for p in HC.host_view(pg.core.positions, pg.meta.N)]
        sim5 = run_direct_simulation(merge(params, Dict{Symbol, Any}(:snapshot_fields => (:x1_test,))))
        @test sim5 !== nothing && all(k -> [v[1] for v in sim5.stats[:x1_test][k]] == [x[1] for x in sim5.x[k]], eachindex(sim5.t))
        # the dataset is solve_equation's: the run's parameters, its metadata, the extent of the grid's domain
        @test sim isa LSimData && sim.params == params
        @test sim.metadata[:steps] == sim.stats[:k_step][1] && sim.metadata[:finite] && !sim.metadata[:stopped_early]
        @test sim.domain.mins[1:2] == [0.0, 0.0] && sim.domain.maxs[1:2] == [1.0, 1.0]           # (then the time axis)
        # what a snapshot stores of a state (`snapshot_state`: the kinetic and BGK runners store the moments)
        st = [State{2, Float64}(1.0, 2.0), State{2, Float64}(3.0, 4.0)]
        @test HC._stored_states(identity, view(st, 1:2)) == st
        @test HC._stored_states(u -> SVector(sum(u)), view(st, 1:2)) == [SVector(3.0), SVector(7.0)]
    end

    @testset "Initial conditions (2D linear advection)" begin
        cases = [
            ("Box", true, Dict{Symbol, Any}(:IC_name => :box, :IC_u_bg => (0.1,), :IC_u_box => (1.0,),
                                            :IC_mins => (0.25, 0.25), :IC_maxs => (0.75, 0.75))),
            ("Gauss", true, Dict{Symbol, Any}(:IC_name => :gauss, :IC_a => (1.0,), :IC_b => (0.5, 0.5), :IC_width => 0.1)),
            ("Sine", true, Dict{Symbol, Any}(:IC_name => :sine, :IC_a => (1.0,), :IC_period => (1.0, 1.0), :IC_c_offset => (0.5,))),
            ("Riemann", false, Dict{Symbol, Any}(:IC_name => :riemann, :IC_uL => (1.0,), :IC_uR => (0.0,),
                                                 :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 1.0))),
            ("Smoothed Riemann", false, Dict{Symbol, Any}(:IC_name => :s_riemann, :IC_uL => (1.0,), :IC_uR => (0.0,),
                                                          :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 0.0), :IC_width => 0.05)),
            ("Quadrant Riemann", false, Dict{Symbol, Any}(:IC_name => :q_riemann, :IC_p0 => (0.5, 0.5),
                                                          :IC_states => ((1.0,), (2.0,), (3.0,), (4.0,)))),
        ]

        @testset "IC: $name" for (name, periodic, ic) in cases
            params = merge(linear_2d_base(periodic), ic, UPWIND1)
            exact = analytical_solution(params)
            sim = run_direct_simulation(params)
            @test sim !== nothing
            if sim !== nothing
                x0, u0 = sim.x[1], sim.u[1]
                # The IC was actually applied to every particle
                @test all(i -> isapprox(u0[i][1], exact(spacetime(x0[i], 0.0))[1]; atol = 1e-12), eachindex(x0))

                # The run reaches tmax, stays finite and (nearly) inside the initial bounds
                @test sim.t[end] ≈ params[:tmax]
                lo, hi = extrema(u[1] for u in u0)
                slack = 0.05 * (hi - lo) + 1e-12
                uend = [u[1] for u in sim.u[end]]
                @test all(isfinite, uend)
                @test lo - slack <= minimum(uend)
                @test maximum(uend) <= hi + slack
            end
        end
    end

    @testset "Snapshot bookkeeping" begin
        params = merge(linear_1d_gauss(50; tmax = 0.1), UPWIND1)
        params[:snapshots] = 4
        sim = run_direct_simulation(params)
        @test sim !== nothing
        if sim !== nothing
            @test length(sim.t) == 5
            @test sim.t[1] == 0
            @test sim.t[end] ≈ 0.1
            @test issorted(sim.t)
            @test all(k -> sim.t[k] >= (k - 1) * 0.1 / 4 - 1e-12, eachindex(sim.t))
            @test all(x -> length(x) == length(sim.x[1]), sim.x)
            @test sim.x[1] == sim.x[end]   # Grid_mover = :none keeps particles fixed
        end
    end

    @testset "Snapshot times of a fixed step: reached up to round-off ($T)" for (T, dt) in ((Float64, 0.1), (Float32, 0.01f0))
        # the summed time of a step that divides the snapshot interval falls short of a snapshot time by round-off (8 steps
        # of 0.1 are 0.7999999999999999; 100 steps of 0.01f0 are 0.99999934): the snapshot was stored one step late (no
        # snapshot at 0.8 and the final time twice in Float64, every snapshot a step late in Float32)
        p = merge(linear_1d_gauss(20; tmax = 1.0), UPWIND1, Dict{Symbol, Any}(:PDE_velocities => ((0.1,),), :snapshots => 10,
                                                                               :Time_dt => dt, :T => T, :Weight_range => 2.5))
        delete!(p, :Time_CFL)
        sim = run_direct_simulation(p)
        @test sim !== nothing
        sim === nothing || @test maximum(abs.(sim.t .- (0:0.1:1))) < (T === Float64 ? 1e-12 : 1e-5)
    end

    @testset "The runners: the final time from either key, the block keys, an interrupt" begin
        # `:Time_tmax` alone (the plain `:tmax` was looked up although the namespaced key overrides it: a KeyError)
        p = merge(linear_1d_gauss(20; tmax = 0.1), UPWIND1)
        only_ns = merge(p, Dict{Symbol, Any}(:Time_tmax => 0.05))
        sim = run_direct_simulation(only_ns)
        @test sim !== nothing && sim.t[end] ≈ 0.05                      # (the namespaced key wins)
        delete!(only_ns, :tmax)
        sim = run_direct_simulation(only_ns)
        @test sim !== nothing && sim.t[end] ≈ 0.05
        @test HC._tmax(Dict{Symbol, Any}(), Dict{Symbol, Any}(:tmax => 2)) == 2
        @test_throws ArgumentError HC._tmax(Dict{Symbol, Any}(), Dict{Symbol, Any}())
        # the keys of the block form are refused by the kinetic runner as by the direct one (they were ignored)
        vels, idx = generate_relax_params(2.0, 1, 1)
        kin = merge(burgers_1d_gauss(40; tmax = 0.01), last(create_method(:ARS222, :MUSCL, 2)),
                    Dict{Symbol, Any}(:Kinetic_velocities => vels, :Kinetic_indices => idx, :Kinetic_epsilon => 1e-6))
        for (key, val) in ((:PDE_block_width, 8), (:PDE_devices, (0,)), (:PDE_blocks_per_launch, 2))
            bad = @test_logs (:error, r"Kinetic Simulation") match_mode = :any run_kinetic_simulation(merge(kin, Dict{Symbol, Any}(key => val)))
            @test bad === nothing
        end
        # Ctrl-C is not a failed run: the runners pass an InterruptException on (it ended only the current run of a sweep)
        old = HC._INTERRUPT_EXCEPTION[]
        try
            # (step 1: the kinetic run here takes a single step, 0.4 Δx / 2 = tmax)
            HC._INTERRUPT_AT_STEP[], HC._INTERRUPT_EXCEPTION[] = 1, InterruptException()
            @test_throws InterruptException run_direct_simulation(p)
            @test_throws InterruptException run_kinetic_simulation(kin)
            @test_throws InterruptException run_bgk_simulation(bgk_wave_params(16; tau = 1e-2, stepper = :ARS222, order = 2))
        finally
            HC._INTERRUPT_AT_STEP[], HC._INTERRUPT_EXCEPTION[] = 0, old
        end
    end

    @testset "Early stop is reported, snapshots = 0 is rejected" begin
        # Sod with MUSCL2 and no limiter at CFL 4 blows up in the first step: the loop stops with a warning
        # (instead of silently), records no NaN time and the runner still returns the data up to that point.
        sod = euler_1d_sod()
        p = merge(sod.shared, sod.methods[:RK2MUSCL2_VK], Dict{Symbol, Any}(:Grid_Ns => (100,), :Time_CFL => 4.0,
                  :Limiter_name => :none, :tmax => 0.2, :snapshots => 4))
        sim = @test_logs (:warn, r"solve_equation stopped at t = .* before tmax") match_mode = :any run_direct_simulation(p)
        @test sim !== nothing
        if sim !== nothing
            @test all(isfinite, sim.t)
            @test sim.t[end] < 0.2
        end

        # A non-finite step (here a NaN fixed dt) stops at once without recording a NaN time
        pn = merge(linear_1d_gauss(50), UPWIND1, Dict{Symbol, Any}(:Time_dt => NaN))
        delete!(pn, :Time_CFL)
        simn = @test_logs (:warn, r"time step is not finite") match_mode = :any run_direct_simulation(pn)
        @test simn !== nothing && simn.t == [0.0, 0.0]

        # Blow-ups the step doesn't see (constant wave speeds): unstable linear advection at CFL 5 first grows
        # (warned once), then overflows; the run stops at the first non-finite snapshot
        pb = merge(linear_1d_gauss(50; tmax = 100.0), UPWIND1, Dict{Symbol, Any}(:Time_CFL => 5.0, :snapshots => 10))
        logsb, simb = Test.collect_test_logs(() -> run_direct_simulation(pb))
        warnsb = [l.message for l in logsb if l.level == Base.CoreLogging.Warn]
        @test simb !== nothing && all(isfinite, simb.t) && simb.t[end] < 100.0
        @test simb.metadata[:stopped_early] && simb.metadata[:t_final] == simb.t[end]   # findable later
        # each blow-up is reported once: the growth warning and one stop (the final slot of a stopped run is not
        # checked again; it used to repeat "not finite" without "stopped before tmax")
        @test length(warnsb) == 2 && occursin("times larger than at t = 0", warnsb[1]) && occursin("stopped before tmax", warnsb[2])
        # ... also when the final slot is the only one after t = 0
        pb1 = merge(pb, Dict{Symbol, Any}(:snapshots => 1))
        simb1 = @test_logs (:warn, r"is not finite \(blown up\)") match_mode = :any run_direct_simulation(pb1)
        # reaches tmax with a non-finite state: findable by :finite, not by :stopped_early
        @test simb1 !== nothing && !simb1.metadata[:stopped_early] && !simb1.metadata[:finite]
        # A NaN state has an infinite CFL step (NaN wave speeds are skipped): it stops, it doesn't jump to tmax
        pnan = merge(burgers_1d_gauss(50), UPWIND1, Dict{Symbol, Any}(:IC_a => (NaN,), :snapshots => 1))
        logsnan, simnan = Test.collect_test_logs(() -> run_direct_simulation(pnan))
        @test count(l -> l.level == Base.CoreLogging.Warn, logsnan) == 1
        @test any(l -> occursin("is not finite (blown up)", l.message), logsnan)
        @test simnan !== nothing && simnan.t[end] == 0.0
        # An infinite CFL number is a configuration error: it stops at once instead of one silent step to tmax
        pcfl = merge(linear_1d_gauss(50), UPWIND1, Dict{Symbol, Any}(:Time_CFL => Inf))
        simcfl = @test_logs (:warn, r"from the CFL number Inf, which must be positive and finite") match_mode = :any run_direct_simulation(pcfl)
        @test simcfl !== nothing && simcfl.t == [0.0, 0.0]
        # A fixed-step blow-up with snapshots = 1 (the final slot is the only check): Sod without limiter at dt = 0.05
        sod1 = euler_1d_sod()
        pf = merge(sod1.shared, sod1.methods[:RK2MUSCL2_VK], Dict{Symbol, Any}(:Grid_Ns => (100,), :Time_dt => 0.05,
                   :Limiter_name => :none, :tmax => 0.2, :snapshots => 1))
        delete!(pf, :Time_CFL)
        simf = @test_logs (:warn, r"not finite") match_mode = :any run_direct_simulation(pf)
        @test simf !== nothing && !simf.metadata[:finite]
        # An infinite fixed step is not a step
        pinf = merge(linear_1d_gauss(50), UPWIND1, Dict{Symbol, Any}(:Time_dt => Inf))
        delete!(pinf, :Time_CFL)
        siminf = @test_logs (:warn, r"time step is not finite") match_mode = :any run_direct_simulation(pinf)
        @test siminf !== nothing && siminf.t == [0.0, 0.0]
        # A step below the resolution of the time itself (Float32: 4 eps tmax) is a collapse and is
        # reported: such a run used to end through the end-of-run test, without a message and before tmax
        p32 = merge(linear_1d_gauss(50), UPWIND1, Dict{Symbol, Any}(:T => Float32, :Time_dt => 2.0f-8))    # (tmax = 0.1: between 1e-12 tmax and 4 eps tmax = 4.8e-8)
        delete!(p32, :Time_CFL)
        sim32 = @test_logs (:warn, r"time step is collapsed") match_mode = :any run_direct_simulation(p32)
        @test sim32 !== nothing && sim32.t[end] == 0 && sim32.metadata[:stopped_early]

        # No fixed time scale: tmax = 1e-13 is integrated (the absolute round-off end 1e-12 returned the IC at t = 0)
        ptiny = merge(linear_1d_gauss(50; tmax = 1e-13), UPWIND1)
        simtiny = run_direct_simulation(ptiny)
        @test simtiny !== nothing && simtiny.t[end] ≈ 1e-13

        # No wave moves (zero velocity: infinite CFL step): the run reaches tmax without a warning
        pz = merge(linear_1d_gauss(50), UPWIND1, Dict{Symbol, Any}(:PDE_velocities => ((0.0,),)))
        logs, simz = Test.collect_test_logs(() -> run_direct_simulation(pz))
        @test simz !== nothing && simz.t[end] ≈ 0.1
        @test !any(l -> l.level >= Base.CoreLogging.Warn, logs)

        p0 = merge(linear_1d_gauss(50), UPWIND1)
        p0[:snapshots] = 0
        logs, sim0 = Test.collect_test_logs(() -> run_direct_simulation(p0))
        @test sim0 === nothing
        errs = [first(l.kwargs[:exception]) for l in logs if haskey(l.kwargs, :exception)]
        @test length(errs) == 1 && errs[1] isa ArgumentError && occursin("snapshots must be ≥ 1", errs[1].msg)
    end

    @testset "Convergence order: $label" for (label, method, min_order) in [
        ("RK2 Upwind1", last(create_method(:RK2, :Upwind, 1; Scheme_upwind_alg_nd = :Classic)), 0.7),
        ("RK2 MUSCL2",  last(create_method(:RK2, :MUSCL, 2)), 1.8),
        ("RK4 MUSCL4",  last(create_method(:RK4, :MUSCL, 4)), 3.5),
    ]
        # Measured on N = 100 → 200: 0.80, 2.06, 4.36
        errs = [first(l1_error(merge(linear_1d_gauss(N), method))) for N in (100, 200)]
        @test all(isfinite, errs)
        observed = log2(errs[1] / errs[2])
        @info "Observed convergence order" label errs observed
        @test observed > min_order
    end

    @testset "Burgers (smooth, pre-shock) vs exact: $label" for (label, method) in [
        ("direct RK2 MUSCL2",     last(create_method(:RK2, :MUSCL, 2))),
        ("kinetic ARS222 MUSCL2", last(create_method(:ARS222, :MUSCL, 2))),
    ]
        vels, idx = generate_relax_params(2.0, 1, 1)
        params = merge(burgers_1d_gauss(200), method, Dict{Symbol, Any}(
            :Kinetic_velocities => vels, :Kinetic_indices => idx, :Kinetic_epsilon => 1e-6))
        err, sim = l1_error(params)
        @test sim !== nothing
        @test err < 0.03
    end

    @testset "Sod shock tube: every configured method vs exact" begin
        config = euler_1d_sod()
        γ = config.shared[:PDE_gamma]
        cases = sort!([(k, v) for (k, v) in config.methods if haskey(v, :Time_stepper)]; by = first)

        @testset "$name" for (name, m) in cases
            err, sim = l1_error(merge(config.shared, m))
            @test sim !== nothing
            @test err < 0.1
            if sim !== nothing
                us = sim.u[end]
                @test minimum(u -> u[1], us) > 0                                          # density
                @test minimum(u -> (γ - 1) * (u[3] - 0.5 * u[2]^2 / u[1]), us) > 0        # pressure
            end
        end
    end

    @testset "MOODu3 through the runner (Sod): the Euler terms inside the flag kernel" begin
        # the configured MOOD method with the criterion replaced: `:U3` takes the non-advective terms of the Euler
        # equations (`nonadvective_rate`, `state_scale`) with the gradients the scheme cached
        config = euler_1d_sod()
        γ  = config.shared[:PDE_gamma]
        m2 = first(v for (_, v) in sort!(collect(config.methods); by = first) if get(v, :MOOD_criterion, :none) === :U2)
        m3 = merge(m2, Dict{Symbol, Any}(:MOOD_criterion => :U3))
        err2, sim2 = l1_error(merge(config.shared, m2))
        err3, sim3 = l1_error(merge(config.shared, m3))
        @test sim3 !== nothing && err3 < 0.1
        @test err3 < 1.2 * err2                                                           # as accurate as with :U2 at shocks
        us = sim3.u[end]
        @test minimum(u -> u[1], us) > 0 && minimum(u -> (γ - 1) * (u[3] - 0.5 * u[2]^2 / u[1]), us) > 0
        # bounded like :U2: no density beyond the initial range by more than 1 % of the jump
        ρ0 = extrema(u -> u[1], sim3.u[1])
        @test maximum(u -> u[1], us) < ρ0[2] + 0.01 * (ρ0[2] - ρ0[1]) && minimum(u -> u[1], us) > ρ0[1] - 0.01 * (ρ0[2] - ρ0[1])
    end

    @testset "The MOOD criteria from the literature through the runner (Sod)" begin
        # HyperCloudCore's comparison criteria with the hooks of the Euler equations: the range-relaxed maximum
        # principle (:NAD; on density and pressure with a second pass: the reference detector of eMOOD), the minimum
        # principle of the specific entropy (:SMIN), the entropy-production indicator of eMOOD (:SPROD), and the
        # maximum principle with the u2 detection on the density behind GP-MOOD's shock detection (:MOOD_shock_only)
        config = euler_1d_sod()
        γ  = config.shared[:PDE_gamma]
        m2 = first(v for (_, v) in sort!(collect(config.methods); by = first) if get(v, :MOOD_criterion, :none) === :U2)
        err2, _ = l1_error(merge(config.shared, m2))
        variants = (Dict{Symbol, Any}(:MOOD_criterion => :NAD),
                    Dict{Symbol, Any}(:MOOD_criterion => :NAD, :MOOD_primitive => true, :MOOD_components => (1, 3), :MOOD_epsilon2 => 0.1),
                    Dict{Symbol, Any}(:MOOD_criterion => :SMIN),
                    Dict{Symbol, Any}(:MOOD_criterion => :SPROD, :MOOD_beta => 1e-5),
                    Dict{Symbol, Any}(:MOOD_criterion => :SPROD, :MOOD_beta => 1e-2, :MOOD_entropy_scaling => :none, :MOOD_beta2_factor => 2),
                    Dict{Symbol, Any}(:MOOD_criterion => :U2, :MOOD_plateau => 0, :MOOD_components => 1, :MOOD_shock_only => true))
        for v in variants
            err, sim = l1_error(merge(config.shared, m2, v))
            @test sim !== nothing
            sim === nothing && continue
            us = sim.u[end]
            @test all(u -> all(isfinite, u), us) && err < 3 * err2                    # a shock tube of the same quality class
            @test minimum(u -> u[1], us) > 0 && minimum(u -> (γ - 1) * (u[3] - 0.5 * u[2]^2 / u[1]), us) > 0
        end
        # with the diagnostics the entropy criteria report their own reason
        sim = run_sim(merge(config.shared, m2, Dict{Symbol, Any}(:MOOD_criterion => :SMIN, :MOOD_diagnostics => true, :snapshots => 2)))
        @test sim !== nothing
        if sim !== nothing
            bits = reduce(|, Int.([v[1] for v in sim.stats[:mood_reasons][end]]))
            @test bits & mood_reasons().entropy != 0 && bits & mood_reasons().dmp == 0
        end
    end

    @testset "MOOD diagnostics through the runner (:MOOD_diagnostics): what was rejected and why, per snapshot interval" begin
        config = euler_1d_sod()
        m2 = first(v for (_, v) in sort!(collect(config.methods); by = first) if get(v, :MOOD_criterion, :none) === :U2)
        p  = merge(config.shared, m2, Dict{Symbol, Any}(:MOOD_criterion => :U3, :snapshots => 4))
        sim0 = run_sim(p)
        sim  = run_sim(merge(p, Dict{Symbol, Any}(:MOOD_diagnostics => true)))
        @test sim !== nothing && sim0 !== nothing
        # recording changes nothing of the run, and a run without it stores none of the fields
        @test sim.u == sim0.u && sim.t == sim0.t && !any(n -> haskey(sim0.stats, n), HC.MOOD_DIAGNOSTIC_FIELDS)
        @test !haskey(sim0.metadata, :mood_diagnostics)
        @test calculate_hash(merge(p, Dict{Symbol, Any}(:MOOD_diagnostics => true))) != calculate_hash(p)   # (another dataset)
        st, reg = sim.stats, sim.domain.stat_registry
        @test all(n -> haskey(st, n) && reg[n] == :all && length(st[n]) == length(sim.t), HC.MOOD_DIAGNOSTIC_FIELDS)
        @test all(n -> all(k -> length(st[n][k]) == length(sim.x[k]), eachindex(sim.t)), HC.MOOD_DIAGNOSTIC_FIELDS)
        val(n, k) = [v[1] for v in st[n][k]]
        # the record of an interval: zeros at t = 0, the steps of the intervals add up to the run's
        @test all(n -> n === :mood_transport || all(iszero, val(n, 1)), HC.MOOD_DIAGNOSTIC_FIELDS) && all(isnan, val(:mood_transport, 1))
        @test sum(val(:mood_steps, k)[1] for k in eachindex(sim.t)) == st[:k_step][1]
        @test all(k -> allequal(val(:mood_steps, k)), eachindex(sim.t))
        # the shock and the contact are rejected in every interval: DMP violations next to a jump, order drops, lowered edges
        R = mood_reasons()
        for k in 2:length(sim.t)
            rej, drops = val(:mood_rejections, k), val(:mood_drops, k)
            @test sum(rej) > 0 && sum(drops) > 0 && rej == drops .+ val(:mood_floor_rejections, k)
            bits = reduce(|, Int.(val(:mood_reasons, k)))
            @test bits & R.dmp != 0 && bits & R.near_jump != 0 && bits & R.unspecified == 0
            @test all(i -> (rej[i] > 0) == (val(:mood_component, k)[i] > 0), eachindex(rej)) && all(c -> 0 <= c <= 3, val(:mood_component, k))
            @test all(val(:mood_lowered_steps, k) .>= val(:mood_dropped_steps, k)) && all(val(:mood_dropped_steps, k) .<= val(:mood_steps, k))
            @test all(i -> rej[i] == 0 || val(:mood_violation, k)[i] > 0, eachindex(rej))
        end
        # the smooth parts of the tube (the far ends) are never rejected
        far = [i for i in eachindex(sim.x[end]) if abs(sim.x[end][i][1]) > 0.45]
        @test !isempty(far) && all(k -> all(iszero, val(:mood_rejections, k)[far]), eachindex(sim.t))
        # the rejections per component of every interval, with the names of the reason bits, in the metadata
        md = sim.metadata[:mood_diagnostics]
        @test md[:components] == 3 && md[:blocks] == 1 && md[:reasons][:dmp] == R.dmp && length(md[:reasons]) == length(R)
        @test length(md[:component_rejections]) == length(sim.t) && all(c -> length(c) == 3, md[:component_rejections])
        @test all(iszero, md[:component_rejections][1]) && all(k -> sum(md[:component_rejections][k]) >= sum(val(:mood_rejections, k)), 2:length(sim.t))
        # a diagnostic field without the record is refused; naming some stores only those
        bad = @test_logs (:error,) match_mode = :any run_sim(merge(p, Dict{Symbol, Any}(:snapshot_fields => (:volumes, :mood_drops))))
        @test bad === nothing
        sim2 = run_sim(merge(p, Dict{Symbol, Any}(:MOOD_diagnostics => true, :snapshot_fields => (:mood_drops,))))
        @test sim2 !== nothing && haskey(sim2.stats, :mood_drops) && !haskey(sim2.stats, :mood_reasons) && !haskey(sim2.stats, :volumes)
        @test [v[1] for v in sim2.stats[:mood_drops][end]] == val(:mood_drops, length(sim.t)) && haskey(sim2.metadata, :mood_diagnostics)
        # a method without MOOD has nothing to record: with the key its run stores no diagnostic field, also not a picked
        # one (the methods of a sweep share the key), and says so; the run is the one without the key
        mv = first(v for (_, v) in sort!(collect(config.methods); by = first) if get(v, :MOOD_criterion, :none) === :none && haskey(v, :Time_stepper))
        pv = merge(config.shared, mv, Dict{Symbol, Any}(:snapshots => 2))
        sim_v0 = run_sim(pv)
        for extra in (Dict{Symbol, Any}(), Dict{Symbol, Any}(:snapshot_fields => (:volumes, :mood_drops, :mood_reasons)))
            pd = merge(pv, Dict{Symbol, Any}(:MOOD_diagnostics => true), extra)
            sim_v = @test_logs (:info, r"no MOOD") match_mode = :any min_level = Base.CoreLogging.Info run_sim(pd)
            @test sim_v !== nothing && sim_v.u == sim_v0.u && haskey(sim_v.stats, :volumes)
            @test !any(n -> haskey(sim_v.stats, n), HC.MOOD_DIAGNOSTIC_FIELDS) && !haskey(sim_v.metadata, :mood_diagnostics)
        end
        # naming a diagnostic field without asking for the diagnostics: the error names what is missing
        pgf = ParticleGrid(get_rectangular_domain(Float64, (0.0,), (1.0,); is_periodic = true), (0.1,), ExponentialWeightFunction(1.0, 0.25), 1)
        err = try HC._field_storage((:volumes, :mood_drops), pgf, 2); "" catch e; sprint(showerror, e) end
        @test occursin(":mood_drops", err) && occursin(":MOOD_diagnostics => true", err) && occursin("method with MOOD", err)
        @test first.(HC._field_storage((:volumes, :mood_drops), pgf, 2; requested = true)) == [:volumes]
        @test_throws ArgumentError HC._field_storage((:nope,), pgf, 2; requested = true)
    end

    @testset "Float32 end-to-end" begin
        p64 = merge(linear_1d_gauss(100), UPWIND1)
        p32 = merge(p64, Dict{Symbol, Any}(:T => Float32))
        err64, _   = l1_error(p64)
        err32, s32 = l1_error(p32)
        @test s32 !== nothing
        @test isfinite(err32)
        @test abs(err32 - err64) < 1e-3
    end

    @testset "Lagrangian mover uses the PDE's fluid velocity" begin
        config = euler_1d_sod()
        params = merge(config.shared, config.methods[:RK2MUSCL2_U1_EPD1], Dict{Symbol, Any}(:Grid_mover => :lagrangian))
        err, sim = l1_error(params)
        @test sim !== nothing
        @test err < 0.1
        sim === nothing || @test sim.x[end] != sim.x[1]           # the particles moved with the flow
    end

    @testset "Execution backend helpers" begin
        @test storage_for(PolyesterBackend()) === Array
        @test storage_for(ThreadsBackend()) === Array
        @test storage_for(KABackend(HyperCloudCore.KA.CPU())) === Array
        previous = get_backend()
        @test with_backend(get_backend, ThreadsBackend()) isa ThreadsBackend
        @test_throws ErrorException with_backend(() -> error("boom"), ThreadsBackend())
        @test get_backend() === previous                            # restored, also after an error
    end

    @testset "Memory limit" begin
        params = merge(linear_1d_gauss(100), UPWIND1)
        try
            set_memory_limit!(64 * 2^20; tolerance = 0.1)
            @test get_memory_limit() == (; limit = 64 * 2^20, tolerance = 0.1, slots_per_particle = nothing)
            sim = run_sim(params)
            @test sim !== nothing
            if sim !== nothing
                @test sim.stats[:reserved_particles][1] >= length(sim.x[end])
                @test sim.stats[:reserved_bytes][1] <= 0.9 * 64 * 2^20
            end
            set_memory_limit!(10_000)                               # cannot hold 100 particles
            @test (@test_logs (:error, r"Error during Direct Simulation") match_mode = :any run_sim(params)) === nothing
        finally
            set_memory_limit!(nothing)
        end
        @test get_memory_limit() === nothing
        @test_throws ArgumentError set_memory_limit!(0)
    end

    @testset "Spherical WENO & progress logging" begin
        # Disable the progress bar and force frequent @info logs
        enable_progress_bar!(false)
        set_progress_interval!(0.001)
        try
            params = Dict{Symbol, Any}(
                :PDE_name => :linear, :PDE_velocities => ((1.0,),),
                :sim_func_name => :run_direct_simulation,
                :tmax => 0.05, :snapshots => 2,
                :Grid_domain => :spherical, :Grid_mins => (0.1,), :Grid_maxs => (1.0,),
                :Grid_Ns => (250,),   # large enough that the ETA log fires
                :Grid_periodic => false, :Grid_randomness_factor => (0.0,), :Grid_seed => 42, :Grid_mover => :none,
                :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
                :IC_name => :gauss, :IC_a => (1.0,), :IC_b => (0.5,), :IC_width => 0.1,
                :Time_CFL => 0.1, :Time_stepper => :RK2,
                :Scheme_name => :WENO, :Scheme_order => 2, :Scheme_MLS_order => 0,
                :Flux_name => :Upwind, :Limiter_name => :none,
                :MOOD_criterion => :none,
            )

            @test_logs (:info, r"Using .* for parallel runs!") (:info, r"Simulation Progress: .*") match_mode = :any begin
                sim = run_direct_simulation(params)
                @test sim !== nothing
                @test sim.t[end] ≈ 0.05
                @test length(sim.x[end]) == 251
            end
        finally
            enable_progress_bar!(true)
            set_progress_interval!(1.0)
        end
    end

    @testset "run_all_simulations driver (with stats)" begin
        methods = Dict{Symbol, Dict{Symbol, Any}}(
            :analytical_solution => Dict{Symbol, Any}(),
            :Upwind => copy(UPWIND1),
        )
        conf = SimulationConfig(linear_1d_gauss(50), methods, [:analytical_solution, :Upwind];
                                reference = :analytical_solution)
        old_path = get_save_path()
        set_save_path!(mktempdir())          # never reuse or write results in the working directory
        try
            summary = run_all_simulations(conf; force_overwrite = true, calculate_stats = true)
            tasks = generate_tasks(conf)
            @test length(tasks) == 1                                   # the reference method is not run
            @test length(summary.ran) == 1 && isempty(summary.failed) && isempty(summary.empty)
            p = only(tasks)
            @test does_sim_data_exist(p)
            if does_sim_data_exist(p)
                sim = load_sim_data(p, Val(:lagrangian))
                @test sim.t[end] ≈ 0.1
                # the runner's metadata comes back with the data, next to PDEStudioCore's provenance
                md = sim.metadata
                @test md[:hypercloudcore] == string(pkgversion(HyperCloudCore)) && md[:stopped_early] == false && md[:finite]
                @test md[:steps] > 0 && md[:t_final] ≈ 0.1 && md[:float_type] == "Float64"
                @test md[:provenance][:solver_module] == "HyperCloud"
                # a second run is cached
                @test length(run_all_simulations(conf; calculate_stats = false).cached) == 1
                exact = analytical_solution(p)
                xs, us = sim.x[end], sim.u[end]
                err = sum(i -> abs(exact(spacetime(xs[i], sim.t[end]))[1] - us[i][1]), eachindex(xs)) / length(xs)
                @test err < 0.15                                      # Upwind1 at N = 50: 0.079
            end
        finally
            set_save_path!(old_path)
        end
    end
end
