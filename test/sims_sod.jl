# Group `examples`: the methods of the `euler_1d_sod` example on the full Sod tube, and the MOOD criteria and
# diagnostics through the runner on it. (In the group of the examples: the example's check compiles the same methods.)

@testset "Simulations" begin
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
end
