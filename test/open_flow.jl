function open_flow_channel_params()
    Dict{Symbol,Any}(
        :PDE_name => :bgk, :PDE_D => 2, :PDE_gamma => 2.0, :PDE_Nv => 8, :PDE_vmax => 4.144547186125894,
        :PDE_velocity_grid => :gauss_hermite, :PDE_tau => 0.02, :PDE_block_width => 8,
        :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0), :Grid_maxs => (0.5, 0.25), :Grid_Ns => (12, 6),
        :Grid_periodic => false, :Grid_randomness_factor => (0.0, 0.0), :Grid_mover => :none,
        :Grid_bc => Dict(1 => FixedDirichlet(), 2 => FixedDirichlet(), 3 => diffuse_wall(1.0), 4 => diffuse_wall(1.0)),
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
        :IC_name => :sine, :IC_a => (0.0, 0.0, 0.0, 0.0), :IC_period => (1.0, 1.0), :IC_c_offset => (1.0, 0.0, 0.0, 1.0),
        :Time_stepper => :ARS222, :Time_dt => 0.005, :Scheme_name => :MUSCL, :Scheme_order => 2,
        :Flux_name => :Rusanov, :Limiter_name => :none, :MOOD_criterion => :none,
        :Boundary_open_flow => Dict{Symbol,Any}(
            :interval => 0.012, :yspan => (0.0, 0.25), :temperature => 1.0,
            :inlet => Dict{Symbol,Any}(:tag => 1, :x => 1/12, :velocity => 0.15),
            :outlet => Dict{Symbol,Any}(:tag => 2, :x => 5/12, :density => 1.0),
            :sections => (0.08, 0.42), :probes => ((0.08, 0.125), (0.42, 0.125))),
        :tmax => 0.037, :snapshots => 2, :remove_ghosts => false, :snapshot_fields => (:tags,),
        :sim_func_name => :run_simulation)
end

# CPU oracle for the chunked host hook: evaluate the fits of full-cloud moments at the end of each
# local-time solve, use the standard equilibrium, and write the ghost blocks directly on the host.
function open_flow_host_reference(params)
    core = HyperCloudCore
    c = HC._open_flow_options(params, Float64)
    conf = HC._namespaces(params)
    ctx = Dict{Symbol, Any}(:T => Float64, :Storage => Array, :D => 2)
    eq = build_equation(conf.PDE, ctx)
    ctx[:Tableau] = build_tableau(conf.Time, ctx)
    run, ic = HC._setup!(ctx, HC._BGK(), eq, conf, params)
    return HC._build_run_domain(conf.Grid, ctx) do geom
        ctx[:Domain], ctx[:WeightConf] = geom, conf.Weight
        pg = HC._build_grid(run, conf.Grid, ctx)
        ctx[:Flux] = HC._run_flux(conf.Flux, ctx)
        ctx[:Limiter] = build_limiter(conf.Limiter, ctx)
        ctx[:MOOD] = build_mood(conf.MOOD, ctx)
        ctx[:Scheme] = build_scheme(HC._scheme_conf(run, params), ctx)
        method, bs = HC._build_stepper!(ctx, run, conf, params, pg, ic, nothing)
        bk = run.bk
        N, r = pg.meta.N, pg.meta.R
        pos, isb, tags = map(a -> HC.host_view(a, N), (pg.core.positions, pg.core.is_boundary, pg.core.tags))
        lo = SVector(minimum(x -> x[1], pos), minimum(x -> x[2], pos))
        hi = SVector(maximum(x -> x[1], pos), maximum(x -> x[2], pos))
        bins = core._bin_points(pos, isb, N, lo, hi, r, pg.domain.L_wrap, pg.domain.invL_wrap)
        fit(vals, x) = first(core._fit_at(bins, pos, vals, SVector(x...), r, 1))
        times, history = [0.0], NamedTuple[]
        states() = [block_moments(bk, bs, i) for i in 1:N]
        ylo, yhi = c.ylo, c.yhi
        ys = range(ylo, yhi; length = 83)[2:end-1]
        while last(times) < params[:tmax]
            push!(times, min(params[:tmax], length(times) * c.interval))
            solve_equation(method, bk, pg, bs, times[end] - times[end-1], conf.Time[:dt];
                snapshots = 1, show_progress = false, snapshot_fields = (),
                reduce = (Y, N, nb, i) -> block_moments(bk, Y, N, nb, i))
            u = states()
            pressure = [SVector((eq.gamma - 1) * (v[4] - 0.5 * (v[2]^2 + v[3]^2) / v[1])) for v in u]
            mass_flux = [sum(y -> fit(u, (x, y))[2], ys) * step(ys) for x in c.sections]
            push!(history, (; pressure = [only(fit(pressure, p)) for p in c.probes], mass_flux))
            for i in 1:N
                isb[i] || continue
                tag, y = tags[i], pos[i][2]
                if tag == c.inlet.tag
                    d = fit(u, (c.inlet.x, clamp(y, ylo, yhi)))
                    ρ, vx, vy = d[1], ylo < y < yhi ? 4c.inlet.velocity * (y - ylo) * (yhi - y) / (yhi - ylo)^2 : 0.0, 0.0
                elseif tag == c.outlet.tag
                    d = fit(u, (c.outlet.x, clamp(y, ylo, yhi)))
                    ρ, vx, vy = c.outlet.density, d[2] / d[1], d[3] / d[1]
                else
                    continue
                end
                f, _ = equilibrium(eq, SVector(ρ, ρ * vx, ρ * vy, ρ * (c.temperature / (eq.gamma - 1) + 0.5 * (vx^2 + vy^2))))
                for b in 1:bs.nb
                    block_view(bs, b)[i] = SVector{8}(ntuple(j -> f[(b - 1) * 8 + j], 8))
                end
            end
        end
        return (; pos = collect(pos), u = states(), times = times[2:end], history)
    end
end

@testset "Lagged BGK open flow" begin
    params = open_flow_channel_params()
    reference = HC.with_backend(() -> open_flow_host_reference(params), PolyesterBackend())
    sim = run_simulation(params)
    @test sim !== nothing
    @test sim.x[end] == reference.pos
    @test maximum(norm, sim.u[end] .- reference.u) < 3e-12
    history = sim.metadata[:open_flow][:history]
    @test getproperty.(history, :time) == reference.times
    @test all(h.transfer_bytes == 145 for h in history)
    @test !sim.metadata[:open_flow][:converged]
    for (h, ref) in zip(history, reference.history)
        @test h.pressure ≈ ref.pressure atol=1e-13
        @test getproperty.(h.sections, :mass_flux) ≈ ref.mass_flux atol=1e-13
        @test all(s -> s.density_min <= s.density_max && s.velocity_min <= s.velocity_max, h.sections)
    end
    tags = first.(sim.stats[:tags][end])
    inlet = findall(==(1), tags)
    outlet = findall(==(2), tags)
    peak = params[:Boundary_open_flow][:inlet][:velocity]
    @test !isempty(inlet) && !isempty(outlet)
    v = [u[2] / u[1] for u in sim.u[end][inlet]]
    y = [clamp(x[2], 0.0, 0.25) for x in sim.x[end][inlet]]
    @test v ≈ 4peak .* y .* (0.25 .- y) ./ 0.25^2 atol=1e-13
    @test [u[1] for u in sim.u[end][outlet]] ≈ ones(length(outlet)) atol=1e-13
    @test maximum(abs, v) > 0.10

    # Restart after the first boundary write and before the second; the diagnostic history also resumes.
    for parts in (nothing, 2)
        p = parts === nothing ? params : merge(params, Dict{Symbol, Any}(:PDE_devices => parts))
        mktempdir() do dir
            straight = parts === nothing ? sim : run_simulation(p)
            if parts !== nothing
                @test straight !== nothing
                @test maximum(norm, straight.u[end] .- sim.u[end]) < 3e-12
                n = straight.metadata[:open_flow][:donors]
                @test all(h.transfer_bytes == 146 + 4n * sizeof(SVector{4, Float64}) for h in straight.metadata[:open_flow][:history])
            end
            set_checkpointing!(dir; every = 1e-9)
            try
                HC._INTERRUPT_AT_STEP[] = 5
                @test run_simulation(p) === nothing
                ck = HC._read_checkpoint(HC.run_checkpoint(p))
                @test ck["loop"].t > first(reference.times)
                @test getproperty.(ck["state"].open_history, :time) == reference.times[1:1]
                HC._INTERRUPT_AT_STEP[] = 0
                resumed = run_simulation(p)
                @test resumed !== nothing
                @test (resumed.x, resumed.u, resumed.t) == (straight.x, straight.u, straight.t)
                @test resumed.metadata[:open_flow] == straight.metadata[:open_flow]
                @test resumed.metadata[:restarts] == 1
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
        end
    end
end

@testset "Tagged force and steady stopping" begin
    p = open_flow_channel_params()
    p[:Grid_domain] = :shape
    p[:Grid_shape] = PolylineShape([(0.0, 0.0), (0.5, 0.0), (0.5, 0.25), (0.0, 0.25)],
                                  [(1, 2), (2, 3), (3, 4), (4, 1)]; tags = [3, 2, 4, 1])
    p[:Grid_geometry_check] = :off
    c = p[:Boundary_open_flow]
    c[:force_tag] = 2
    c[:stop] = Dict(:rtol => 1e4, :mean_velocity => 0.05, :velocity_rtol => 10.0)
    sim = run_simulation(p)
    @test sim !== nothing
    meta = sim.metadata[:open_flow]
    @test meta[:converged]
    @test sim.t[end] == 2c[:interval] < p[:tmax]
    @test length(meta[:history]) == 2
    @test first(meta[:history]).force[1] ≈ 0.25 atol=1e-12
    @test first(meta[:history]).force[2] ≈ 0.0 atol=1e-12
    @test all(h.transfer_bytes == 161 for h in meta[:history])

    c[:force_tag] = 4
    p[:Grid_bc][4] = diffuse_wall(1.0; conservative = true)
    @test run_simulation(p) === nothing
end
