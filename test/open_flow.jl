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
        ys = range(ylo, yhi; length = 83) # trapezoid over the full span, wall ends included
        while last(times) < params[:tmax]
            push!(times, min(params[:tmax], length(times) * c.interval))
            solve_equation(method, bk, pg, bs, times[end] - times[end-1], conf.Time[:dt];
                snapshots = 1, show_progress = false, snapshot_fields = (),
                reduce = (Y, N, nb, i) -> block_moments(bk, Y, N, nb, i))
            u = states()
            pressure = [SVector((eq.gamma - 1) * (v[4] - 0.5 * (v[2]^2 + v[3]^2) / v[1])) for v in u]
            mass_flux = [(sum(y -> fit(u, (x, y))[2], ys) - (fit(u, (x, ylo))[2] + fit(u, (x, yhi))[2]) / 2) * step(ys)
                         for x in c.sections]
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
        return (; pos = collect(pos), u = states(), times = times[2:end], history, gamma = eq.gamma)
    end
end

# Reorder a checkpoint without changing the state or the neighbour order within each row.
function reorder_open_checkpoint(ck, perm)
    offsets = [0; cumsum(ck.neighbor_counts)]
    slots = reduce(vcat, [(offsets[i] + 1):offsets[i + 1] for i in perm])
    fields = (:positions, :volumes, :is_boundary, :tags, :particle_orders, :normals,
              :wall_distances, :wall_curvatures, :rhos, :neighbor_counts)
    particles = NamedTuple{fields}(map(k -> getproperty(ck, k)[perm], fields))
    return merge(ck, particles, (; neighbor_indices = invperm(perm)[ck.neighbor_indices[slots]],
                                 neighbor_weights = ck.neighbor_weights[slots],
                                 neighbor_distances = ck.neighbor_distances[slots],
                                 blocks = vec(reshape(ck.blocks, ck.N, ck.nb)[perm, :])))
end

function test_open_flow_error(p, message)
    logs, sim = Test.collect_test_logs(() -> run_simulation(p))
    @test sim === nothing
    @test any(logs) do log
        err = get(log.kwargs, :exception, nothing)
        err !== nothing && occursin(message, sprint(showerror, first(err)))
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
    @test all(h.valid for h in history)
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

    selected = run_simulation(merge(params, Dict(:PDE_devices => [0])))
    @test (selected.x, selected.u, selected.t) == (sim.x, sim.u, sim.t)
    @test all(h.transfer_bytes == 145 for h in selected.metadata[:open_flow][:history])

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
                file = HC.run_checkpoint(p)
                ck = HC._read_checkpoint(file)
                @test ck["loop"].t > first(reference.times)
                @test getproperty.(ck["state"].open_history, :time) == reference.times[1:1]
                HC._INTERRUPT_AT_STEP[] = 0
                resumed = run_simulation(p)
                @test resumed !== nothing
                @test (resumed.x, resumed.u, resumed.t) == (straight.x, straight.u, straight.t)
                @test resumed.metadata[:open_flow] == straight.metadata[:open_flow]
                @test resumed.metadata[:restarts] == 1

                # Another build can produce an equivalent cloud ordered differently. Swap one inlet ghost
                # and one interior particle in the saved state to catch writes through stale ghost indices.
                saved = ck["state"].state
                i = findfirst(!, saved.is_boundary)
                j = findfirst(k -> saved.is_boundary[k] && saved.tags[k] == 1 && saved.positions[k][2] ≈ 0.125,
                              eachindex(saved.tags))
                perm = collect(1:saved.N)
                perm[i], perm[j] = perm[j], perm[i]
                ck["state"] = merge(ck["state"], (; state = reorder_open_checkpoint(saved, perm)))
                HC.JLD2.save(file.path, ck)
                reordered = run_simulation(p)
                @test reordered.metadata[:restarts] == 1
                @test reordered.x[end] == straight.x[end][perm]
                @test maximum(norm, reordered.u[end] .- straight.u[end][perm]) < 3e-12
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
        end
    end
end

@testset "Open flow and snapshot patch loads resume together" begin
    @testset "PDE_devices = $parts" for parts in (nothing, 2)
        p = open_flow_channel_params()
        parts === nothing || (p[:PDE_devices] = parts)
        p[:patch_loads] = Dict(1 => Dict(:facets => [((0.0, 0.125), (-1.0, 0.0), 0.25)]))
        p[:snapshot_fields] = (:tags, :volumes)
        straight = run_simulation(p)
        @test straight !== nothing
        fx = first.(straight.stats[:patch_1_fx])
        @test fx[1] ≈ -0.25
        @test abs(fx[2] - fx[1]) > 1e-5

        mktempdir() do dir
            set_checkpointing!(dir; every = 1e-9)
            try
                HC._INTERRUPT_AT_STEP[] = 6
                @test run_simulation(p) === nothing
                ck = HC._read_checkpoint(HC.run_checkpoint(p))
                @test ck["snapshot_slots"] == [1, 2]
                @test Set(keys(ck["fields"])) == Set(p[:snapshot_fields])
                @test only(keys(ck["patch_loads"])) == 1
                @test first.(ck["patch_loads"][1].samples) == fx[1:2]
                @test getproperty.(ck["state"].open_history, :time) == [p[:Boundary_open_flow][:interval]]

                HC._INTERRUPT_AT_STEP[] = 0
                resumed = run_simulation(p)
                @test resumed !== nothing
                @test resumed.metadata[:restarts] == 1
                @test resumed.metadata[:open_flow] == straight.metadata[:open_flow]
                @test (resumed.x, resumed.u, resumed.t) == (straight.x, straight.u, straight.t)
                for name in (:patch_1_fx, :patch_1_fy, :patch_1_torque)
                    @test resumed.stats[name] == straight.stats[name]
                end
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
        end
    end
end

@testset "Open-flow Maxwellian thermodynamics" begin
    p = open_flow_channel_params()
    c = p[:Boundary_open_flow]
    c[:temperature] = 0.9
    c[:outlet][:density] = 1.07
    p[:PDE_gamma] = 1.4
    p[:IC_c_offset] = (1.0, 0.03, -0.02, 2.4)
    parsed = HC._open_flow_options(p, Float64)
    @test parsed.temperature == 0.9
    @test parsed.outlet.density == 1.07
    sim = run_simulation(p)
    @test sim !== nothing
    reference = HC.with_backend(() -> open_flow_host_reference(p), PolyesterBackend())
    @test reference.gamma == 1.4
    outlet = findall(==(2), first.(sim.stats[:tags][end]))
    @test !isempty(outlet)
    @test all(u -> u[1] ≈ 1.07, sim.u[end][outlet])
    @test all(u -> 0.4 * (u[4] - (u[2]^2 + u[3]^2) / (2u[1])) ≈ 1.07 * 0.9, sim.u[end][outlet])
    velocities(u) = [SVector(v[2], v[3]) / v[1] for v in u[outlet]]
    @test maximum(norm, velocities(sim.u[end])) > 0.01
    @test maximum(norm, velocities(sim.u[end]) .- velocities(reference.u)) < 3e-12

    p = open_flow_channel_params()
    p[:Boundary_open_flow][:temperature] = 10.0
    p[:tmax] = p[:Boundary_open_flow][:interval]
    test_open_flow_error(p, "refine or widen the velocity grid")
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

    p[:tmax], p[:snapshots] = 0.048, 4
    scheduled = run_simulation(p)
    @test scheduled.metadata[:open_flow][:converged]
    @test scheduled.t == [0.0, 0.012, 0.024]

    c[:force_tag] = 4
    p[:Grid_bc][4] = diffuse_wall(1.0; conservative = true)
    @test run_simulation(p) === nothing

    p[:Grid_bc][4] = diffuse_wall(1.0)
    p[:Grid_maxs], p[:Grid_Ns] = (1.0, 0.25), (24, 6)
    p[:Grid_shape] = PolylineShape(
        [(0.0, 0.0), (0.5, 0.0), (0.5, 0.25), (0.0, 0.25),
         (0.768, 0.102), (0.773, 0.102), (0.773, 0.107), (0.768, 0.107)],
        [(1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5)];
        tags = [3, 2, 4, 1, 3, 2, 4, 1])
    test_open_flow_error(p, "force tag 4 facet 7")
end

@testset "Open-flow diagnostic validity and options" begin
    p = open_flow_channel_params()
    c = p[:Boundary_open_flow]
    for (key, value) in (:interval => true, :temperature => true, :yspan => (0.0, 0.25, 0.5),
                         :yspan => (false, 0.25), :sections => (true,), :section_samples => true,
                         :probes => ((true, 0.125),), :reference_pressure => true, :force_tag => true)
        @test_throws ArgumentError HC._open_flow_options(merge(p, Dict(:Boundary_open_flow => merge(c, Dict(key => value)))), Float64)
    end
    for (side, key, value) in ((:inlet, :tag, true), (:inlet, :x, false), (:inlet, :velocity, true),
                               (:inlet, :velocity, (0.1, false)), (:outlet, :density, true))
        bad = merge(c, Dict(side => merge(c[side], Dict(key => value))))
        @test_throws ArgumentError HC._open_flow_options(merge(p, Dict(:Boundary_open_flow => bad)), Float64)
    end
    c[:stop] = Dict(:rtol => true, :mean_velocity => 0.1, :velocity_rtol => 0.5)
    c[:force_tag] = 4
    @test_throws ArgumentError HC._open_flow_options(p, Float64)

    plan = (; dy = 0.5, probe_offset = 4, force_offset = 6)
    config = (; sections = [0.0], samples = 1, probes = [(0.0, 0.0), (1.0, 0.0)], pressure_ref = 0.0)
    part = (; ghosts = Int[], bk = (; eq = (; gamma = 2.0)), sections = [zero(SVector{8, Float64})],
             probes = zeros(2), forces = [SVector(0.0, 0.0)], areas = [SVector(1.0, 0.0)],
             fit = (; offsets = collect(1:8), indices = [1, 1, 1, 2, 1, 3, 1], weights = ones(7)),
             moments = [SVector(1.0, 0.1, 0.0, 1.0, 1.0, 0.0, 1.0),
                        SVector(1.0, 0.1, 0.0, 1.0, 1.0, 0.0, 1.0),
                        SVector(1.0, 0.1, 0.0, 0.9, 1.0, 0.0, 1.0)])
    good, _ = HC._open_measure!(part, plan, config)
    stop = (; rtol = 10.0, mean_velocity = 0.1, velocity_rtol = 0.1)
    @test good.valid
    @test first(good.sections).integrated_density == 1.0 # full span H = 2dy, wall ends weighted 1/2
    @test HC._open_steady(good, good, stop)
    part.moments[3] = Base.setindex(part.moments[3], 0.0, 4) # negative probe pressure
    invalid, _ = HC._open_measure!(part, plan, config)
    @test !invalid.valid
    @test !HC._open_steady(good, invalid, stop)
    @test !HC._open_steady(invalid, good, stop)
    part.moments[3] = part.moments[1]
    part.moments[2] = zero(part.moments[2]) # no centre density
    invalid, _ = HC._open_measure!(part, plan, config)
    @test !invalid.valid
    @test isnan(first(invalid.sections).peak_momentum_over_center_density)
end

# Fitted section rows that return an exact Poiseuille profile: span ends (u = 0), interior samples, centre.
function open_section_parabola(samples; H = 0.41, ylo = 0.1, umax = 0.3, rho = 1.2)
    dy = H / (samples + 1)
    u(y) = 4umax * (y - ylo) * (ylo + H - y) / H^2
    rows = [SVector(rho, rho * u(ylo + k * dy), 0.0, 1.0, 1.0, 0.0, 1.0) for k in 0:(samples + 1)]
    push!(rows, SVector(rho, rho * umax, 0.0, 1.0, 1.0, 0.0, 1.0))
    n = length(rows)
    plan = (; dy, probe_offset = n, force_offset = n)
    config = (; sections = [0.5], samples, probes = SVector{2, Float64}[], pressure_ref = 0.0)
    part = (; ghosts = Int[], bk = (; eq = (; gamma = 1.4)), sections = [zero(SVector{8, Float64})],
             probes = Float64[], forces = SVector{2, Float64}[], areas = SVector{2, Float64}[],
             fit = (; offsets = collect(1:(n + 1)), indices = collect(1:n), weights = ones(n)), moments = rows)
    metrics, _ = HC._open_measure!(part, plan, config)
    return only(metrics.sections), metrics
end

@testset "Open-flow section quadrature covers the full span" begin
    # The mean of a parabola with peak 0.3 is 0.2. Leaving out the wall ends overestimated it by
    # (samples + 2) / (samples + 1) - 1 (1.2 % for 81 samples) and the velocity stopping rule failed.
    H, rho, mean = 0.41, 1.2, 0.2
    for samples in (1, 9, 81)
        s, metrics = open_section_parabola(samples; H, rho)
        @test s.integrated_density ≈ rho * H rtol=1e-14
        @test s.mass_flux ≈ rho * mean * H * (1 - 1 / (samples + 1)^2) rtol=1e-13 # trapezoid error
        @test s.mean_velocity ≈ mean * (1 - 1 / (samples + 1)^2) rtol=1e-13
        @test 0 < s.velocity_min <= s.velocity_max ≈ 0.3 # extrema stay over the interior samples
        @test s.peak_momentum_over_center_density ≈ s.velocity_max
        @test metrics.valid
    end
    s, metrics = open_section_parabola(81; H, rho)
    @test abs(s.mean_velocity / mean - 1) < 2e-4 # the velocity condition of the stopping rule, at 0.02 %
end

@testset "Open-flow section: a non-positive span-end density invalidates the section" begin
    # The span ends enter the trapezoid but not the extrema, so `density_min > 0` alone cannot catch them.
    for bad in (-0.01, 0.0, NaN, Inf), row in (:lower, :upper)
        rows = [SVector(1.2, 0.1, 0.0, 1.0, 1.0, 0.0, 1.0) for _ in 1:12] # ends, 9 interior samples, centre
        rows[row === :lower ? 1 : 11] = SVector(bad, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0)
        n = length(rows)
        part = (; ghosts = Int[], bk = (; eq = (; gamma = 1.4)), sections = [zero(SVector{8, Float64})],
                 probes = Float64[], forces = SVector{2, Float64}[], areas = SVector{2, Float64}[],
                 fit = (; offsets = collect(1:(n + 1)), indices = collect(1:n), weights = ones(n)), moments = rows)
        metrics, _ = HC._open_measure!(part, (; dy = 0.041, probe_offset = n, force_offset = n),
                                       (; sections = [0.5], samples = 9, probes = SVector{2, Float64}[],
                                          pressure_ref = 0.0))
        s = only(metrics.sections)
        @test !metrics.valid
        @test isnan(s.mass_flux) && isnan(s.integrated_density) && isnan(s.mean_velocity)
        @test s.density_min == s.density_max == 1.2 # extrema stay over the interior samples
        # The steady rule needs valid metrics; stub the pressure and force it reads.
        m = (; metrics..., pressure = [2.0, 1.0], force = (1.0, 0.0))
        @test !HC._open_steady(m, (; m..., valid = true), (; rtol = 10.0, mean_velocity = 0.1, velocity_rtol = 10.0))
    end
end
