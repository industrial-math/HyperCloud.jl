# `:Wall_conservation` (`src/SimulationFunctions/wall_conservation.jl`): the closure the switch picks per run, its fallbacks
# and errors, the plain-weight row limit, and the `:mass` statistic of BGK runs. The closed lid box of T213 table A
# (2-D BGK, γ 2, Nv 8², τ 0.05, lid 0.1, ARS222, CFL 0.35, range 2.5) at small N.

const WC_REST = (1.0, 0.0, 0.0, 1.0)
# The parameter hash of the first testset's configuration on HyperCloud 387d2b3 (before the switch)
const WC_BASE_HASH = "d368bc41ca0f1dbbba21dd011165dbc2d805a4b4f8afbb00f7f004a3982c090d"

"The closed 2-D lid box, its walls left at the default closure unless `walls` (tag => condition) says otherwise."
function wc_box(N, jitter; tmax = 0.2, U = 0.1, walls = (), extra...)
    bc = BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0), 3 => diffuse_wall(1.0), 4 => diffuse_wall(1.0; velocity = (U, 0.0)))
    for (tag, w) in walls
        bc[tag] = w
    end
    p = Dict{Symbol, Any}(
        :PDE_name => :bgk, :PDE_D => 2, :PDE_gamma => 2.0, :PDE_Nv => 8, :PDE_vmax => 5.0, :PDE_tau => 0.05,
        :sim_func_name => :run_simulation, :tmax => tmax, :snapshots => 2,
        :Grid_domain => :rectangular, :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (N, N),
        :Grid_periodic => (false, false), :Grid_randomness_factor => (jitter, jitter), :Grid_seed => 1, :Grid_mover => :none,
        :Grid_bc => bc,
        :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
        :IC_name => :riemann, :IC_uL => WC_REST, :IC_uR => WC_REST, :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 0.0),
        :Time_CFL => 0.35, :Time_stepper => :ARS222, :Limiter_name => :none)
    return merge(p, Dict{Symbol, Any}(extra))
end

"The keys of the hand-back set-up written out (what `:Wall_conservation => :auto` sets on `wc_box`)."
const WC_STRICT_KEYS = Dict{Symbol, Any}(:Grid_volumes => :mls, :Scheme_name => :MUSCL, :Scheme_order => 2, :Scheme_streamed => true,
                                         :Flux_name => :Rusanov, :MOOD_criterion => :none, :Scheme_conservative_plain_weights => true)
"`wc_box` with every wall set to `conservative` and the hand-back keys written out."
function wc_explicit(N, jitter; conservative = :mirror_handback, U = 0.1, kw...)
    walls = (t => diffuse_wall(1.0; conservative) for t in 1:3)
    p = wc_box(N, jitter; U, walls = (walls..., 4 => diffuse_wall(1.0; velocity = (U, 0.0), conservative)), kw...)
    return merge(p, WC_STRICT_KEYS)
end

"Runs `p` and returns `(sim, logs)` (every log record from Info up)."
function wc_run(p)
    logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
    sim = Base.CoreLogging.with_logger(() -> run_simulation(p), logger)
    return sim, logger.logs
end
wc_lines(logs, level) = [string(l.message) for l in logs if l.level == level]
wc_has(logs, level, r) = any(m -> occursin(r, m), wc_lines(logs, level))
"The text of the exception the runner logged (\"\" without one)."
function wc_error(logs)
    i = findlast(l -> haskey(l.kwargs, :exception), logs)
    return i === nothing ? "" : sprint(showerror, first(logs[i].kwargs[:exception]))
end
wc_drift(sim) = last(last(sim.stats[:mass_drift]))
wc_mass(sim) = [sum(first(v) * u[1] for (v, u) in zip(V, U)) for (V, U) in zip(sim.stats[:volumes], sim.u)]

@testset "Wall conservation switch (:Wall_conservation)" begin
    @testset "Without the key: the parameters, their hash and the run as before" begin
        p = wc_box(12, 0.25; tmax = 0.05, Scheme_name = :MUSCL, Scheme_order = 2, Flux_name = :Rusanov)
        # (the hash of this configuration on HyperCloud 387d2b3, before the switch)
        @test calculate_hash(p) == WC_BASE_HASH
        sim, logs = wc_run(p)
        off, _ = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :off)))
        @test sim !== nothing && off !== nothing
        @test sim.u == off.u && sim.x == off.x
        @test !wc_has(logs, Base.CoreLogging.Info, r"Wall conservation")
        @test calculate_hash(merge(p, Dict{Symbol, Any}(:Wall_conservation => :off))) != calculate_hash(p)
        # an explicit mirror-only wall: the same run without the switch, its own identity (the default keeps its form)
        mo = merge(p, Dict{Symbol, Any}(:Grid_bc => BCD(t => diffuse_wall(1.0; conservative = :mirror_only) for t in 1:4)))
        mo[:Grid_bc][4] = diffuse_wall(1.0; velocity = (0.1, 0.0), conservative = :mirror_only)
        @test run_simulation(mo).u == sim.u
        @test calculate_hash(mo) != calculate_hash(p)
        @test diffuse_wall(1.0; conservative = :mirror_only).op.conservative === false
        @test_throws r":mirror_only" diffuse_wall(1.0; conservative = :closed)
        # bad values: errors before the run
        for (k, v) in ((:Wall_conservation, :on), (:Wall_conservation, true), (:Wall_conservation_max_rows, -1))
            bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :auto, k => v)))
            @test bad === nothing && occursin(string(k), wc_error(blogs))
        end
        bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation_max_rows => 10)))
        @test bad === nothing && occursin("needs :Wall_conservation => :auto", wc_error(blogs))
    end

    @testset ":auto in the closed box: hand-back, the strict set-up bit for bit, round-off mass" begin
        for jitter in (0.0, 0.25)
            ref = run_simulation(wc_explicit(16, jitter; tmax = 1.0))
            sim, logs = wc_run(wc_box(16, jitter; tmax = 1.0, Wall_conservation = :auto))
            @test sim !== nothing && ref !== nothing
            @test sim.u == ref.u && sim.x == ref.x
            @test wc_has(logs, Base.CoreLogging.Info,
                         r"^Wall conservation \(:auto\): hand-back on tags \[1, 2, 3, 4\], plain weights projected \(\d+ rows, .* s\), expected mass drift: round-off \(set: :Grid_volumes => :mls")
            @test isempty(wc_lines(logs, Base.CoreLogging.Warn))
            @test abs(wc_drift(sim)) < 1e-11 && wc_mass(sim) == first.(sim.stats[:mass])
            @test wc_has(logs, Base.CoreLogging.Info, r"^Mass drift over the run \(t = 0.0 → 1.0, .* s\): relative change")
        end
        # :strict: the same run
        sim, logs = wc_run(wc_box(16, 0.25; tmax = 0.1, Wall_conservation = :strict))
        @test sim !== nothing && sim.u == run_simulation(wc_explicit(16, 0.25; tmax = 0.1)).u
        @test wc_has(logs, Base.CoreLogging.Info, r"Wall conservation \(:strict\): hand-back on tags \[1, 2, 3, 4\], plain weights projected")
    end

    @testset "The plain rows: HyperCloudCore's rings, counted before the flux" begin
        p = merge(wc_explicit(16, 0.25), Dict{Symbol, Any}(:Scheme_conservative_plain_weights => false))
        ctx = Dict{Symbol, Any}(:D => 2, :T => Float64)
        eq = build_equation(HC.extract_namespace(p, :PDE), ctx)
        HC._set_equation!(ctx, eq)
        gc = HC.extract_namespace(p, :Grid)
        ctx[:Domain] = HC._build_run_domain(gc, ctx)
        ctx[:WeightConf] = HC.extract_namespace(p, :Weight)
        pg = HC.build_run_grid(gc, ctx)
        ctx[:Grid] = pg
        rows = HC._plain_rows(pg, [1, 2, 3, 4])
        w = HC._run_flux(HC.extract_namespace(p, :Flux), ctx)
        HyperCloudCore._prepare_wall_rows!(w, pg)
        role = Array(view(parent(w.role), 1:pg.meta.N))
        @test rows == count(i -> !pg.core.is_boundary[i] && role[i] == 0, 1:pg.meta.N) > 0
        @test HC._plain_rows(pg, Int[]) == count(i -> !pg.core.is_boundary[i], 1:pg.meta.N)
    end

    @testset "Row limit: hand-back without the projection warns with the measured defect" begin
        sim, logs = wc_run(wc_box(16, 0.25; tmax = 0.2, Wall_conservation = :auto, Wall_conservation_max_rows = 10))
        @test sim !== nothing
        warns = wc_lines(logs, Base.CoreLogging.Warn)
        @test length(warns) == 1 &&
              occursin(r"hand-back on tags \[1, 2, 3, 4\], plain-weight projection skipped: \d+ plain rows \(estimate\) > the limit 10 of :Wall_conservation_max_rows\. Measured plain-pair defect 1\.\de-1 ", only(warns))
        @test occursin("raise :Wall_conservation_max_rows", only(warns)) && occursin(r"expected drift about \d\.\de-6…\d\.\de-4 per unit time", only(warns))
        @test HC._sci(2.7e-4) == "2.7e-4" && HC._sci(-9.96e-3) == "-1.0e-2" && HC._sci(0.0) == "0.0"
        @test 1e-9 < abs(wc_drift(sim)) < 1e-3                                         # (it leaks, as announced)
        # a lattice: the plain pairs are reciprocal, round-off without the projection
        lat, llogs = wc_run(wc_box(16, 0.0; tmax = 0.2, Wall_conservation = :auto, Wall_conservation_max_rows = 10))
        @test isempty(wc_lines(llogs, Base.CoreLogging.Warn)) && abs(wc_drift(lat)) < 1e-11
        @test wc_has(llogs, Base.CoreLogging.Info, r"projection skipped.*expected mass drift: round-off \(measured plain-pair defect")
        # :strict projects whatever the limit
        _, slogs = wc_run(wc_box(16, 0.25; tmax = 0.02, Wall_conservation = :strict, Wall_conservation_max_rows = 10))
        @test wc_has(slogs, Base.CoreLogging.Info, r"plain weights projected")
    end

    @testset "Fallbacks of :auto (pair closure, reason in the log) and errors of :strict" begin
        mood = Dict{Symbol, Any}(:MOOD_criterion => :K, :MOOD_strategy => :EPD1, :MOOD_delta_relax => 1e-4)
        cases = [
            ("MOOD", merge(wc_box(12, 0.25; tmax = 0.05), mood), r"MOOD_criterion => :none"),
            ("split devices", wc_box(12, 0.0; tmax = 0.02, PDE_block_width = 16, PDE_devices = 2), r"PDE_devices"),
            ("Shepard volumes", wc_box(12, 0.25; tmax = 0.05, Grid_volumes = :shepard), r"Grid_volumes => :mls"),
        ]
        for (name, p, reason) in cases
            @testset "$name" begin
                sim, logs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :auto)))
                @test sim !== nothing
                warns = wc_lines(logs, Base.CoreLogging.Warn)
                line = filter(m -> startswith(m, "Wall conservation (:auto)"), warns)
                @test length(line) == 1 && occursin(r"pair closure on tags \[1, 2, 3, 4\]", only(line)) &&
                      occursin("Hand-back is not used", only(line)) && occursin(reason, only(line)) &&
                      occursin("+39 %", only(line))
                # (the switch's line replaces the general pair-closure warning)
                @test !any(m -> startswith(m, "Diffuse wall tags [1, 2, 3, 4] use the pair closure"), warns)
                name == "Shepard volumes" || @test abs(wc_drift(sim)) < 1e-11
                bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
                @test bad === nothing
                @test occursin(":Wall_conservation => :strict: mirror hand-back cannot close this run", wc_error(blogs)) &&
                      occursin(reason, wc_error(blogs))
            end
        end
        @testset "A mixture (1-D)" begin
            lam = [19.96 1.153; 1.153 17.52]
            m = merge(bgk_wall_base(; Ns = 20, tmax = 0.01), Dict{Symbol, Any}(:PDE_name => :bgk_mixture, :PDE_masses => (1.0, 10.0),
                      :PDE_lambda => lam, :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0, 3.0),
                      :IC_uL => (1.0, 0.0, 1.0, 0.3, 0.0, 0.3), :IC_uR => (1.0, 0.0, 1.0, 0.3, 0.0, 0.3),
                      :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(2.0)), :Wall_conservation => :auto))
            delete!(m, :PDE_tau); delete!(m, :PDE_gamma)
            sim, logs = wc_run(m)
            @test sim !== nothing
            @test wc_has(logs, Base.CoreLogging.Info, r"pair closure on tags \[1, 2\].*Hand-back is not used: mirror_handback requires single-gas BGK")
            @test abs(wc_drift(sim)) < 1e-11                         # (the mass of the mixture: Σ_s m_s n_s)
            bad, blogs = wc_run(merge(m, Dict{Symbol, Any}(:Wall_conservation => :strict)))
            @test bad === nothing && occursin("single-gas BGK", wc_error(blogs))
        end
        @testset "A moving wall (1-D piston): pair closure without plain weights" begin
            piston = Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), translating((-0.2,)))
            tube = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), piston)
            p = merge(bgk_wall_base(; Ns = 40, tmax = 0.02), Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => tube,
                      :Grid_mins => (0.0,), :Grid_maxs => (1.5,), :Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0)),
                      :Wall_conservation => :auto))
            sim, logs = wc_run(p)
            @test sim !== nothing
            @test wc_has(logs, Base.CoreLogging.Info,
                         r"pair closure on tags \[1, 2\] \(no plain-weight projection: .*static grid.*Hand-back is not used: mirror_handback requires static geometry")
            bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
            @test bad === nothing && occursin("static geometry", wc_error(blogs))
        end
        @testset "Mirror-only where the pair closure does not apply" begin
            p = wc_box(12, 0.0; tmax = 0.02, walls = (2 => diffuse_wall(1.0; accommodation = 0.5),), Wall_conservation = :auto)
            sim, logs = wc_run(p)
            @test sim !== nothing
            line = only(filter(m -> startswith(m, "Wall conservation"), wc_lines(logs, Base.CoreLogging.Warn)))
            @test occursin(r"pair closure on tags \[1, 3, 4\].*mirror-only on tags \[2\] \(tag 2: accommodation 0.5 < 1\)", line) &&
                  occursin("full accommodation", line) && occursin("Mirror-only walls do not conserve mass", line)
        end
    end

    @testset "Closures the user chose stay" begin
        # an explicit pair-closed lid: hand-back cannot close the box, the others get the pair closure, the lid keeps its own
        p = wc_box(12, 0.0; tmax = 0.02, walls = (4 => diffuse_wall(1.0; velocity = (0.1, 0.0), conservative = true),),
                   Wall_conservation = :auto)
        sim, logs = wc_run(p)
        @test sim !== nothing
        line = only(filter(m -> startswith(m, "Wall conservation"), wc_lines(logs, Base.CoreLogging.Warn)))
        @test occursin(r"pair closure on tags \[1, 2, 3\] ", line) && occursin("check :Grid_bc tag 4, which has a pairwise-closure wall", line)
        @test wc_has(logs, Base.CoreLogging.Warn, r"^Diffuse wall tags \[4\] use the pair closure")   # (the user's own: warned as before)
        # (the fallback after the grid replaces the walls in the grid's own conditions: the run of the pair closure set by hand)
        @test sim.u == run_simulation(wc_explicit(12, 0.0; tmax = 0.02, conservative = true)).u
        # an explicit mirror-only lid: kept, and the general warning names it
        p = wc_box(12, 0.0; tmax = 0.02, walls = (4 => diffuse_wall(1.0; velocity = (0.1, 0.0), conservative = :mirror_only),),
                   Wall_conservation = :auto)
        sim, logs = wc_run(p)
        @test sim !== nothing && wc_has(logs, Base.CoreLogging.Warn, r"pair closure on tags \[1, 2, 3\] ")
        @test wc_has(logs, Base.CoreLogging.Warn, r"^Diffuse wall tags \[4\] are mirror-only while tags \[1, 2, 3\] close their pairs")
        bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
        @test bad === nothing && occursin("a mirror-only wall", wc_error(blogs))
        # every wall chosen (hand-back): nothing to close, the run is the explicit one
        sim, logs = wc_run(merge(wc_explicit(12, 0.0; tmax = 0.02), Dict{Symbol, Any}(:Wall_conservation => :auto)))
        @test sim.u == run_simulation(wc_explicit(12, 0.0; tmax = 0.02)).u
        @test wc_has(logs, Base.CoreLogging.Info, r"no diffuse wall left at the default closure; nothing to close")
    end

    @testset "Open faces (FixedDirichlet): hand-back" begin
        reservoir(c) = merge(handback_reservoirs(diffuse_wall(1.0; conservative = c), FixedDirichlet(), FixedDirichlet()),
                        Dict{Symbol, Any}(:tmax => 0.01))
        p = merge(reservoir(false), Dict{Symbol, Any}(:Wall_conservation => :auto))
        sim, logs = wc_run(p)
        @test sim !== nothing && sim.u == run_simulation(reservoir(:mirror_handback)).u
        @test wc_has(logs, Base.CoreLogging.Info, r"hand-back on tags \[3, 4, 5\]")
        @test isempty(wc_lines(logs, Base.CoreLogging.Warn))
    end

    @testset "The mass statistic and the drift line" begin
        # a leaking box (mirror-only walls, coarse jittered cloud): the warning above 1e-3 in a closed domain
        p = wc_box(8, 0.3; tmax = 0.5, U = 0.5, Scheme_name = :MUSCL, Scheme_order = 2, Flux_name = :Rusanov)
        sim, logs = wc_run(p)
        @test sim !== nothing && wc_mass(sim) == first.(sim.stats[:mass])
        @test first.(sim.stats[:mass_drift]) ≈ wc_mass(sim) ./ wc_mass(sim)[1] .- 1
        @test abs(wc_drift(sim)) > 1e-3
        @test wc_has(logs, Base.CoreLogging.Warn, r"^Mass drift over the run \(t = 0.0 → 0.5, .* s\): relative change .* above 1e-3 in a closed domain")
        # nothing without the stored volumes, and no warning with open faces
        nov = run_simulation(merge(p, Dict{Symbol, Any}(:snapshot_fields => (:particle_orders,))))
        @test !haskey(nov.stats, :mass)
    end
end
