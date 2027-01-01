# `:Wall_conservation` (`src/SimulationFunctions/wall_conservation.jl`): the closure the switch picks per run, its fallbacks
# and errors, the plain-weight row limit, and the `:bgk_mass` statistic and drift line of runs with the switch. The
# closed lid box of T213 table A (2-D BGK, γ 2, Nv 8², τ 0.05, lid 0.1, ARS222, CFL 0.35, range 2.5) at small N, and
# 1-D walls (`bgk_wall_base`) for the cases that only need a wall.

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
    return merge(WC_STRICT_KEYS, p)
end

"1-D BGK between two walls (`bgk_wall_base`), the walls at the default closure unless given."
wc_tube(; Ns = 20, tmax = 0.01, bc = BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(1.0)), extra...) =
    merge(bgk_wall_base(; Ns, tmax), Dict{Symbol, Any}(:Grid_bc => bc, :sim_func_name => :run_simulation), Dict{Symbol, Any}(extra))

"Runs `p` and returns `(sim, logs)` (every log record from Info up)."
function wc_run(p)
    logger = Test.TestLogger(min_level = Base.CoreLogging.Info)
    sim = Base.CoreLogging.with_logger(() -> run_simulation(p), logger)
    return sim, logger.logs
end
wc_lines(logs, level) = [string(l.message) for l in logs if l.level == level]
wc_has(logs, level, r) = any(m -> occursin(r, m), wc_lines(logs, level))
wc_any(logs, r) = any(l -> occursin(r, string(l.message)), logs)
"The switch's summary line (its level and text)."
function wc_summary(logs)
    i = only(findall(l -> startswith(string(l.message), "Wall conservation ("), logs))
    return logs[i].level, string(logs[i].message)
end
"The text of the exception the runner logged (\"\" without one)."
function wc_error(logs)
    i = findlast(l -> haskey(l.kwargs, :exception), logs)
    return i === nothing ? "" : sprint(showerror, first(logs[i].kwargs[:exception]))
end
wc_drift(sim) = last(last(sim.stats[:bgk_mass_drift]))
wc_mass(sim) = [sum(first(v) * u[1] for (v, u) in zip(V, U)) for (V, U) in zip(sim.stats[:volumes], sim.u)]
"A completed run: a dataset with snapshots and a finite run time."
wc_ok(sim) = sim !== nothing && !isempty(sim.u) && isfinite(first(sim.stats[:Runtime]))

@testset "Wall conservation switch (:Wall_conservation)" begin
    @testset "Without the key: the parameters, their hash, the logs, the statistics and the run as before" begin
        p = wc_box(12, 0.25; tmax = 0.05, Scheme_name = :MUSCL, Scheme_order = 2, Flux_name = :Rusanov)
        # (the hash of this configuration on HyperCloud 387d2b3, before the switch)
        @test calculate_hash(p) == WC_BASE_HASH
        sim, logs = wc_run(p)
        off, offlogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :off)))
        @test wc_ok(sim) && wc_ok(off)
        @test sim.u == off.u && sim.x == off.x
        for l in (logs, offlogs)
            @test !wc_any(l, r"Wall conservation|Mass drift|Mass over the run|bgk_mass")
        end
        @test !any(k -> startswith(string(k), "bgk_mass"), keys(sim.stats)) && !haskey(sim.stats, :mass)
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
            @test wc_ok(sim) && wc_ok(ref)
            @test sim.u == ref.u && sim.x == ref.x
            level, line = wc_summary(logs)
            @test level == Base.CoreLogging.Info && occursin(r"^Wall conservation \(:auto\): hand-back on tags \[1, 2, 3, 4\], plain weights projected \(\d+ rows, geometry preparation [\d.e-]+ s\), expected mass drift: round-off \(set: :Grid_volumes => :mls", line)
            @test isempty(wc_lines(logs, Base.CoreLogging.Warn))
            @test abs(wc_drift(sim)) < 1e-11 && isapprox(first.(sim.stats[:bgk_mass]), wc_mass(sim); rtol = 1e-14)
            @test wc_has(logs, Base.CoreLogging.Info, r"^Mass drift over the run \(t = 0.0 → 1.0, [\d.]+ s\): relative change [-\d.e]+ of Σ V ρ\.$")
        end
        # :strict: the same run
        sim, logs = wc_run(wc_box(16, 0.25; tmax = 0.1, Wall_conservation = :strict))
        @test wc_ok(sim) && sim.u == run_simulation(wc_explicit(16, 0.25; tmax = 0.1)).u
        @test occursin(r"Wall conservation \(:strict\): hand-back on tags \[1, 2, 3, 4\], plain weights projected", last(wc_summary(logs)))
        # the projection set by the user: reported with its rows and time, the same run
        sim, logs = wc_run(wc_box(16, 0.25; tmax = 0.1, Wall_conservation = :auto, Scheme_conservative_plain_weights = true))
        @test wc_ok(sim) && sim.u == run_simulation(wc_explicit(16, 0.25; tmax = 0.1)).u
        @test occursin(r"plain weights projected \(\d+ rows, geometry preparation [\d.e-]+ s, :Scheme_conservative_plain_weights set by the user\), expected mass drift: round-off",
                       last(wc_summary(logs)))
    end

    @testset "Global and per-tag scope: inactive tags and MUSCL2's moment-correction flag" begin
        # an unused `:gas` tag and an unused partially accommodating tag do not keep hand-back from the active walls
        p = wc_box(12, 0.0; tmax = 0.02, walls = (7 => diffuse_wall(:gas), 8 => diffuse_wall(1.0; accommodation = 0.5)),
                   Wall_conservation = :strict)
        sim, logs = wc_run(p)
        @test wc_ok(sim) && sim.u == run_simulation(wc_box(12, 0.0; tmax = 0.02, Wall_conservation = :strict)).u
        @test occursin(r"hand-back on tags \[1, 2, 3, 4\], plain weights projected", last(wc_summary(logs)))
        # an active `:gas` wall: the fallback, the reason names the tag
        sim, logs = wc_run(wc_box(12, 0.0; tmax = 0.02, walls = (2 => diffuse_wall(:gas),), Wall_conservation = :auto))
        @test wc_ok(sim) && occursin(r"Hand-back is not used: mirror_handback on tag 2 requires a fixed positive wall temperature", last(wc_summary(logs)))
        # HyperCloudCore applies the moment correction at order 1 only: MUSCL2 with the flag still resolves to hand-back
        sim, logs = wc_run(wc_box(12, 0.0; tmax = 0.02, Wall_conservation = :strict, Scheme_moment_correction = true))
        @test wc_ok(sim) && occursin(r"hand-back on tags \[1, 2, 3, 4\]", last(wc_summary(logs)))
    end

    @testset "The plain rows: HyperCloudCore's rings, counted before the flux, without allocations in the loops" begin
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
        # the counter on a synthetic host case (1e4 rows, 64 slots): the two role vectors, nothing per row
        N = 10_000
        boundary = [i > N - 100 for i in 1:N]
        tags = fill(Int32(1), N)
        ranges = [(64(i - 1) + 1):(64i) for i in 1:N]
        indices = [mod1(7i + 13, N) for i in 1:64N]
        closes = [true]
        HC._count_plain_rows(boundary, tags, ranges, indices, closes)
        @test (@allocated HC._count_plain_rows(boundary, tags, ranges, indices, closes)) < 4N
    end

    @testset "Row limit: hand-back without the projection warns with the measured defect" begin
        sim, logs = wc_run(wc_box(16, 0.25; tmax = 0.2, Wall_conservation = :auto, Wall_conservation_max_rows = 10))
        @test wc_ok(sim)
        warns = wc_lines(logs, Base.CoreLogging.Warn)
        @test length(warns) == 1 &&
              occursin(r"hand-back on tags \[1, 2, 3, 4\], plain-weight projection skipped: \d+ plain rows > the limit 10 of :Wall_conservation_max_rows\. Measured plain-pair defect 1\.\de-1 ", only(warns))
        @test occursin(r"raise :Wall_conservation_max_rows above \d+", only(warns)) &&
              occursin(r"seen in a few jittered test cases: about \d\.\de-6…\d\.\de-4 relative drift per unit time, .* not a bound", only(warns))
        @test HC._sci(2.7e-4) == "2.7e-4" && HC._sci(-9.96e-3) == "-1.0e-2" && HC._sci(0.0) == "0.0"
        @test 1e-9 < abs(wc_drift(sim)) < 1e-3                                         # (it leaks, as announced)
        # a lattice: the plain pairs are reciprocal, round-off without the projection
        lat, llogs = wc_run(wc_box(16, 0.0; tmax = 0.2, Wall_conservation = :auto, Wall_conservation_max_rows = 10))
        @test wc_ok(lat) && isempty(wc_lines(llogs, Base.CoreLogging.Warn)) && abs(wc_drift(lat)) < 1e-11
        @test occursin(r"projection skipped.*expected mass drift: round-off \(measured plain-pair defect", last(wc_summary(llogs)))
        # :auto with the projection turned off by the user: the remedy is to remove that key
        usim, ulogs = wc_run(wc_box(16, 0.25; tmax = 0.02, Wall_conservation = :auto, Scheme_conservative_plain_weights = false))
        @test wc_ok(usim) && 1e-11 < abs(wc_drift(usim)) < 1e-3                          # (it runs, and leaks as announced)
        level, line = wc_summary(ulogs)
        @test level == Base.CoreLogging.Warn && occursin("(:Scheme_conservative_plain_weights => false, set by the user)", line) &&
              occursin("remove :Scheme_conservative_plain_weights => false", line) && !occursin("raise", line)
        # :strict projects whatever the limit, and refuses a projection turned off by the user
        ssim, slogs = wc_run(wc_box(16, 0.25; tmax = 0.02, Wall_conservation = :strict, Wall_conservation_max_rows = 10))
        @test wc_ok(ssim) && occursin(r"plain weights projected", last(wc_summary(slogs)))
        bad, blogs = wc_run(wc_box(16, 0.25; tmax = 0.02, Wall_conservation = :strict, Scheme_conservative_plain_weights = false))
        @test bad === nothing && occursin(":Wall_conservation => :strict projects the plain weights", wc_error(blogs))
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
                @test wc_ok(sim)
                level, line = wc_summary(logs)
                @test level == Base.CoreLogging.Warn && occursin(r"pair closure on tags \[1, 2, 3, 4\]", line) &&
                      occursin("Hand-back is not used", line) && occursin(reason, line) && occursin("+39 %", line)
                @test !occursin("NaN", line)
                # (the switch's line replaces the general pair-closure warning)
                @test !wc_has(logs, Base.CoreLogging.Warn, r"^Diffuse wall tags \[1, 2, 3, 4\] use the pair closure")
                name == "Shepard volumes" || @test abs(wc_drift(sim)) < 1e-11
                bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
                @test bad === nothing
                @test occursin(":Wall_conservation => :strict: mirror hand-back cannot close this run", wc_error(blogs)) &&
                      occursin(reason, wc_error(blogs))
                # the fallback is the pair closure set by hand (with the projection the switch enabled)
                if name == "MOOD"
                    manual = merge(wc_explicit(12, 0.25; tmax = 0.05, conservative = true), mood)
                    @test sim.u == run_simulation(manual).u
                end
            end
        end
        @testset "A mixture (1-D): the mass of the species" begin
            lam = [19.96 1.153; 1.153 17.52]
            m = wc_tube(; Ns = 20, tmax = 0.01, PDE_name = :bgk_mixture, PDE_masses = (1.0, 10.0), PDE_lambda = lam,
                        PDE_epsilon = 1e-2, PDE_Nv = 16, PDE_vmax = (6.0, 3.0), IC_uL = (1.0, 0.0, 1.0, 0.3, 0.0, 0.3),
                        IC_uR = (1.2, 0.0, 1.0, 0.2, 0.0, 0.3), Grid_bc = BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(2.0)),
                        Wall_conservation = :auto)
            delete!(m, :PDE_tau); delete!(m, :PDE_gamma)
            sim, logs = wc_run(m)
            @test wc_ok(sim)
            @test occursin(r"pair closure on tags \[1, 2\].*Hand-back is not used: mirror_handback requires single-gas BGK", last(wc_summary(logs)))
            # the statistic against the volume-weighted sums of the species (masses 1 and 10, number densities at 1 and 4)
            species = [sum(first(v) * (u[1] + 10 * u[4]) for (v, u) in zip(V, U)) for (V, U) in zip(sim.stats[:volumes], sim.u)]
            @test first.(sim.stats[:bgk_mass]) ≈ species rtol = 1e-14
            @test !(first.(sim.stats[:bgk_mass]) ≈ wc_mass(sim))            # (not the first species alone)
            @test abs(wc_drift(sim)) < 1e-11
            bad, blogs = wc_run(merge(m, Dict{Symbol, Any}(:Wall_conservation => :strict)))
            @test bad === nothing && occursin("single-gas BGK", wc_error(blogs))
        end
        @testset "A moving wall (1-D piston): pair closure without plain weights" begin
            piston = Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), translating((-0.2,)))
            tube = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), piston)
            p = wc_tube(; Ns = 40, tmax = 0.02, Grid_domain = :shape, Grid_shape = tube, Grid_mins = (0.0,), Grid_maxs = (1.5,),
                        Wall_conservation = :auto)
            sim, logs = wc_run(p)
            @test wc_ok(sim)
            @test occursin(r"pair closure on tags \[1, 2\] \(no plain-weight projection: .*static grid.*Hand-back is not used: mirror_handback requires static geometry.*not conserved to round-off here \(plain weights not projected, moving geometry\)",
                           last(wc_summary(logs)))
            bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
            @test bad === nothing && occursin("static geometry", wc_error(blogs))
            # split over devices: the wall on the moving piece needs a local emission, it stays mirror-only
            sim, logs = wc_run(merge(p, Dict{Symbol, Any}(:PDE_block_width => 8, :PDE_devices => 2)))
            @test wc_ok(sim) && occursin(r"pair closure on tags \[1\] \(.*\); mirror-only on tags \[2\] \(tag 2: a wall on a moving piece needs a local emission, which HyperCloudCore refuses on a state split over devices \(:PDE_devices\)\)",
                                         last(wc_summary(logs)))
        end
        @testset "What HyperCloudCore accepts: a moving cloud, a `:gas` wall on a split state" begin
            # a Lagrangian cloud has no wall faces: every wall stays mirror-only, and the run completes
            p = wc_tube(; Grid_mover = :lagrangian, Wall_conservation = :auto)
            sim, logs = wc_run(p)
            level, line = wc_summary(logs)
            @test wc_ok(sim) && level == Base.CoreLogging.Warn &&
                  occursin(r"mirror-only on tags \[1, 2\] \(tags \[1, 2\]: the cloud moves \(:Grid_mover => :lagrangian\)", line)
            @test !occursin("pair closure", line)
            bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
            @test bad === nothing && occursin(":Grid_mover => :none", wc_error(blogs))
            # a split state: the `:gas` wall stays mirror-only, the static wall beside it gets the pair closure
            p = wc_tube(; PDE_block_width = 8, PDE_devices = 2, Grid_bc = BCD(1 => diffuse_wall(:gas), 2 => diffuse_wall(1.0)),
                        Wall_conservation = :auto)
            sim, logs = wc_run(p)
            level, line = wc_summary(logs)
            @test wc_ok(sim) && occursin(r"pair closure on tags \[2\] \(plain weights projected \(\d+ rows\)\); mirror-only on tags \[1\] \(tag 1: a `:gas` wall needs a local emission", line)
            @test !occursin("NaN", line) && !occursin(r"rows, .* s\)", line)
            # the user's own pair-closed `:gas` wall on a split state keeps HyperCloudCore's error
            own = merge(p, Dict{Symbol, Any}(:Grid_bc => BCD(1 => diffuse_wall(:gas; conservative = true), 2 => diffuse_wall(1.0))))
            bad, blogs = wc_run(own)
            @test bad === nothing && occursin("conservative wall faces across parts require prescribed static faces", wc_error(blogs))
        end
        @testset "Mirror-only where the pair closure does not apply" begin
            p = wc_box(12, 0.0; tmax = 0.02, walls = (2 => diffuse_wall(1.0; accommodation = 0.5),), Wall_conservation = :auto)
            sim, logs = wc_run(p)
            @test wc_ok(sim)
            level, line = wc_summary(logs)
            @test level == Base.CoreLogging.Warn &&
                  occursin(r"pair closure on tags \[1, 3, 4\].*mirror-only on tags \[2\] \(tag 2: accommodation 0.5 < 1\)", line) &&
                  occursin("full accommodation", line) && occursin("Mirror-only walls do not conserve mass", line)
        end
    end

    @testset "Closures the user chose stay" begin
        # an explicit pair-closed lid: hand-back cannot close the box, the others get the pair closure, the lid keeps its own
        p = wc_box(12, 0.0; tmax = 0.02, walls = (4 => diffuse_wall(1.0; velocity = (0.1, 0.0), conservative = true),),
                   Wall_conservation = :auto)
        sim, logs = wc_run(p)
        @test wc_ok(sim)
        line = last(wc_summary(logs))
        @test occursin(r"pair closure on tags \[1, 2, 3\] ", line) && occursin("check :Grid_bc tag 4, which has a pairwise-closure wall", line)
        @test wc_has(logs, Base.CoreLogging.Warn, r"^Diffuse wall tags \[4\] use the pair closure")   # (the user's own: warned as before)
        # (the fallback after the grid replaces the walls in the grid's own conditions: the run of the pair closure set by hand)
        @test sim.u == run_simulation(wc_explicit(12, 0.0; tmax = 0.02, conservative = true)).u
        # an explicit mirror-only lid: kept, and the general warning names it
        p = wc_box(12, 0.0; tmax = 0.02, walls = (4 => diffuse_wall(1.0; velocity = (0.1, 0.0), conservative = :mirror_only),),
                   Wall_conservation = :auto)
        sim, logs = wc_run(p)
        @test wc_ok(sim) && occursin(r"pair closure on tags \[1, 2, 3\] ", last(wc_summary(logs)))
        @test wc_has(logs, Base.CoreLogging.Warn, r"^Diffuse wall tags \[4\] are mirror-only while tags \[1, 2, 3\] close their pairs")
        bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
        @test bad === nothing && occursin("a mirror-only wall", wc_error(blogs))
        # every wall chosen (hand-back): nothing to close (also under :strict), the run is the explicit one
        for mode in (:auto, :strict)
            sim, logs = wc_run(merge(wc_explicit(12, 0.0; tmax = 0.02), Dict{Symbol, Any}(:Wall_conservation => mode)))
            @test wc_ok(sim) && sim.u == run_simulation(wc_explicit(12, 0.0; tmax = 0.02)).u
            level, line = wc_summary(logs)
            @test level == Base.CoreLogging.Info && occursin(r"no diffuse wall left at the default closure, nothing to close", line)
        end
    end

    @testset "Shared emission, explicit mirror-only walls, unused default walls" begin
        # shared emission (tag 4, the user's own pair-closed lid) beside a default `:gas` wall (tag 1): HyperCloudCore refuses
        # local closing faces with shared emission, so the gas wall stays mirror-only; the static walls get the pair closure
        lid = diffuse_wall(1.0; velocity = (0.1, 0.0), conservative = true)
        p = wc_box(12, 0.0; tmax = 0.02, walls = (1 => diffuse_wall(:gas), 4 => lid), Flux_shared_wall_tags = (4,))
        sim, logs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :auto)))
        @test wc_ok(sim)
        level, line = wc_summary(logs)
        @test level == Base.CoreLogging.Warn &&
              occursin(r"pair closure on tags \[2, 3\] \(plain weights projected .*\); mirror-only on tags \[1\] \(tag 1: a `:gas` wall needs a local emission, which HyperCloudCore refuses with shared emission \(:Flux_shared_wall_tags\)\)", line) &&
              occursin("Hand-back is not used: mirror_handback requires :Flux_shared_wall_tags to be an empty tuple", line)
        @test !occursin("round-off.", line) && occursin("not conserved to round-off here (mirror-only walls on tags [1])", line)
        # the same closures set by hand without the switch (tag 1 mirror-only as without the key): the same run
        manual = merge(p, Dict{Symbol, Any}(:Grid_volumes => :mls, :Scheme_name => :MUSCL, :Scheme_order => 2, :Scheme_streamed => true,
                                            :Flux_name => :Rusanov, :Scheme_conservative_plain_weights => true))
        manual[:Grid_bc] = BCD(1 => diffuse_wall(:gas), 2 => diffuse_wall(1.0; conservative = true),
                               3 => diffuse_wall(1.0; conservative = true), 4 => lid)
        @test sim.u == run_simulation(manual).u
        # :strict: hand-back cannot be combined with shared emission, an error that says so
        bad, blogs = wc_run(merge(p, Dict{Symbol, Any}(:Wall_conservation => :strict)))
        @test bad === nothing && occursin(":Wall_conservation => :strict: mirror hand-back cannot close this run", wc_error(blogs)) &&
              occursin(":Flux_shared_wall_tags to be an empty tuple", wc_error(blogs))
        # the user's own pair-closed `:gas` wall keeps HyperCloudCore's error
        own = merge(p, Dict{Symbol, Any}(:Wall_conservation => :auto))
        own[:Grid_bc] = merge(own[:Grid_bc], BCD(1 => diffuse_wall(:gas; conservative = true)))
        bad, blogs = wc_run(own)
        @test bad === nothing && occursin("shared_wall_tags is incompatible with local closing faces", wc_error(blogs))

        # an explicit mirror-only lid on a jittered cloud: the summary does not promise round-off, it names the lid
        p = wc_box(12, 0.25; tmax = 0.02, U = 0.5, walls = (4 => diffuse_wall(1.0; velocity = (0.5, 0.0), conservative = :mirror_only),),
                   Wall_conservation = :auto)
        sim, logs = wc_run(p)
        level, line = wc_summary(logs)
        @test wc_ok(sim) && level == Base.CoreLogging.Warn && !occursin("round-off.", line) &&
              occursin("not conserved to round-off here (mirror-only walls on tags [4])", line) &&
              occursin("tags [4] are mirror-only as given in :Grid_bc", line)
        # an open fallback run: the total mass also follows the open-face flux
        mood = Dict{Symbol, Any}(:MOOD_criterion => :K, :MOOD_strategy => :EPD1, :MOOD_delta_relax => 1e-4)
        inlet = merge(wc_tube(; tmax = 0.01, Grid_bc = BCD(1 => FixedDirichlet(), 2 => diffuse_wall(1.0)), Wall_conservation = :auto,
                              Wall_conservation_max_rows = 0), mood)
        sim, logs = wc_run(inlet)
        @test wc_ok(sim) && occursin("not conserved to round-off here (plain weights not projected); the total mass also follows the flux through the open faces.",
                                     last(wc_summary(logs)))

        # a fully periodic tube: its default walls have no boundary particle, nothing to close (also :strict), the walls as
        # given (with the keys the switch set)
        tube = wc_tube(; Grid_periodic = true)
        given = run_simulation(merge(tube, Dict{Symbol, Any}(:Grid_volumes => :mls, :Scheme_streamed => true)))
        for mode in (:auto, :strict)
            sim, logs = wc_run(merge(tube, Dict{Symbol, Any}(:Wall_conservation => mode)))
            @test wc_ok(sim) && sim.u == given.u
            level, line = wc_summary(logs)
            @test level == Base.CoreLogging.Info &&
                  occursin(r"no diffuse wall left at the default closure on an active tag \(the default walls on tags \[1, 2\] have no boundary particle\), nothing to close", line)
        end
        # a global exclusion (MOOD) with only unused walls: :strict does not fail either
        sim, logs = wc_run(merge(tube, mood, Dict{Symbol, Any}(:Wall_conservation => :strict)))
        @test wc_ok(sim) && occursin("nothing to close", last(wc_summary(logs)))

        # an unused default wall beside active ones decides nothing: a jittered channel periodic in y (tags 3 and 4 have no
        # boundary particle), the run with a fully accommodating default wall on tag 3 equals the run without it
        channel = wc_box(12, 0.2; tmax = 0.03, Grid_periodic = (false, true),
                         IC_uL = (1.0, 0.09, 0.02, 1.005), IC_uR = (0.9, 0.036, -0.02, 0.91))
        for (mode, acc) in ((:auto, 0.6), (:auto, 1.0), (:strict, 0.6), (:strict, 1.0))
            active = BCD(1 => diffuse_wall(1.0; accommodation = acc), 2 => diffuse_wall(1.0; accommodation = acc))
            runs = [wc_run(merge(channel, Dict{Symbol, Any}(:Wall_conservation => mode, :Grid_bc => bc)))
                    for bc in (active, merge(active, BCD(3 => diffuse_wall(1.0))))]
            (a, alogs), (b, blogs) = runs
            if mode === :strict && acc < 1
                @test a === nothing && b === nothing && wc_error(alogs) == wc_error(blogs) &&
                      occursin("requires full accommodation", wc_error(blogs))
            else
                @test wc_ok(a) && wc_ok(b) && a.t == b.t && a.x == b.x && a.u == b.u
                # (the same summary, the measured seconds aside: nothing about tag 3)
                untimed(logs) = replace(last(wc_summary(logs)), r"geometry preparation [^ ]+ s" => "")
                @test first(wc_summary(alogs)) == first(wc_summary(blogs)) && untimed(alogs) == untimed(blogs)
            end
        end
    end

    @testset "Open faces: hand-back, the wall balance, the total mass follows the open faces" begin
        reservoir(c) = merge(handback_reservoirs(diffuse_wall(1.0; conservative = c), FixedDirichlet(), FixedDirichlet()),
                        Dict{Symbol, Any}(:tmax => 0.01))
        p = merge(reservoir(false), Dict{Symbol, Any}(:Wall_conservation => :auto))
        sim, logs = wc_run(p)
        @test wc_ok(sim) && sim.u == run_simulation(reservoir(:mirror_handback)).u
        line = last(wc_summary(logs))
        @test occursin(r"hand-back on tags \[3, 4, 5\], plain weights projected \(\d+ rows, .* s, :Scheme_conservative_plain_weights set by the user\), wall mass balance exact to round-off, the total mass follows the flux through the open faces", line)
        @test !occursin("expected mass drift", line)
        @test isempty(wc_lines(logs, Base.CoreLogging.Warn))
        # a 1-D inlet (gas at speed 0.3 into a closed end): the mass grows above 1e-3, no closed-domain warning
        inlet = wc_tube(; tmax = 0.04, IC_uL = (1.0, 0.3, 2.5), IC_uR = (1.0, 0.3, 2.5),
                        Grid_bc = BCD(1 => FixedDirichlet(), 2 => diffuse_wall(1.0)), Wall_conservation = :auto)
        sim, logs = wc_run(inlet)
        @test wc_ok(sim) && wc_drift(sim) > 1e-3
        @test isempty(wc_lines(logs, Base.CoreLogging.Warn))
        @test wc_has(logs, Base.CoreLogging.Info, r"^Mass drift over the run .* \(open faces: the total mass follows their flux\)\.$")
    end

    @testset "The mass statistic and the drift line" begin
        # a leaking box (explicit mirror-only walls, nothing to close, Shepard volumes, coarse jittered cloud): the
        # warning above 1e-3 in a closed domain
        walls = Tuple(t => diffuse_wall(1.0; velocity = t == 4 ? (0.5, 0.0) : nothing, conservative = :mirror_only) for t in 1:4)
        p = wc_box(8, 0.3; tmax = 0.5, U = 0.5, walls, Grid_volumes = :shepard, Wall_conservation = :auto)
        sim, logs = wc_run(p)
        @test wc_ok(sim) && isapprox(first.(sim.stats[:bgk_mass]), wc_mass(sim); rtol = 1e-14)
        @test first.(sim.stats[:bgk_mass_drift]) ≈ wc_mass(sim) ./ wc_mass(sim)[1] .- 1
        @test abs(wc_drift(sim)) > 1e-3
        @test wc_has(logs, Base.CoreLogging.Warn, r"^Mass drift over the run \(t = 0.0 → 0.5, [\d.]+ s\): relative change .* above 1e-3 in a closed domain: the run does not conserve mass")
        # nothing without the stored volumes
        nov, nlogs = wc_run(merge(p, Dict{Symbol, Any}(:snapshot_fields => (:particle_orders,))))
        @test wc_ok(nov) && !haskey(nov.stats, :bgk_mass) && !wc_any(nlogs, r"Mass drift")
        # a nonfinite or zero initial mass: no relative drift, a warning
        eq = build_equation(HC.extract_namespace(p, :PDE), Dict{Symbol, Any}(:D => 2, :T => Float64))
        wc, _ = HC._wall_conservation(p)
        sim.u[1] = [zero(u) for u in sim.u[1]]
        delete!(sim.stats, :bgk_mass); delete!(sim.stats, :bgk_mass_drift)
        zlogs = Test.TestLogger(min_level = Base.CoreLogging.Info)
        Base.CoreLogging.with_logger(() -> HC._record_mass!(sim, eq, p, wc), zlogs)
        @test wc_has(zlogs.logs, Base.CoreLogging.Warn, r"the initial mass Σ V ρ is 0.0, no relative drift")
        @test haskey(sim.stats, :bgk_mass) && !haskey(sim.stats, :bgk_mass_drift)
        # Float32: the sums in Float64 (a million equal volumes; a ramp with the mean of the uniform density)
        n = 10^6
        V = [SVector(1f0 / n) for _ in 1:n]
        uniform = [SVector(1f0, 0f0, 0f0, 1f0) for _ in 1:n]
        ramp = [SVector(Float32(0.5 + (i - 0.5) / n), 0f0, 0f0, 1f0) for i in 1:n]
        m = HC._mass_series(eq, [V, V], [uniform, ramp])
        @test eltype(m) == Float64 && abs(m[2] / m[1] - 1) < 1e-6
    end

    @testset "Statistic names: a registered or stored name is not taken (the hyperbolic preset)" begin
        registry = copy(PDEStudioCore.get_stat_registry())
        try
            PDEStudioCore.set_stat_preset!("hyperbolic")
            @test haskey(PDEStudioCore.get_stat_registry(), :mass)
            p = wc_tube(; Wall_conservation = :auto)
            sim, logs = wc_run(p)
            @test wc_ok(sim) && haskey(sim.stats, :bgk_mass) && haskey(sim.stats, :bgk_mass_drift)
            # without the switch, with the preset: as before
            @test wc_ok(run_simulation(wc_tube()))
            # a registered `:bgk_mass`: the next free name, said in the log
            PDEStudioCore.register_stat!(:bgk_mass, :time)
            sim, logs = wc_run(p)
            @test wc_ok(sim) && haskey(sim.stats, :bgk_mass_2) && haskey(sim.stats, :bgk_mass_drift)
            @test wc_has(logs, Base.CoreLogging.Info, r"stored as :bgk_mass_2, :bgk_mass_drift \(the default names are taken\)")
        finally
            PDEStudioCore.set_stat_registry!(registry)
        end
    end
end
