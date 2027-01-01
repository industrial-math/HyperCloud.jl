# Group `walls-conservative`: the conservative diffuse walls (`diffuse_wall(…; conservative = true)`), every wall pair a
# wall face that HyperCloudCore closes with the run's flux: the pieces, the single gas, the mixture, the block form,
# moving walls and a free body. (The other wall tests are in sims_walls.jl; `BCD`, `bgk_wall_base` and `mass_change`
# are in runtests.jl.)

@testset "Walls" begin
    @testset "Wall-closure warnings" begin
        rest = (1.0, 0.0, 0.0, 1.0)
        params = merge(bgk_wall_base(; tmax = 0.002), Dict{Symbol, Any}(
            :PDE_D => 2, :PDE_gamma => 2.0, :PDE_Nv => 8, :PDE_vmax => 4.0,
            :Grid_mins => (0.0, 0.0), :Grid_maxs => (1.0, 1.0), :Grid_Ns => (8, 8),
            :Grid_periodic => (true, false), :Grid_randomness_factor => (0.0, 0.0),
            :Grid_volumes => :mls, :IC_uL => rest, :IC_uR => rest,
            :IC_p0 => (0.5, 0.5), :IC_n => (1.0, 0.0), :Scheme_streamed => true))
        stationary = diffuse_wall(1.0; conservative = true)
        sliding = diffuse_wall(1.0; conservative = true, velocity = (0.04, 0.0))
        mirror = diffuse_wall(1.0)
        run_with(changes...) = run_bgk_simulation(merge(params, Dict{Symbol, Any}(changes...)))
        channel(bottom, top; shared = (), extra...) =
            run_with(:Grid_bc => BCD(3 => bottom, 4 => top), :Flux_shared_wall_tags => shared, extra...)

        # Everything a run logs at Warn and above, and its result
        function logged(f)
            logger = Test.TestLogger(; min_level = Base.CoreLogging.Warn)
            result = Base.CoreLogging.with_logger(f, logger)
            return result, logger.logs
        end
        # The warnings of runs that must finish (a failed run logs an error and returns `nothing`)
        function warnings(f)
            result, logs = logged(f)
            @test result !== nothing
            @test all(l -> l.level == Base.CoreLogging.Warn, logs)
            return [string(l.message) for l in logs]
        end
        # The four warnings, by a phrase each
        PAIR, PLAIN, SHEPARD, MIXED = "use the pair closure", "plain weights alone", "with Shepard volumes", "are mirror-only while"
        having(w, key) = filter(m -> occursin(key, m), w)
        GUIDE = "Which wall closure?"
        ours(w) = having(w, GUIDE)   # (HyperCloudCore's own warnings, e.g. about map tags without particles, aside)

        @testset "Pair closure: one warning per run, at walls at rest too" begin
            w = warnings(() -> channel(stationary, stationary))
            @test length(w) == 1
            m = only(having(w, PAIR))
            @test occursin("tags [3, 4]", m)                                   # the tags
            @test occursin("wrong tangential wall momentum", m)                # the risk
            @test occursin("at a wall at rest", m)
            @test occursin(":mirror_handback", m) && occursin(":Flux_shared_wall_tags", m)   # the remedies of this run
            @test occursin(GUIDE, m)
            @test !occursin("tangential wall velocity", m)
            for (bottom, top, tag) in ((stationary, mirror, "[3]"), (mirror, stationary, "[4]"))
                w = warnings(() -> channel(bottom, top))
                @test occursin("tags $tag", only(having(w, PAIR)))
            end
            # A wall velocity along the normal is no sliding
            for top in (diffuse_wall(1.0; conservative = true, velocity = (0.0, 0.0)),
                        diffuse_wall(1.0; conservative = true, velocity = (0.0, 0.04)))
                w = warnings(() -> channel(stationary, top))
                @test length(w) == 1 && !occursin("tangential wall velocity", only(w))
            end
            # Each run warns again (no `maxlog` across runs), and only once
            @test length(warnings(() -> (channel(stationary, stationary); channel(stationary, stationary)))) == 2
        end

        @testset "Sliding wall: named in the same warning, no second one" begin
            w = warnings(() -> channel(stationary, sliding))
            @test length(w) == 1
            @test occursin(PAIR, only(w)) && occursin("Tag 4 has a tangential wall velocity", only(w))
            # Keep the logger active across runs: the warning of one run does not hide that of the next
            w = warnings(() -> (channel(stationary, sliding); channel(sliding, sliding)))
            @test length(w) == 2
            @test occursin("Tag 4 has", w[1]) && occursin(r"Tag [34] has", w[2])
            # A sliding wall that is not pair-closed adds nothing
            w = warnings(() -> channel(stationary, diffuse_wall(1.0; velocity = (0.04, 0.0))))
            @test !any(m -> occursin("tangential wall velocity", m), w)
        end

        @testset "Prescribed sliding velocity at the wall foot" begin
            sliding_field = RigidWallRotation((0.0, 0.0), 0.04)
            w = warnings(() -> channel(stationary, diffuse_wall(1.0; conservative = true, velocity_field = sliding_field)))
            @test length(w) == 1 && occursin("Tag 4 has a tangential wall velocity", only(w))
            # At the lid (y = 1) this field is purely normal. At the ghost positions it also slides.
            normal_field = RigidWallRotation((0.0, 1.0), 0.04)
            w = warnings(() -> channel(stationary, diffuse_wall(1.0; conservative = true, velocity_field = normal_field)))
            @test length(w) == 1 && !occursin("tangential wall velocity", only(w))
            w = warnings(() -> channel(stationary, diffuse_wall(1.0; velocity_field = sliding_field)))
            @test !any(m -> occursin("tangential wall velocity", m), w)
        end

        @testset "Remedies that apply: no shared faces with a wall velocity field or a `:gas` closing face" begin
            # HyperCloudCore refuses `:Flux_shared_wall_tags` whenever a wall velocity field or a local closing face is in
            # the conditions; hand-back supports the field but not a `:gas` wall
            field_wall = diffuse_wall(1.0; conservative = true, velocity_field = RigidWallRotation((0.0, 0.0), 0.04))
            m = only(having(warnings(() -> channel(stationary, field_wall)), PAIR))
            @test !occursin(":Flux_shared_wall_tags", m)
            @test occursin(":mirror_handback", m) && occursin("where it applies", m)
            m = only(having(warnings(() -> channel(stationary, diffuse_wall(:gas; conservative = true))), PAIR))
            @test !occursin(":Flux_shared_wall_tags", m) && !occursin(":mirror_handback", m)
            @test occursin("conservative = false", m)
        end

        @testset "Hand-back remedy next to open faces" begin
            # A channel with an open inlet and outlet: hand-back accepts `FixedDirichlet` and `OutflowBC` faces next to
            # its walls, so the remedy says so instead of asking for a closed vessel
            m = only(having(warnings(() -> run_with(:Grid_periodic => (false, false),
                                                    :Grid_bc => BCD(1 => FixedDirichlet(), 2 => OutflowBC(),
                                                                    3 => stationary, 4 => stationary))), PAIR))
            @test occursin(":mirror_handback", m)
            @test occursin("open faces with `FixedDirichlet()` or `OutflowBC()` are fine", m)
            @test occursin("no `:Boundary_open_flow`", m)
            @test !occursin("closed vessel", m)
        end

        @testset "No scan of the cloud without ghosts" begin
            # (`core = nothing`: reading the cloud's arrays would throw)
            fake(N_ghost, core) = (; geometry = (; bc_map = Dict(3 => mirror)), meta = (; N = 4, N_ghost), core)
            @test HyperCloud._active_wall_tags(fake(0, nothing)) == Int[]
            @test HyperCloud._active_wall_tags(fake(2, (; tags = [0, 0, 3, 3], is_boundary = [false, false, true, true]))) == [3]
        end

        @testset "Remedies that apply: a state split over two host parts" begin
            # One warning from the outer runner (none per part), without hand-back and shared walls, which need one part
            w = warnings(() -> channel(stationary, stationary; PDE_block_width = 8, PDE_devices = 2))
            @test length(w) == 1
            m = only(having(w, PAIR))
            @test !occursin(":mirror_handback", m) && !occursin(":Flux_shared_wall_tags", m)
            @test occursin("conservative = false", m)
        end

        @testset "No warning for the safe set-ups" begin
            # The shared planar closure of flat box walls, and mirror-only walls without plain weights
            @test isempty(warnings(() -> channel(stationary, sliding; shared = (3, 4))))
            @test isempty(warnings(() -> channel(mirror, mirror)))
            @test isempty(warnings(() -> channel(mirror, diffuse_wall(1.0; velocity = (0.04, 0.0)))))
            # Slip walls are not diffuse walls: they are no mirror-only tags of a vessel
            @test isempty(warnings(() -> channel(slip_wall(), slip_wall())))
            # A partial shared selection: only the pair-closed tag outside it is named
            w = warnings(() -> channel(stationary, stationary; shared = (3,)))
            @test occursin("tags [4]", only(having(w, PAIR)))
        end

        @testset "Only active tags count" begin
            # Fully periodic box: the conservative walls of the map have no particle, and Shepard volumes are not a risk
            pair_walls = BCD(3 => stationary, 4 => stationary)
            delete_volumes(changes...) = (p = merge(params, Dict{Symbol, Any}(changes...)); delete!(p, :Grid_volumes); run_bgk_simulation(p))
            @test isempty(ours(warnings(() -> delete_volumes(:Grid_periodic => (true, true), :Grid_bc => pair_walls))))
            # Periodic x axis with unused pair-closed tags 1 and 2: no mixed warning, and the plain-weights warning stays
            unused = BCD(1 => stationary, 2 => stationary, 3 => mirror, 4 => mirror)
            w = ours(warnings(() -> run_with(:Grid_bc => unused, :Scheme_conservative_plain_weights => true)))
            @test length(w) == 1
            @test occursin("tags [3, 4]", only(having(w, PLAIN)))
        end

        @testset "Plain weights without a wall that closes its pairs" begin
            w = warnings(() -> channel(mirror, mirror; Scheme_conservative_plain_weights = true))
            @test length(w) == 1
            m = only(having(w, PLAIN))
            @test occursin(":Scheme_conservative_plain_weights => true", m)
            @test occursin("tags [3, 4]", m)
            @test occursin("do not enforce the wall mass balance", m)
            @test occursin("drop the key", m) && occursin(GUIDE, m)
            @test occursin(":mirror_handback", m)   # single gas: hand-back is offered
            # With a closing wall there is no such warning
            @test isempty(having(warnings(() -> channel(stationary, stationary; Scheme_conservative_plain_weights = true)), PLAIN))
            # Without the key, or without any wall, there is none either
            @test isempty(warnings(() -> channel(mirror, mirror; Scheme_conservative_plain_weights = false)))
            @test isempty(warnings(() -> run_with(:Grid_periodic => (true, true), :Scheme_conservative_plain_weights => true)))
            # A mixture: hand-back refuses mixtures, so only the pair closure is offered
            mix1 = BGKMixture(Val(1), (1.0,), fill(1.0, 1, 1), (velocity_grid(:uniform, 16, 6.0),); epsilon = 1e-2)
            U1 = mixture_state(mix1, (1.0,), (0.0,), (1.0,))
            mixture = merge(bgk_wall_base(; Ns = 20, tmax = 0.002), Dict{Symbol, Any}(:PDE_name => :bgk_mixture,
                :PDE_masses => (1.0,), :PDE_lambda => fill(1.0, 1, 1), :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0,),
                :IC_uL => Tuple(U1), :IC_uR => Tuple(U1), :Grid_volumes => :mls, :Scheme_streamed => true,
                :Scheme_conservative_plain_weights => true, :Grid_bc => BCD(1 => mirror, 2 => mirror)))
            delete!(mixture, :PDE_tau); delete!(mixture, :PDE_gamma)
            m = only(having(warnings(() -> run_bgk_simulation(mixture)), PLAIN))
            @test occursin("tags [1, 2]", m)
            @test !occursin(":mirror_handback", m) && occursin("`conservative = true`", m)
        end

        @testset "Pair closure with Shepard volumes" begin
            w = warnings(() -> channel(stationary, stationary; Grid_volumes = :shepard))
            @test length(w) == 2
            m = only(having(w, SHEPARD))
            @test occursin("tags [3, 4]", m)
            @test occursin("`:Grid_volumes => :shepard`", m)
            @test occursin("uses the selected volumes", m) && occursin("not the physical mass", m)
            @test occursin("Remedy: `:Grid_volumes => :mls`", m)
            # The key omitted: the same explanation, naming the default
            omitted = merge(params, Dict{Symbol, Any}(:Grid_bc => BCD(3 => stationary, 4 => stationary)))
            delete!(omitted, :Grid_volumes)
            m = only(having(warnings(() -> run_bgk_simulation(omitted)), SHEPARD))
            @test occursin("omitted", m) && occursin("uses the selected volumes", m) && occursin("not the physical mass", m)
            # Once per run
            w = warnings(() -> (channel(stationary, stationary; Grid_volumes = :shepard); channel(stationary, stationary; Grid_volumes = :shepard)))
            @test length(having(w, SHEPARD)) == 2
            # MLS volumes: no such warning; mirror-only walls with Shepard volumes are not a conservative set-up
            @test isempty(having(warnings(() -> channel(stationary, stationary)), SHEPARD))
            @test isempty(warnings(() -> channel(mirror, mirror; Grid_volumes = :shepard)))
        end

        @testset "Pair-closed and mirror-only tags together" begin
            m = only(having(warnings(() -> channel(stationary, mirror)), MIXED))
            @test occursin("tags [4] are mirror-only while tags [3]", m)
            @test occursin("not closed", m) && occursin("one closure on every wall", m)
            @test occursin("tags [3] are mirror-only while tags [4]", only(having(warnings(() -> channel(mirror, stationary)), MIXED)))
            @test isempty(having(warnings(() -> channel(stationary, stationary)), MIXED))
            @test isempty(having(warnings(() -> channel(mirror, mirror)), MIXED))
        end

        @testset "A scheme without wall faces: only HyperCloudCore explains the fallback" begin
            # Central drops the wall faces (HyperCloudCore warns once per session); the walls are ghost walls then
            p = merge(params, Dict{Symbol, Any}(:Scheme_name => :Central, :Grid_bc => BCD(3 => stationary, 4 => mirror)))
            delete!(p, :Grid_volumes)
            w = warnings(() -> run_bgk_simulation(p))
            @test length(w) == 1 && occursin("uses ordinary ghost walls", only(w))   # (`maxlog` counts per logger)
        end

        @testset "A refused run gives no wall-closure warning" begin
            for (changes, message) in (
                ((:Grid_bc => BCD(3 => stationary, 4 => stationary), :Scheme_name => :Upwind, :Scheme_order => 1,
                  :Scheme_upwind_alg_nd => :Classic),
                 "need a MUSCL scheme"),
                ((:Grid_bc => BCD(3 => stationary, 4 => stationary), :Flux_shared_wall_tags => (3,),
                  :PDE_block_width => 8, :PDE_devices => 2), "omit `shared_wall_tags`"),
                ((:Grid_bc => BCD(3 => stationary, 4 => diffuse_wall(:gas; conservative = true)),
                  :PDE_block_width => 8, :PDE_devices => 2), "prescribed static faces"))
                result, logs = logged(() -> run_with(changes...))
                @test result === nothing
                @test length(logs) == 1 && only(logs).level == Base.CoreLogging.Error
                err, _ = only(logs).kwargs[:exception]
                @test occursin(message, sprint(showerror, err))
            end
        end
    end

    @testset "Conservative diffuse walls (`conservative = true`): every wall pair a wall face, the content of a closed vessel" begin
        HCC = HyperCloudCore
        w1 = diffuse_wall(1.0; conservative = true)
        @test HCC.closes_wall_pairs(w1) && !HCC.closes_wall_pairs(diffuse_wall(1.0)) && !HCC.closes_wall_pairs(slip_wall())
        @test w1.op.conservative && !DiffuseWall(1.0).conservative && !DiffuseWall(:gas).conservative
        @test DiffuseWall{Float64, Nothing}(1.0, nothing, 1.0).conservative == false
        # the stored form of a wall without the option is what it was; with it the option is part of the identity
        if isdefined(HyperCloud.PDEStudioCore, :param_identity)
            id = HyperCloud.PDEStudioCore.param_identity
            @test keys(id(DiffuseWall(1.0))) == (:temperature, :velocity, :accommodation)
            @test id(w1.op).conservative === true
        end
        # --- the pieces, single gas: the emission, the mass, and the closure HyperCloudCore makes of them with the run's
        #     flux (the ghost side of a pair with the density that returns what the particle sends)
        nodes, wq = velocity_grid(:uniform, 16, 6.0)
        eq = BGKEquation(Val(1), nodes, wq, 1.4, ConstantRelaxationTime(1e-2))
        fw, _ = equilibrium(eq, SVector(1.0, 0.0, 2.5))                       # the wall's Maxwellian (θ = 1)
        f, _  = equilibrium(eq, SVector(1.3, 0.4, 0.5 * 1.3 * 0.4^2 + 2.5 * 1.3 * 1.6))
        @test HCC.wall_species(eq) == 1 && HCC.wall_mass(eq, f)[1] ≈ 1.3
        face = HCC.wall_face(w1.op, eq)
        @test face isa HyperCloud.DiffuseFace{1}
        E = @inferred HCC.wall_emission(face, eq, nothing)
        @test E ≈ fw                                                                     # (unit density)
        # the half mass fluxes the closure takes from the flux: the two halves of the mass flux of the state
        half = HCC._halves(RusanovFlux(), eq, eq, f, Val(1))
        @test half[1] > 0 > half[2] && half[1] + half[2] ≈ moments(eq, f)[2]
        function pair_mass(fi, g, c, dir; e = eq)                                         # the mass flux of the pair, c ⋅ F*
            fL, fR = dir[1] > 0 ? (fi, g) : (g, fi)
            F = RusanovFlux()(Flux{1, 32, Float64}((fL,)), Flux{1, 32, Float64}((fR,)), HCC.flux(e, fL), HCC.flux(e, fR), e)
            return c[1] * HCC.wall_mass(eq, F[1])[1]
        end
        for (c, dir) in ((SVector(0.7), SVector(1.0)), (SVector(-0.4), SVector(-1.0)))
            g, λ, a = HCC._wall_pair_ghost(RusanovFlux(), eq, face, f, c, dir)
            @test abs(pair_mass(f, g, c, dir)) < 1e-13 && g ≈ λ[1] * fw                 # the pair returns what it is sent
            @test a[1] ≈ c[1] * (dir[1] > 0 ? half[1] : half[2])
            @test HCC._wall_pair_ghost(RusanovFlux(), eq, face, fw, c, dir)[1] ≈ fw     # the wall's own gas is returned as it is
        end
        # (a weight against the sorting direction sends nothing: no exchange)
        g, λ, a = HCC._wall_pair_ghost(RusanovFlux(), eq, face, f, SVector(-0.7), SVector(1.0))
        @test g == f && iszero(λ) && iszero(a)
        @test_throws "needs full accommodation (got 0.5)" HCC.wall_face(DiffuseWall(1.0; accommodation = 0.5, conservative = true), eq)
        # the block form: the blocks of the same emission and mass
        bk = BGKBlocks(eq, Val(8))
        Y  = [State{8, Float64}(ntuple(j -> f[(b - 1) * 8 + j], 8)) for b in 1:HCC.num_blocks(bk)]
        @test all(b -> (@inferred HCC.wall_emission(face, BlockOf(bk, b), nothing)) ≈ State{8, Float64}(ntuple(j -> fw[(b - 1) * 8 + j], 8)), 1:4)
        @test sum(HCC.wall_mass(BlockOf(bk, b), Y[b]) for b in 1:HCC.num_blocks(bk)) ≈ 1.3
        @test sum(HCC._halves(RusanovFlux(), BlockOf(bk, b), BlockOf(bk, b), Y[b], Val(1)) for b in 1:4) ≈ half
        # (the species and the face of the block form are the BGK equation's, through `parent_equation`)
        @test HCC.wall_species(bk) == 1 && HCC.wall_face(w1.op, bk) == face
        @testset "Split parts must prescribe the same wall temperatures" begin
            function temperature_part(blocks, right_temperature)
                walls = BCD(1 => w1, 2 => diffuse_wall(right_temperature; conservative = true))
                geom = get_rectangular_domain(Float64, (0.0,), (1.0,); bc_map = walls)
                pg = ParticleGrid(geom, (0.05,), ExponentialWeightFunction(1.0, 0.125), 8)
                wf = wall_faces(RusanovFlux(), bk, pg; first_block = first(blocks))
                sc = MUSCL(Float64, 1, 8, 2, NoLimiter(), wf)
                ts = BlockTimeStepper(bk, sc, MOOD(), (), RK3_SSP_Tableau(Float64); blocks)
                return BlockPart(pg, ts, BlockState(bk, pg; blocks))
            end
            @test_throws "same prescribed wall face parameters" BlockDevices(bk, [temperature_part(1:2, 1.0),
                                                                                   temperature_part(3:4, 2.0)])
        end
        # the mixture: every species with its own Maxwellian and its own density
        lam = [19.96 1.153; 1.153 17.52]
        mix = BGKMixture(Val(1), (1.0, 10.0), lam, (velocity_grid(:uniform, 16, 6.0), velocity_grid(:uniform, 16, 3.0)); epsilon = 1e-2)
        Um  = mixture_state(mix, (1.0, 0.3), (0.2, 0.2), (1.2, 1.2))
        fm  = HyperCloud._cat(ntuple(s -> first(equilibrium(mix.species[s], SVector{3}(Um[(3s - 2):(3s)]))), 2))
        @test HCC.wall_species(mix) == 2 && HCC.wall_mass(mix, fm) ≈ SVector(1.0, 0.3)
        @test HCC.wall_scale(mix, fm, SVector(2.0, 3.0)) ≈ HyperCloud._cat((2 * fm[SVector{32}(1:32)], 3 * fm[SVector{32}(33:64)]))
        fmx = HCC.wall_face(w1.op, mix)
        @test fmx isa HyperCloud.DiffuseFace{2} && HCC.wall_mass(mix, HCC.wall_emission(fmx, mix, nothing)) ≈ SVector(1.0, 1.0)
        gm, λm, _ = HCC._wall_pair_ghost(RusanovFlux(), mix, fmx, fm, SVector(0.7), SVector(1.0))
        Fm = RusanovFlux()(Flux{1, 64, Float64}((fm,)), Flux{1, 64, Float64}((gm,)), HCC.flux(mix, fm), HCC.flux(mix, gm), mix)
        @test maximum(abs, HCC.wall_mass(mix, Fm[1])) < 1e-13 && all(>(0), λm)           # (species by species)
        mb = MixtureBlocks(mix, Val(8))
        Em = HCC.wall_emission(fmx, mix, nothing)
        @test all(b -> HCC.wall_emission(fmx, BlockOf(mb, b), nothing) ≈ State{8, Float64}(ntuple(j -> Em[(b - 1) * 8 + j], 8)), 1:HCC.num_blocks(mb))
        @test [HCC.wall_block_species(mb, b) for b in 1:HCC.num_blocks(mb)] == [1, 1, 1, 1, 2, 2, 2, 2]
        @test HCC.wall_species(mb) == 2 && HCC.wall_face(w1.op, mb) == fmx                # (the mixture's, `parent_equation`)
        @test_throws ArgumentError HCC.wall_species(LinearAdvection(((2.0,),), Float64))  # (neither its own nor a parent's)
        # nothing of this may be left to run time: it runs in device kernels (see the note at the load's tests)
        allocs(f::F, args...) where {F} = (f(args...); @allocated f(args...))
        @test allocs(HCC.wall_emission, face, eq, nothing) == 0 && allocs(HCC.wall_emission, fmx, mix, nothing) == 0
        @test allocs(HCC.wall_emission, face, BlockOf(bk, 2), nothing) == 0 && allocs(HCC.wall_emission, fmx, BlockOf(mb, 6), nothing) == 0
        @test allocs(HCC.wall_mass, mix, fm) == 0 && allocs(HCC.wall_mass, BlockOf(mb, 6), State{8, Float64}(ntuple(j -> fm[40 + j], 8))) == 0
        @test allocs(HCC.wall_scale, mix, fm, SVector(2.0, 3.0)) == 0

        # --- a wall that moves, and a wall at the temperature of the gas: the Maxwellian per particle, the pair closed in
        #     the frame of the wall
        gasw = DiffuseWall(:gas; conservative = true)
        @test HCC.wall_face_local(gasw) && !HCC.wall_face_local(w1.op) && HCC.closes_wall_pairs(diffuse_wall(:gas; conservative = true))
        # the flux relative to the wall: per velocity the upwind flux of v − w
        function frame_mass(fi, g, c, dir, wv)
            n = 0.0
            for k in 1:16
                v, wk = HyperCloud.velocity_node(eq, k)
                u = v[1] - wv[1]
                n += wk * u * ((dir[1] > 0) == (u >= 0) ? fi[k] : g[k])
            end
            return c[1] * n
        end
        for wv in (SVector(-0.3), SVector(0.25))
            loc = @inferred HCC.wall_local_face(face, eq, f, wv)
            @test loc.ok && loc isa HyperCloud.DiffuseLocal{1}
            fwv, _ = equilibrium(eq, SVector(1.0, wv[1], 0.5 * wv[1]^2 + 2.5))
            @test HCC.wall_emission(face, eq, loc) ≈ fwv                                  # the Maxwellian at the wall's velocity
            for (c, dir) in ((SVector(0.7), SVector(1.0)), (SVector(-0.4), SVector(-1.0)))
                g, λ, a = HCC._wall_pair_ghost(RusanovFlux(), eq, face, f, c, dir, loc, wv)
                @test g != f && abs(frame_mass(f, g, c, dir, wv)) < 1e-13 && a[1] > 0     # nothing passes relative to the wall
                @test g ≈ λ[1] * fwv
            end
            # (a pair that sends nothing relative to the wall: no exchange)
            g, λ, a = HCC._wall_pair_ghost(RusanovFlux(), eq, face, f, SVector(-0.7), SVector(1.0), loc, wv)
            @test g == f && iszero(a)
            # the block form of the local face
            @test HCC.wall_local_face(face, bk, Y, 1, length(Y), 1, wv) == loc
            @test all(b -> HCC.wall_emission(face, BlockOf(bk, b), loc) ≈ State{8, Float64}(ntuple(j -> fwv[(b - 1) * 8 + j], 8)), 1:4)
        end
        # a wall at rest in this form is the wall at rest
        loc0 = HCC.wall_local_face(face, eq, f, SVector(0.0))
        @test HCC._wall_pair_ghost(RusanovFlux(), eq, face, f, SVector(0.7), SVector(1.0), loc0, SVector(0.0))[1] ≈
              HCC._wall_pair_ghost(RusanovFlux(), eq, face, f, SVector(0.7), SVector(1.0))[1]
        # the wall at the temperature of the gas returns a gas at rest in equilibrium as it is, whatever its temperature
        fgas = HCC.wall_face(gasw, eq)
        fe, _ = equilibrium(eq, SVector(1.3, 0.0, 2.5 * 1.3 * 1.6))
        loce = @inferred HCC.wall_local_face(fgas, eq, fe, SVector(0.0))
        @test loce.ok && HCC._wall_pair_ghost(RusanovFlux(), eq, fgas, fe, SVector(0.7), SVector(1.0), loce, SVector(0.0))[1] ≈ fe
        # (a zero state, as the faces evaluate it for the type: no Maxwellian, no emission)
        z0 = HCC.wall_local_face(fgas, eq, zero(f), SVector(0.0))
        @test !z0.ok && iszero(HCC.wall_emission(fgas, eq, z0))
        # the mixture: species by species, at the temperature of the mixture
        fmg  = HCC.wall_face(gasw, mix)
        Ue   = mixture_state(mix, (1.0, 0.3), (0.0, 0.0), (1.2, 1.2))
        fme  = HyperCloud._cat(ntuple(s -> first(equilibrium(mix.species[s], SVector{3}(Ue[(3s - 2):(3s)]))), 2))
        locm = @inferred HCC.wall_local_face(fmg, mix, fme, SVector(0.0))
        @test locm.ok && HCC._wall_pair_ghost(RusanovFlux(), mix, fmg, fme, SVector(0.7), SVector(1.0), locm, SVector(0.0))[1] ≈ fme
        wv   = SVector(-0.3)
        locw = HCC.wall_local_face(fmx, mix, fm, wv)
        Ym   = [State{8, Float64}(ntuple(j -> fm[(b - 1) * 8 + j], 8)) for b in 1:HCC.num_blocks(mb)]
        @test HCC.wall_local_face(fmx, mb, Ym, 1, length(Ym), 1, wv) == locw
        gmw, λw, _ = HCC._wall_pair_ghost(RusanovFlux(), mix, fmx, fm, SVector(0.7), SVector(1.0), locw, wv)
        Fmw = RusanovFlux()(Flux{1, 64, Float64}((fm,)), Flux{1, 64, Float64}((gmw,)), HCC.flux(HCC.ALEFrame(mix, wv), fm),
                            HCC.flux(HCC.ALEFrame(mix, wv), gmw), HCC.ALEFrame(mix, wv))
        @test maximum(abs, HCC.wall_mass(mix, Fmw[1])) < 1e-13 && all(>(0), λw)
        @test allocs(HCC.wall_local_face, face, eq, f, wv) == 0 && allocs(HCC.wall_local_face, fmg, mix, fme, wv) == 0
        @test allocs(HCC.wall_local_face, face, bk, Y, 1, length(Y), 1, wv) == 0 && allocs(HCC.wall_local_face, fmx, mb, Ym, 1, length(Ym), 1, wv) == 0
        @test allocs(HCC.wall_emission, fmx, BlockOf(mb, 6), locw) == 0 && allocs(HCC.wall_emission, fmx, mix, locw) == 0

        # --- runs. An equilibrium gas between such walls stays in equilibrium (standard and block form)
        cons(θ) = diffuse_wall(θ; conservative = true)
        for extra in ((), (:PDE_block_width => 8,))
            sim = run_bgk_simulation(merge(bgk_wall_base(), Dict{Symbol, Any}(:Grid_bc => BCD(1 => cons(1.0), 2 => cons(1.0)), :Grid_volumes => :mls, extra...)))
            @test sim !== nothing
            sim !== nothing && @test maximum(maximum(abs.(u - SVector(1.0, 0.0, 2.5))) for u in sim.u[end]) < 1e-12
        end
        # The hot-wall tube (the mass by the trapezoid rule, independent of the cloud's volumes): the mirrored ghosts lose
        # mass at first order (6.97e-3 / 3.60e-3 at 50 / 100 particles), the wall faces at second (−6.9e-5 / −2.1e-5)
        function drift(conservative, Ns; extra...)
            sim = run_bgk_simulation(merge(bgk_wall_base(; Ns, tmax = 0.5), Dict{Symbol, Any}(:Grid_volumes => :mls,
                :Grid_bc => BCD(1 => diffuse_wall(1.0; conservative), 2 => diffuse_wall(2.0; conservative)), extra...)))
            return sim === nothing ? (NaN, nothing) : (mass_change(sim), sim)
        end
        d0, _ = drift(false, 50)
        d1, s1 = drift(true, 50)
        d2, _ = drift(true, 100)
        @test d0 > 5e-3 && abs(d1) < 1e-4 && abs(d2) < abs(d1) / 3
        @test maximum(u -> 2 * (u[3] - 0.5 * u[2]^2 / u[1]) / (5 * u[1]), s1.u[end]) > 1.8          # heated next to the hot wall
        # the block form is the same run
        db, sb = drift(true, 50; PDE_block_width = 8)
        @test abs(db - d1) < 1e-10 && maximum(maximum(abs.(ub - us)) for (ub, us) in zip(sb.u[end], s1.u[end])) < 1e-9
        # A divergence fit of degree 3 (MUSCL3, MUSCL4, stencil radius 3.5): the far ghost of a stencil has a weight
        # against its offset, and its pair cannot be closed. What it carries is handed back like the pair defects: the
        # content of the cloud's volumes stays (the A1 review of 0.8.7 measured −3.1e-3 and −2.9e-3 here). (MUSCL3 only:
        # MUSCL4 fits its divergence with the same degree 3, `_div_idx`, and was a compilation of its own.)
        for (order, extra) in ((3, ()), (3, (:PDE_block_width => 8,)))
            sim = run_bgk_simulation(merge(bgk_wall_base(; Ns = 50, tmax = 0.2), Dict{Symbol, Any}(:Grid_volumes => :mls, :snapshot_fields => (:volumes,),
                :Scheme_order => order, :Weight_range => 3.5, :Grid_bc => BCD(1 => cons(1.0), 2 => cons(2.0)), extra...)))
            @test sim !== nothing
            sim === nothing && continue
            vcont(k) = sum(first(sim.stats[:volumes][k][i]) * sim.u[k][i][1] for i in eachindex(sim.u[k]))
            @test abs(vcont(lastindex(sim.t)) / vcont(1) - 1) < 1e-11
        end
        # A wall at the temperature of the gas as the first closing tag, in a Chu gas (γ = 1.4): its face has no emission
        # of its own (the placeholder α = 0 gives θ̂ = −1/0 and log(−Inf) in the Chu normalisation), so the block pipeline
        # checks its mass table on the tag's local sample. HyperCloudCore 0.12.3 checked it on the placeholder, and every
        # such block run failed in setup with a DomainError (fixed in 0.12.4). The vessel keeps its content in both forms.
        gas_first = map(((), (:PDE_block_width => 8,))) do extra
            sim = run_bgk_simulation(merge(bgk_wall_base(; Ns = 40, tmax = 0.05), Dict{Symbol, Any}(:Grid_volumes => :mls,
                :snapshot_fields => (:volumes,), :IC_uR => (0.5, 0.0, 1.0),
                :Grid_bc => BCD(1 => diffuse_wall(:gas; conservative = true), 2 => cons(2.0)), extra...)))
            @test sim !== nothing
            sim
        end
        if all(!isnothing, gas_first)
            gcont(sim, k) = sum(first(sim.stats[:volumes][k][i]) * sim.u[k][i][1] for i in eachindex(sim.u[k]))
            @test all(sim -> abs(gcont(sim, lastindex(sim.t)) / gcont(sim, 1) - 1) < 1e-11, gas_first)
            @test maximum(maximum(abs.(ub - us)) for (ub, us) in zip(gas_first[2].u[end], gas_first[1].u[end])) < 1e-9
        end
        # with MOOD (partial passes) the wall keeps its mass as well
        dm, _ = drift(true, 50; MOOD_criterion = :K, MOOD_strategy = :EPD1, MOOD_delta_relax = 1e-4, Flux_name = :AlignedRusanov)
        @test abs(dm) < 2e-4
        # MOODk's share for rough components next to a boundary (`:MOOD_relative_wall`) leaves the wall layer alone: on
        # the mirrored ghosts the wall then lets more mass through (+6.2e-3 → +7.5e-3), between conservative walls it
        # costs nothing (−3.2e-6 → −3.3e-6)
        kw = (; MOOD_criterion = :K, MOOD_strategy = :EPD1, MOOD_delta_relax = 1e-4, Flux_name = :AlignedRusanov)
        dw, _ = drift(true, 50; kw..., MOOD_relative_wall = 0.02)
        g0, _ = drift(false, 50; kw...)
        gw, _ = drift(false, 50; kw..., MOOD_relative_wall = 0.02)
        @test abs(dw) < 2e-5
        @test g0 > 5e-3 && gw > 1.1 * g0
        # A mixture between a cold and a hot conservative wall: the content of every species, with the cloud's volumes,
        # to round-off (the volumes of a lattice differ only next to the walls, where the closure hands the defects back)
        U0 = mixture_state(mix, (1.0, 0.3), (0.0, 0.0), (1.0, 1.0))
        mbase = merge(bgk_wall_base(; tmax = 0.2), Dict{Symbol, Any}(:PDE_name => :bgk_mixture, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam,
                      :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0, 3.0), :IC_uL => Tuple(U0), :IC_uR => Tuple(U0),
                      :Grid_volumes => :mls, :snapshot_fields => (:volumes,)))
        delete!(mbase, :PDE_tau); delete!(mbase, :PDE_gamma)
        content(sim, k, s) = sum(first(sim.stats[:volumes][k][i]) * sim.u[k][i][3s - 2] for i in eachindex(sim.u[k]))
        change(sim, s) = content(sim, lastindex(sim.t), s) / content(sim, 1, s) - 1
        ref = run_bgk_simulation(merge(mbase, Dict{Symbol, Any}(:Grid_bc => BCD(1 => diffuse_wall(1.0), 2 => diffuse_wall(2.0)))))
        @test ref !== nothing && abs(change(ref, 1)) > 1e-3
        sims = map(((), (:PDE_block_width => 8,))) do extra
            sim = run_bgk_simulation(merge(mbase, Dict{Symbol, Any}(:Grid_bc => BCD(1 => cons(1.0), 2 => cons(2.0)), extra...)))
            @test sim !== nothing
            @test abs(change(sim, 1)) < 1e-11 && abs(change(sim, 2)) < 1e-11
            sim
        end
        @test maximum(maximum(abs.(ub - us)) for (ub, us) in zip(sims[2].u[end], sims[1].u[end])) < 1e-9
        # The uneven split cuts inside a species. The halves and the band residual must be summed species by species.
        split = run_bgk_simulation(merge(mbase, Dict{Symbol, Any}(
            :PDE_block_width => 8, :PDE_devices => 3,
            :Grid_bc => BCD(1 => cons(1.0), 2 => cons(2.0)))))
        @test split !== nothing
        if split !== nothing
            @test split.x == sims[2].x && split.stats[:volumes] == sims[2].stats[:volumes]
            @test maximum(norm(u - v, Inf) for (a, b) in zip(split.u, sims[2].u) for (u, v) in zip(a, b)) < 1e-11
            @test abs(change(split, 1)) < 1e-11 && abs(change(split, 2)) < 1e-11
        end
        # --- moving walls. A piston closing a tube at 0.2 until the shock has come back from the end wall (the mass by the
        #     trapezoid rule up to the faces): −5.0e-3 with the ghost states, +4.3e-4 with conservative walls
        function piston_run(conservative; Tw = 1.0, w = 0.2, extra...)
            piston = Moving(Tagged(HalfSpace((1.0,), (1.0,)), 2), translating((-w,)))
            tube   = intersect(Tagged(Cuboid((0.0,), (1.5,)), 1), piston)
            sim = run_bgk_simulation(merge(bgk_wall_base(; Ns = 150, tmax = 1.0), Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => tube,
                :Grid_mins => (0.0,), :Grid_maxs => (1.5,), :Grid_volumes => :mls,
                :Grid_bc => BCD(1 => diffuse_wall(1.0; conservative), 2 => diffuse_wall(Tw; conservative)), extra...)))
            sim === nothing && return (NaN, nothing)
            xs = [x[1] for x in sim.x[end]]; o = sortperm(xs); us = sim.u[end]
            m = sum((us[o[i]][1] + us[o[i + 1]][1]) / 2 * (xs[o[i + 1]] - xs[o[i]]) for i in 1:length(o) - 1) +
                us[o[1]][1] * xs[o[1]] + us[o[end]][1] * (1 - w * sim.t[end] - xs[o[end]])
            return (m - 1, sim)
        end
        p0, _  = piston_run(false)
        p1, s1 = piston_run(true)
        @test p0 < -3e-3 && abs(p1) < 8e-4
        @test maximum(u -> u[1], s1.u[end]) > 1.4                                         # (the shock has been reflected)
        pb, sb = piston_run(true; PDE_block_width = 8)                                    # the block form is the same run
        @test abs(pb - p1) < 1e-9 && length(sb.x[end]) == length(s1.x[end])
        # a piston at the temperature of the gas, and a receding one (+4.1e-4, +1.1e-3)
        pgas, _ = piston_run(true; Tw = :gas)
        prec, _ = piston_run(true; w = -0.2)
        @test abs(pgas) < 8e-4 && abs(prec) < 1.6e-3
        # A free slab between two gases (the test of the free bodies above) with conservative walls, its own at the
        # temperature of the gas: the first load is the pressure difference, and each side keeps its gas
        c3(ρ, u, pr) = (ρ, ρ * u, pr / 2 + 0.5ρ * u^2)
        slab = Dict{Symbol, Any}(
            :PDE_name => :bgk, :PDE_D => 1, :PDE_gamma => 3.0, :PDE_Nv => 32, :PDE_vmax => 8.0, :PDE_tau => 1e-3,
            :sim_func_name => :run_bgk_simulation, :tmax => 0.3, :snapshots => 2,
            :Grid_domain => :shape, :Grid_periodic => false, :Grid_randomness_factor => (0.0,), :Grid_seed => 1, :Grid_mover => :none,
            :Grid_shape => "Cuboid((T(0),), (T(2),)) - free_body(Tagged(Cuboid((T(0.9),), (T(1.1),)), 3); density = 5)",
            :Grid_mins => (0.0,), :Grid_maxs => (2.0,), :Grid_Ns => (100,), :Grid_volumes => :mls,
            :Grid_bc => BCD(1 => cons(1.0), 2 => cons(1.0), 3 => diffuse_wall(:gas; conservative = true)),
            :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5,
            :IC_name => :riemann, :IC_uL => c3(1.0, 0.0, 1.0), :IC_uR => c3(0.5, 0.0, 0.5), :IC_p0 => (1.0,), :IC_n => (1.0,),
            :Time_CFL => 0.3, :Time_stepper => :ARS222, :Scheme_name => :MUSCL, :Scheme_order => 2, :Flux_name => :Rusanov,
            :Limiter_name => :VK, :Limiter_mode => :hard, :MOOD_criterion => :none)
        ss = run_bgk_simulation(slab)
        @test ss !== nothing
        if ss !== nothing
            b  = only(ss.metadata[:bodies])
            xc = first(ss.stats[:body_x][end])
            @test b[:force][1][1] ≈ 0.5 atol = 1e-10
            @test xc > 1.01
            function side(left)
                I  = [i for i in eachindex(ss.x[end]) if (ss.x[end][i][1] < xc) == left]
                xs = [ss.x[end][i][1] for i in I]; ns = [ss.u[end][i][1] for i in I]; o = sortperm(xs)
                a, e = left ? (0.0, xc - 0.1) : (xc + 0.1, 2.0)
                return sum((ns[o[i]] + ns[o[i + 1]]) / 2 * (xs[o[i + 1]] - xs[o[i]]) for i in 1:length(o) - 1) + ns[o[1]] * (xs[o[1]] - a) +
                       ns[o[end]] * (e - xs[o[end]])
            end
            @test abs(side(true) / 0.9 - 1) < 6e-4 && abs(side(false) / 0.45 - 1) < 8e-4          # (measured +2.4e-4, +2.7e-4)
        end
    end

    @testset "A mixture of one species with conservative walls (standard pipeline): wall_scale is not ambiguous" begin
        # (HyperCloud's mixture method and HyperCloudCore's default for one conserved quantity were ambiguous for L = 1)
        mix1 = BGKMixture(Val(1), (1.0,), fill(1.0, 1, 1), (velocity_grid(:uniform, 16, 6.0),); epsilon = 1e-2)
        U1 = mixture_state(mix1, (1.0,), (0.0,), (1.0,))
        f1 = first(equilibrium(mix1.species[1], SVector{3}(U1)))
        @test HyperCloudCore.wall_scale(mix1, f1, SVector(2.0)) == 2.0 * f1
        conf = merge(bgk_wall_base(; tmax = 0.02), Dict{Symbol, Any}(:PDE_name => :bgk_mixture, :PDE_masses => (1.0,), :PDE_lambda => fill(1.0, 1, 1),
                     :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0,), :IC_uL => Tuple(U1), :IC_uR => Tuple(U1), :Grid_volumes => :mls,
                     :Grid_bc => BCD(1 => diffuse_wall(1.0; conservative = true), 2 => diffuse_wall(2.0; conservative = true))))
        delete!(conf, :PDE_tau); delete!(conf, :PDE_gamma)
        @test run_bgk_simulation(conf) !== nothing
    end

    @testset "The kernels of a block run with conservative walls: no run-time index into the kernel arguments" begin
        # The GPU rules HyperCloudCore checks on the host (`kernel_ir_findings`, its docs/src/gpu_roadmap.md): a run-time index
        # into a static vector of the kernel arguments (the velocity grid, the species' offsets, the masses), or a closure
        # kept as a call, copies all arguments of a GPU kernel to local memory (kilobytes per thread in the wall kernels of
        # the lid cavity on a V100). Every kernel of a step of the mixture in blocks with a cold conservative wall and a
        # moving one at the temperature of the gas (local faces), plus the ghost-wall passes of a partial diffuse wall.
        lam  = [19.96 1.153; 1.153 17.52]
        mix  = BGKMixture(Val(1), (1.0, 10.0), lam, (velocity_grid(:uniform, 16, 6.0), velocity_grid(:uniform, 16, 3.0)); epsilon = 1e-2)
        cons(T) = diffuse_wall(T; conservative = true)
        U0 = mixture_state(mix, (1.0, 0.3), (0.0, 0.0), (1.0, 1.0))
        conf = merge(bgk_wall_base(; tmax = 0.01), Dict{Symbol, Any}(:PDE_name => :bgk_mixture, :PDE_masses => (1.0, 10.0), :PDE_lambda => lam,
                     :PDE_epsilon => 1e-2, :PDE_Nv => 16, :PDE_vmax => (6.0, 3.0), :PDE_block_width => 8, :IC_uL => Tuple(U0), :IC_uR => Tuple(U0),
                     :Grid_volumes => :mls, :Grid_bc => BCD(1 => cons(1.0), 2 => diffuse_wall(:gas; conservative = true, velocity = (0.1,)))))
        delete!(conf, :PDE_tau); delete!(conf, :PDE_gamma)
        # (a backend that records the kernels, `HyperCloudCore.record_launch!`; its method of `foreach_particle` is removed
        # again: a fourth method would leave the calls on the abstract backend uninferred, and they would allocate)
        @eval struct _RecordingBackend <: HyperCloudCore.ExecutionBackend
            launches::Vector{Any}
        end
        @eval HyperCloudCore.foreach_particle(body::F, b::_RecordingBackend, N::Int, args::Tuple) where {F} =
            (HyperCloudCore.record_launch!(b.launches, body, args); foreach_particle(body, PolyesterBackend(), N, args))
        rb  = Base.invokelatest(_RecordingBackend, Any[])
        rb_partial = Base.invokelatest(_RecordingBackend, Any[])
        partial_conf = merge(conf, Dict{Symbol, Any}(:tmax => 1e-4, :Grid_bc => BCD(
            1 => diffuse_wall(1.0; accommodation = 0.8), 2 => diffuse_wall(:gas; velocity = (0.1,), accommodation = 0.8))))
        sim, partial_sim = try
            (Base.invokelatest(with_backend, () -> run_bgk_simulation(conf), rb),
             Base.invokelatest(with_backend, () -> run_bgk_simulation(partial_conf), rb_partial))
        finally
            Base.delete_method(only(methods(HyperCloudCore.foreach_particle, Tuple{Any, _RecordingBackend, Int, Tuple})))
        end
        @test sim !== nothing && partial_sim !== nothing
        found = HyperCloudCore.kernel_ir_findings(rb.launches; skip = r"^_block_reduce_all!")   # (the snapshots reduce on the host form)
        @test any(f -> occursin("_wall_half_body!", f.label), found) && any(f -> occursin("_wall_emit_body!", f.label), found)
        partial_walls = filter(rb_partial.launches) do (body, types)
            occursin(r">_block_wall_(reduce|apply)_body!", HyperCloudCore.kernel_label(body, types))
        end
        partial_found = HyperCloudCore.kernel_ir_findings(partial_walls)
        @test any(f -> endswith(f.label, "_block_wall_reduce_body!"), partial_found) &&
              any(f -> endswith(f.label, "_block_wall_apply_body!"), partial_found)
        append!(found, partial_found)
        bad = [(f.label, f.dynamic) for f in found if !isempty(f.dynamic)]
        @test isempty(bad)
        isempty(bad) || @info "run-time indices into the kernel arguments" bad
        # no closure kept as a call
        @test !any(f -> any(c -> occursin(r"^(#\d+|\S*##\d+) ", c), f.calls), found)
    end
end
