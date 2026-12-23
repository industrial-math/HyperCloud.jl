include("annulus_fixture.jl")

const WallCore = HyperCloudCore

# Assemble the same wall from an independently projected velocity at the chosen wall point.
function check_diffuse_field_hooks(eq, blocks, f::State{M, T}, ::Val{W}, point) where {M, T, W}
    field = x -> SVector(T(0.12) + T(0.2) * x[1]^2, -T(0.17) + T(0.1) * x[2])
    n = SVector(T(0.6), T(0.8))
    raw = field(point)
    w = raw - dot(raw, n) * n
    wall = WallPoint(point, n, T(0.2), zero(point))
    fw = T(1.17) * f
    Y = [State{W, T}(ntuple(j -> f[(b - 1) * W + j], Val(W))) for b in 1:(M ÷ W)]
    Yw = T(1.17) .* Y
    for (temperature, accommodation) in ((T(1.1), one(T)), (T(1.1), T(0.6)), (:gas, T(0.6)))
        op = WallCore.kernel_tables(Array, DiffuseWall(temperature; velocity_field = field, accommodation))
        constant = WallCore.kernel_tables(Array, DiffuseWall(temperature; velocity = w, accommodation))
        target = constant(eq, f, wall, fw)
        @test norm(target - f, Inf) > T(1e-4)
        @test op(eq, f, wall, fw) ≈ target rtol = 32eps(T)
        nb = length(Y)
        prm = WallCore.block_wall_reduce(op, blocks, Y, 1, nb, 1, wall, Yw)
        constant_prm = WallCore.block_wall_reduce(constant, blocks, Y, 1, nb, 1, wall, Yw)
        @test prm.alpha ≈ constant_prm.alpha
        @test prm.rho_w ≈ constant_prm.rho_w
        apply(op, p, rows) = reduce(vcat, [WallCore.block_wall_apply(op, blocks, Y[b], b, p, wall, rows, 1, nb, 1) for b in 1:nb])
        @test apply(op, prm, Y) ≈ apply(constant, constant_prm, Y) rtol = 32eps(T)
        if accommodation == 1
            @test apply(op, prm, Y) ≈ target rtol = 128eps(T)
            gases = eq isa BGKEquation ? (eq,) : eq.species
            states = eq isa BGKEquation ? (target,) : HyperCloud._blocks(eq, target)
            wall_states = eq isa BGKEquation ? (fw,) : HyperCloud._blocks(eq, fw)
            for (gas, returned, incident) in zip(gases, states, wall_states)
                nv = length(gas.nodes)^2
                net = sum(1:nv) do k
                    v, wq = HyperCloud.velocity_node(gas, k)
                    c = dot(v - w, n)
                    wq * c * (c > 0 ? incident[k] : returned[k])
                end
                @test abs(net) <= 128eps(T)
            end
            partial(op, b) = WallCore.block_wall_partial(op, blocks, Y[b], b, wall, Yw[b])
            a = sum(partial(op, b) for b in 1:(nb ÷ 2))
            b = sum(partial(op, b) for b in (nb ÷ 2 + 1):nb)
            @test a + b ≈ sum(partial(constant, b) for b in 1:nb)
            split = WallCore.block_wall_finalize(op, blocks, a + b, wall)
            @test split.alpha ≈ constant_prm.alpha
            @test apply(op, split, nothing) ≈ target rtol = 64eps(T)
        end
    end

    face = WallCore.wall_face(DiffuseWall(T(1.1); velocity_field = field, conservative = true), eq)
    loc = @inferred WallCore.wall_local_face(face, eq, w)
    emission = @inferred WallCore.wall_emission(face, eq, loc)
    blockloc = @inferred WallCore.wall_local_face(face, blocks, w)
    @test loc.ok && blockloc == loc
    @test reduce(vcat, [WallCore.wall_emission(face, BlockOf(blocks, b), blockloc) for b in 1:length(Y)]) ≈ emission
    if eq isa BGKEquation
        @test moments(eq, emission) ≈ SVector(one(T), w..., T(1.1) + dot(w, w) / 2) rtol = 64eps(T)
    else
        for (m, sp, mass) in zip(species_moments(eq, emission), eq.species, eq.masses)
            e = T(0.55) * (2 + sp.K) * eq.kB / mass
            @test m ≈ SVector(one(T), w..., e + dot(w, w) / 2) rtol = 64eps(T)
        end
    end
end

# A node exactly at the geometric wall velocity exercises the half-range branch
# where even a rounded tangential projection can affect classification.
function check_grazing_hooks()
    eq = BGKEquation(Val(2), velocity_grid(:uniform, 6, 3.0)..., 2.0, ConstantRelaxationTime(Inf))
    bk = BGKBlocks(eq, Val(4))
    n = (1 - 8eps()) * SVector(0.6, 0.8)
    raw = -n
    slip = raw - dot(raw, n) * n
    k = 22
    b, j = fldmod1(k, 4)
    v, _ = HyperCloud.velocity_node(eq, k)
    wall = WallPoint(SVector(0.4, 0.1), n, 0.2, v)
    @test dot(v - (v + slip), n) > 0
    op = WallCore.kernel_tables(Array, DiffuseWall(1.0; velocity_field = x -> raw))
    constant = WallCore.kernel_tables(Array, DiffuseWall(1.0; velocity = slip))
    point_state = SVector{4}(ntuple(i -> i == j ? 1.0 : 0.0, 4))
    part(wd) = WallCore.block_wall_partial(wd, bk, point_state, b, wall, point_state)
    @test first(part(constant)) > 0
    @test part(op) == part(constant)

    f = first(equilibrium(eq, SVector(1.0, 0.1, 0.3, 1.3)))
    Y = [SVector{4}(ntuple(i -> f[(block - 1) * 4 + i], 4)) for block in 1:9]
    prm = WallCore.block_wall_reduce(constant, bk, Y, 1, 9, 1, wall, Y)
    @test all(prm.ok)
    apply(wd) = WallCore.block_wall_apply(wd, bk, point_state, b, prm, wall, nothing, 1, 9, 1)
    @test apply(constant)[j] == 1
    @test apply(op) == apply(constant)

    grid = (eq.nodes, eq.weights)
    mix = BGKMixture(Val(2), (1.0, 2.0), [20.0 1.0; 1.0 17.0], (grid, grid); epsilon = 0.1)
    mb = MixtureBlocks(mix, Val(4))
    fm = HyperCloud._cat(map(s -> first(equilibrium(s, SVector(1.0, 0.1, 0.3, 1.3))), mix.species))
    nb = length(fm) ÷ 4
    rows = [SVector{4}(ntuple(i -> fm[(block - 1) * 4 + i], 4)) for block in 1:nb]
    partial_field = WallCore.kernel_tables(Array, DiffuseWall(1.0; velocity_field = x -> raw, accommodation = 0.6))
    partial_constant = WallCore.kernel_tables(Array, DiffuseWall(1.0; velocity = slip, accommodation = 0.6))
    params = WallCore.block_wall_reduce(partial_constant, mb, rows, 1, nb, 1, wall, rows)
    @test all(params.ok)
    apply_partial(wd) = WallCore.block_wall_apply(wd, mb, point_state, b, params, wall, rows, 1, nb, 1)
    @test apply_partial(partial_constant)[j] == 1
    @test apply_partial(partial_field) == apply_partial(partial_constant)

    check_grazing_mixture_hooks(op, constant, WallPoint(wall.position, n, wall.distance, zero(n)))
end

function check_grazing_mixture_hooks(op, constant, wall)
    # A zero node in each species tests the fully diffuse mixture apply and split
    # incident flux with the same projection and zero geometric wall velocity.
    odd_grid = velocity_grid(:uniform, 5, 3.0)
    mix = BGKMixture(Val(2), (1.0, 2.0), [20.0 1.0; 1.0 17.0], (odd_grid, odd_grid); gamma = 2.0, epsilon = 0.1)
    mb = MixtureBlocks(mix, Val(5))
    fm = HyperCloud._cat(map(s -> first(equilibrium(s, SVector(1.0, 0.1, 0.3, 1.3))), mix.species))
    nb = length(fm) ÷ 5
    rows = [SVector{5}(ntuple(i -> fm[(block - 1) * 5 + i], 5)) for block in 1:nb]
    grazing = SVector(0.0, 0.0, 1.0, 0.0, 0.0)
    params = WallCore.block_wall_reduce(constant, mb, rows, 1, nb, 1, wall, rows)
    @test all(params.ok)
    for (block, flux_slot) in ((3, 1), (8, 6))
        applied = WallCore.block_wall_apply(constant, mb, grazing, block, params, wall, nothing, 1, nb, 1)
        @test applied[3] == 1
        @test WallCore.block_wall_apply(op, mb, grazing, block, params, wall, nothing, 1, nb, 1) == applied
        partial = WallCore.block_wall_partial(constant, mb, grazing, block, wall, grazing)
        @test partial[flux_slot] > 0
        @test WallCore.block_wall_partial(op, mb, grazing, block, wall, grazing) == partial
    end
end

@testset "Six-node mixture ghost in a fresh process" begin
    # Julia's LLVM SLP vectorizer could crash while first compiling this wall.
    script = """
        using HyperCloud, StaticArrays
        grid = velocity_grid(:uniform, 6, 4.0)
        mix = BGKMixture(Val(2), (1.0, 2.0), [20.0 1.0; 1.0 17.0], (grid, grid); epsilon = 0.1)
        f = HyperCloud._cat(map(s -> first(equilibrium(s, SVector(1.0, 0.1, 0.3, 1.3))), mix.species))
        wall = WallPoint(SVector(0.5, 0.2), SVector(0.6, 0.8), 0.05, SVector(0.0, 0.0))
        rotation = RigidWallRotation((0.0, 0.0), 0.04)
        op = diffuse_wall(1.0; velocity_field = rotation, accommodation = 0.6).op
        println(sum(op(mix, f, wall, f)))
        kernel_op = HyperCloudCore.kernel_tables(Array, op)
        println(sum(kernel_op(mix, f, wall, f)))
        """
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no --threads=1
           --optimize=2 --check-bounds=yes -e $script`
    mktemp() do _, output
        proc = run(pipeline(ignorestatus(cmd); stdout = output))
        @test success(proc)
        if success(proc)
            # The constant wall at the projected velocity (-0.01472, 0.01104).
            @test parse.(Float64, readlines(seekstart(output))) ≈ fill(2.129190738657449, 2) rtol = 64eps()
        end
    end
end

@testset "Prescribed diffuse wall velocity" begin
    @test typeof(diffuse_wall(1.0).op) === DiffuseWall{Float64, Nothing}
    @test typeof(diffuse_wall(1.0; velocity = (0.0, 0.0)).op) === DiffuseWall{Float64, SVector{2, Float64}}
    @test_throws "mutually exclusive" diffuse_wall(1.0; velocity = (0.0, 0.0), velocity_field = identity)
    @test_throws "prescribed wall temperature" diffuse_wall(:gas; velocity_field = identity, conservative = true)
    mutable_data = [0.2, 0.3]
    @test_throws "isbits callable" diffuse_wall(1.0; velocity_field = x -> x + mutable_data)
    @test_throws ArgumentError calculate_hash(Dict(:Grid_bc => Dict(1 => diffuse_wall(1.0; velocity_field = x -> x))))

    @testset "Ghost, whole block, split reduction and conservative emission" begin
        for T in (Float32, Float64)
            grid = velocity_grid(:uniform, 8, T(4), T)
            eq = BGKEquation(Val(2), grid..., T(2), ConstantRelaxationTime(T(Inf)))
            f = first(equilibrium(eq, SVector{4, T}(1.1, 0.14, 0.23, 1.4)))
            mix = BGKMixture(Val(2), (T(1), T(2)), T[20 1; 1 17], (grid, grid); epsilon = T(0.1))
            fm = HyperCloud._cat(map(s -> first(equilibrium(s, SVector{4, T}(0.9, 0.05, 0.3, 1.2))), mix.species))
            for x in (SVector{2, T}(0.5, 0.1), SVector{2, T}(1.1, 0.4))
                check_diffuse_field_hooks(eq, BGKBlocks(eq, Val(8)), f, Val(8), x)
                check_diffuse_field_hooks(mix, MixtureBlocks(mix, Val(8)), fm, Val(8), x)
            end
        end
        check_grazing_hooks()
    end

    @testset "Rejections on active tags" begin
        eq = BGKEquation(Val(2), velocity_grid(:uniform, 6, 4.0)..., 2.0, ConstantRelaxationTime(Inf))
        f = first(equilibrium(eq, SVector(1.0, 0.0, 0.0, 1.0)))
        function cavity(bc)
            geom = get_rectangular_domain(Float64, (0.0, 0.0), (1.0, 1.0); bc_map = Dict{Int, AbstractBoundaryCondition}(4 => bc))
            pg = ParticleGrid(geom, (0.125, 0.125), ExponentialWeightFunction(1.0, 0.3125), length(f);
                              volume_estimator = MLSVolumes(2))
            fill!(pg.rhos, f)
            return pg
        end
        for field in (x -> (0.0,), x -> (NaN, 0.0), x -> (9.0, 0.0))
            pg = cavity(diffuse_wall(1.0; velocity_field = field))
            @test_throws "invalid wall velocity or unrealizable wall emission on tag 4" WallCore._validate_wall_velocity!(
                pg.geometry.bc_map[4], eq, pg, 4, get_backend())
        end
        closure_pg = cavity(diffuse_wall(1.0; velocity_field = x -> zero(x)))
        @test_throws "is a function" HyperCloud._check_wall_ops(eq, closure_pg.geometry)
        pg = cavity(diffuse_wall(1.0; velocity_field = RigidWallRotation((0.0, 0.0), 0.04), conservative = true))
        @test HyperCloud._check_wall_ops(eq, pg.geometry) === nothing
        @test_throws "velocity field" wall_faces(AlignedRusanovFlux(), eq, pg; shared_wall_tags = (4,))
        for shape in ("Moving(Tagged(HalfSpace((T(1),), (T(1),)), 2), translating((-0.15,)))",
                      "free_body(Tagged(HalfSpace((T(1),), (T(1),)), 2); mass = 4, center = (1,))")
            field = x -> zero(x)
            c = Dict{Symbol, Any}(:D => 1, :T => Float64)
            geom = HyperCloud._build_run_domain(Dict{Symbol, Any}(
                :domain => :shape, :shape => "intersect(Tagged(Cuboid((T(0),), (T(1.5),)), 1), $shape)",
                :mins => (0.0,), :maxs => (1.5,), :bc => Dict(2 => diffuse_wall(1.0; velocity_field = field))), c)
            gas = BGKEquation(Val(1), velocity_grid(:uniform, 6, 4.0)..., 3.0, ConstantRelaxationTime(Inf))
            pg1 = ParticleGrid(geom, (0.125,), ExponentialWeightFunction(1.0, 0.3125), 6)
            @test_throws "Moving or free-body piece" WallCore._validate_wall_velocity!(geom.bc_map[2], gas, pg1, 2, get_backend())
        end
    end

    @testset "Kinetic load at each facet" begin
        field = x -> SVector(0.1 + 0.3x[1]^2, 0.4)
        geom = get_rectangular_domain(Float64, (0.0, 0.0), (1.0, 1.0);
                                      bc_map = Dict{Int, AbstractBoundaryCondition}(1 => diffuse_wall(1.0; conservative = true),
                                                    4 => diffuse_wall(1.0; velocity_field = field, conservative = true)))
        eq = BGKEquation(Val(2), velocity_grid(:uniform, 8, 4.0)..., 2.0, ConstantRelaxationTime(Inf))
        f = first(equilibrium(eq, SVector(1.0, 0.05, 0.27, 1.1)))
        pg = ParticleGrid(geom, (0.125, 0.125), ExponentialWeightFunction(1.0, 0.3125), length(f))
        fill!(pg.rhos, f)
        faces = wall_faces(AlignedRusanovFlux(), eq, pg)
        @test faces.static_field.tags == [false, false, false, true]
        @test !any(faces.loctag)
        ghosts = [i for i in 1:pg.meta.N if pg.core.is_boundary[i] && pg.core.tags[i] == 4]
        @test length(ghosts) > 2
        for g in ghosts
            n = pg.core.normals[g]
            foot = pg.core.positions[g] - pg.core.wall_distances[g] * n
            raw = SVector(0.1 + 0.3foot[1]^2, 0.4)
            w = raw - dot(raw, n) * n
            E = WallCore.wall_emission(faces.faces[4], eq, faces.static_field.params[g])
            @test moments(eq, E) ≈ SVector(1.0, w..., 1 + dot(w, w) / 2) atol = 2e-13
        end
        facets = [(SVector(0.3, 1.0), SVector(0.0, 1.0), 0.3), (SVector(0.8, 1.0), SVector(0.0, 1.0), 0.7)]
        center = SVector(0.4, 0.15)
        patch = PatchLoad(4, facets; center, reference_pressure = 1.0)
        load = patch_load(eq, pg, patch)
        force, torque = zero(center), 0.0
        for (x, n, weight) in facets
            w = SVector(0.1 + 0.3x[1]^2, 0.0)
            traction = sum(eachindex(f)) do k
                v, wq = HyperCloud.velocity_node(eq, k)
                wq * f[k] * dot(v, n) * (v - w)
            end
            F = weight * (traction - n)
            force += F
            r = x - center
            torque += r[1] * F[2] - r[2] * F[1]
        end
        @test load.force ≈ force atol = 2e-13
        @test only(load.torque) ≈ torque atol = 2e-13
    end

    @testset "Named patch identity and restart" begin
        # Keep a dispatch barrier between the test closure and each simulation runner.
        # The direct calls in this test reproduced a native exit on KA CPU.
        run_annulus(p) = Base.invokelatest(HyperCloud.run_simulation, p)
        mktempdir() do dir
            file = annulus_surface(joinpath(dir, "annulus.msh"), (64, 96))
            p = annulus_params(file; gap_cells = 3, Nv = 6)
            ctx = Dict{Symbol, Any}(:D => 2, :T => Float64)
            d = HyperCloud._build_run_domain(HyperCloud.extract_namespace(p, :Grid), ctx)
            @test wall_velocity_field(d.bc_map[1]) == RigidWallRotation((0.0, 0.0), 0.04)
            @test wall_velocity_field(d.bc_map[2]) === nothing
            @test d.shape isa WallCore.PolylineShape
            changed = annulus_params(file; gap_cells = 3, Nv = 6, speed = -0.04)
            swapped = merge(p, Dict(:Grid_bc => Dict("annulus/outer" => p[:Grid_bc]["annulus/inner"],
                                                     "annulus/inner" => p[:Grid_bc]["annulus/outer"])))
            @test allunique(calculate_hash.((p, changed, swapped)))

            patches = map(tag -> PatchLoad(d.shape, tag; reference_pressure = 1.0), (1, 2))
            p[:patch_loads] = Dict(patch.tag => Dict(
                :facets => collect(zip(patch.points, patch.normals, patch.weights)),
                :center => patch.center, :reference_pressure => patch.reference_pressure,
            ) for patch in patches)
            macroscopics = run_annulus(p)
            block = run_annulus(merge(p, Dict(:PDE_block_width => 4)))
            split_conservative = run_annulus(merge(p, Dict(:PDE_block_width => 4, :PDE_devices => 2)))
            @test macroscopics !== nothing && block !== nothing && split_conservative !== nothing
            @test macroscopics.x == block.x
            @test all(isapprox.(macroscopics.u, block.u; atol = 2e-12))
            @test split_conservative.x == block.x
            @test all(isapprox.(split_conservative.u, block.u; atol = 2e-12))
            for name in (:patch_1_torque, :patch_2_torque)
                history = first.(block.stats[name])
                @test all(isfinite, history)
                @test first.(split_conservative.stats[name]) ≈ history atol = 2e-12
            end
            for sim in (macroscopics, block, split_conservative)
                mass = map(sim.u, sim.stats[:volumes]) do state, volumes
                    sum(first(state[i]) * first(volumes[i]) for i in eachindex(state, volumes))
                end
                @test maximum(abs.(mass .- first(mass))) <= 2e-12
            end
            mirror = annulus_params(file; gap_cells = 3, Nv = 6, conservative = false)
            whole = run_annulus(merge(mirror, Dict(:PDE_block_width => 4)))
            split = run_annulus(merge(mirror, Dict(:PDE_block_width => 4, :PDE_devices => 2)))
            @test whole !== nothing && split !== nothing
            @test whole.x == split.x && all(isapprox.(whole.u, split.u; atol = 2e-12))

            p[:save_relax] = true
            p[:remove_ghosts] = false
            uninterrupted = run_annulus(p)
            set_checkpointing!(dir; every = 1e-9)
            try
                @test allunique(HyperCloud.run_checkpoint(merge(q, Dict(:save_relax => true, :remove_ghosts => false))).path
                                for q in (p, changed, swapped))
                HyperCloud._INTERRUPT_AT_STEP[] = 3
                @test run_annulus(p) === nothing
                @test isfile(HyperCloud.run_checkpoint(p).path)
                HyperCloud._INTERRUPT_AT_STEP[] = 0
                resumed = run_annulus(p)
                @test uninterrupted !== nothing && resumed !== nothing
                @test resumed.metadata[:restarts] == 1
                @test isequal((resumed.x, resumed.u, resumed.t), (uninterrupted.x, uninterrupted.u, uninterrupted.t))
                @test isequal(resumed.stats[:patch_1_torque], uninterrupted.stats[:patch_1_torque])
                @test isequal(resumed.stats[:patch_2_torque], uninterrupted.stats[:patch_2_torque])

                eq = build_equation(HyperCloud.extract_namespace(p, :PDE), ctx)
                ctx[:M] = length(first(uninterrupted.u[end]))
                ctx[:Domain] = d
                ctx[:WeightConf] = HyperCloud.extract_namespace(p, :Weight)
                pg = HyperCloud.build_run_grid(HyperCloud.extract_namespace(p, :Grid), ctx)
                function torque_at(sim, k)
                    @test view(pg.core.positions, 1:pg.meta.N) == sim.x[k]
                    copyto!(parent(pg.rhos), 1, sim.u[k], 1, pg.meta.N)
                    return map(patch -> only(patch_load(eq, pg, patch).torque), patches)
                end
                # Both runs have freshly applied ghosts at their non-initial snapshots.
                @test all(k -> isequal(torque_at(resumed, k), torque_at(uninterrupted, k)), 2:length(resumed.t))
                @test all(2:length(resumed.t)) do k
                    torque = torque_at(resumed, k)
                    saved = (first(resumed.stats[:patch_1_torque][k]), first(resumed.stats[:patch_2_torque][k]))
                    all(isapprox.(torque, saved; atol = 2e-12))
                end
            finally
                HyperCloud._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
        end
    end
end

@testset "Free-molecular annulus smoke test" begin
    # The wall stress is a fitted diagnostic. The small cloud resolves the sign
    # and scale of torque and its late-time drift with a deliberately loose tolerance.
    HyperCloud.with_backend(PolyesterBackend()) do
        mktempdir() do dir
            file = annulus_surface(joinpath(dir, "annulus.msh"), (40, 60))
            p = annulus_params(file; gap_cells = 3, Nv = 6)
            c = annulus_block_case(p, Val(4))
            dt = 0.35 * WallCore.get_time_step(c.pg, c.bk, c.scheme, c.state)
            annulus_advance!(c, 0.0, 1.125, dt)
            previous = annulus_torque(c)
            annulus_advance!(c, 1.125, 1.5, dt)
            inner, outer = annulus_torque(c)
            @test inner < 0 < outer
            @test (outer - inner) / 2 ≈ sqrt(2π) * 0.04 rtol = 0.25
            @test abs(inner + outer) < 0.02
            @test max(abs(inner - previous[1]), abs(outer - previous[2])) < 0.003
        end
    end
end
