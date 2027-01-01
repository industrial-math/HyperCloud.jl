# What identifies HyperCloud's values in a run's parameters (`src/param_identity.jl`). Needs PDEStudioCore with
# `param_identity` (0.9); with an earlier version nothing is declared and the testset is skipped.
@testset "Parameter identity of configuration values" begin
    if !isdefined(PDEStudioCore, :param_identity)
        @test_skip "PDEStudioCore $(pkgversion(PDEStudioCore)) has no param_identity"
    else
        HCC = HyperCloudCore
        text(v) = val2str(get_clean_params(Dict(:v => v))[:v])
        hash_of(v) = calculate_hash(Dict(:v => v))

        # Boundary conditions with their defaults keep the stored form of earlier versions (and so the names of the
        # stored runs): these texts are the ones in existing data folders
        bcs = Dict{Int, AbstractBoundaryCondition}(1 => FixedDirichlet(), 2 => OutflowBC())
        @test text(bcs) == "Dict{Int64, AbstractBoundaryCondition}(1 => FixedDirichlet, 2 => OutflowBC)"
        @test text(slip_wall()) == "MirrorBC(op=SlipWall)"
        @test text(diffuse_wall(300.0)) == "MirrorBC(op=DiffuseWall(temperature=300.0, velocity=Nothing, accommodation=1.0))"
        @test text(diffuse_wall(300.0; conservative = true)) ==
            "MirrorBC(op=DiffuseWall(temperature=300.0, velocity=Nothing, accommodation=1.0, conservative=true))"
        @test text(diffuse_wall(300.0; conservative = :mirror_handback)) ==
            "MirrorBC(op=DiffuseWall(temperature=300.0, velocity=Nothing, accommodation=1.0, conservative=:mirror_handback))"
        # an explicit mirror-only wall (`:Wall_conservation` keeps it) is named; `false` written out is the default's form
        @test text(diffuse_wall(300.0; conservative = :mirror_only)) ==
            "MirrorBC(op=DiffuseWall(temperature=300.0, velocity=Nothing, accommodation=1.0, conservative=:mirror_only))"
        @test text(diffuse_wall(300.0; conservative = false)) == text(diffuse_wall(300.0))
        # ... and what isn't a default tells runs apart: the degree and boundedness of a mirror, an extrapolation's degree
        @test text(MirrorBC(SlipWall(); degree = 2)) == "MirrorBC(op=SlipWall, degree=2, bounded=true)"
        @test hash_of(MirrorBC(SlipWall(); bounded = false)) != hash_of(slip_wall())
        @test text(ExtrapolationBC(1)) == "ExtrapolationBC{1}" && hash_of(ExtrapolationBC(1)) != hash_of(ExtrapolationBC(2))

        # Shapes are data; a domain is identified by its inputs, not by its functions or derived fields
        shape = HCC.Cuboid((0.0, 0.0), (1.0, 1.0))
        @test text(shape) == "Cuboid(mins=Float64[0.0, 0.0], maxs=Float64[1.0, 1.0], open=Bool[false, false])"
        walls = Dict{Int, AbstractBoundaryCondition}(1 => slip_wall())
        domain(s) = HCC.GeometricDomain(s; bc_map = walls)
        @test hash_of(domain(shape)) == hash_of(domain(HCC.Cuboid((0.0, 0.0), (1.0, 1.0))))   # (built again)
        @test hash_of(domain(shape)) != hash_of(domain(HCC.Cuboid((0.0, 0.0), (1.0, 2.0))))
        @test !occursin("volume", text(domain(shape))) && !occursin("is_interior", text(domain(shape)))
        # unset fields keep their stored form (`Nothing`), also a domain without a shape
        box = HCC.GeometricDomain(:box, HCC.SVector(0.0), HCC.SVector(1.0), HCC.SVector(false), x -> true, x -> 1, walls)
        @test occursin("shape=Nothing", text(box)) && calculate_hash(Dict(:Grid_domain => box)) isa String
        @test text(diffuse_wall(300.0; velocity = (0.1,))) == "MirrorBC(op=DiffuseWall(temperature=300.0, velocity=Float64[0.1], accommodation=1.0))"

        # A moving piece whose motion is a function can't be compared: refused; the string form is data
        moving = HCC.Moving(HCC.Tagged(HCC.HalfSpace((1.0,), (1.0,)), 2), HCC.translating((-0.5,)))
        @test_throws r":Grid_shape.motion is a function" calculate_hash(Dict(:Grid_shape => moving))
        @test calculate_hash(Dict(:Grid_shape => "Moving(Tagged(HalfSpace((T(1),), (T(1),)), 2), translating((-T(0.5),)))")) isa String

        # The shapes of HyperCloudCore 0.12 (nothing to declare with 0.11)
        if isdefined(HCC, :PolylineShape)
            @testset "Cylinder, Extruded and mesh shapes" begin
                # Cylinder and Extruded by their fields (a cylinder stores its first endpoint, unit axis and length)
                cyl = HCC.Cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 2.0), 0.5)
                @test text(cyl) == "Cylinder(a=Float64[0.0, 0.0, 0.0], axis=Float64[0.0, 0.0, 1.0], len=2.0, radius=0.5, open=false)"
                @test hash_of(cyl) == hash_of(HCC.Cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 2.0), 0.5))
                for other in (HCC.Cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 2.0), 0.5; open = true),
                              HCC.Cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 2.0), 0.6),
                              HCC.Cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 3.0), 0.5),
                              HCC.Cylinder((0.0, 0.0, 1.0), (0.0, 0.0, 3.0), 0.5),
                              HCC.Cylinder((0.0, 0.0, 0.0), (0.0, 2.0, 0.0), 0.5),
                              HCC.Cylinder((0.0f0, 0.0f0, 0.0f0), (0.0f0, 0.0f0, 2.0f0), 0.5f0))
                    @test hash_of(other) != hash_of(cyl)
                end
                disc = HCC.Ball((0.0, 0.0), 1.0)
                ext = HCC.Extruded(disc, 3, 0.0, 1.0)
                @test text(ext) == "Extruded(shape=Ball(center=Float64[0.0, 0.0], radius=1.0), axis=3, lo=0.0, hi=1.0, cap_tags=(5, 6))"
                @test text(HCC.Extruded(disc, 1)) == "Extruded(shape=Ball(center=Float64[0.0, 0.0], radius=1.0), axis=1, lo=-Inf, hi=Inf, cap_tags=(5, 6))"
                for other in (HCC.Extruded(HCC.Ball((0.0, 0.0), 2.0), 3, 0.0, 1.0), HCC.Extruded(disc, 2, 0.0, 1.0),
                              HCC.Extruded(disc, 3, -1.0, 1.0), HCC.Extruded(disc, 3, 0.0, 2.0),
                              HCC.Extruded(disc, 3, 0.0, 1.0; cap_tags = (5, 7)), HCC.Extruded(disc, 3))
                    @test hash_of(other) != hash_of(ext)
                end

                # Meshes by a digest of their content: the converted input, however it was given
                sq = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
                segs = [(1, 2), (2, 3), (3, 4), (4, 1)]
                square(; v = sq, s = segs, kw...) = HCC.PolylineShape(v, s; kw...)
                tet_v = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)]
                tet_f = [(1, 3, 2), (1, 2, 4), (2, 3, 4), (1, 4, 3)]
                tet(; v = tet_v, f = tet_f, kw...) = HCC.TriangleSurface(v, f; kw...)
                pid = PDEStudioCore.param_identity
                # pinned: the digest is the same in every session and on every machine (format "HyperCloud mesh digest 1")
                @test pid(square()) == (; precision = Float64, vertices = 4, elements = 4,
                                        sha256 = "0e22f60a7951238214296aa42fb764eec639911f5c906f07328a915a2eb17cc7")
                @test pid(tet()) == (; precision = Float64, vertices = 4, elements = 4,
                                     sha256 = "49660cde0f6c009dbc3731f7d10031382ac764fd594090cdaa5d1af4b5880d72")
                @test startswith(text(square()), "PolylineShape(precision=Float64, vertices=4, elements=4, sha256=\"")
                # the same input in other forms: equal (a 2 × n matrix, SVectors, Int32 indices, default options spelled out)
                for same in (square(v = [0.0 1.0 1.0 0.0; 0.0 0.0 1.0 1.0], s = [1 2 3 4; 2 3 4 1]),
                             square(v = HCC.SVector{2}.(sq), s = [Int32.(e) for e in segs]),
                             square(tags = [1, 1, 1, 1], crease_angle = 30, smooth_normals = true))
                    @test hash_of(same) == hash_of(square())
                end
                @test hash_of(tet(v = reduce(hcat, collect.(tet_v)), f = reduce(hcat, collect.(tet_f)))) == hash_of(tet())
                # every input tells meshes apart: vertices, elements, tags, CAD normals and curvatures, options, precision
                n2 = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
                for other in (square(v = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.5)]),
                              square(v = [(-0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]),
                              square(s = [(2, 3), (3, 4), (4, 1), (1, 2)]),   # (the same square, the segments in another order)
                              square(tags = [1, 2, 1, 1]), square(normals = n2), square(curvatures = [0.0, 0.0, 0.0, 0.0]),
                              square(normals = n2, curvatures = [0.0, 0.0, 0.0, 0.0]),
                              square(crease_angle = 45), square(smooth_normals = false),
                              HCC.PolylineShape{Float32}(sq, segs))
                    @test hash_of(other) != hash_of(square())
                end
                @test hash_of(square(normals = n2)) != hash_of(square(normals = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.1)]))
                @test hash_of(square(curvatures = [0.0, 0.0, 0.0, 0.0])) != hash_of(square(curvatures = [0.0, 0.0, 0.0, 1.0]))
                @test pid(HCC.PolylineShape{Float32}(sq, segs)).precision == Float32
                id3 = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
                for other in (tet(v = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 2.0)]),
                              tet(f = [(3, 2, 1), (1, 2, 4), (2, 3, 4), (1, 4, 3)]),   # (a triangle's corners rotated)
                              tet(tags = [1, 1, 2, 1]), tet(normals = [(-1.0, -1.0, -1.0), (1.0, -1.0, -1.0), (-1.0, 1.0, -1.0), (-1.0, -1.0, 1.0)]),
                              tet(curvatures = [0id3, 0id3, 0id3, 0id3]), tet(crease_angle = 60), tet(smooth_normals = false),
                              HCC.TriangleSurface{Float32}(tet_v, tet_f))
                    @test hash_of(other) != hash_of(tet())
                end
                # CAD values by value: equal values hash equal, a changed value changes the hash; CAD normals are stored
                # as unit vectors, so a normal given with another length is the same input
                tn = [(-1.0, -1.0, -1.0), (1.0, -1.0, -1.0), (-1.0, 1.0, -1.0), (-1.0, -1.0, 1.0)]
                tk = [0id3, 0id3, 0id3, 0id3]
                @test hash_of(tet(normals = tn)) == hash_of(tet(normals = copy(tn)))
                @test hash_of(tet(normals = tn)) == hash_of(tet(normals = [2.0 .* n for n in tn]))
                @test hash_of(tet(normals = tn)) == hash_of(tet(normals = [3.0 .* n for n in tn]))
                @test hash_of(tet(normals = tn)) != hash_of(tet(normals = [tn[1:3]; [(-1.0, -1.0, 1.1)]]))
                @test hash_of(tet(curvatures = tk)) == hash_of(tet(curvatures = [zeros(3, 3) for _ in 1:4]))
                @test hash_of(tet(curvatures = tk)) != hash_of(tet(curvatures = [tk[1:3]; [0.5id3]]))
                if hasfield(typeof(square()), :corner_curvatures)
                    for (make, vertex, corner) in ((square, zeros(4), zeros(8)),
                                                   (tet, tk, fill(0id3, 12)))
                        a = make(corner_curvatures = corner)
                        changed = copy(corner)
                        changed[end] = oneunit(changed[end])
                        @test hash_of(a) != hash_of(make())
                        @test hash_of(a) != hash_of(make(curvatures = vertex))
                        @test hash_of(a) == hash_of(make(corner_curvatures = reshape(corner, length(corner) ÷ 4, :)))
                        @test hash_of(a) != hash_of(make(corner_curvatures = changed))
                    end
                end
                @test hash_of(tet(curvatures = tk)) != hash_of(tet(curvatures = [tk[1:3]; [[0.0 0.1 0.0; 0.1 0.0 0.0; 0.0 0.0 0.0]]]))
                @test hash_of(tet(normals = tn, curvatures = tk)) == hash_of(tet(normals = [2.0 .* n for n in tn], curvatures = copy(tk)))
                @test hash_of(tet(normals = tn, curvatures = tk)) != hash_of(tet(normals = tn, curvatures = [tk[1:3]; [0.5id3]]))
                @test hash_of(square(normals = n2)) == hash_of(square(normals = [2.0 .* n for n in n2]))

                # A mesh inside other shapes: an extruded polyline, tagged, rotated, translated and combined
                nested(m) = HCC.Translated(HCC.Rotated(HCC.Tagged(HCC.Extruded(m, 3, 0.0, 1.0), 7), (0.0, 0.0, 1.0), 0.5),
                                           (1.0, 0.0, 0.0)) ∪ HCC.Ball((5.0, 0.0, 0.0), 1.0)
                @test hash_of(nested(square())) == hash_of(nested(square(v = [0.0 1.0 1.0 0.0; 0.0 0.0 1.0 1.0])))
                for other in (nested(square(v = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.5)])), nested(square(tags = [1, 2, 1, 1])))
                    @test hash_of(other) != hash_of(nested(square()))
                end

                # the digest is the same on every thread (a pure function of the stored input)
                @test all(==(pid(tet()).sha256), fetch.([Threads.@spawn(pid(tet()).sha256) for _ in 1:4]))

                # A configuration with a mesh shape: hashed, normalized, run and found again in the cache
                shape = HCC.Cuboid((-2.0, -2.0), (2.0, 2.0)) - HCC.Tagged(square(v = [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]), 5)
                params = Dict{Symbol, Any}(
                    :sim_func_name => :run_simulation, :tmax => 0.02, :snapshots => 1, :remove_ghosts => false,
                    :Grid_domain => :shape, :Grid_shape => shape, :Grid_Ns => (12, 12), :Grid_periodic => false,
                    :Grid_randomness_factor => (0.0, 0.0), :Grid_seed => 1, :Grid_mover => :none,
                    :Grid_bc => Dict{Int, AbstractBoundaryCondition}(t => OutflowBC() for t in 1:5),
                    :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5, :Time_CFL => 0.2,
                    :IC_name => :gauss, :IC_a => (1.0,), :IC_b => (0.0, 0.0), :IC_width => 1.0,
                    :PDE_name => :linear, :PDE_velocities => ((1.0,), (1.0,)))
                merge!(params, UPWIND1)
                @test calculate_hash(params) == calculate_hash(merge(params, Dict(:Grid_shape => HCC.Cuboid((-2.0, -2.0), (2.0, 2.0)) -
                    HCC.Tagged(square(v = [-0.5 0.5 0.5 -0.5; -0.5 -0.5 0.5 0.5]), 5))))
                @test calculate_hash(params) != calculate_hash(merge(params, Dict(:Grid_shape => HCC.Cuboid((-2.0, -2.0), (2.0, 2.0)) -
                    HCC.Tagged(square(v = [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)], tags = [1, 1, 2, 1]), 5))))
                conf = SimulationConfig(params, Dict{Symbol, Dict{Symbol, Any}}(), Symbol[])
                old_path = get_save_path()
                set_save_path!(mktempdir())
                try
                    summary = run_all_simulations(conf; force_overwrite = true, calculate_stats = false)
                    @test length(summary.ran) == 1 && isempty(summary.failed) && isempty(summary.empty)
                    @test does_sim_data_exist(only(generate_tasks(conf)))
                    @test length(run_all_simulations(conf; calculate_stats = false).cached) == 1
                finally
                    set_save_path!(old_path)
                end
            end
        end

        # Every run of the shipped examples is made of data or declared values
        for config in (advection_2d(), burgers_kinetic(), euler_1d_sod(), bgk_1d_sod(), euler_1d_piston())
            @test all(t -> calculate_hash(t) isa String, generate_tasks(config))
        end
    end
end
