# Geometry from CAD files (`src/SurfaceFiles/`): the MSH and STL readers, `SurfaceFile` (identity by content),
# `surface_mesh` in `:Grid_shape` with `:Grid_surfaces`, names in `:Grid_bc`, and a restart. The files are written here
# into a temporary folder (no gmsh, no network).

# --- Writers of small test files --------------------------------------------------------------------------------------
# A mesh: vertices (tuples of 3 coordinates), elements (index tuples: 3 in 3-D, 2 in 2-D), the patch of every element
# (1, 2, …) and the patch names. `cad`: per element a vector of `cad_normal` values (3 per corner); `curv`: per element
# a vector of `cad_principal_curvatures` values; `curv_nodal`: the curvature as $ElementNodeData (values per corner).
function write_msh22(path, V, E, P, names; cad = nothing, curv = nothing, curv_nodal = false, extra = "")
    edim = length(E[1]) - 1                                 # (2: triangles, 1: lines)
    etype = edim == 2 ? 2 : 1
    open(path, "w") do io
        println(io, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat")
        println(io, "\$PhysicalNames\n$(length(names) + 1)")
        for (k, n) in enumerate(names)
            println(io, "$edim $(10k) \"$n\"")              # (physical tags 10, 20, …: the patches are their order)
        end
        println(io, "3 99 \"fluid\"\n\$EndPhysicalNames")
        println(io, "\$Nodes\n$(length(V))")
        foreach(((i, v),) -> println(io, "$(i + 100) $(v[1]) $(v[2]) $(v[3])"), enumerate(V))   # (node ids 101, …)
        println(io, "\$EndNodes\n\$Elements\n$(length(E) + 1)")
        println(io, "1 15 2 0 1 101")                       # a point element, skipped
        for (k, e) in enumerate(E)
            println(io, "$(k + 1) $etype 2 $(10P[k]) $(P[k]) ", join(e .+ 100, " "))
        end
        println(io, "\$EndElements")
        print(io, extra)
        cad === nothing || _write_data(io, "ElementNodeData", "cad_normal", 3, cad, length(E[1]))
        curv === nothing || _write_data(io, curv_nodal ? "ElementNodeData" : "ElementData", "cad_principal_curvatures",
                                        curv_nodal ? length(curv[1]) ÷ length(E[1]) : length(curv[1]), curv,
                                        curv_nodal ? length(E[1]) : 0)
    end
    return path
end
function _write_data(io, section, name, nc, values, nodes; first_id = 2)
    println(io, "\$$section\n1\n\"$name\"\n1\n0.0\n3\n0\n$nc\n$(length(values))")
    for (k, v) in enumerate(values)
        println(io, k - 1 + first_id, " ", nodes > 0 ? "$nodes " : "", join(v, " "))
    end
    println(io, "\$End$section")
end

function write_msh41(path, V, E, P, names; cad = nothing, entity_physicals = nothing)
    edim = length(E[1]) - 1
    etype = edim == 2 ? 2 : 1
    np = length(names)
    open(path, "w") do io
        println(io, "\$MeshFormat\n4.1 0 8\n\$EndMeshFormat")
        println(io, "\$PhysicalNames\n$np")
        foreach(((k, n),) -> println(io, "$edim $(5 + k) \"$n\""), enumerate(names))   # (physical tags 6, 7, …)
        println(io, "\$EndPhysicalNames\n\$Entities")
        # one entity per patch (entity k + 20 in physical group 5 + k)
        println(io, edim == 2 ? "0 0 $np 0" : "0 $np 0 0")
        for k in 1:np
            phys = entity_physicals === nothing ? "1 $(5 + k)" : entity_physicals(k)
            println(io, "$(k + 20) 0 0 0 1 1 1 $phys 0")
        end
        println(io, "\$EndEntities")
        println(io, "\$Nodes\n1 $(length(V)) 1 $(length(V))\n2 1 0 $(length(V))")
        foreach(i -> println(io, i), 1:length(V))
        foreach(v -> println(io, "$(v[1]) $(v[2]) $(v[3])"), V)
        println(io, "\$EndNodes\n\$Elements\n$np $(length(E)) 1 $(length(E))")
        id = 0
        for k in 1:np
            idx = findall(==(k), P)
            println(io, "$edim $(k + 20) $etype $(length(idx))")
            for j in idx
                println(io, j, " ", join(E[j], " "))       # (element ids = their index)
            end
        end
        println(io, "\$EndElements")
        cad === nothing || _write_data(io, "ElementNodeData", "cad_normal", 3, cad, length(E[1]); first_id = 1)
    end
    return path
end

function write_stl_ascii(path, V, E, P, names)
    open(path, "w") do io
        for (k, n) in enumerate(names)
            println(io, "solid $n")
            for j in findall(==(k), P)
                a, b, c = (SVector{3, Float64}(V[i]) for i in E[j])
                nrm = normalize(cross(b - a, c - a))
                println(io, "  facet normal $(nrm[1]) $(nrm[2]) $(nrm[3])\n    outer loop")
                foreach(x -> println(io, "      vertex $(x[1]) $(x[2]) $(x[3])"), (a, b, c))
                println(io, "    endloop\n  endfacet")
            end
            println(io, "endsolid $n")
        end
    end
    return path
end

function write_stl_binary(path, V, E)
    open(path, "w") do io
        write(io, rpad("solid binary test", 80))           # (a header starting with "solid": the size decides)
        write(io, htol(UInt32(length(E))))
        for e in E
            foreach(_ -> write(io, htol(0.0f0)), 1:3)
            for i in e, c in 1:3
                write(io, htol(Float32(V[i][c])))
            end
            write(io, htol(UInt16(0)))
        end
    end
    return path
end

# --- Test geometries ----------------------------------------------------------------------------------------------------
# The box [lo, hi]³ as 12 outward triangles, patch k = the face HyperCloudCore's Cuboid tags k (-x, +x, -y, +y, -z, +z)
function box_mesh(lo = (0.0, 0.0, 0.0), hi = (1.0, 1.0, 1.0))
    V = [(i == 0 ? lo[1] : hi[1], j == 0 ? lo[2] : hi[2], k == 0 ? lo[3] : hi[3]) for k in 0:1 for j in 0:1 for i in 0:1]
    vid(i, j, k) = 1 + i + 2j + 4k
    quads = [((0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)), ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)),
             ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)), ((0, 1, 0), (1, 1, 0), (1, 1, 1), (0, 1, 1)),
             ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)), ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))]
    outward = [(-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1)]
    E, P = NTuple{3, Int}[], Int[]
    for (f, q) in enumerate(quads)
        a, b, c, d = (vid(x...) for x in q)
        for t in ((a, b, c), (a, c, d))
            p = SVector{3, Float64}.(V[collect(t)])
            n = cross(p[2] - p[1], p[3] - p[1])
            push!(E, dot(n, SVector(outward[f])) > 0 ? t : (t[1], t[3], t[2]))
            push!(P, f)
        end
    end
    return V, E, P, ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]
end

# The square [lo, hi]² as 4 counter-clockwise segments in z = 0, patches as Cuboid's tags (-x, +x, -y, +y)
function square_mesh(lo = (0.0, 0.0), hi = (1.0, 1.0))
    V = [(lo[1], lo[2], 0.0), (hi[1], lo[2], 0.0), (hi[1], hi[2], 0.0), (lo[1], hi[2], 0.0)]
    return V, [(1, 2), (2, 3), (3, 4), (4, 1)], [3, 2, 4, 1], ["left", "right", "bottom", "top"]
end

# A polygonal disc of radius r: n segments, the upper half patch 1, the lower patch 2
function disc_mesh(n, r = 1.0)
    V = [(r * cos(2π * k / n), r * sin(2π * k / n), 0.0) for k in 0:n-1]
    E = [(k, mod1(k + 1, n)) for k in 1:n]
    P = [k <= n ÷ 2 ? 1 : 2 for k in 1:n]
    return V, E, P, ["upper", "lower"]
end

# An icosphere of radius r (`levels` subdivisions), one patch per hemisphere (by the triangle centroid)
function icosphere_mesh(levels, r = 1.0)
    t = (1 + sqrt(5)) / 2
    V = [normalize(SVector{3, Float64}(v)) for v in ((-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t),
                                                    (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1))]
    F = [(1, 12, 6), (1, 6, 2), (1, 2, 8), (1, 8, 11), (1, 11, 12), (2, 6, 10), (6, 12, 5), (12, 11, 3), (11, 8, 7),
         (8, 2, 9), (4, 10, 5), (4, 5, 3), (4, 3, 7), (4, 7, 9), (4, 9, 10), (5, 10, 6), (3, 5, 12), (7, 3, 11),
         (9, 7, 8), (10, 9, 2)]
    for _ in 1:levels
        mid = Dict{Tuple{Int, Int}, Int}()
        m(a, b) = get!(mid, minmax(a, b)) do
            push!(V, normalize(V[a] + V[b])); length(V)
        end
        F = reduce(vcat, [[(a, m(a, b), m(c, a)), (b, m(b, c), m(a, b)), (c, m(c, a), m(b, c)), (m(a, b), m(b, c), m(c, a))]
                          for (a, b, c) in F])
    end
    P = [sum(V[i][3] for i in f) >= 0 ? 1 : 2 for f in F]
    return [Tuple(r * v) for v in V], F, P, ["north", "south"]
end

@testset "Geometry from CAD files" begin
    if !isdefined(HyperCloudCore, :TriangleSurface)
        @test_skip "HyperCloudCore $(pkgversion(HyperCloudCore)) has no mesh shapes"
    else
    HCC = HyperCloudCore
    mktempdir() do dir
        f(name) = joinpath(dir, name)

        @testset "Readers: MSH 2.2 / 4.1, STL ASCII / binary give the same mesh" begin
            V, E, P, names = box_mesh()
            m22 = read_surface_mesh(write_msh22(f("box22.msh"), V, E, P, names))
            m41 = read_surface_mesh(write_msh41(f("box41.msh"), V, E, P, names))
            sta = read_surface_mesh(write_stl_ascii(f("box.stl"), V, E, P, names))
            stb = read_surface_mesh(write_stl_binary(f("boxb.stl"), V, E))
            for m in (m22, m41, sta, stb)
                @test m isa HC.SurfaceMesh{3} && length(m.elements) == 12 && length(m.vertices) == 8
                @test [m.vertices[i] for e in m.elements for i in e] == [SVector{3, Float64}(V[i]) for e in E for i in e]
            end
            @test m22.patches == m41.patches == sta.patches == P && all(==(1), stb.patches)
            @test m22.patch_names == m41.patch_names == sta.patch_names == names && stb.patch_names == [""]
            @test (m22.format, m41.format, sta.format, stb.format) == ("MSH 2.2", "MSH 4.1", "ASCII STL", "binary STL")
            @test occursin("6 patch(es)", sprint(show, MIME"text/plain"(), m22)) && occursin("\"zmax\"", sprint(show, MIME"text/plain"(), m22))

            # the shapes: tags = patch + offset, scale; the same box as a Cuboid (distances and tags on a lattice)
            box = surface_mesh(f("box41.msh"))
            @test box isa HCC.TriangleSurface{Float64} && shape_volume(box) ≈ 1
            cub = HCC.Cuboid((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
            pts = [SVector(x, y, z) for x in -0.3:0.15:1.3, y in -0.3:0.15:1.3, z in -0.3:0.15:1.3]
            @test all(x -> isapprox(signed_distance(box, x), signed_distance(cub, x); atol = 1e-12), pts)
            @test all(x -> boundary_tag(box, x) == boundary_tag(cub, x), pts)
            big = surface_mesh(f("box22.msh"); scale = 2, tag_offset = 4, T = Float32)
            @test big isa HCC.TriangleSurface{Float32} && sort!(unique(big.tags)) == 5:10 && shape_volume(big) ≈ 8
            @test boundary_tag(big, SVector(2.5f0, 1.0f0, 1.0f0)) == 4 + 2
            # welding: corners moved by less than the tolerance are one vertex; with weld = 0 they are not
            Vj = [v .+ 1e-9 * (k % 3) for (k, v) in enumerate(V)]
            open(f("jitter.stl"), "w") do io
                println(io, "solid j")
                for e in E
                    println(io, "facet normal 0 0 0\nouter loop")
                    foreach(i -> println(io, "vertex ", join(Vj[i] .+ (i == e[1] ? 1e-10 : 0.0), " ")), e)
                    println(io, "endloop\nendfacet")
                end
                println(io, "endsolid j")
            end
            @test length(read_surface_mesh(f("jitter.stl")).vertices) == 8
            @test length(read_surface_mesh(f("jitter.stl"); weld = 0).vertices) > 8
        end

        @testset "2-D: a disc polygon with CAD normals and curvature" begin
            n, r = 64, 0.5
            V, E, P, names = disc_mesh(n, r)
            cad = [[V[a][1] / r, V[a][2] / r, 0.0, V[b][1] / r, V[b][2] / r, 0.0] for (a, b) in E]
            path = write_msh22(f("disc.msh"), V, E, P, names; cad, curv = [[1 / r] for _ in E])
            m = read_surface_mesh(path)
            @test m isa HC.SurfaceMesh{2} && m.patch_names == names && m.patches == P
            @test all(k -> m.normals[k] ≈ SVector(m.vertices[k]...) / r, eachindex(m.vertices)) && all(≈(1 / r), m.curvatures)
            disc = surface_mesh(path; scale = 2)
            @test disc isa HCC.PolylineShape{Float64} && disc.normals !== nothing && all(≈(1 / (2r)), disc.curvatures)
            @test isapprox(shape_volume(disc), π * (2r)^2; rtol = 2e-3)
            @test boundary_tag(disc, SVector(0.0, 2.0)) == 1 && boundary_tag(disc, SVector(0.0, -2.0)) == 2
            # 4.1, the same polygon; without the CAD blocks: no normals
            m41 = read_surface_mesh(write_msh41(f("disc41.msh"), V, E, P, names; cad))
            @test Set(m41.vertices) == Set(m.vertices) && m41.patches == sort(P)
            @test m41.normals !== nothing && read_surface_mesh(path; cad_data = false).normals === nothing
        end

        @testset "3-D: an icosphere with CAD normals and principal curvatures (MSH 2.2, per corner)" begin
            r = 0.4
            V, F, P, names = icosphere_mesh(2, r)
            tangents(n) = (t1 = normalize(cross(n, abs(n[1]) < 0.9 ? SVector(1.0, 0, 0) : SVector(0, 1.0, 0))); (t1, cross(n, t1)))
            nrm(i) = normalize(SVector{3, Float64}(V[i]))
            cad = [reduce(vcat, [collect(nrm(i)) for i in t]) for t in F]
            curv = [reduce(vcat, [[1 / r, 1 / r, tangents(nrm(i))[1]..., tangents(nrm(i))[2]...] for i in t]) for t in F]
            path = write_msh22(f("sphere.msh"), V, F, P, names; cad, curv, curv_nodal = true)
            s = surface_mesh(path)
            @test s isa HCC.TriangleSurface{Float64} && length(s.triangles) == 320 && sort!(unique(s.tags)) == [1, 2]
            @test all(k -> s.curvatures[k] ≈ (I - s.normals[k] * s.normals[k]') / r, eachindex(s.vertices))
            @test isapprox(shape_volume(s), 4π * r^3 / 3; rtol = 0.05)
            # per element (8 values) works too; 2 values (no directions) are refused, unless the CAD data is ignored
            pe = write_msh22(f("sphere_el.msh"), V, F, P, names; curv = [[1 / r, 1 / r, tangents(nrm(t[1]))[1]..., tangents(nrm(t[1]))[2]...] for t in F])
            @test read_surface_mesh(pe).curvatures isa Vector{<:SMatrix}
            p2 = write_msh22(f("sphere_k2.msh"), V, F, P, names; curv = [[1 / r, 1 / r] for _ in F])
            @test_throws r"needs 8 \(κ₁ κ₂ and the principal directions" read_surface_mesh(p2)
            @test read_surface_mesh(p2; cad_data = false).curvatures === nothing
        end

        @testset "Refused files" begin
            V, E, P, names = box_mesh()
            good = read(write_msh22(f("b.msh"), V, E, P, names), String)
            bad(text) = (p = f("bad.msh"); write(p, text); p)
            @test_throws r"binary MSH files are not read" read_surface_mesh(bad(replace(good, "2.2 0 8" => "2.2 1 8")))
            @test_throws r"MSH version 4.0 is not read" read_surface_mesh(bad(replace(good, "2.2 0 8" => "4.0 0 8")))
            # a volume-only file (one tetrahedron), quadrangles, 6-node triangles
            tet = "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\n\$EndNodes\n" *
                  "\$Elements\n1\n1 4 2 1 1 1 2 3 4\n\$EndElements\n"
            @test_throws r"only volume elements \(1 4-node tetrahedron" read_surface_mesh(bad(tet))
            quad = replace(tet, "1 4 2 1 1 1 2 3 4" => "1 3 2 1 1 1 2 3 4")
            @test_throws r"unsupported element type\(s\) 1 4-node quadrangle" read_surface_mesh(bad(quad))
            @test_throws r"in no physical group" read_surface_mesh(bad(replace(good, r"\n2 2 2 10 1 " => "\n2 2 2 0 1 ")))
            @test_throws r"uses the node 108, which is not in" read_surface_mesh(bad(replace(good, "\n108 " => "\n109 ")))
            @test_throws r"belongs to the physical groups 6, 9" read_surface_mesh(write_msh41(f("two.msh"), V, E, P, names;
                entity_physicals = k -> k == 1 ? "2 6 9" : "1 $(5 + k)"))
            @test_throws r"line 3: `vertex` outside a solid" read_surface_mesh(bad("solid a\nendsolid a\nvertex 0 0 0\n"))
            @test_throws r"neither|nor an STL file" read_surface_mesh(bad("hello"))
            @test_throws ArgumentError SurfaceFile(f("missing.msh"))
            # Core's mesh checks: an open box (one triangle missing), reported with the file and its patches
            write_msh22(f("open.msh"), V, E[1:end-1], P[1:end-1], names)
            err = try surface_mesh(f("open.msh"); tag_offset = 2); nothing catch e; e end
            @test err isa HCC.MeshDefectError && occursin("open.msh", err.kind) && occursin("3 \"xmin\"", err.kind) &&
                  occursin("8 \"zmax\"", err.kind)
        end

        @testset "Identity: the content of the file, not its path" begin
            V, E, P, names = square_mesh()
            a = SurfaceFile(write_msh22(f("sq.msh"), V, E, P, names))
            mkpath(f("elsewhere"))
            b = SurfaceFile(cp(f("sq.msh"), f("elsewhere/renamed.msh")))
            Vc = copy(V); Vc[3] = (1.0, 1.0 + 1e-12, 0.0)
            c = SurfaceFile(write_msh22(f("sq_changed.msh"), Vc, E, P, names))
            conf(file; shape = "surface_mesh(\"sq\")") = Dict{Symbol, Any}(:Grid_domain => :shape, :Grid_shape => shape,
                :Grid_surfaces => Dict("sq" => file))
            @test calculate_hash(conf(a)) == calculate_hash(conf(b))                     # moved: same run
            @test calculate_hash(conf(a)) != calculate_hash(conf(c))                     # one vertex changed: another
            @test calculate_hash(conf(a)) != calculate_hash(conf(a; shape = "surface_mesh(\"sq\"; scale = 2)"))   # (options: text)
            stored = get_clean_params(conf(a))[:Grid_surfaces]
            @test occursin(a.sha256, val2str(stored)) && !occursin("sq.msh", val2str(stored))
            # the run uses the bytes read when the SurfaceFile was made: overwriting the file changes nothing
            write(f("sq.msh"), read(f("sq_changed.msh")))
            @test read_surface_mesh(a).vertices[3] == SVector(1.0, 1.0)
            # a path in place of a SurfaceFile is refused (the hash would see the path)
            @test_throws r"give SurfaceFile" HC._build_run_domain(HC.extract_namespace(conf(f("sq.msh")), :Grid),
                                                                  Dict{Symbol, Any}(:T => Float64, :D => 2))
        end

        # The 2-D runs: the square as a mesh and as a Cuboid (same particles, tags and result), names in :Grid_bc
        V, E, P, names = square_mesh()
        sq = SurfaceFile(write_msh41(f("square.msh"), V, E, P, names))
        base = merge(Dict{Symbol, Any}(
            :sim_func_name => :run_simulation, :tmax => 0.02, :snapshots => 1, :remove_ghosts => false,
            :Grid_domain => :shape, :Grid_Ns => (12, 12), :Grid_periodic => false,
            :Grid_randomness_factor => (0.0, 0.0), :Grid_seed => 1, :Grid_mover => :none,
            :Grid_bc => Dict{Int, AbstractBoundaryCondition}(t => OutflowBC() for t in 1:4),
            :Weight_name => :exponential, :Weight_alpha => 1.0, :Weight_range => 2.5, :Time_CFL => 0.2,
            :IC_name => :gauss, :IC_a => (1.0,), :IC_b => (0.5, 0.5), :IC_width => 0.3,
            :PDE_name => :linear, :PDE_velocities => ((1.0,), (1.0,))), UPWIND1)
        mesh_params = merge(base, Dict{Symbol, Any}(:Grid_shape => "surface_mesh(\"box\")", :Grid_surfaces => Dict("box" => sq)))
        cuboid_params = merge(base, Dict{Symbol, Any}(:Grid_shape => "Cuboid((T(0), T(0)), (T(1), T(1)))"))

        @testset "A mesh square against the Cuboid: grid and run" begin
            function grid(p)
                ctx = Dict{Symbol, Any}(:T => Float64, :D => 2, :M => 1)
                gconf = HC.extract_namespace(p, :Grid)
                ctx[:Domain] = HC._build_run_domain(gconf, ctx)
                ctx[:WeightConf] = HC.extract_namespace(p, :Weight)
                return build_particle_grid(gconf, ctx), ctx[:Domain]
            end
            (gm, dm), (gc, dc) = grid(mesh_params), grid(cuboid_params)
            @test dm.shape isa HCC.PolylineShape && dm.bc_map == dc.bc_map
            @test gm.core.positions == gc.core.positions && gm.core.tags == gc.core.tags && gm.core.is_boundary == gc.core.is_boundary
            @test isapprox(gm.core.wall_distances, gc.core.wall_distances; atol = 1e-12)
            # the normals agree except where the distance is tied between two sides (the corners, the diagonals near
            # them), where the gradient is not defined and the mesh and the box pick differently (HyperCloudCore)
            tied(x) = (d = sort([x[1], 1 - x[1], x[2], 1 - x[2]]); abs(d[1] - d[2]) < 1e-12)
            differ = findall(k -> norm(gm.core.normals[k] - gc.core.normals[k]) > 1e-12, eachindex(gm.core.normals))
            @test all(k -> tied(gm.core.positions[k]), differ) && length(differ) < 10
            sm, sc = run_sim(mesh_params), run_sim(cuboid_params)
            @test sm !== nothing && sc !== nothing && sm.x == sc.x && isapprox(sm.u[end], sc.u[end]; atol = 1e-12)

            # names in :Grid_bc: the whole surface, a patch by name and by number override it; the same run
            named = merge(mesh_params, Dict{Symbol, Any}(:Grid_bc => Dict{String, AbstractBoundaryCondition}(
                "box" => FixedDirichlet(), "box/left" => OutflowBC(), "box/2" => OutflowBC(), "3" => OutflowBC(), "box/top" => OutflowBC())))
            gconf = HC.extract_namespace(named, :Grid)
            dn = HC._build_run_domain(gconf, Dict{Symbol, Any}(:T => Float64, :D => 2))
            @test sort!(collect(keys(dn.bc_map))) == 1:4 && all(bc -> bc isa OutflowBC, values(dn.bc_map))
            @test calculate_hash(named) isa String && calculate_hash(named) != calculate_hash(mesh_params)
            sn = run_sim(named)
            @test sn !== nothing && sn.x == sm.x && sn.u[end] == sm.u[end]
            only_surface = merge(mesh_params, Dict{Symbol, Any}(:Grid_bc => Dict("box" => FixedDirichlet())))
            @test all(bc -> bc isa FixedDirichlet, values(HC._build_run_domain(HC.extract_namespace(only_surface, :Grid),
                                                                                 Dict{Symbol, Any}(:T => Float64, :D => 2)).bc_map))
            # with an offset and inside a CSG expression
            offset = merge(named, Dict{Symbol, Any}(:Grid_shape => "Cuboid((T(-1), T(-1)), (T(2), T(2))) - surface_mesh(\"box\"; tag_offset = 4)",
                                                    :Grid_bc => Dict("box/right" => OutflowBC(), "1" => OutflowBC())))
            @test sort!(collect(keys(HC._build_run_domain(HC.extract_namespace(offset, :Grid), Dict{Symbol, Any}(:T => Float64, :D => 2)).bc_map))) == [1, 6]

            # errors: unknown and ambiguous names, the same tag twice, a name without the surface, a path inside a run
            build(bc; shape = "surface_mesh(\"box\")", surfaces = Dict("box" => sq)) = HC._build_run_domain(
                HC.extract_namespace(merge(mesh_params, Dict{Symbol, Any}(:Grid_bc => bc, :Grid_shape => shape, :Grid_surfaces => surfaces)), :Grid),
                Dict{Symbol, Any}(:T => Float64, :D => 2))
            @test_throws r"no patch \"inlet\" in the surface \"box\"; names: \"box\", \"box/left\"" build(Dict("box/inlet" => OutflowBC()))
            @test_throws r"no surface \"wing\" in :Grid_shape" build(Dict("wing" => OutflowBC()))
            @test_throws r"the tag 1 is given by \"1\" and by \"box/left\"" build(Dict("1" => OutflowBC(), "box/left" => OutflowBC()))
            @test_throws r"no surface \"other\" in :Grid_surfaces \(it names \"box\"\)" build(Dict("box" => OutflowBC()); shape = "surface_mesh(\"other\")")
            @test_throws r"not a path|not a number|without '/'" build(Dict(1 => OutflowBC()); surfaces = Dict("a/b" => sq))
            same = SurfaceFile(write_msh22(f("same.msh"), V, E, P, ["wall", "wall", "bottom", "top"]))
            @test_throws r"\"box/wall\" is ambiguous: the surface has 2 patches named \"wall\" \(patches 1, 2\)" build(
                Dict("box/wall" => OutflowBC()); surfaces = Dict("box" => same))
            # the runner logs the error and returns nothing
            @test (@test_logs (:error, r"Error during") match_mode = :any run_sim(merge(mesh_params, Dict{Symbol, Any}(:Grid_bc => Dict("wing" => OutflowBC()))))) === nothing
        end

        @testset "Restart: a checkpointed mesh run resumes after the file moved" begin
            set_checkpointing!(nothing)
            p = merge(mesh_params, Dict{Symbol, Any}(:tmax => 0.1, :snapshots => 2))
            straight = run_sim(p)
            ckdir = f("ck")
            set_checkpointing!(ckdir; every = 1e-9)
            try
                HC._INTERRUPT_AT_STEP[] = 3
                @test run_sim(p) === nothing && length(readdir(ckdir)) == 1
                HC._INTERRUPT_AT_STEP[] = 0
                # the file moved and was overwritten: the run is rebuilt from the same content found elsewhere
                mkpath(f("moved")); cp(f("square.msh"), f("moved/square.msh"))
                write(f("square.msh"), "garbage")
                moved = merge(p, Dict{Symbol, Any}(:Grid_surfaces => Dict("box" => SurfaceFile(f("moved/square.msh")))))
                @test calculate_hash(moved) == calculate_hash(p)
                resumed = run_sim(moved)
                @test resumed !== nothing && resumed.metadata[:restarts] == 1
                @test resumed.x == straight.x && resumed.u == straight.u && resumed.t == straight.t
                @test isempty(readdir(ckdir))
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
        end
    end
    end
end
