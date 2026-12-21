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
        curv === nothing || _write_curvatures(io, curv, curv_nodal ? length(E[1]) : 0; first_id = 2)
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
function _write_curvatures(io, values, corners; first_id)
    section = corners > 0 ? "ElementNodeData" : "ElementData"
    _write_data(io, section, "cad_principal_curvatures", length(first(values)) ÷ max(1, corners),
                values, corners; first_id)
end

function write_msh41(path, V, E, P, names; cad = nothing, curv = nothing, curv_nodal = false, entity_physicals = nothing)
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
        println(io, "\$Nodes\n1 $(length(V)) 1 $(length(V))\n$edim 21 0 $(length(V))")
        foreach(i -> println(io, i), 1:length(V))
        foreach(v -> println(io, "$(v[1]) $(v[2]) $(v[3])"), V)
        println(io, "\$EndNodes\n\$Elements\n$np $(length(E)) 1 $(length(E))")
        for k in 1:np
            idx = findall(==(k), P)
            println(io, "$edim $(k + 20) $etype $(length(idx))")
            for j in idx
                println(io, j, " ", join(E[j], " "))       # (element ids = their index)
            end
        end
        println(io, "\$EndElements")
        cad === nothing || _write_data(io, "ElementNodeData", "cad_normal", 3, cad, length(E[1]); first_id = 1)
        curv === nothing || _write_curvatures(io, curv, curv_nodal ? length(E[1]) : 0; first_id = 1)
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

# A flat wall meets a semicircle tangentially. The middle layer of the extrusion lets us probe the seam away from
# the caps. Reversing the extrusion inside a box models a concave cylindrical wall bounding the fluid.
function fillet_mesh(r, dim; cavity = false)
    V = [(-1.0, -r, 0.0); [(r * cospi(t), r * sinpi(t), 0.0) for t in -0.5:0.125:0.5]; (-1.0, r, 0.0)]
    n = length(V)
    lines = [(i, mod1(i + 1, n)) for i in 1:n]
    patches = [i in (1, n - 1) ? 1 : i == n ? 3 : 2 for i in 1:n]
    names = ["flat", "fillet", "back"]
    dim == 2 && return V, lines, patches, names

    vertices = [(x, y, z) for z in (0.0, 0.5, 1.0) for (x, y, _) in V]
    append!(vertices, [(-0.25, 0.0, 0.0), (-0.25, 0.0, 1.0)])
    F, tags = NTuple{3, Int}[], Int[]
    for offset in (0, n), (k, (i, j)) in enumerate(lines)
        a, b = i + offset, j + offset
        append!(F, [(a, b, b + n), (a, b + n, a + n)])
        append!(tags, fill(patches[k], 2))
    end
    for (a, b) in lines
        append!(F, [(3n + 1, b, a), (3n + 2, a + 2n, b + 2n)])
        append!(tags, [4, 5])
    end
    append!(names, ["base", "lid"])
    if cavity
        outer_v, outer_f, outer_p, outer_names = box_mesh((-2.0, -2.0, -1.0), (2.0, 2.0, 2.0))
        return [vertices; outer_v], [reverse.(F); [f .+ length(vertices) for f in outer_f]],
               [tags; outer_p .+ length(names)], [names; outer_names]
    end
    return vertices, F, tags, names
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

function cad_batch_lookup()
    outcomes = Vector{Any}(undef, 12)
    HyperCloudCore.@batch for i in eachindex(outcomes)
        outcomes[i] = try
            shape_volume(surface_mesh("lookup"))
        catch err
            err
        end
    end
    @test all(outcomes) do outcome
        outcome == 1 || (outcome isa ArgumentError &&
            occursin("no active :Grid_surfaces registry for \"lookup\"", sprint(showerror, outcome)))
    end
    return nothing
end

function cad_batch_direct_reads(path, snapshot)
    calls = (() -> SurfaceFile(path), () -> surface_mesh(snapshot),
             () -> read_surface_mesh(path), () -> read_surface_mesh(snapshot))
    outcomes = Vector{Any}(undef, 12)
    HyperCloudCore.@batch for i in eachindex(outcomes)
        outcomes[i] = map(calls) do call
            try
                call()
            catch err
                err
            end
        end
    end
    @test all(outcomes) do batch
        all(err -> err isa ArgumentError && occursin(":Grid_surfaces", sprint(showerror, err)), batch)
    end
    return nothing
end

const CAD_RUN_READY = Ref{Channel{Nothing}}()
const CAD_RUN_RELEASE = Ref{Channel{Nothing}}()
function cad_hold_analytic_shape()
    put!(CAD_RUN_READY[], nothing)
    take!(CAD_RUN_RELEASE[])
    return Cuboid((0.0, 0.0), (1.0, 1.0))
end

@testset "Boundary keys without CAD meshes" begin
    conf = Dict{Symbol, Any}(:domain => :shape, :shape => "Cuboid((T(0), T(0)), (T(1), T(1)))",
                             :bc => Dict("1" => OutflowBC()))
    ctx = Dict{Symbol, Any}(:T => Float64, :D => 2)
    @test HC._build_run_domain(conf, ctx).bc_map[1] isa OutflowBC
    conf[:bc] = Dict("box" => OutflowBC())
    @test_throws r"no surface \"box\" in :Grid_shape; names: none" HC._build_run_domain(conf, ctx)
end

@testset "Geometry from CAD files" begin
    if !isdefined(HyperCloudCore, :TriangleSurface)
        @test_skip "HyperCloudCore $(pkgversion(HyperCloudCore)) has no mesh shapes"
    else
    HCC = HyperCloudCore
    mktempdir() do dir
        f(name) = joinpath(dir, name)

        @testset "MSH 4.1 block entity references" begin
            path = write_msh41(f("entities.msh"), square_mesh()...)
            original = read(path, String)
            write(path, replace(original, "\n1 21 1 1\n" => "\n1 31 1 1\n"))
            @test_throws r"entities.msh: line \d+: block references entity 31 of dimension 1, which is not in \$Entities" read_surface_mesh(path)
            write(path, replace(original, "\n1 21 0 4\n" => "\n1 31 0 4\n"))
            @test_throws r"entities.msh: line \d+: block references entity 31 of dimension 1, which is not in \$Entities" read_surface_mesh(path)
            write(path, replace(original, r"(?s)\$Entities\n.*?\$EndEntities\n" => ""))
            @test read_surface_mesh(path).patch_names == fill("", 4)
            write(path, replace(original, r"(?s)\$Entities\n.*?\$EndEntities\n" => "\$Entities\n0 0 0 0\n\$EndEntities\n"))
            @test_throws r"block references entity 21 .* not in" read_surface_mesh(path)
            missing_point = replace(original, "\n21 0 0 0 1 1 1 1 6 0\n" =>
                "\n21 0 0 0 1 1 1 1 6 1 -999\n")
            write(path, missing_point)
            @test_throws r"entities.msh: line \d+: entity 21 references bounding entity -999 of dimension 0" read_surface_mesh(path)
            write(path, replace(missing_point, "\n0 4 0 0\n" => "\n1 4 0 0\n999 0 0 0 0\n"))
            @test read_surface_mesh(path).patch_names == ["left", "right", "bottom", "top"]
        end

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
            box = surface_mesh(SurfaceFile(f("box41.msh")))
            @test box isa HCC.TriangleSurface{Float64} && shape_volume(box) ≈ 1
            cub = HCC.Cuboid((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
            pts = [SVector(x, y, z) for x in -0.3:0.15:1.3, y in -0.3:0.15:1.3, z in -0.3:0.15:1.3]
            @test all(x -> isapprox(signed_distance(box, x), signed_distance(cub, x); atol = 1e-12), pts)
            @test all(x -> boundary_tag(box, x) == boundary_tag(cub, x), pts)
            big = surface_mesh(SurfaceFile(f("box22.msh")); scale = 2, tag_offset = 4, T = Float32)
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
            disc = surface_mesh(SurfaceFile(path); scale = 2)
            @test disc isa HCC.PolylineShape{Float64} && disc.normals !== nothing && all(≈(1 / (2r)), disc.curvatures)
            @test isapprox(shape_volume(disc), π * (2r)^2; rtol = 2e-3)
            @test boundary_tag(disc, SVector(0.0, 2.0)) == 1 && boundary_tag(disc, SVector(0.0, -2.0)) == 2
            # 4.1, the same polygon; without the CAD blocks: no normals
            m41 = read_surface_mesh(write_msh41(f("disc41.msh"), V, E, P, names; cad))
            @test Set(m41.vertices) == Set(m.vertices) && m41.patches == sort(P)
            @test m41.normals !== nothing && read_surface_mesh(path; cad_data = false).normals === nothing
            @test m.corner_normals !== nothing && m.corner_curvatures === nothing
            @test read_surface_mesh(path; cad_data = false).corner_normals === nothing
            src = read(path, String)
            # ID 1 is a point element. CAD data for an ignored but declared element is allowed.
            point_record = replace(src, "\n1\n64\n2 2.0\n" => "\n1\n65\n1 0.0\n2 2.0\n")
            invalid = f("cad-reference.msh")
            write(invalid, point_record)
            @test read_surface_mesh(invalid).curvatures == m.curvatures
            write(invalid, replace(point_record, "\n1 0.0\n2 2.0\n" => "\n999 0.0\n2 2.0\n"))
            @test_throws r"cad-reference.msh: line \d+: \"cad_principal_curvatures\" references element 999" read_surface_mesh(invalid)
            @test read_surface_mesh(invalid; cad_data = false).curvatures === nothing
        end

        @testset "3-D: an icosphere with CAD normals and principal curvatures (MSH 2.2, per corner)" begin
            r = 0.4
            V, F, P, names = icosphere_mesh(2, r)
            tangents(n) = (t1 = normalize(cross(n, abs(n[1]) < 0.9 ? SVector(1.0, 0, 0) : SVector(0, 1.0, 0))); (t1, cross(n, t1)))
            nrm(i) = normalize(SVector{3, Float64}(V[i]))
            cad = [reduce(vcat, [collect(nrm(i)) for i in t]) for t in F]
            curv = [reduce(vcat, [[1 / r, 1 / r, tangents(nrm(i))[1]..., tangents(nrm(i))[2]...] for i in t]) for t in F]
            path = write_msh22(f("sphere.msh"), V, F, P, names; cad, curv, curv_nodal = true)
            s = surface_mesh(SurfaceFile(path))
            @test s isa HCC.TriangleSurface{Float64} && length(s.triangles) == 320 && sort!(unique(s.tags)) == [1, 2]
            if hasfield(typeof(s), :corner_curvatures)
                @test s.curvatures === nothing
                @test all(eachindex(s.triangles)) do e
                    t = s.triangles[e]
                    expected = [(I - s.normals[v] * s.normals[v]') / r for v in t]
                    x = sum(s.vertices[v] for v in t) / 3
                    all(c -> s.corner_curvatures[3(e - 1) + c] ≈ expected[c], 1:3) &&
                        boundary_hessian(s, x) ≈ sum(expected) / 3
                end
            else
                @test all(k -> s.curvatures[k] ≈ (I - s.normals[k] * s.normals[k]') / r, eachindex(s.vertices))
            end
            @test isapprox(shape_volume(s), 4π * r^3 / 3; rtol = 0.05)
            # per element (8 values) works too; 2 values (no directions) are refused, unless the CAD data is ignored
            pe = write_msh22(f("sphere_el.msh"), V, F, P, names; curv = [[1 / r, 1 / r, tangents(nrm(t[1]))[1]..., tangents(nrm(t[1]))[2]...] for t in F])
            element_data = read_surface_mesh(pe)
            @test element_data.corner_curvatures isa Vector{<:SMatrix}
            if hasfield(typeof(s), :corner_curvatures)
                tri = surface_mesh(SurfaceFile(pe))
                @test tri.corner_curvatures !== nothing
                if tri.corner_curvatures !== nothing
                    @test all(eachindex(F)) do e
                        n = nrm(first(F[e]))
                        H = (I - n * n') / r
                        tri.corner_curvatures[(3e - 2):3e] ≈ fill(H, 3)
                    end
                end
            end
            p2 = write_msh22(f("sphere_k2.msh"), V, F, P, names; curv = [[1 / r, 1 / r] for _ in F])
            @test_throws r"needs 8 \(κ₁ κ₂ and the principal directions" read_surface_mesh(p2)
            @test read_surface_mesh(p2; cad_data = false).curvatures === nothing
        end

        @testset "CAD normals at a 3-D crease" begin
            V, F, P, names = box_mesh()
            # Increase the number of triangles on the lid without changing the box geometry.
            # An indiscriminate vertex average then passes the 30° agreement check on the lid.
            for _ in 1:3
                lid = findall(==(6), P)
                for e in lid
                    a, b, c = F[e]
                    push!(V, Tuple((SVector(V[a]) + SVector(V[b]) + SVector(V[c])) / 3))
                    d = length(V)
                    F[e] = (a, b, d)
                    append!(F, [(b, c, d), (c, a, d)])
                    append!(P, [6, 6])
                end
            end
            fn = [normalize(cross(SVector(V[b]) - SVector(V[a]), SVector(V[c]) - SVector(V[a]))) for (a, b, c) in F]
            cad = [repeat(collect(n), 3) for n in fn]
            for writer in (write_msh22, write_msh41)
                file = SurfaceFile(writer(f("box-cad.msh"), V, F, P, names; cad))
                m = read_surface_mesh(file)
                corners = findall(x -> all(y -> y in (0, 1), x), m.vertices)
                @test all(i -> iszero(m.normals[i]), corners)
                @test all(i -> i in corners || m.normals[i] ≈ SVector(0, 0, 1), eachindex(m.vertices))
                for crease_angle in (30, 180)
                    s = surface_mesh(file; crease_angle)
                    @test all(e -> all(n -> isapprox(n, SVector(0, 0, 1); atol = 8eps(), rtol = 0), s.cnormal[e]), findall(==(6), s.tags))
                end
                converted = surface_mesh(file)
                @test all(i -> all(isnan, converted.normals[i]), corners)
                @test all(i -> i in corners || converted.normals[i] == m.normals[i], eachindex(m.vertices))
                @test_throws HCC.MeshDefectError HCC.TriangleSurface(m.vertices, m.elements; m.normals)
                @test_throws HCC.MeshDefectError HCC.TriangleSurface(converted.vertices, converted.triangles; converted.normals)
                @test_throws r"mixed CAD normals require HyperCloudCore's _mesh_normals conversion hook" HC._SparseCADNormals(
                    m.normals, Module(:CoreWithoutMeshNormals))
                raw = surface_mesh(file; cad_data = false)
                @test raw.normals === nothing
                @test HC._mesh_digest(converted) != HC._mesh_digest(raw)
            end

            # A lid vertex has a CAD normal tilted from the geometric fan.
            # Perturb one of its samples just below and just above the tolerance.
            incident = [(e, findfirst(==(9), F[e])) for e in findall(t -> 9 in t, F)]
            tilted = normalize(SVector(0.1, 0.0, 1.0))
            for (e, c) in incident
                cad[e][(3c - 2):3c] .= tilted
            end
            e, c = first(incident)
            x = SVector(V[9])
            for (δ, agrees) in ((4e-11, true), (1.1e-10, false))
                cad[e][3c - 1] = δ
                file = SurfaceFile(write_msh22(f("box-cad-roundoff.msh"), V, F, P, names; cad))
                m = read_surface_mesh(file)
                v = findfirst(==(x), m.vertices)
                first_sample = m.corner_normals[3(e - 1) + c]
                @test m.normals[v] == (agrees ? first_sample : zero(tilted))
                expected = agrees ? first_sample : SVector(0.0, 0.0, 1.0)
                @test HCC.boundary_face_normal(surface_mesh(file), x) ≈ expected atol = 8eps() rtol = 0
            end

            # A capped cylinder made by extruding the existing disc fixture.
            n = 40
            ring, lines, _, _ = disc_mesh(n)
            V = [(x, y, z) for z in (0.0, 1.0, 2.0) for (x, y, _) in ring]
            append!(V, [(0.0, 0.0, 0.0), (0.0, 0.0, 2.0)])
            F = [(a + k, b + k, b + k + n) for k in (0, n) for (a, b) in lines]
            append!(F, [(a + k, b + k + n, a + k + n) for k in (0, n) for (a, b) in lines])
            append!(F, [(3n + 1, b, a) for (a, b) in lines])
            append!(F, [(3n + 2, a + 2n, b + 2n) for (a, b) in lines])
            P = [fill(1, 4n); fill(2, n); fill(3, n)]
            radial(i) = SVector(V[i][1], V[i][2], 0.0)
            cad = [P[e] == 1 ? reduce(vcat, collect.(radial.(ids))) : repeat([0.0, 0.0, P[e] == 2 ? -1.0 : 1.0], 3)
                   for (e, ids) in enumerate(F)]
            s = surface_mesh(SurfaceFile(write_msh22(f("cylinder-cad.msh"), V, F, P, ["side", "base", "lid"]; cad)))
            @test all(findall(==(1), s.tags)) do e
                all(dot(normal, SVector(s.vertices[v][1], s.vertices[v][2], 0)) > cosd(2)
                    for (normal, v) in zip(s.cnormal[e], s.triangles[e]))
            end
        end

        if hasfield(HCC.TriangleSurface{Float64}, :corner_curvatures)
            @testset "Uniform CAD curvature survives a remote triangle split" begin
                V, F, P, names = icosphere_mesh(2)
                probe_triangle = F[100]
                x = sum(i -> SVector(V[i]), probe_triangle) / 3
                for split in (false, true)
                    if split
                        a, b, c = F[1]
                        push!(V, Tuple((SVector(V[a]) + SVector(V[b]) + SVector(V[c])) / 3))
                        d = length(V)
                        F[1] = (a, b, d)
                        append!(F, [(b, c, d), (c, a, d)])
                        append!(P, fill(P[1], 2))
                    end
                    samples = map(F) do (a, b, c)
                        ab, ac = SVector(V[b]) - SVector(V[a]), SVector(V[c]) - SVector(V[a])
                        u, n = normalize(ab), normalize(cross(ab, ac))
                        repeat(collect(n), 3), [0.0, 0.0, u..., cross(n, u)...]
                    end
                    cad, curv = first.(samples), last.(samples)
                    for nodal in (false, true)
                        file = SurfaceFile(write_msh22(f("sphere-flat.msh"), V, F, P, names; cad,
                                                      curv = nodal ? repeat.(curv, 3) : curv, curv_nodal = nodal))
                        @test count(!iszero, read_surface_mesh(file).normals) == Int(split)
                        for T in (Float32, Float64)
                            @test iszero(boundary_hessian(surface_mesh(file; T), SVector{3, T}(x)))
                        end
                    end
                end
            end
        end

        @testset "CAD corner data at a tangent seam" begin
            r = 0.5
            for writer in (write_msh22, write_msh41), (D, cavity) in ((2, false), (3, false), (3, true))
                V, E, P, names = fillet_mesh(r, D; cavity)
                outward = cavity ? -1 : 1
                Z = SVector(0.0, 0.0, 1.0)
                cad, curv = Vector{Float64}[], Vector{Float64}[]
                for (e, ids) in enumerate(E)
                    a, b = SVector.(V[collect(ids[1:2])])
                    facet = D == 3 ? normalize(cross(b - a, SVector(V[ids[3]]) - a)) :
                                     normalize(cross(b - a, Z))
                    radial(i) = SVector(V[i][1] / r, V[i][2] / r, 0.0)
                    ns = [P[e] == 2 ? outward * radial(i) : facet for i in ids]
                    push!(cad, reduce(vcat, collect.(ns)))
                    κ = P[e] == 2 ? outward / r : 0.0
                    # The fillet is curved around its axis only. Use non-axis-aligned directions on the arc.
                    push!(curv, D == 2 ? fill(κ, 2) :
                          reduce(vcat, [[κ, 0.0, cross(Z, radial(i))..., Z...] for i in ids]))
                end
                file = SurfaceFile(writer(f("fillet.msh"), V, E, P, names; cad, curv, curv_nodal = true))
                m = read_surface_mesh(file)
                bare = read_surface_mesh(file; cad_data = false)
                @test bare.corner_normals === bare.corner_curvatures === nothing
                # MSH 4.1 groups elements by entity, so resolve samples by element ID, not data-row order.
                lookup = Dict(Tuple(V[i][1:D] for i in ids) => e for (e, ids) in enumerate(E))
                for (e, ids) in enumerate(m.elements)
                    original = lookup[Tuple(Tuple(m.vertices[i]) for i in ids)]
                    for c in 1:D
                        n = SVector{D}(ntuple(i -> cad[original][3(c - 1) + i], D))
                        @test m.corner_normals[D * (e - 1) + c] ≈ n
                    end
                end

                s = surface_mesh(file)
                if hasfield(typeof(s), :corner_curvatures)
                    @test s.curvatures === nothing && s.corner_curvatures == m.corner_curvatures
                    Shape = D == 3 ? HCC.TriangleSurface : HCC.PolylineShape
                    flat = D == 2 ? SVector(-0.05, -r) : SVector(-0.05, -r, 0.46)
                    @test boundary_tag(s, flat) == 1
                    @test iszero(boundary_hessian(s, flat))
                    if D == 2
                        averaged = Shape(m.vertices, m.elements; tags = m.patches, m.normals, m.curvatures)
                        @test outward * tr(boundary_hessian(averaged, flat)) > 0.2 / r
                    end

                    scaled = surface_mesh(file; scale = 2, T = Float32, tag_offset = 10)
                    for e in findall(==(2), m.patches)
                        ids = m.elements[e]
                        x = sum(m.vertices[i] for i in ids) / D
                        @test boundary_tag(s, x) == 2
                        @test tr(boundary_hessian(s, x)) ≈ outward / r
                        if D == 3
                            ds = [cross(Z, m.vertices[i]) / r for i in ids]
                            @test boundary_hessian(s, x) ≈ sum(d * d' for d in ds) * (outward / (D * r))
                        end
                        x32 = SVector{D, Float32}(2x)
                        @test boundary_tag(scaled, x32) == 12
                        @test tr(boundary_hessian(scaled, x32)) ≈ Float32(outward / (2r))
                    end
                else
                    @test s.curvatures == (D == 2 ? m.curvatures : nothing)
                end
            end
        end

        @testset "Distinct CAD curvatures at each segment end" begin
            for writer in (write_msh22, write_msh41)
                V, E, P, names = square_mesh()
                curv = [[Float64(2e - 1), Float64(2e)] for e in eachindex(E)]
                file = SurfaceFile(writer(f("ends.msh"), V, E, P, names; curv, curv_nodal = true))
                m, s = read_surface_mesh(file), surface_mesh(file)
                # The bottom segment has patch 3 and curvatures 1 and 2, starting at (0, 0).
                e = findfirst(==(3), m.patches)
                @test m.corner_curvatures[2e - 1:2e] == [1, 2]
                if hasfield(typeof(s), :corner_curvatures)
                    @test tr(boundary_hessian(s, SVector(0.25, 0.0))) ≈ 1.25
                    @test tr(boundary_hessian(s, SVector(0.75, 0.0))) ≈ 1.75
                end
            end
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
            err = try surface_mesh(SurfaceFile(f("open.msh")); tag_offset = 2); nothing catch e; e end
            @test err isa HCC.MeshDefectError && occursin("open.msh", err.kind) && occursin("3 \"xmin\"", err.kind) &&
                  occursin("8 \"zmax\"", err.kind)
        end

        @testset "MSH counts, tag ranges, record arity and finite values" begin
            v22 = read(f("box22.msh"), String)
            v41 = read(f("box41.msh"), String)
            malformed = f("malformed.msh")
            function reject(text, edit, message)
                changed = replace(text, edit; count = 1)
                @test changed != text
                write(malformed, changed)
                @test_throws Regex("malformed\\.msh: line [0-9]+: .*" * message) read_surface_mesh(malformed)
            end
            for v in ("2.0", "2.1")
                reject(v22, "2.2 0 8" => "$v 0 8", "version $v is not read")
            end
            reject(v22, "\$Nodes\n8\n" => "\$Nodes\n-8\n", "node count")
            reject(v22, "\$Nodes\n8\n" => "\$Nodes\n8 1\n", "expected node count")
            reject(v22, "\n102 1.0" => "\n101 1.0", "repeated node tag")
            reject(v22, "\n2 2 2 10 1" => "\n1 2 2 10 1", "repeated element tag")
            reject(v22, "\n2 2 2 10 1" => "\n2 2 -1 10 1", "invalid tag count")
            reject(v22, "\n2 2 2 10 1" => "\n2 2 $(typemax(Int)) 10 1", "invalid tag count")
            reject(v22, r"\n(2 2 2 10 1 [^\n]*)\n" => s"\n\1 101\n", "needs 3 node tags")
            reject(v22, r"\n2 2 2 10 1 [^\n]*\n" => "\n2 2\n", "element line too short")
            reject(v22, "\n101 0.0" => "\n101 NaN", "finite number")
            reject(v22, "\n101 0.0" => "\n101 Inf", "finite number")
            reject(v41, "1 8 1 8\n2 21 0 8" => "1 9 1 9\n2 21 0 8", "node block totals")
            reject(v41, "1 8 1 8\n2 21 0 8" => "1 8 1 9\n2 21 0 8", "node tags do not match")
            reject(v41, "1 8 1 8\n2 21 0 8" => "1 8 1 8\n2 21 0 -8", "node block count")
            reject(v41, "6 12 1 12\n" => "6 13 1 13\n", "element block totals")
            reject(v41, "\n12 " => "\n13 ", "element tag 13 is outside")
            reject(v41, "\n12 " => "\n11 ", "repeated element tag")
            reject(v41, "\n12 " => "\n12\n", "needs 3 node tags")
            reject(v41, "\n12 " => "\n12 1 ", "needs 3 node tags")
            reject(v41, "0 0 6 0" => "0 0 -6 0", "entity count")

            cad = read(f("disc.msh"), String)
            reject(cad, "\n3\n0\n3\n64\n2 2 " => "\n3\n0\n3\n64\n2 $(typemax(Int)) ", "wrong data arity")
            reject(cad, "\n3\n0\n3\n64\n2 2 " => "\n3\n0\n3\n64\n2\n", "incomplete data record")
            reject(v41, "\n22 0 0 0 1 1 1" => "\n21 0 0 0 1 1 1", "repeated entity tag")
            reject(v41, "\n2 7 \"xmax\"" => "\n2 6 \"xmax\"", "repeated physical tag")

            # The claimed million tags in a tiny truncated file must be refused before allocating a tag array.
            truncated(n) = Vector{UInt8}(codeunits("\$MeshFormat\n4.1 0 8\n\$EndMeshFormat\n\$Nodes\n1 $n 1 $n\n1 1 0 $n\n1\n"))
            function read_truncated(bytes)
                try
                    HC._read_surface_bytes(bytes, "truncated.msh")
                catch err
                    return err
                end
            end
            small, large = truncated(10), truncated(1_000_000)
            @test read_truncated(large) isa ArgumentError
            @test occursin(r"truncated.msh: line 5: node count", sprint(showerror, read_truncated(large)))
            read_truncated(small)
            @test (@allocated read_truncated(large)) <= (@allocated read_truncated(small)) + 100_000

            # Physical membership of a point and a line in a 3-D mesh is irrelevant to its boundary groups.
            other_dims = replace(v41, "\$Entities\n0 0 6 0\n" => "\$Entities\n1 1 6 0\n91 0 0 0 2 81 82\n" *
                "92 0 0 0 1 0 0 2 81 82 0\n", "\$Elements\n6 12 1 12\n" =>
                "\$Elements\n8 14 1 14\n0 91 15 1\n13 1\n1 92 1 1\n14 1 2\n")
            write(malformed, other_dims)
            @test read_surface_mesh(malformed).patches == read_surface_mesh(f("box41.msh")).patches
        end

        @testset "STL format, facet state and welding" begin
            path = f("modified.stl")
            binary = read(f("boxb.stl"))
            binary[1] = UInt8('$')
            write(path, binary)
            @test read_surface_mesh(path).format == "binary STL"
            ascii = read(f("box.stl"), String)
            write(path, replace(ascii, "  endfacet\n" => ""; count = 1))
            @test_throws r"modified.stl: line \d+: expected `endfacet`" read_surface_mesh(path)
            across = "solid first\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\n" *
                "endsolid first\nsolid second\nendloop\nendfacet\nendsolid second"
            write(path, across)
            @test_throws r"modified.stl: line 7: expected `vertex` or `endloop`" read_surface_mesh(path)
            write(path, replace(ascii, "vertex 0.0" => "vertex -0.0"; count = 1))
            @test length(read_surface_mesh(path; weld = 0).vertices) == 8
            @test_throws r"modified.stl: weld tolerance .* out of range" read_surface_mesh(path; weld = 1e-21)
            @test_throws r"modified.stl: weld tolerance .* out of range" read_surface_mesh(path; weld = floatmax(Float64))
        end

        @testset "Reader robustness under truncation and byte flips" begin
            # Include both versions, both STL encodings and both kinds of CAD data blocks.
            for fixture in ("box22.msh", "box41.msh", "box.stl", "boxb.stl", "disc.msh", "disc41.msh",
                            "sphere.msh", "sphere_el.msh", "jitter.stl")
                original = read(f(fixture))
                stride = max(1, length(original) ÷ 256)
                for k in 1:stride:length(original)
                    flipped = copy(original)
                    flipped[k] ⊻= isodd(k) ? 0x80 : 0x01
                    for bytes in (original[1:k-1], flipped)
                        mesh = try
                            HC._read_surface_bytes(bytes, fixture)
                        catch err
                            failure = sprint(showerror, err)
                            @test (fixture, k, err isa ArgumentError && occursin(fixture, failure) ? "" : failure) ==
                                  (fixture, k, "")
                            continue
                        end
                        @test length(mesh.elements) == length(mesh.patches) > 0 &&
                              all(t -> all(i -> 1 <= i <= length(mesh.vertices), t), mesh.elements) &&
                              all(k -> 1 <= k <= length(mesh.patch_names), mesh.patches) &&
                              all(x -> all(isfinite, x), mesh.vertices)
                    end
                end
            end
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
            @test isequal(a, b) && a == b && hash(a) == hash(b) && !isequal(a, c)
            @test length(Set([a, b, c])) == 2
            @test calculate_hash(conf(a)) != calculate_hash(conf(c))                     # one vertex changed: another
            @test calculate_hash(conf(a)) != calculate_hash(conf(a; shape = "surface_mesh(\"sq\"; scale = 2)"))   # (options: text)
            stored = get_clean_params(conf(a))[:Grid_surfaces]
            @test occursin(a.sha256, val2str(stored)) && !occursin("sq.msh", val2str(stored))
            # the run uses the bytes read when the SurfaceFile was made: overwriting the file changes nothing
            write(f("sq.msh"), read(f("sq_changed.msh")))
            @test read_surface_mesh(a).vertices[3] == SVector(1.0, 1.0)
            # A caller can edit its copy of the bytes or shape without changing another build or its hash.
            original_hash = calculate_hash(conf(a))
            shape = surface_mesh(a)
            exposed = a.bytes
            edited = Vector{UInt8}(codeunits(replace(String(copy(exposed)), "1.0 1.0 0.0" => "2.0 1.0 0.0")))
            @test length(edited) == length(exposed)
            copyto!(exposed, edited)
            @test calculate_hash(conf(a)) == original_hash && a.bytes != exposed
            @test read_surface_mesh(a).vertices[3] == SVector(1.0, 1.0)
            @test shape_volume(surface_mesh(a)) ≈ 1
            shape.tags[1] = 31
            @test surface_mesh(a).tags[1] == 3 && calculate_hash(conf(a)) == original_hash
            write(f("open_moved.msh"), read(f("open.msh")))
            @test_throws r"read from .*open_moved.msh" surface_mesh(SurfaceFile(f("open_moved.msh")); tag_offset = 2)
            # a path in place of a SurfaceFile is refused (the hash would see the path)
            @test_throws r"give SurfaceFile" HC._build_run_domain(HC.extract_namespace(conf(f("sq.msh")), :Grid),
                                                                  Dict{Symbol, Any}(:T => Float64, :D => 2))
        end

        @testset "Surface path through a symlink and its parent" begin
            mkpath(f("real/child"))
            symlink(f("real/child"), f("link"))
            local_path = write_msh22(f("path.msh"), square_mesh()...)
            target = write_msh22(f("real/path.msh"), square_mesh((0.0, 0.0), (2.0, 2.0))...)
            supplied = f("link/../path.msh")
            snapshot = SurfaceFile(supplied)
            @test snapshot.bytes == read(supplied) == read(target)
            @test snapshot.sha256 == SurfaceFile(target).sha256 != SurfaceFile(local_path).sha256
            @test shape_volume(surface_mesh(snapshot)) ≈ 4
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

        @testset "Sweep deduplicates identical files" begin
            same = SurfaceFile(cp(f("square.msh"), f("duplicate.msh")))
            varied = Dict(:Grid_surfaces => [Dict("box" => sq), Dict("box" => same)])
            @test length(PDEStudioCore.generate_tasks(SimulationConfig(mesh_params; varied))) == 1
        end

        @testset "CAD lookup in batch workers cannot open a path" begin
            if Threads.nthreads() > 1
                write_msh22(f("lookup"), square_mesh((0.0, 0.0), (2.0, 2.0))...)
                conf = Dict{Symbol, Any}(:domain => :shape, :surfaces => Dict("lookup" => sq),
                    :shape => """cad_batch_lookup();
                        cad_batch_direct_reads($(repr(f("lookup"))), HyperCloud._SURFACE_SCOPE[].files["lookup"]);
                        surface_mesh("lookup")""")
                ctx = Dict{Symbol, Any}(:T => Float64, :D => 2)
                cd(dir) do
                    @test shape_volume(HC._build_run_domain(conf, ctx).shape) ≈ 1
                end
            end
        end

        @testset "Overlapping runs keep standalone CAD reads guarded" begin
            CAD_RUN_READY[] = Channel{Nothing}(1)
            CAD_RUN_RELEASE[] = Channel{Nothing}(1)
            analytic = merge(cuboid_params, Dict(:Grid_shape => "cad_hold_analytic_shape()"))
            held = Threads.@spawn run_sim(analytic)
            bind(CAD_RUN_READY[], held)
            try
                take!(CAD_RUN_READY[])
                @test_throws r":Grid_surfaces" read_surface_mesh(sq)
                @test fetch(Threads.@spawn run_sim(mesh_params)) !== nothing
                @test_throws r":Grid_surfaces" read_surface_mesh(sq)
            finally
                put!(CAD_RUN_RELEASE[], nothing)
                wait(held)
            end
            @test fetch(held) !== nothing
            @test shape_volume(surface_mesh(sq)) ≈ 1
        end

        @testset "A child task retains its registered snapshots" begin
            release = Channel{Nothing}(1)
            ctx = Dict{Symbol, Any}(:T => Float64, :D => 2)
            conf = HC.extract_namespace(mesh_params, :Grid)
            child = HC._build_run_domain(conf, ctx) do _
                Threads.@spawn begin
                    take!(release)
                    shape_volume(surface_mesh("box"))
                end
            end
            put!(release, nothing)
            @test fetch(child) ≈ 1
            @test_throws r"no active :Grid_surfaces registry" surface_mesh("box")
        end

        @testset "Deferred CAD callbacks" begin
            path = f("deferred.msh")
            write(path, sq.bytes)
            scope_context = Dict{Symbol, Any}(:D => 2, :T => Float64)
            build(shape) = HC._build_run_domain(HC.extract_namespace(merge(mesh_params, Dict(:Grid_shape => shape)), :Grid), scope_context)
            location = SVector(-0.2, 0.5)
            unbound = build("Tagged(Cuboid((0., 0.), (1., 1.)), t -> round(Int, shape_volume(surface_mesh($(repr(path))))))")
            @test_throws r"no active :Grid_surfaces registry.*deferred.msh" boundary_tag(unbound.shape, location)
            captured = build("""let mesh = surface_mesh("box"); Tagged(Cuboid((0., 0.), (1., 1.)), t -> round(Int, shape_volume(mesh))); end""")
            write_msh41(path, square_mesh((0.0, 0.0), (2.0, 2.0))...)
            @test boundary_tag(captured.shape, location) == 1

            shape = "Tagged(Cuboid((0., 0.), (1., 1.)), t -> (read_surface_mesh($(repr(path))).vertices[3][1] > 1 ? 2 : 1))"
            p = merge(base, Dict{Symbol, Any}(:Grid_shape => shape, :tmax => 0.1, :snapshots => 2))
            ckdir = mkpath(f("deferred-checkpoints"))
            set_checkpointing!(ckdir; every = 1e-9)
            try
                HC._INTERRUPT_AT_STEP[] = 3
                logs, result = Test.collect_test_logs(() -> run_sim(p))
                @test result === nothing
                @test any(log -> haskey(log.kwargs, :exception) &&
                    occursin(r"read_surface_mesh: .*:Grid_surfaces", sprint(showerror, log.kwargs[:exception][1])), logs)
                @test isempty(readdir(ckdir))
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
        end

        @testset "Motion callbacks cannot checkpoint unregistered CAD reads" begin
            path = f("motion.msh")
            motion = """Moving(surface_mesh("box"), t -> translating((iszero(t) ? 0.0 :
                0.01 * shape_volume(surface_mesh(SurfaceFile($(repr(path))))), 0.0))(t))"""
            p = merge(mesh_params, Dict(:Grid_shape => motion, :tmax => 0.1, :snapshots => 2))
            ckdir = mkpath(f("motion-checkpoints"))
            set_checkpointing!(ckdir; every = 1e-9)
            try
                for (side, interrupt_at) in ((1.0, 3), (2.0, 0))
                    write_msh41(path, square_mesh((0.0, 0.0), (side, side))...)
                    HC._INTERRUPT_AT_STEP[] = interrupt_at
                    logs, result = Test.collect_test_logs(() -> run_sim(p))
                    @test result === nothing
                    @test any(log -> haskey(log.kwargs, :exception) &&
                        occursin(r"SurfaceFile: .*:Grid_surfaces", sprint(showerror, log.kwargs[:exception][1])), logs)
                    @test isempty(readdir(ckdir))
                end
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
            # The same callback can use a registered snapshot, even after its source disappears.
            files = merge(p[:Grid_surfaces], Dict("motion" => SurfaceFile(path)))
            rm(path)
            registered = replace(motion, "SurfaceFile($(repr(path)))" => "\"motion\"")
            @test run_sim(merge(p, Dict(:Grid_shape => registered, :Grid_surfaces => files))) !== nothing
        end

        @testset "Geometry check mode, report and surface names" begin
            if !(isdefined(HCC, :GeometryOptions) && isdefined(HCC, :GeometryCheckError))
                @test_skip "HyperCloudCore $(pkgversion(HCC)) has no grid geometry checks"
            else
                function report_grid(p; backend = PolyesterBackend())
                    ctx = Dict{Symbol, Any}(:T => Float64, :D => 2, :M => 1)
                    gconf = HC.extract_namespace(p, :Grid)
                    ctx[:Domain] = HC._build_run_domain(gconf, ctx)
                    ctx[:WeightConf] = HC.extract_namespace(p, :Weight)
                    try
                        HC.with_backend(backend) do
                            HC.build_run_grid(gconf, ctx)
                        end
                        return get(ctx, :GeometryReport, nothing)
                    catch err
                        # Strict setup leaves the report in the build context.
                        @test err isa GeometryCheckError && err.report === ctx[:GeometryReport]
                        return err
                    end
                end

                narrow = merge(mesh_params, Dict(:Grid_Ns => (2, 8), :Grid_bc => Dict("box" => OutflowBC())))
                modes = [merge(narrow, Dict(:Grid_geometry_check => mode)) for mode in (:warn, :strict, :off)]
                @test allunique(calculate_hash.([narrow, modes...]))
                @test_logs (:warn, r"Geometry check.*box/left"s) report_grid(modes[1])
                err = report_grid(modes[2]; backend = KABackend(HCC.KA.CPU()))
                @test err isa GeometryCheckError
                @test occursin("box/left", sprint(showerror, err))
                @test err.report.labels[2] == "box/right"
                @test report_grid(modes[3]) === nothing

                # Width 1 is between R=0.625 and 2R. Only the options key
                # changes in this comparison through the production builder.
                wide = merge(mesh_params, Dict(:Grid_Ns => (4, 4), :Grid_geometry_check => :warn))
                limited = merge(wide, Dict(:Grid_geometry_options => GeometryOptions(width_ratio = 1)))
                @test calculate_hash(wide) != calculate_hash(limited)
                with_defaults = merge(wide, Dict(:Grid_geometry_options => GeometryOptions()))
                @test calculate_hash(with_defaults) != calculate_hash(limited)
                wide_report = @test_logs report_grid(wide)
                limited_report = @test_logs report_grid(limited)
                @test any(f -> f.code === :fluid_gap && f.worst == 1, wide_report.findings)
                @test all(f -> f.code !== :fluid_gap, limited_report.findings)

                shared = merge(mesh_params, Dict(
                    :Grid_shape => """union(surface_mesh("box"), Cuboid((T(2), T(0)), (T(2.1), T(1))))""",
                    :Grid_Ns => (21, 10)))
                report = @test_logs (:warn, r"Geometry check.*ambiguous tag: box/right, unnamed boundary"s) report_grid(shared)
                @test report.labels[1] == "ambiguous tag: box/left, unnamed boundary"
                @test report.labels[2] == "ambiguous tag: box/right, unnamed boundary"
            end
        end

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
            @test build(Dict("1" => FixedDirichlet(), "box/left" => OutflowBC(), "box" => OutflowBC())).bc_map[1] isa FixedDirichlet
            @test_throws r"the tag 1 is given by .*; names: .*box/left" build(Dict("1" => OutflowBC(), "01" => OutflowBC(), "box" => OutflowBC()))
            @test_throws r"the tag 1 is given by .*; names: .*box/left" build(Dict("box/1" => OutflowBC(), "box/left" => OutflowBC()))
            @test_throws r"no surface \"other\" in :Grid_surfaces \(it names \"box\"\)" build(Dict("box" => OutflowBC()); shape = "surface_mesh(\"other\")")
            @test_throws r"not a path|not a number|without '/'" build(Dict(1 => OutflowBC()); surfaces = Dict("a/b" => sq))
            same = SurfaceFile(write_msh22(f("same.msh"), V, E, P, ["wall", "wall", "bottom", "top"]))
            @test_throws r"\"box/wall\" is ambiguous: the surface has 2 patches named \"wall\" \(patches 1, 2\).*names: .*box/wall" build(
                Dict("box/wall" => OutflowBC()); surfaces = Dict("box" => same))
            unnamed = SurfaceFile(write_msh22(f("unnamed.msh"), V, E, P, ["", "right", "bottom", "top"]))
            @test_throws r"empty patch name in \"box/\"; use a patch number.*box/1" build(
                Dict("box/" => OutflowBC()); surfaces = Dict("box" => unnamed))
            @test haskey(build(Dict("box/1" => OutflowBC()); surfaces = Dict("box" => unnamed)).bc_map, 1)
            @test_throws r"tag 8 .* shared by other boundaries" build(Dict("box/left" => OutflowBC());
                shape = "Tagged(surface_mesh(\"box\"), 8)")
            @test collect(keys(build(Dict("box" => OutflowBC()); shape = "Tagged(surface_mesh(\"box\"), 8)").bc_map)) == [8]
            sharing = "union(surface_mesh(\"box\"), Translated(surface_mesh(\"other\"), SVector(T(2), T(0))))"
            @test_throws r"tag 1 .* shared by other boundaries" build(Dict("box/left" => OutflowBC());
                shape = sharing, surfaces = Dict("box" => sq, "other" => sq))
            @test build(Dict("box/left" => OutflowBC(), "1" => FixedDirichlet());
                shape = sharing, surfaces = Dict("box" => sq, "other" => sq)).bc_map[1] isa FixedDirichlet
            @test_throws r"tag 1 .* shared by other boundaries" build(Dict("box/left" => OutflowBC());
                shape = "Cuboid((T(-1), T(-1)), (T(2), T(2))) - surface_mesh(\"box\")")
            @test_throws r"no surface \"box\" in :Grid_shape" build(Dict("box" => OutflowBC());
                shape = "surface_mesh(\"box\"); Cuboid((T(0),T(0)), (T(1),T(1)))")
            @test_throws r"callable Tagged; use explicit tag keys" build(Dict("box/left" => OutflowBC());
                shape = "Tagged(surface_mesh(\"box\"), t -> t + 10)")
            nested = "(HyperCloud._build_run_domain(Dict(:domain => :shape, :shape => " *
                repr("surface_mesh(\"box\"; tag_offset = 9)") * "), Dict(:T => T)); surface_mesh(\"box\"))"
            @test_throws r"no surface \"box\" in :Grid_surfaces \(the configuration names none\)" build(
                Dict("box" => OutflowBC()); shape = nested)
            # the runner logs the error and returns nothing
            @test (@test_logs (:error, r"Error during") match_mode = :any run_sim(merge(mesh_params, Dict{Symbol, Any}(:Grid_bc => Dict("wing" => OutflowBC()))))) === nothing
        end

        @testset "Unregistered file reads cannot checkpoint a shape expression" begin
            path = f("unregistered.msh")
            original = String(copy(sq.bytes))
            write(path, original)
            p = merge(base, Dict{Symbol, Any}(:Grid_shape => "surface_mesh($(repr(path)))", :tmax => 0.1, :snapshots => 2))
            ckdir = mkpath(f("unregistered-checkpoints"))
            set_checkpointing!(ckdir; every = 1e-9)
            try
                HC._INTERRUPT_AT_STEP[] = 3
                logs, result = Test.collect_test_logs(() -> run_sim(p))
                @test result === nothing
                @test any(log -> haskey(log.kwargs, :exception) &&
                    occursin(r"no surface .*the configuration names none", sprint(showerror, log.kwargs[:exception][1])), logs)
                @test isempty(readdir(ckdir))
                HC._INTERRUPT_AT_STEP[] = 0
                write(path, replace(original, "1.0 1.0 0.0" => "0.9 1.0 0.0"))
                logs, result = Test.collect_test_logs(() -> run_sim(p))
                @test result === nothing
                @test any(log -> haskey(log.kwargs, :exception) &&
                    occursin(r"no surface .*the configuration names none", sprint(showerror, log.kwargs[:exception][1])), logs)
                @test isempty(readdir(ckdir))
                context = Dict{Symbol, Any}(:T => Float64, :D => 2)
                for call in ("SurfaceFile($(repr(path)))", "surface_mesh(SurfaceFile($(repr(path))))",
                             "read_surface_mesh($(repr(path)))", "read_surface_mesh(HyperCloud._SURFACE_SCOPE[].files[\"box\"])")
                    conf = Dict{Symbol, Any}(:domain => :shape, :surfaces => Dict("box" => sq), :shape => call *
                        "; Cuboid((T(0),T(0)), (T(1),T(1)))")
                    @test_throws r":Grid_surfaces" HC._build_run_domain(conf, context)
                end
            finally
                HC._INTERRUPT_AT_STEP[] = 0
                set_checkpointing!(nothing)
            end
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
