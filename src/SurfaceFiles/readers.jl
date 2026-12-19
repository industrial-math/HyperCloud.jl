# ==============================================================================
# --- Readers of tagged surface meshes: Gmsh MSH 2.2 / 4.1 (ASCII) and STL ---
# ==============================================================================
# Standard library only. A reader returns a `SurfaceMesh` in the units of the file: the vertices, the elements (triangles
# in 3-D, segments in 2-D), the patch (1, 2, …) of every element with the patch names, and optionally CAD normals and
# curvatures per vertex. `surface_mesh` turns it into HyperCloudCore's `TriangleSurface` / `PolylineShape`, whose
# constructors check the mesh (closed, oriented, no degenerate elements).

"""
    SurfaceMesh{D}

A surface mesh as read from a file (see [`read_surface_mesh`](@ref)), in the units of the file. Fields: `vertices`
(`SVector{D, Float64}`), `elements` (`NTuple{D, Int32}`: triangles in 3-D, segments in 2-D), `patches` (the patch index
`1:length(patch_names)` of each element), `patch_names` (`""` for an unnamed patch), `normals` and `curvatures` (per
vertex from the CAD blocks of an MSH file, or `nothing`), `format` and `source` (for messages).
"""
struct SurfaceMesh{D}
    vertices::Vector{SVector{D, Float64}}
    elements::Vector{NTuple{D, Int32}}
    patches::Vector{Int32}
    patch_names::Vector{String}
    normals::Union{Nothing, Vector{SVector{D, Float64}}}
    curvatures::Union{Nothing, Vector{Float64}, Vector{SMatrix{3, 3, Float64, 9}}}
    format::String
    source::String
end

function Base.show(io::IO, ::MIME"text/plain", m::SurfaceMesh{D}) where {D}
    kind = D == 3 ? "triangles" : "segments"
    print(io, "SurfaceMesh{$D} from ", m.source, " (", m.format, "): ", length(m.vertices), " vertices, ",
          length(m.elements), " ", kind, ", ", length(m.patch_names), " patch(es)")
    m.normals === nothing || print(io, ", CAD normals")
    m.curvatures === nothing || print(io, ", CAD curvatures")
    for (k, name) in enumerate(m.patch_names)
        print(io, "\n  ", k, ": ", isempty(name) ? "(unnamed)" : repr(name), ", ", count(==(k), m.patches), " ", kind)
    end
end

_surface_error(source, msg) = throw(ArgumentError("surface file $source: $msg"))

# --- Format detection ----------------------------------------------------------------------------------------------
function _read_surface_bytes(bytes::Vector{UInt8}, source::AbstractString; weld::Real = 1e-6, cad_data::Bool = true)
    (isfinite(weld) && weld >= 0) || throw(ArgumentError("read_surface_mesh: weld must be a finite number >= 0, got $weld"))
    i = findfirst(b -> !(b in (0x20, 0x09, 0x0a, 0x0d)), bytes)
    i === nothing && _surface_error(source, "the file is empty")
    if bytes[i] == UInt8('$')
        return _read_msh(bytes, source; cad_data)
    elseif _is_binary_stl(bytes)
        return _read_stl_binary(bytes, source; weld)
    elseif length(bytes) >= i + 4 && lowercase(String(bytes[i:i + 4])) == "solid"
        return _read_stl_ascii(bytes, source; weld)
    end
    _surface_error(source, "not a Gmsh MSH file (it would start with \$MeshFormat) nor an STL file (ASCII starting with " *
                           "`solid`, or binary: an 80-byte header, the triangle count and 50 bytes per triangle)")
end

# --- Gmsh MSH (ASCII 2.2 and 4.1) -----------------------------------------------------------------------------------
# Line reader with line numbers for the messages
mutable struct _Lines
    io::IOBuffer
    line::Int
    source::String
end
function _next(r::_Lines)
    while !eof(r.io)
        r.line += 1
        s = strip(readline(r.io))
        isempty(s) || return s
    end
    _surface_error(r.source, "unexpected end of the file after line $(r.line)")
end
_fail(r::_Lines, msg) = _surface_error(r.source, "line $(r.line): $msg")
function _ints(r::_Lines, s)
    out = Int[]
    for t in split(s)
        v = tryparse(Int, t)
        v === nothing && _fail(r, "expected integers, got $(repr(String(s)))")
        push!(out, v)
    end
    return out
end
function _floats(r::_Lines, toks)
    out = Float64[]
    for t in toks
        v = tryparse(Float64, t)
        v === nothing && _fail(r, "expected numbers, got $(repr(String(t)))")
        push!(out, v)
    end
    return out
end
function _expect_end(r::_Lines, name)
    s = _next(r)
    s == "\$End$name" || _fail(r, "expected \$End$name, got $(repr(String(s)))")
end

# Gmsh element types: (dimension, name)
const _MSH_TYPES = Dict{Int, Tuple{Int, String}}(
    1 => (1, "2-node line"), 2 => (2, "3-node triangle"), 3 => (2, "4-node quadrangle"), 4 => (3, "4-node tetrahedron"),
    5 => (3, "8-node hexahedron"), 6 => (3, "6-node prism"), 7 => (3, "5-node pyramid"), 8 => (1, "3-node line"),
    9 => (2, "6-node triangle"), 10 => (2, "9-node quadrangle"), 11 => (3, "10-node tetrahedron"),
    12 => (3, "27-node hexahedron"), 13 => (3, "18-node prism"), 14 => (3, "14-node pyramid"), 15 => (0, "1-node point"),
    16 => (2, "8-node quadrangle"), 17 => (3, "20-node hexahedron"), 18 => (3, "15-node prism"),
    19 => (3, "13-node pyramid"), 20 => (2, "9-node triangle"), 21 => (2, "10-node triangle"),
    22 => (2, "12-node triangle"), 23 => (2, "15-node triangle"), 24 => (2, "15-node triangle"),
    25 => (2, "21-node triangle"), 26 => (1, "4-node line"), 27 => (1, "5-node line"), 28 => (1, "6-node line"),
    29 => (3, "20-node tetrahedron"), 30 => (3, "35-node tetrahedron"), 31 => (3, "56-node tetrahedron"),
    92 => (3, "64-node hexahedron"), 93 => (3, "125-node hexahedron"))
_msh_type_name(t) = haskey(_MSH_TYPES, t) ? _MSH_TYPES[t][2] : "type $t"
_msh_type_dim(t) = haskey(_MSH_TYPES, t) ? _MSH_TYPES[t][1] : -1

# One element as read: its id, type, geometric entity, physical group (0: none) and nodes
struct _MshElement
    id::Int
    type::Int
    entity::Int
    physical::Int
    nodes::Vector{Int}
end

# A data block ($ElementData / $ElementNodeData): values per element id, the number of components and of nodes per element
struct _MshData
    nodal::Bool
    components::Int
    values::Dict{Int, Vector{Float64}}
end

function _read_msh(bytes::Vector{UInt8}, source::AbstractString; cad_data::Bool = true)
    r = _Lines(IOBuffer(bytes), 0, String(source))
    version = 0
    names = Dict{Tuple{Int, Int}, String}()             # (dim, physical tag) => name
    entity_physicals = Dict{Tuple{Int, Int}, Vector{Int}}()   # (dim, entity tag) => physical tags (4.1)
    nodes = Dict{Int, SVector{3, Float64}}()
    elements = _MshElement[]
    data = Dict{String, _MshData}()
    while !eof(r.io)
        s = strip(readline(r.io)); r.line += 1
        isempty(s) && continue
        startswith(s, '$') || _fail(r, "expected a section (\$Name), got $(repr(String(s)))")
        section = s[2:end]
        if section == "MeshFormat"
            p = split(_next(r))
            length(p) >= 3 || _fail(r, "the \$MeshFormat line needs the version, the file type and the data size")
            p[2] == "0" || _fail(r, "binary MSH files are not read: export ASCII (gmsh: `-format msh41` or `msh22` " *
                                    "without `-bin`, or Mesh.Binary = 0)")
            version = p[1] in ("2", "2.0", "2.1", "2.2") ? 2 : p[1] == "4.1" ? 4 :
                      _fail(r, "MSH version $(p[1]) is not read: export version 2.2 or 4.1 (gmsh: `-format msh22` or `msh41`)")
            _expect_end(r, "MeshFormat")
        elseif version == 0
            _fail(r, "the file does not start with \$MeshFormat")
        elseif section == "PhysicalNames"
            for _ in 1:only(_ints(r, _next(r)))
                s = _next(r)
                m = match(r"^(\d+)\s+(-?\d+)\s+\"(.*)\"$", s)
                m === nothing && _fail(r, "expected `dimension tag \"name\"`, got $(repr(String(s)))")
                names[(parse(Int, m[1]), parse(Int, m[2]))] = m[3]
            end
            _expect_end(r, "PhysicalNames")
        elseif section == "Entities" && version == 4
            counts = _ints(r, _next(r))
            length(counts) == 4 || _fail(r, "expected the numbers of points, curves, surfaces and volumes")
            for (dim, n) in enumerate(counts), _ in 1:n
                t = split(_next(r))
                tag = parse(Int, t[1])
                k = dim == 1 ? 5 : 8                    # (a point: tag x y z; others: tag and a bounding box)
                length(t) >= k || _fail(r, "entity line too short")
                np = parse(Int, t[k])
                length(t) >= k + np || _fail(r, "entity line too short")
                entity_physicals[(dim - 1, tag)] = [abs(parse(Int, t[k + j])) for j in 1:np]
            end
            _expect_end(r, "Entities")
        elseif section == "Nodes"
            if version == 2
                for _ in 1:only(_ints(r, _next(r)))
                    t = split(_next(r))
                    length(t) >= 4 || _fail(r, "a node needs its number and three coordinates")
                    x = _floats(r, t[2:4])
                    nodes[parse(Int, t[1])] = SVector{3, Float64}(x[1], x[2], x[3])
                end
            else
                h = _ints(r, _next(r))
                length(h) == 4 || _fail(r, "expected `numEntityBlocks numNodes minNodeTag maxNodeTag`")
                for _ in 1:h[1]
                    b = _ints(r, _next(r))
                    length(b) == 4 || _fail(r, "expected `entityDim entityTag parametric numNodesInBlock`")
                    ids = [only(_ints(r, _next(r))) for _ in 1:b[4]]
                    for id in ids
                        x = _floats(r, split(_next(r)))
                        length(x) >= 3 || _fail(r, "a node needs three coordinates")
                        nodes[id] = SVector{3, Float64}(x[1], x[2], x[3])
                    end
                end
            end
            _expect_end(r, "Nodes")
        elseif section == "Elements"
            if version == 2
                for _ in 1:only(_ints(r, _next(r)))
                    v = _ints(r, _next(r))
                    (length(v) >= 3 && length(v) >= 3 + v[3]) || _fail(r, "element line too short")
                    nt = v[3]
                    push!(elements, _MshElement(v[1], v[2], nt >= 2 ? v[5] : 0, nt >= 1 ? v[4] : 0, v[4 + nt:end]))
                end
            else
                h = _ints(r, _next(r))
                length(h) == 4 || _fail(r, "expected `numEntityBlocks numElements minElementTag maxElementTag`")
                for _ in 1:h[1]
                    b = _ints(r, _next(r))
                    length(b) == 4 || _fail(r, "expected `entityDim entityTag elementType numElementsInBlock`")
                    phys = get(entity_physicals, (b[1], b[2]), Int[])
                    length(phys) > 1 && _surface_error(source, "the entity $(b[2]) of dimension $(b[1]) belongs to the " *
                        "physical groups $(join(phys, ", ")): every element must be in one group (one patch)")
                    p = isempty(phys) ? 0 : phys[1]
                    for _ in 1:b[4]
                        v = _ints(r, _next(r))
                        push!(elements, _MshElement(v[1], b[3], b[2], p, v[2:end]))
                    end
                end
            end
            _expect_end(r, "Elements")
        elseif section in ("ElementData", "ElementNodeData")
            nodal = section == "ElementNodeData"
            strs = [strip(_next(r), '"') for _ in 1:only(_ints(r, _next(r)))]
            for _ in 1:only(_ints(r, _next(r))); _next(r); end              # (real tags: the time)
            its = [only(_ints(r, _next(r))) for _ in 1:only(_ints(r, _next(r)))]
            length(its) >= 3 || _fail(r, "a data block needs the integer tags time step, components and count")
            name, nc, n = isempty(strs) ? "" : strs[1], its[2], its[3]
            values = Dict{Int, Vector{Float64}}()
            for _ in 1:n
                t = split(_next(r))
                id = parse(Int, t[1])
                vals = _floats(r, t[(nodal ? 3 : 2):end])
                k = nodal ? parse(Int, t[2]) * nc : nc
                length(vals) == k || _fail(r, "$(repr(name)): expected $k values for element $id, got $(length(vals))")
                values[id] = vals
            end
            data[name] = _MshData(nodal, nc, values)
            _expect_end(r, section)
        else                                                                 # (other sections are skipped)
            while true
                s = _next(r)
                s == "\$End$section" && break
            end
        end
    end
    version == 0 && _surface_error(source, "no \$MeshFormat section")
    isempty(elements) && _surface_error(source, "the file has no elements")
    fmt = version == 2 ? "MSH 2.2" : "MSH 4.1"
    return _msh_surface(elements, nodes, names, cad_data ? data : Dict{String, _MshData}(), fmt, source)
end

function _type_counts(els)
    c = Dict{Int, Int}()
    foreach(e -> c[e.type] = get(c, e.type, 0) + 1, els)
    return join(("$n $(_msh_type_name(t))(s)" for (t, n) in sort!(collect(c))), ", ")
end

# The surface elements of an MSH file: triangles in 3-D, or 2-node lines in the plane z = 0 (2-D)
function _msh_surface(elements, nodes, names, data, fmt, source)
    dims = [_msh_type_dim(e.type) for e in elements]
    any(<(0), dims) && _surface_error(source, "unknown element type(s): $(_type_counts(elements[dims .< 0]))")
    lines = elements[dims .== 1]
    planar = !isempty(lines) && all(x -> x[3] == 0, values(nodes))
    D = planar ? 2 : any(==(2), dims) ? 3 : 0
    if D == 0
        isempty(lines) || _surface_error(source, "the file has lines but no triangles, and not all nodes lie in the " *
                                                 "plane z = 0 (a 2-D mesh is a closed polyline in that plane)")
        any(==(3), dims) && _surface_error(source, "the file holds only volume elements ($(_type_counts(elements))): " *
            "export the boundary surface (triangles in 3-D, lines in 2-D) with a physical group per patch")
        _surface_error(source, "the file has no surface elements")
    end
    kept = elements[dims .== D - 1]
    supported = D == 3 ? 2 : 1
    bad = filter(e -> e.type != supported, kept)
    isempty(bad) || _surface_error(source, "unsupported element type(s) $(_type_counts(bad)): a $(D)-D surface is made of " *
        "$(_msh_type_name(supported))s only (gmsh: Mesh.ElementOrder = 1, Mesh.RecombineAll = 0)")

    # patches: the physical groups, or the geometric entities if no element is in a physical group
    phys = [e.physical for e in kept]
    by_entity = all(iszero, phys)
    if !by_entity && any(iszero, phys)
        _surface_error(source, "$(count(iszero, phys)) of $(length(kept)) $(_msh_type_name(supported))s are in no " *
                               "physical group: put every boundary element in one (one group per patch)")
    end
    keys_ = by_entity ? [e.entity for e in kept] : phys
    ids = sort!(unique(keys_))
    index = Dict(id => Int32(k) for (k, id) in enumerate(ids))
    patch_names = by_entity ? fill("", length(ids)) : [get(names, (D - 1, id), "") for id in ids]

    # nodes renumbered in the order of first use
    vindex = Dict{Int, Int32}()
    vertices = SVector{D, Float64}[]
    elems = Vector{NTuple{D, Int32}}(undef, length(kept))
    for (k, e) in enumerate(kept)
        elems[k] = ntuple(Val(D)) do c
            n = e.nodes[c]
            get!(vindex, n) do
                haskey(nodes, n) || _surface_error(source, "element $(e.id) uses the node $n, which is not in \$Nodes")
                push!(vertices, SVector{D, Float64}(ntuple(i -> nodes[n][i], Val(D))))
                Int32(length(vertices))
            end
        end
    end
    normals, curvatures = _msh_cad_data(data, kept, elems, length(vertices), Val(D), source)
    return SurfaceMesh{D}(vertices, elems, Int32[index[k] for k in keys_], patch_names, normals, curvatures, fmt, String(source))
end

# Per-vertex CAD data from the optional blocks `cad_normal` (corner normals, $ElementNodeData, 3 components) and
# `cad_principal_curvatures` (2-D: κ; 3-D: κ₁ κ₂ d₁ d₂, 8 components; per element ($ElementData) or per corner
# ($ElementNodeData)). A vertex gets the mean over the elements (corners) around it; the normal is normalised.
function _msh_cad_data(data, kept, elems, nv, ::Val{D}, source) where {D}
    normals = nothing
    if haskey(data, "cad_normal")
        blk = data["cad_normal"]
        (blk.nodal && blk.components == 3) ||
            _surface_error(source, "\"cad_normal\" must be an \$ElementNodeData block with 3 components per node")
        acc = zeros(SVector{D, Float64}, nv)
        for (k, e) in enumerate(kept)
            v = get(blk.values, e.id, nothing)
            v === nothing && _surface_error(source, "\"cad_normal\" has no values for element $(e.id)")
            length(v) == 3D || _surface_error(source, "\"cad_normal\": element $(e.id) needs $D corner normals")
            for c in 1:D
                n = SVector{D, Float64}(ntuple(i -> v[3(c - 1) + i], Val(D)))
                l = norm(n)
                (isfinite(l) && l > 0) || _surface_error(source, "\"cad_normal\": element $(e.id) has a zero or non-finite normal")
                acc[elems[k][c]] += n / l
            end
        end
        normals = [norm(a) > 0 ? a / norm(a) : a for a in acc]
        any(a -> !(norm(a) > 0), normals) && _surface_error(source, "\"cad_normal\": the corner normals at a vertex cancel out")
    end
    curvatures = nothing
    if haskey(data, "cad_principal_curvatures")
        blk = data["cad_principal_curvatures"]
        want = D == 2 ? 1 : 8
        blk.components == want || _surface_error(source, "\"cad_principal_curvatures\" has $(blk.components) components " *
            "per value; a $(D)-D mesh needs $want (" * (D == 2 ? "the curvature κ" : "κ₁ κ₂ and the principal directions d₁ d₂") *
            "). Read the mesh with `cad_data = false` to ignore the CAD blocks")
        sample(v) = D == 2 ? v[1] : (d1 = SVector(v[3], v[4], v[5]); d2 = SVector(v[6], v[7], v[8]);
                                     SMatrix{3, 3, Float64, 9}(v[1] * d1 * d1' + v[2] * d2 * d2'))
        S = D == 2 ? Float64 : SMatrix{3, 3, Float64, 9}
        acc, cnt = zeros(S, nv), zeros(Int, nv)
        for (k, e) in enumerate(kept)
            v = get(blk.values, e.id, nothing)
            v === nothing && _surface_error(source, "\"cad_principal_curvatures\" has no values for element $(e.id)")
            for c in 1:D
                w = blk.nodal ? (length(v) == D * want ? v[want * (c - 1) + 1:want * c] :
                                 _surface_error(source, "\"cad_principal_curvatures\": element $(e.id) needs $D corners")) : v
                acc[elems[k][c]] += sample(w); cnt[elems[k][c]] += 1
            end
        end
        curvatures = acc ./ cnt
        D == 3 && (curvatures = [(c + c') / 2 for c in curvatures])     # (the sum of rank-one terms is symmetric up to round-off)
    end
    return normals, curvatures
end

# --- STL ---------------------------------------------------------------------------------------------------------------
_is_binary_stl(b) = length(b) >= 84 && length(b) == 84 + 50 * Int(ltoh(reinterpret(UInt32, b[81:84])[1]))

function _read_stl_binary(bytes::Vector{UInt8}, source; weld)
    n = Int(ltoh(reinterpret(UInt32, bytes[81:84])[1]))
    n > 0 || _surface_error(source, "the binary STL file has no triangles")
    corners = Vector{SVector{3, Float64}}(undef, 3n)
    for f in 1:n, c in 1:3
        o = 84 + 50(f - 1) + 12 + 12(c - 1)                   # (12 bytes of facet normal first, ignored)
        x = ltoh.(reinterpret(Float32, bytes[o + 1:o + 12]))
        corners[3(f - 1) + c] = SVector{3, Float64}(x[1], x[2], x[3])
    end
    return _stl_mesh(corners, ones(Int32, n), [""], "binary STL", source, weld)
end

function _read_stl_ascii(bytes::Vector{UInt8}, source; weld)
    corners = SVector{3, Float64}[]
    patches = Int32[]
    names = String[]
    inside, nloop = false, 0
    for (ln, raw) in enumerate(eachline(IOBuffer(bytes)))
        s = strip(raw)
        isempty(s) && continue
        word, rest = let p = split(s; limit = 2); lowercase(p[1]), length(p) > 1 ? strip(p[2]) : "" end
        fail(msg) = _surface_error(source, "line $ln: $msg")
        if word == "solid"
            inside && fail("`solid` inside a solid (missing `endsolid`)")
            inside = true
            push!(names, String(rest))
        elseif word == "endsolid"
            inside || fail("`endsolid` without `solid`")
            inside = false
        elseif word == "vertex"
            inside || fail("`vertex` outside a solid")
            t = split(rest)
            length(t) == 3 || fail("a vertex needs three coordinates")
            x = map(t) do c
                v = tryparse(Float64, c)
                v === nothing && fail("expected a number, got $(repr(String(c)))")
                v
            end
            push!(corners, SVector{3, Float64}(x...))
            nloop += 1
        elseif word == "endloop"
            nloop == 3 || fail("a facet has $nloop vertices; STL facets are triangles")
            push!(patches, Int32(length(names)))
            nloop = 0
        elseif word in ("facet", "outer", "endfacet")
        else
            fail("unexpected $(repr(String(word)))")
        end
    end
    inside && _surface_error(source, "missing `endsolid`")
    isempty(patches) && _surface_error(source, "the STL file has no facets")
    length(corners) == 3length(patches) || _surface_error(source, "a facet is not closed by `endloop`")
    return _stl_mesh(corners, patches, names, "ASCII STL", source, weld)
end

# Welds the facet corners: a corner within `weld` × the diagonal of the bounding box of an earlier vertex is that vertex
# (the first one found, in the order of the file)
function _stl_mesh(corners, patches, names, fmt, source, weld)
    all(c -> all(isfinite, c), corners) || _surface_error(source, "non-finite vertex coordinates")
    lo = reduce((a, b) -> min.(a, b), corners)
    hi = reduce((a, b) -> max.(a, b), corners)
    tol = weld * norm(hi - lo)
    vertices = SVector{3, Float64}[]
    index = Vector{Int32}(undef, length(corners))
    if tol > 0
        cell = Dict{NTuple{3, Int}, Vector{Int32}}()
        key(x) = ntuple(i -> floor(Int, (x[i] - lo[i]) / tol), 3)
        for (k, x) in enumerate(corners)
            c = key(x)
            found = Int32(0)
            for dx in -1:1, dy in -1:1, dz in -1:1
                for v in get(cell, (c[1] + dx, c[2] + dy, c[3] + dz), Int32[])
                    norm(vertices[v] - x) <= tol && (found == 0 || v < found) && (found = v)
                end
            end
            if found == 0
                push!(vertices, x)
                found = Int32(length(vertices))
                push!(get!(cell, c, Int32[]), found)
            end
            index[k] = found
        end
    else
        exact = Dict{SVector{3, Float64}, Int32}()
        for (k, x) in enumerate(corners)
            index[k] = get!(exact, x) do
                push!(vertices, x)
                Int32(length(vertices))
            end
        end
    end
    elems = [(index[3f - 2], index[3f - 1], index[3f]) for f in 1:length(patches)]
    return SurfaceMesh{3}(vertices, elems, patches, names, nothing, nothing, fmt, String(source))
end
