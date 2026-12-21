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
vertex from the CAD blocks of an MSH file, or `nothing` for absent blocks), `corner_normals` and
`corner_curvatures` (flat vectors or `nothing`; corner `c` of element `e` is at `D * (e - 1) + c`), `format` and
`source` (for messages).
"""
struct SurfaceMesh{D}
    vertices::Vector{SVector{D, Float64}}
    elements::Vector{NTuple{D, Int32}}
    patches::Vector{Int32}
    patch_names::Vector{String}
    normals::Union{Nothing, Vector{SVector{D, Float64}}}
    curvatures::Union{Nothing, Vector{Float64}, Vector{SMatrix{3, 3, Float64, 9}},
                      Vector{Union{Nothing, SMatrix{3, 3, Float64, 9}}}}
    corner_normals::Union{Nothing, Vector{SVector{D, Float64}}}
    corner_curvatures::Union{Nothing, Vector{Float64}, Vector{SMatrix{3, 3, Float64, 9}}}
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

function _surface_weld(weld, source)
    w = Float64(weld)
    (isfinite(w) && weld >= 0 && (w > 0 || iszero(weld))) ||
        _surface_error(source, "weld tolerance $weld is out of range; expected a nonnegative finite Float64")
    return iszero(w) ? 0.0 : w
end

# --- Format detection ----------------------------------------------------------------------------------------------
function _read_surface_bytes(bytes::Vector{UInt8}, source::AbstractString; weld::Real = 1e-6, cad_data::Bool = true)
    weld = _surface_weld(weld, source)
    _is_binary_stl(bytes) && return _read_stl_binary(bytes, source; weld)
    i = findfirst(b -> !(b in (0x20, 0x09, 0x0a, 0x0d)), bytes)
    i === nothing && _surface_error(source, "line 1: the file is empty")
    if bytes[i] == UInt8('$')
        return _read_msh(bytes, source; cad_data)
    elseif length(bytes) - i >= 4 && all(k -> (bytes[i + k - 1] | 0x20) == codeunit("solid", k), 1:5)
        return _read_stl_ascii(bytes, source; weld)
    end
    _surface_error(source, "line 1: not a Gmsh MSH file (it would start with \$MeshFormat) nor an STL file (ASCII starting with " *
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
        isvalid(s) || _fail(r, "invalid UTF-8")
        isempty(s) || return s
    end
    _surface_error(r.source, "unexpected end of the file after line $(r.line)")
end
_fail(r::_Lines, msg) = _surface_error(r.source, "line $(r.line): $msg")
function _int(r::_Lines, token)
    value = tryparse(Int, token)
    value === nothing && _fail(r, "expected an integer, got $(repr(String(token)))")
    return value
end

function _ints(r::_Lines, n::Int, description)
    tokens = split(_next(r))
    length(tokens) == n || _fail(r, "expected $description ($n integers)")
    return [_int(r, t) for t in tokens]
end

_scalar(r::_Lines, description) = only(_ints(r, 1, description))

function _floats(r::_Lines, tokens)
    return map(tokens) do t
        value = tryparse(Float64, t)
        value !== nothing && isfinite(value) || _fail(r, "expected a finite number, got $(repr(String(t)))")
        value
    end
end

# Each record takes at least one byte, and a 4.1 node needs separate tag and coordinate records.
function _count(r::_Lines, n, description; records_per_item = 1)
    0 <= n <= bytesavailable(r.io) ÷ records_per_item ||
        _fail(r, "$description ($n) is negative or exceeds the remaining input")
    return n
end

function _msh_header(r, kind; records_per_item = 1)
    blocks, total, lo, hi = _ints(r, 4, "block count, $kind count, minimum tag and maximum tag")
    _count(r, blocks, "$kind block count")
    _count(r, total, "$kind count"; records_per_item)
    (total == 0 ? lo == hi == 0 : 0 < lo <= hi && total - 1 <= hi - lo) ||
        _fail(r, "invalid $kind tag range $lo:$hi for $total records")
    return blocks, total, lo, hi
end

function _record_id(r, seen, id, kind; lo = 1, hi = typemax(Int))
    lo <= id <= hi || _fail(r, "$kind tag $id is outside $lo:$hi")
    id in seen && _fail(r, "repeated $kind tag $id")
    push!(seen, id)
    return id
end

function _check_total(r, seen, total, lo, hi, kind)
    length(seen) == total || _fail(r, "$kind block totals do not match the declared count $total")
    isempty(seen) || extrema(seen) == (lo, hi) || _fail(r, "$kind tags do not match the declared range $lo:$hi")
end

function _expect_end(r::_Lines, name)
    s = _next(r)
    s == "\$End$name" || _fail(r, "expected \$End$name, got $(repr(String(s)))")
end

# Gmsh element types: (dimension, node count, name)
const _MSH_TYPES = Dict{Int, Tuple{Int, Int, String}}(
    1 => (1, 2, "2-node line"), 2 => (2, 3, "3-node triangle"), 3 => (2, 4, "4-node quadrangle"), 4 => (3, 4, "4-node tetrahedron"),
    5 => (3, 8, "8-node hexahedron"), 6 => (3, 6, "6-node prism"), 7 => (3, 5, "5-node pyramid"), 8 => (1, 3, "3-node line"),
    9 => (2, 6, "6-node triangle"), 10 => (2, 9, "9-node quadrangle"), 11 => (3, 10, "10-node tetrahedron"),
    12 => (3, 27, "27-node hexahedron"), 13 => (3, 18, "18-node prism"), 14 => (3, 14, "14-node pyramid"), 15 => (0, 1, "1-node point"),
    16 => (2, 8, "8-node quadrangle"), 17 => (3, 20, "20-node hexahedron"), 18 => (3, 15, "15-node prism"),
    19 => (3, 13, "13-node pyramid"), 20 => (2, 9, "9-node triangle"), 21 => (2, 10, "10-node triangle"),
    22 => (2, 12, "12-node triangle"), 23 => (2, 15, "15-node triangle"), 24 => (2, 15, "15-node triangle"),
    25 => (2, 21, "21-node triangle"), 26 => (1, 4, "4-node line"), 27 => (1, 5, "5-node line"), 28 => (1, 6, "6-node line"),
    29 => (3, 20, "20-node tetrahedron"), 30 => (3, 35, "35-node tetrahedron"), 31 => (3, 56, "56-node tetrahedron"),
    92 => (3, 64, "64-node hexahedron"), 93 => (3, 125, "125-node hexahedron"))
_msh_type_name(t) = haskey(_MSH_TYPES, t) ? _MSH_TYPES[t][3] : "type $t"
_msh_type_dim(t) = haskey(_MSH_TYPES, t) ? _MSH_TYPES[t][1] : -1

# One element as read: its id, type, geometric entity, physical group (0: none) and nodes
struct _MshElement
    id::Int
    type::Int
    entity::Int
    physical::Int
    nodes::Vector{Int}
    line::Int
end

# A data block ($ElementData / $ElementNodeData): values per element id, the number of components and of nodes per element
struct _MshData
    nodal::Bool
    components::Int
    values::Dict{Int, Vector{Float64}}
    line::Int
end

function _read_msh(bytes::Vector{UInt8}, source::AbstractString; cad_data::Bool = true)
    r = _Lines(IOBuffer(bytes), 0, String(source))
    _next(r) == "\$MeshFormat" || _fail(r, "the file does not start with \$MeshFormat")
    format = split(_next(r))
    length(format) == 3 || _fail(r, "expected the version, file type and data size")
    format[2] == "0" || _fail(r, "binary MSH files are not read: export ASCII (gmsh: `-format msh41` or `msh22` " *
                                "without `-bin`, or Mesh.Binary = 0)")
    format[1] in ("2.2", "4.1") ||
        _fail(r, "MSH version $(format[1]) is not read: export version 2.2 or 4.1 (gmsh: `-format msh22` or `msh41`)")
    format[3] == "8" || _fail(r, "expected MSH data size 8")
    v4 = format[1] == "4.1"
    _expect_end(r, "MeshFormat")
    names = Dict{Tuple{Int, Int}, String}()
    entity_physicals = Dict{Tuple{Int, Int}, Vector{Int}}()
    entity_refs = Tuple{Int, Int, Int}[] # dimension, tag and block-header line
    nodes = Dict{Int, SVector{3, Float64}}()
    elements = _MshElement[]
    data = Dict{String, _MshData}()
    seen = Set{String}(["MeshFormat"])
    while !eof(r.io)
        r.line += 1
        s = strip(readline(r.io))
        isempty(s) && continue
        isvalid(s) && occursin(r"^\$[A-Za-z][A-Za-z0-9_]*$", s) && !startswith(s, "\$End") ||
            _fail(r, "expected a section (\$Name), got $(repr(String(s)))")
        section = s[2:end]
        if section in ("MeshFormat", "PhysicalNames", "Entities", "Nodes", "Elements")
            section in seen && _fail(r, "repeated \$$section section")
            push!(seen, section)
        end
        if section == "PhysicalNames"
            for _ in 1:_count(r, _scalar(r, "physical name count"), "physical name count")
                s = _next(r)
                m = match(r"^(\d+)\s+(\d+)\s+\"(.*)\"$", s)
                m === nothing && _fail(r, "expected `dimension tag \"name\"`, got $(repr(String(s)))")
                dim, tag = _int(r, m[1]), _int(r, m[2])
                0 <= dim <= 3 && tag > 0 || _fail(r, "invalid physical dimension or tag")
                haskey(names, (dim, tag)) && _fail(r, "repeated physical tag $tag in dimension $dim")
                names[(dim, tag)] = m[3]
            end
        elseif section == "Entities" && v4
            _read_msh_entities!(r, entity_physicals)
        elseif section == "Nodes"
            _read_msh_nodes!(r, nodes, v4, entity_refs)
        elseif section == "Elements"
            _read_msh_elements!(r, elements, v4, entity_refs)
        elseif section in ("ElementData", "ElementNodeData") && cad_data
            _read_msh_data!(r, data, section == "ElementNodeData")
        else
            while _next(r) != "\$End$section"
                # Ignore optional sections we do not use.
            end
            continue
        end
        _expect_end(r, section)
    end
    isempty(elements) && _fail(r, "the file has no elements")
    if v4 && "Entities" in seen
        for (dim, tag, line) in entity_refs
            haskey(entity_physicals, (dim, tag)) ||
                _surface_error(source, "line $line: block references entity $tag of dimension $dim, which is not in \$Entities")
        end
    end
    for e in elements, n in e.nodes
        haskey(nodes, n) || _surface_error(source, "line $(e.line): element $(e.id) uses the node $n, which is not in \$Nodes")
    end
    cad_blocks = ("cad_normal", "cad_principal_curvatures")
    if any(name -> haskey(data, name), cad_blocks)
        element_ids = Set(e.id for e in elements)
        for name in cad_blocks
            haskey(data, name) || continue
            block = data[name]
            for id in keys(block.values)
                id in element_ids || _surface_error(source,
                    "line $(block.line): $(repr(name)) references element $id, which is not in \$Elements")
            end
        end
    end
    return _msh_surface(elements, nodes, names, entity_physicals, data, "MSH $(format[1])", source)
end

function _read_msh_entities!(r, entity_physicals)
    counts = _ints(r, 4, "the numbers of points, curves, surfaces and volumes")
    for (dim, n) in enumerate(counts), _ in 1:_count(r, n, "entity count")
        t = split(_next(r))
        k = dim == 1 ? 5 : 8 # tag, point or bounding box, physical tag count
        length(t) >= k || _fail(r, "entity line too short")
        tag = _int(r, t[1])
        tag > 0 || _fail(r, "entity tag must be positive")
        key = (dim - 1, tag)
        haskey(entity_physicals, key) && _fail(r, "repeated entity tag $tag in dimension $(dim - 1)")
        _floats(r, t[2:k-1])
        np = _int(r, t[k])
        0 <= np <= length(t) - k || _fail(r, "invalid physical tag count for entity $tag")
        phys = [_int(r, t[k + j]) for j in 1:np]
        all(>(0), phys) || _fail(r, "physical tags must be positive")
        rest = length(t) - k - np
        if dim == 1
            rest == 0 || _fail(r, "extra fields for point entity $tag")
        else
            rest >= 1 && _int(r, t[k+np+1]) == rest - 1 || _fail(r, "invalid bounding entity count for entity $tag")
            for j in k+np+2:length(t)
                bound = _int(r, t[j])
                bound != 0 || _fail(r, "bounding entity tags must be nonzero")
                # The table lists dimensions in ascending order. The sign gives the orientation.
                bound != typemin(Int) && haskey(entity_physicals, (dim - 2, abs(bound))) ||
                    _fail(r, "entity $tag references bounding entity $bound of dimension $(dim - 2), which is not in \$Entities")
            end
        end
        entity_physicals[key] = phys
    end
end

function _read_msh_nodes!(r, nodes, v4, entity_refs)
    seen = Set{Int}()
    if !v4
        for _ in 1:_count(r, _scalar(r, "node count"), "node count")
            t = split(_next(r))
            length(t) == 4 || _fail(r, "a node needs its tag and three coordinates")
            id = _record_id(r, seen, _int(r, t[1]), "node")
            nodes[id] = SVector{3, Float64}(_floats(r, t[2:end]))
        end
        return
    end
    blocks, total, lo, hi = _msh_header(r, "node"; records_per_item = 2)
    for _ in 1:blocks
        dim, entity, parametric, n = _ints(r, 4, "entity dimension, entity tag, parametric flag and node count")
        0 <= dim <= 3 && entity > 0 && parametric in (0, 1) || _fail(r, "invalid node block header")
        push!(entity_refs, (dim, entity, r.line))
        _count(r, n, "node block count"; records_per_item = 2)
        n <= total - length(seen) || _fail(r, "node block exceeds the declared total $total")
        ids = Int[]
        for _ in 1:n
            push!(ids, _record_id(r, seen, _scalar(r, "node tag"), "node"; lo, hi))
        end
        for id in ids
            tokens = split(_next(r))
            length(tokens) == 3 + parametric * dim || _fail(r, "wrong coordinate arity for node $id")
            x = _floats(r, tokens)
            nodes[id] = SVector{3, Float64}(x[1], x[2], x[3])
        end
    end
    _check_total(r, seen, total, lo, hi, "node")
end

function _element_nodes(r, id, type, tokens)
    info = get(_MSH_TYPES, type, nothing)
    info === nothing && _fail(r, "unknown element type $type")
    length(tokens) == info[2] || _fail(r, "element $id ($(_msh_type_name(type))) needs $(info[2]) node tags, got $(length(tokens))")
    nodes = [_int(r, t) for t in tokens]
    all(>(0), nodes) || _fail(r, "element $id has nonpositive node tags")
    allunique(nodes) || _fail(r, "element $id repeats a node tag")
    return nodes
end

function _read_msh_elements!(r, elements, v4, entity_refs)
    seen = Set{Int}()
    if !v4
        for _ in 1:_count(r, _scalar(r, "element count"), "element count")
            tokens = split(_next(r))
            length(tokens) >= 3 || _fail(r, "element line too short")
            id = _record_id(r, seen, _int(r, tokens[1]), "element")
            type, nt = _int(r, tokens[2]), _int(r, tokens[3])
            0 <= nt <= length(tokens) - 3 || _fail(r, "invalid tag count for element $id")
            tags = [_int(r, tokens[j]) for j in 4:3+nt]
            physical = nt >= 1 ? tags[1] : 0
            entity = nt >= 2 ? tags[2] : 0
            physical >= 0 && entity >= 0 || _fail(r, "negative physical or entity tag for element $id")
            nodes = _element_nodes(r, id, type, view(tokens, 4+nt:length(tokens)))
            push!(elements, _MshElement(id, type, entity, physical, nodes, r.line))
        end
        return
    end
    blocks, total, lo, hi = _msh_header(r, "element")
    for _ in 1:blocks
        dim, entity, type, n = _ints(r, 4, "entity dimension, entity tag, element type and element count")
        0 <= dim <= 3 && entity > 0 && dim == _msh_type_dim(type) || _fail(r, "invalid entity dimension, tag or element type in block")
        push!(entity_refs, (dim, entity, r.line))
        _count(r, n, "element block count")
        n <= total - length(seen) || _fail(r, "element block exceeds the declared total $total")
        for _ in 1:n
            tokens = split(_next(r))
            id = _record_id(r, seen, _int(r, tokens[1]), "element"; lo, hi)
            nodes = _element_nodes(r, id, type, view(tokens, 2:length(tokens)))
            push!(elements, _MshElement(id, type, entity, 0, nodes, r.line))
        end
    end
    _check_total(r, seen, total, lo, hi, "element")
end

function _read_msh_data!(r, data, nodal)
    line = r.line
    name = ""
    for k in 1:_count(r, _scalar(r, "string tag count"), "string tag count")
        text = _next(r)
        k == 1 && (name = String(strip(text, '"')))
    end
    for _ in 1:_count(r, _scalar(r, "real tag count"), "real tag count")
        tokens = split(_next(r))
        length(tokens) == 1 || _fail(r, "expected one real tag")
        _floats(r, tokens)
    end
    ni = _count(r, _scalar(r, "integer tag count"), "integer tag count")
    ni >= 3 || _fail(r, "a data block needs the integer tags time step, components and count")
    _scalar(r, "time step")
    nc = _scalar(r, "component count")
    nc > 0 || _fail(r, "component count must be positive")
    n = _count(r, _scalar(r, "data record count"), "data record count")
    for _ in 4:ni
        _scalar(r, "integer tag")
    end
    values = Dict{Int, Vector{Float64}}()
    firstvalue = nodal ? 3 : 2
    for _ in 1:n
        tokens = split(_next(r))
        length(tokens) >= firstvalue || _fail(r, "$(repr(name)): incomplete data record")
        id = _int(r, tokens[1])
        id > 0 || _fail(r, "$(repr(name)): element tag must be positive")
        haskey(values, id) && _fail(r, "$(repr(name)): repeated data for element $id")
        corners = nodal ? _int(r, tokens[2]) : 1
        nv = length(tokens) - firstvalue + 1
        # Compare by division before multiplying untrusted counts.
        corners > 0 && nv % nc == 0 && nv ÷ nc == corners ||
            _fail(r, "$(repr(name)): wrong data arity for element $id")
        values[id] = _floats(r, view(tokens, firstvalue:length(tokens)))
    end
    data[name] = _MshData(nodal, nc, values, line)
end

function _type_counts(els)
    c = Dict{Int, Int}()
    foreach(e -> c[e.type] = get(c, e.type, 0) + 1, els)
    return join(("$n $(_msh_type_name(t))(s)" for (t, n) in sort!(collect(c))), ", ")
end

# The surface elements of an MSH file: triangles in 3-D, or 2-node lines in the plane z = 0 (2-D)
function _msh_surface(elements, nodes, names, entity_physicals, data, fmt, source)
    dims = [_msh_type_dim(e.type) for e in elements]
    lines = elements[dims .== 1]
    planar = !isempty(lines) && all(x -> x[3] == 0, values(nodes))
    D = planar ? 2 : any(==(2), dims) ? 3 : 0
    if D == 0
        source = "$source: line $(first(elements).line)"
        isempty(lines) || _surface_error(source, "the file has lines but no triangles, and not all nodes lie in the " *
                                                 "plane z = 0 (a 2-D mesh is a closed polyline in that plane)")
        any(==(3), dims) && _surface_error(source, "the file holds only volume elements ($(_type_counts(elements))): " *
            "export the boundary surface (triangles in 3-D, lines in 2-D) with a physical group per patch")
        _surface_error(source, "the file has no surface elements")
    end
    kept = elements[dims .== D - 1]
    supported = D == 3 ? 2 : 1
    bad = filter(e -> e.type != supported, kept)
    isempty(bad) || _surface_error(source, "line $(first(bad).line): unsupported element type(s) $(_type_counts(bad)): a $(D)-D surface is made of " *
        "$(_msh_type_name(supported))s only (gmsh: Mesh.ElementOrder = 1, Mesh.RecombineAll = 0)")

    # patches: the physical groups, or the geometric entities if no element is in a physical group
    phys = map(kept) do e
        groups = get(entity_physicals, (D - 1, e.entity), nothing)
        groups === nothing && return e.physical
        length(groups) > 1 && _surface_error(source, "line $(e.line): the entity $(e.entity) of dimension $(D - 1) " *
            "belongs to the physical groups $(join(groups, ", ")): every boundary element must be in one group (one patch)")
        return isempty(groups) ? 0 : only(groups)
    end
    by_entity = all(iszero, phys)
    if !by_entity && any(iszero, phys)
        _surface_error(source, "line $(kept[findfirst(iszero, phys)].line): $(count(iszero, phys)) of $(length(kept)) $(_msh_type_name(supported))s are in no " *
                               "physical group: put every boundary element in one (one group per patch)")
    end
    keys_ = by_entity ? [e.entity for e in kept] : phys
    ids = sort!(unique(keys_))
    length(ids) <= typemax(Int32) || _surface_error(source, "line $(first(kept).line): too many patches")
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
                length(vertices) < typemax(Int32) || _surface_error(source, "line $(e.line): too many vertices")
                push!(vertices, SVector{D, Float64}(ntuple(i -> nodes[n][i], Val(D))))
                Int32(length(vertices))
            end
        end
    end
    cad = _msh_cad_data(data, kept, elems, length(vertices), Val(D), source)
    return SurfaceMesh{D}(vertices, elems, Int32[index[k] for k in keys_], patch_names, cad..., fmt, String(source))
end

# Compare each sample directly with the first to avoid accepting a chain of small differences
# across several faces. Preserve the historical rounding of vertex data when samples are identical.
function _record_cad_sample!(first_sample, agrees, identical, counts, vertex, sample)
    if counts[vertex] == 0
        first_sample[vertex] = sample
    elseif agrees[vertex] && sample != first_sample[vertex]
        identical[vertex] = false
        agrees[vertex] = isapprox(sample, first_sample[vertex]; rtol = 1e-10, atol = 0)
    end
    counts[vertex] += 1
    return identical[vertex]
end

# Keep the raw samples in retained element and local corner order.
function _msh_cad_data(data, kept, elems, nv, ::Val{D}, source) where {D}
    normals = corner_normals = nothing
    if haskey(data, "cad_normal")
        blk = data["cad_normal"]
        (blk.nodal && blk.components == 3) ||
            _surface_error(source, "line $(blk.line): \"cad_normal\" must be an \$ElementNodeData block with 3 components per node")
        acc = zeros(SVector{D, Float64}, nv)
        first_sample, agrees, identical, counts = similar(acc), trues(nv), trues(nv), zeros(Int, nv)
        corner_normals = Vector{SVector{D, Float64}}(undef, D * length(kept))
        for (k, e) in enumerate(kept)
            v = get(blk.values, e.id, nothing)
            v === nothing && _surface_error(source, "line $(blk.line): \"cad_normal\" has no values for element $(e.id)")
            length(v) == 3D || _surface_error(source, "line $(blk.line): \"cad_normal\": element $(e.id) needs $D corner normals")
            for c in 1:D
                n = SVector{D, Float64}(ntuple(i -> v[3(c - 1) + i], Val(D)))
                l = norm(n)
                (isfinite(l) && l > 0) || _surface_error(source, "line $(blk.line): \"cad_normal\": element $(e.id) has a zero or non-finite normal")
                unit = n / l
                corner_normals[D * (k - 1) + c] = unit
                vertex = elems[k][c]
                if D == 2 || _record_cad_sample!(first_sample, agrees, identical, counts, vertex, unit)
                    acc[vertex] += unit
                end
            end
        end
        normals = map(eachindex(acc)) do i
            a = acc[i]
            agrees[i] || return zero(a)
            identical[i] || return first_sample[i]
            return norm(a) > 0 ? a / norm(a) : a
        end
        D == 2 && any(iszero, normals) &&
            _surface_error(source, "line $(blk.line): \"cad_normal\": the corner normals at a vertex cancel out")
    end
    curvatures = corner_curvatures = nothing
    if haskey(data, "cad_principal_curvatures")
        blk = data["cad_principal_curvatures"]
        want = D == 2 ? 1 : 8
        blk.components == want || _surface_error(source, "line $(blk.line): \"cad_principal_curvatures\" has $(blk.components) components " *
            "per value; a $(D)-D mesh needs $want (" * (D == 2 ? "the curvature κ" : "κ₁ κ₂ and the principal directions d₁ d₂") *
            "). Read the mesh with `cad_data = false` to ignore the CAD blocks")
        S = D == 2 ? Float64 : SMatrix{3, 3, Float64, 9}
        samples = blk.nodal || D == 3 ? Vector{S}(undef, D * length(kept)) : nothing
        symmetric(h) = D == 2 ? h : h / 2 + h' / 2
        sample(v, i) = D == 2 ? v[i + 1] : (d1 = SVector(v[i + 3], v[i + 4], v[i + 5]);
                                             d2 = SVector(v[i + 6], v[i + 7], v[i + 8]);
                                             v[i + 1] * d1 * d1' + v[i + 2] * d2 * d2')
        acc = zeros(S, nv)
        first_sample, agrees, identical, counts = similar(acc), trues(nv), trues(nv), zeros(Int, nv)
        for (k, e) in enumerate(kept)
            v = get(blk.values, e.id, nothing)
            v === nothing && _surface_error(source, "line $(blk.line): \"cad_principal_curvatures\" has no values for element $(e.id)")
            if blk.nodal && length(v) != D * want
                _surface_error(source, "line $(blk.line): \"cad_principal_curvatures\": element $(e.id) needs $D corners")
            end
            for c in 1:D
                h = sample(v, blk.nodal ? want * (c - 1) : 0)
                samples === nothing || (samples[D * (k - 1) + c] = symmetric(h))
                vertex = elems[k][c]
                if D == 2
                    acc[vertex] += h
                    counts[vertex] += 1
                elseif _record_cad_sample!(first_sample, agrees, identical, counts, vertex, samples[D * (k - 1) + c])
                    acc[vertex] += h
                end
            end
        end
        vertex_values = map(eachindex(acc)) do i
            agrees[i] || return zero(S)
            return identical[i] ? symmetric(acc[i] / counts[i]) : first_sample[i]
        end
        (all(c -> all(isfinite, c), vertex_values) &&
         (samples === nothing || all(c -> all(isfinite, c), samples))) ||
            _surface_error(source, "line $(blk.line): non-finite derived CAD curvature")
        # Core can discard vertex curvature at a crease or where a CAD normal
        # is rejected. Keep each element's samples at its corners when either
        # field disagrees at a shared vertex, even if the curvature is uniform.
        uniform = all(agrees)
        conflicting_normals = D == 3 && normals !== nothing && any(iszero, normals)
        corner_curvatures = blk.nodal || !uniform || conflicting_normals ? samples : nothing
        curvatures = uniform ? vertex_values :
                     Union{Nothing, S}[agrees[i] ? vertex_values[i] : nothing for i in eachindex(vertex_values)]
    end
    return normals, curvatures, corner_normals, corner_curvatures
end

# --- STL ---------------------------------------------------------------------------------------------------------------
_stl_count(bytes) = ltoh(reinterpret(UInt32, bytes[81:84])[1])
_is_binary_stl(bytes) = length(bytes) >= 84 && length(bytes) == 84 + 50 * UInt64(_stl_count(bytes))

function _read_stl_binary(bytes::Vector{UInt8}, source; weld)
    n = Int(_stl_count(bytes))
    n > 0 || _surface_error(source, "the binary STL file has no triangles")
    corners = Vector{SVector{3, Float64}}(undef, 3n)
    for f in 1:n, c in 1:3
        o = 84 + 50(f - 1) + 12 + 12(c - 1)                   # (12 bytes of facet normal first, ignored)
        x = ltoh.(reinterpret(Float32, bytes[o + 1:o + 12]))
        all(isfinite, x) || _surface_error(source, "facet $f, corner $c: non-finite vertex coordinates")
        corners[3(f - 1) + c] = SVector{3, Float64}(x[1], x[2], x[3])
    end
    return _stl_mesh(corners, ones(Int32, n), [""], "binary STL", source, weld)
end

function _read_stl_ascii(bytes::Vector{UInt8}, source; weld)
    corners = SVector{3, Float64}[]
    patches = Int32[]
    names = String[]
    r = _Lines(IOBuffer(bytes), 0, String(source))
    state, nloop = :outside, 0
    for raw in eachline(r.io)
        r.line += 1
        s = strip(raw)
        isempty(s) && continue
        isvalid(s) || _fail(r, "invalid UTF-8")
        parts = split(s; limit = 2)
        word = lowercase(parts[1])
        rest = length(parts) > 1 ? strip(parts[2]) : ""
        if state == :outside && word == "solid"
            length(names) < typemax(Int32) || _fail(r, "too many solids")
            push!(names, String(rest))
            state = :solid
        elseif state == :solid && word == "endsolid"
            isempty(rest) || rest == last(names) || _fail(r, "`endsolid` name does not match the opening solid")
            state = :outside
        elseif state == :solid && word == "facet"
            tokens = split(rest)
            length(tokens) == 4 && lowercase(tokens[1]) == "normal" || _fail(r, "expected `facet normal nx ny nz`")
            _floats(r, view(tokens, 2:4))
            state = :facet
        elseif state == :facet && word == "outer" && lowercase(rest) == "loop"
            state, nloop = :loop, 0
        elseif state == :loop && word == "vertex"
            tokens = split(rest)
            length(tokens) == 3 || _fail(r, "a vertex needs three coordinates")
            nloop < 3 || _fail(r, "a facet has more than three vertices")
            push!(corners, SVector{3, Float64}(_floats(r, tokens)))
            nloop += 1
        elseif state == :loop && word == "endloop" && isempty(rest)
            nloop == 3 || _fail(r, "a facet has $nloop vertices; STL facets are triangles")
            state = :endfacet
        elseif state == :endfacet && word == "endfacet" && isempty(rest)
            push!(patches, Int32(length(names)))
            state = :solid
        elseif state == :outside && word == "vertex"
            _fail(r, "`vertex` outside a solid")
        else
            expected = (outside = "`solid`", solid = "`facet` or `endsolid`", facet = "`outer loop`",
                        loop = "`vertex` or `endloop`", endfacet = "`endfacet`")
            _fail(r, "expected $(expected[state]), got $(repr(String(s)))")
        end
    end
    state == :outside || _fail(r, "unexpected end of the file inside a solid (state $state)")
    isempty(patches) && _fail(r, "the STL file has no facets")
    return _stl_mesh(corners, patches, names, "ASCII STL", source, weld)
end

_canonical_corner(x) = map(v -> iszero(v) ? 0.0 : v, x)

# Welds the facet corners: a corner within `weld` × the diagonal of the bounding box of an earlier vertex is that vertex
# (the first one found, in the order of the file)
function _stl_mesh(corners, patches, names, fmt, source, weld)
    length(corners) <= typemax(Int32) || _surface_error(source, "too many facet corners")
    tol = 0.0
    lo = first(corners)
    if weld > 0
        lo = reduce((a, b) -> min.(a, b), corners)
        hi = reduce((a, b) -> max.(a, b), corners)
        diagonal = hypot((hi - lo)...)
        if diagonal != 0
            tol = weld * diagonal
            # Bound the largest cell index and leave room for its neighbouring cells.
            (isfinite(tol) && tol > 0 && maximum(hi - lo) / tol < Float64(typemax(Int))) ||
                _surface_error(source, "weld tolerance $weld is out of range for this bounding box")
        end
    end
    vertices = SVector{3, Float64}[]
    index = Vector{Int32}(undef, length(corners))
    if tol > 0
        cell = Dict{NTuple{3, Int}, Vector{Int32}}()
        key(x) = ntuple(i -> floor(Int, (x[i] - lo[i]) / tol), 3)
        for (k, corner) in enumerate(corners)
            x = _canonical_corner(corner)
            c = key(x)
            found = Int32(0)
            for dx in -1:1, dy in -1:1, dz in -1:1
                for v in get(cell, (c[1] + dx, c[2] + dy, c[3] + dz), Int32[])
                    hypot((vertices[v] - x)...) <= tol && (found == 0 || v < found) && (found = v)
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
            point = _canonical_corner(x)
            index[k] = get!(exact, point) do
                push!(vertices, point)
                Int32(length(vertices))
            end
        end
    end
    elems = [(index[3f - 2], index[3f - 1], index[3f]) for f in 1:length(patches)]
    return SurfaceMesh{3}(vertices, elems, patches, names, nothing, nothing, nothing, nothing, fmt, String(source))
end
