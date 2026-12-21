# ==============================================================================
# --- Geometry from CAD files: surface files in a configuration ---
# ==============================================================================
# `:Grid_surfaces => Dict("bracket" => SurfaceFile("geometry/bracket.msh"))` names the files of a run;
# `surface_mesh("bracket"; scale, tag_offset)` in `:Grid_shape` turns one into a HyperCloudCore mesh shape;
# `:Grid_bc` may name the patches ("bracket", "bracket/inlet", "bracket/3"), resolved to integer tags when the domain
# is built.
#
# Identity. PDEStudioCore hashes the parameters as the user gives them (no hook resolves a value first), so a path in
# the parameters would identify a run by the path: a changed file would find the old results. A `SurfaceFile` reads the
# file once, when the configuration is made, and is identified by the SHA-256 digest of its bytes (`param_identity`),
# not by the path: the same content anywhere shares a cache entry, a changed byte does not. The run builds its mesh
# from these bytes, the ones the digest names, not from the file again. The reader options (`scale`, `tag_offset`, …)
# are text in the `:Grid_shape` string, which is hashed as text.

include("readers.jl")

export SurfaceFile, surface_mesh, read_surface_mesh

"""
    SurfaceFile(path)

A surface mesh file (Gmsh MSH 2.2 or 4.1 ASCII, STL ASCII or binary) for `:Grid_surfaces`. The file is read when the
`SurfaceFile` is made; a relative `path` is relative to the current directory (`pwd()`; write
`joinpath(@__DIR__, "geometry/bracket.msh")` in a configuration file for a path relative to that file).

In a run's parameters it is identified by the SHA-256 digest of the file's bytes and their count, not by the path:
two configurations with files of the same content have the same hash (and share results and checkpoints), a file
with one changed byte gives another hash. The run builds its mesh from the bytes read here, so the file may change or
move afterwards without changing what the run computes. The `path` and `sha256` properties give the resolved absolute path
and hex digest. The `bytes` property returns a fresh copy of the captured bytes.
"""
struct SurfaceFile
    path::String
    sha256::String
    snapshot::String

    function SurfaceFile(path::AbstractString)
        _require_surface_config("SurfaceFile")
        isfile(path) || throw(ArgumentError("SurfaceFile: no file $(repr(String(path)))"))
        p = realpath(path)
        snapshot = String(read(p))
        return new(p, bytes2hex(SHA.sha256(codeunits(snapshot))), snapshot)
    end
end

Base.getproperty(f::SurfaceFile, name::Symbol) =
    name === :bytes ? Vector{UInt8}(codeunits(getfield(f, :snapshot))) : getfield(f, name)
Base.propertynames(::SurfaceFile, private::Bool = false) =
    private ? (:path, :sha256, :bytes, :snapshot) : (:path, :sha256, :bytes)

Base.show(io::IO, f::SurfaceFile) = print(io, "SurfaceFile(", repr(f.path), "; sha256 = ", first(f.sha256, 12), "…)")

_surface_identity(f::SurfaceFile) = (; sha256 = f.sha256, size = Int64(ncodeunits(f.snapshot)))
Base.:(==)(a::SurfaceFile, b::SurfaceFile) = _surface_identity(a) == _surface_identity(b)
Base.hash(f::SurfaceFile, h::UInt) = hash(_surface_identity(f), h)

if isdefined(PDEStudioCore, :param_identity)
    PDEStudioCore.param_identity(f::SurfaceFile) = _surface_identity(f)
end

"""
    read_surface_mesh(file; weld = 1e-6, cad_data = true) -> SurfaceMesh

Reads a surface mesh file (a path or a [`SurfaceFile`](@ref)), in the units of the file. The format follows from the
content:

- **Gmsh MSH 2.2 or 4.1, ASCII.** In 3-D the 3-node triangles, in 2-D (when the file has lines and every node lies
  in the plane `z = 0`) the 2-node lines; other elements of lower or higher dimension (points, lines in 3-D, area or
  volume elements) are skipped. Every physical group of these elements is one patch, numbered in the order of the
  group tags, with the group's name (`\$PhysicalNames`); without any physical group, every geometric entity is one
  patch. Optional blocks: `"cad_normal"` (`\$ElementNodeData`, one normal per element corner) and
  `"cad_principal_curvatures"` (in 3-D `κ₁ κ₂ d₁ d₂`, 8 components; in 2-D `κ`; as `\$ElementData` per element or
  `\$ElementNodeData` per corner). The reader keeps the corner samples. A 3-D vertex value is usable only when
  its corner samples agree within a relative tolerance of `1e-10`. Curvature is positive where the region is
  convex. In 3-D it is stored as the matrix `κ₁ d₁ d₁' + κ₂ d₂ d₂'`.
  `cad_data = false` ignores the blocks. Refused: binary files, other versions (including 2.0 and 2.1),
  volume-only files, higher-order or quadrangle boundary elements and boundary elements in multiple physical groups.
  When any boundary element has a physical group, all boundary elements must have one.
- **STL, ASCII or binary.** Every `solid name … endsolid` block is one patch named `name` (a binary file is one
  unnamed patch); facet normals are ignored (the corner order gives the orientation). Corners closer than `weld`
  times the diagonal of the bounding box are one vertex (`weld = 0`: only equal coordinates). This global
  tolerance can merge distinct close features.

Call this reader while preparing the configuration or from a script with no active HyperCloud runs. In a run use
[`surface_mesh(name)`](@ref surface_mesh) with a file in `:Grid_surfaces`.

The result (`SurfaceMesh{D}`) has the fields `vertices`, `elements`, `patches` (the patch index of each element),
`patch_names`, `normals` (normalised vertex values), `curvatures` (vertex values), `corner_normals` (unit vectors),
`corner_curvatures`, `format`, and `source`, and prints its patch table. A zero vertex normal or a `nothing` entry in
the vertex curvatures marks disagreement in 3-D. The corner fields are flat vectors in element and local corner
order. A 3-D per-element curvature block also fills `corner_curvatures` when either the normals or the curvatures
disagree at a shared vertex. An absent field of CAD data is `nothing`. The shape constructor checks connectivity
when [`surface_mesh`](@ref) builds the shape.
"""
function read_surface_mesh(file::SurfaceFile; kwargs...)
    _require_surface_config("read_surface_mesh")
    return _read_surface_file(file; kwargs...)
end
_read_surface_file(file::SurfaceFile; kwargs...) = _read_surface_bytes(file.bytes, file.path; kwargs...)
function read_surface_mesh(path::AbstractString; kwargs...)
    _require_surface_config("read_surface_mesh")
    return _read_surface_file(SurfaceFile(path); kwargs...)
end

# --- The surfaces of the run being built ------------------------------------------------------------------------------
# Each run has its own registry. Track returned tag vectors only while building a domain with named BCs.
struct _SurfacePatches
    name::String
    names::Vector{String}
    indices::Vector{Int32}
end

mutable struct _SurfaceScope
    files::Dict{String, SurfaceFile}
    T::Type
    used::Union{Nothing, IdDict{Vector{Int32}, _SurfacePatches}}
    lock::ReentrantLock
end
const _SURFACE_SCOPE = Base.ScopedValues.ScopedValue{Union{Nothing, _SurfaceScope}}(nothing)

# Polyester workers reuse tasks that do not inherit scoped values. Count overlapping runs and standalone
# domain builds so the last one to exit releases the process-wide guard.
const _SURFACE_GUARDS = Threads.Atomic{Int}(0)

function _require_surface_config(reader)
    iszero(_SURFACE_GUARDS[]) || throw(ArgumentError(
        "$reader: direct CAD reads are disabled during a HyperCloud run or domain build. " *
        "Register the file under :Grid_surfaces and use surface_mesh(name)."))
end

# Meshes and shapes made in this session, by content digest and options (a sweep builds the same mesh once)
const _SURFACE_CACHE = Dict{Any, Any}()
const _SURFACE_CACHE_LOCK = ReentrantLock()
const _SURFACE_CACHE_SIZE = 16
function _cached(f, key)
    lock(_SURFACE_CACHE_LOCK) do
        haskey(_SURFACE_CACHE, key) && return _SURFACE_CACHE[key]
        length(_SURFACE_CACHE) >= _SURFACE_CACHE_SIZE && empty!(_SURFACE_CACHE)
        return _SURFACE_CACHE[key] = f()
    end
end

"""
    surface_mesh(name; scale = 1, tag_offset = 0, T, crease_angle = 30, smooth_normals = true, weld = 1e-6, cad_data = true)
    surface_mesh(file::SurfaceFile; …)

The region bounded by a surface mesh file as a HyperCloudCore shape: a `TriangleSurface` (3-D) or a `PolylineShape`
(2-D), which combines with the other shapes (`Cuboid(…) - surface_mesh("bracket")`, `Moving`, `free_body`, …).

- In a `:Grid_shape` string, `name` is a key of the run's `:Grid_surfaces` (the file of that [`SurfaceFile`](@ref)),
  and `T` is the run's precision. Resolve the name before creating callbacks or entering a batch loop, and use
  the resulting shape there. A string argument always looks up a registry name and requires an active registry.
  In scripts with no active HyperCloud runs, use `surface_mesh(SurfaceFile(path))`. The precision defaults to `Float64`.
- `scale` multiplies the coordinates (and divides CAD curvatures): the file's units are not guessed (`scale = 1e-3`
  for a file in millimetres and a run in metres).
- For 3-D meshes, the geometry supplies the normal at vertices where CAD corner normals disagree. For 2-D
  meshes, the normalised vertex means are passed to Core's usual normal agreement check. With HyperCloudCore
  0.12.2 or later, corner curvatures stay on their own triangles or segments. The reader copies 3-D per-element
  curvatures to the corners when either CAD normals or curvatures disagree at a shared vertex.
  With older Core versions, conflicting 3-D curvature blocks use geometric curvature.
- Tags: patch `k` (see [`read_surface_mesh`](@ref): the physical groups of an MSH file in the order of their tags, the
  solids of an STL file in file order) gets the tag `tag_offset + k`. Names in `:Grid_bc` follow the final
  tags, provided they identify only the selected patches. Use small, non-overlapping offsets when combining shapes.
- `crease_angle`, `smooth_normals`: passed to the shape's constructor; `weld`, `cad_data`: to the reader.

The constructor checks the mesh (closed, consistently oriented, no degenerate or duplicate elements, positive tags)
and refuses a defective one with a `MeshDefectError` that names the file and its patches. Meshes are cached in the
session by the content of the file and the options. To rebuild a 3-D shape with both agreeing and conflicting
CAD normals, use `surface_mesh` again. Core's public constructor rejects the zero markers in the reader's
`normals` and the NaN markers in the constructed shape's `normals` with `MeshDefectError`.
"""
function surface_mesh(name::AbstractString; T::Union{Nothing, Type} = nothing, kwargs...)
    scope = _SURFACE_SCOPE[]
    scope === nothing && throw(ArgumentError(
        "surface_mesh: no active :Grid_surfaces registry for $(repr(String(name))); " *
        "resolve the mesh in :Grid_shape before creating a callback or entering a batch loop. " *
        "In a script, use surface_mesh(SurfaceFile(path))."))
    haskey(scope.files, name) || throw(ArgumentError("surface_mesh: no surface $(repr(String(name))) in :Grid_surfaces" *
        (isempty(scope.files) ? " (the configuration names none)" : " (it names $(join(repr.(sort!(collect(keys(scope.files)))), ", ")))") *
        ". Inside a run, surface_mesh takes the name of a :Grid_surfaces entry, not a path"))
    shape, mesh = _surface_shape(scope.files[name], T === nothing ? scope.T : T; kwargs...)
    lock(scope.lock) do
        used = scope.used
        used === nothing || (used[shape.tags] = _SurfacePatches(String(name), mesh.patch_names, mesh.patches))
    end
    return shape
end
function surface_mesh(file::SurfaceFile; T::Type = Float64, kwargs...)
    _require_surface_config("surface_mesh")
    return first(_surface_shape(file, T; kwargs...))
end

function _surface_shape(file::SurfaceFile, ::Type{T}; scale::Real = 1, tag_offset::Integer = 0, crease_angle::Real = 30,
                        smooth_normals::Bool = true, weld::Real = 1e-6, cad_data::Bool = true) where {T}
    isdefined(HyperCloudCore, :TriangleSurface) ||
        error("surface_mesh needs HyperCloudCore 0.12 or later (TriangleSurface, PolylineShape)")
    s = Float64(scale)
    (isfinite(s) && s > 0) || throw(ArgumentError("surface_mesh: scale must be positive and finite as Float64, got $scale"))
    w = _surface_weld(weld, file.path)
    angle = Float64(crease_angle)
    tag_offset >= 0 || throw(ArgumentError("surface_mesh: tag_offset must be >= 0, got $tag_offset"))
    mesh = _cached((:mesh, file.sha256, w, cad_data)) do
        _read_surface_file(file; weld = w, cad_data)
    end
    tag_offset <= typemax(Int32) - length(mesh.patch_names) ||
        throw(ArgumentError("surface_mesh: tag_offset $tag_offset leaves no room for all patch tags"))
    key = (:shape, file.sha256, w, cad_data, s, Int(tag_offset), T, angle, smooth_normals)
    shape = _cached(key) do
        _mesh_shape(mesh, T, s, tag_offset, angle, smooth_normals, file.path)
    end
    return deepcopy(shape), mesh
end

# Core 0.12 takes either a dense vector of nonzero normals or no CAD normals.
# A missing normal must fail Core's dot-product test for every fan, even at a 180° crease angle.
# The private conversion hook carries NaN markers through construction. Core's
# queries use the derived fan normals.
struct _SparseCADNormals{T}
    values::Vector{SVector{3, T}}

    function _SparseCADNormals(values::Vector{SVector{3, T}}, core::Module = HyperCloudCore) where {T}
        isdefined(core, :_mesh_normals) || error(
            "surface_mesh: mixed CAD normals require HyperCloudCore's _mesh_normals conversion hook")
        return new{T}(values)
    end
end

@static if isdefined(HyperCloudCore, :_mesh_normals)
    function HyperCloudCore._mesh_normals(::Type{T}, dim::Val{3}, input::_SparseCADNormals{T}, nv, defects) where {T}
        values = input.values
        missing = findall(iszero, values)
        placeholder = SVector{3, T}(one(T), zero(T), zero(T))
        validated = HyperCloudCore._mesh_normals(T, dim, [iszero(n) ? placeholder : n for n in values], nv, defects)
        validated[missing] .= Ref(SVector{3, T}(T(NaN), T(NaN), T(NaN)))
        return validated
    end
end

function _mesh_shape(mesh::SurfaceMesh{D}, ::Type{T}, scale, tag_offset, crease_angle, smooth_normals, source) where {D, T}
    vertices = [SVector{D, T}(v * scale) for v in mesh.vertices]
    normals = mesh.normals === nothing ? nothing : [SVector{D, T}(n) for n in mesh.normals]
    if D == 3 && normals !== nothing && any(iszero, normals)
        normals = all(iszero, normals) ? nothing : _SparseCADNormals(normals)
    end
    tags = Int(tag_offset) .+ Int.(mesh.patches)
    Shape = D == 3 ? HyperCloudCore.TriangleSurface{T} : HyperCloudCore.PolylineShape{T}
    try
        if mesh.corner_curvatures !== nothing && hasfield(Shape, :corner_curvatures)
            corner_curvatures = [T.(c / scale) for c in mesh.corner_curvatures]
            return Shape(vertices, mesh.elements; tags, normals, corner_curvatures, crease_angle, smooth_normals)
        end
        # Core versions without corner curvature support can only accept one value per vertex.
        curvatures = mesh.curvatures
        vertex_data = curvatures === nothing || any(isnothing, curvatures) ? nothing : [T.(c / scale) for c in curvatures]
        return Shape(vertices, mesh.elements; tags, normals, curvatures = vertex_data, crease_angle, smooth_normals)
    catch e
        e isa HyperCloudCore.MeshDefectError || rethrow()
        patches = join(("$(tag_offset + k) $(isempty(n) ? "(unnamed)" : repr(n))" for (k, n) in enumerate(mesh.patch_names)), ", ")
        throw(HyperCloudCore.MeshDefectError("$(e.kind) read from $source ($(mesh.format); tags and patches: $patches; " *
                                             "coordinates scaled by $scale)", e.report))
    end
end

# --- Building a run's domain ------------------------------------------------------------------------------------------
# HyperCloudCore's `build_domain`, with the run's `:Grid_surfaces` in scope for `surface_mesh` and the names in
# `:Grid_bc` resolved to the final shape's tags. An empty registry keeps nested builds independent.
# The continuation runs with the same registry through grid generation and stepping.
_build_run_domain(grid_conf::Dict, context::Dict) = _build_run_domain(identity, grid_conf, context)
function _build_run_domain(f, grid_conf::Dict, context::Dict)
    bc_key = haskey(grid_conf, :bc) ? :bc : :bc_map
    raw = get(grid_conf, bc_key, nothing)
    named = raw isa AbstractDict && any(k -> !(k isa Integer), keys(raw))
    files = _surface_files(get(grid_conf, :surfaces, Dict{String, SurfaceFile}()))
    capture_labels = !isempty(files) && get(grid_conf, :geometry_check, :warn) !== :off
    used = named || capture_labels ? IdDict{Vector{Int32}, _SurfacePatches}() : nothing
    scope = _SurfaceScope(files, real_type(context), used, ReentrantLock())
    conf = grid_conf
    if named
        any(v -> v isa HyperCloudCore.GeometricDomain, values(grid_conf)) &&
            throw(ArgumentError(":Grid_bc names boundaries by name; names need a domain built from :Grid_shape, not a pre-built GeometricDomain"))
        conf = copy(grid_conf)
        conf[bc_key] = Dict{Int, AbstractBoundaryCondition}()
    end
    Threads.atomic_add!(_SURFACE_GUARDS, 1)
    try
        return Base.ScopedValues.with(_SURFACE_SCOPE => scope) do
            geom = try
                build_domain(conf, context)
            finally
                lock(scope.lock) do
                    scope.used = nothing
                end
            end
            pop!(context, :BoundaryLabels, nothing)
            if used !== nothing
                owners, patches, opaque = _boundary_owners(geom.shape, used)
                if named
                    resolved = _resolve_bc_names(raw, owners, patches, opaque)
                    merge!(geom.bc_map, parse_bc(Dict{Symbol, Any}(:bc => resolved)))
                end
                capture_labels && (context[:BoundaryLabels] = _boundary_owner_labels(owners, patches, opaque))
            end
            f(geom)
        end
    finally
        Threads.atomic_sub!(_SURFACE_GUARDS, 1)
    end
end

function _surface_files(surfaces)
    surfaces isa AbstractDict || throw(ArgumentError(":Grid_surfaces must be a Dict of names to SurfaceFiles, got $(typeof(surfaces))"))
    files = Dict{String, SurfaceFile}()
    for (name, file) in surfaces
        name isa AbstractString || throw(ArgumentError(":Grid_surfaces: the names are Strings, got $(repr(name))"))
        (isempty(name) || occursin('/', name) || tryparse(Int, name) !== nothing) && throw(ArgumentError(
            ":Grid_surfaces: the name $(repr(name)) is not allowed (it must be non-empty, without '/', and not a number)"))
        file isa AbstractString && throw(ArgumentError(
            ":Grid_surfaces[$(repr(name))] is the path $(repr(file)): give SurfaceFile($(repr(file))), so that the run is " *
            "identified by the content of the file (by its path, a changed file would find the results of the old one)"))
        file isa SurfaceFile || throw(ArgumentError(":Grid_surfaces[$(repr(name))] must be a SurfaceFile, got $(typeof(file))"))
        files[String(name)] = file
    end
    return files
end

# Track the possible owners of each final tag. CSG and pose wrappers preserve tags, and integer
# Tagged replaces them. Unknown shapes and callable retaggers can provide arbitrary tags.
const _PatchOwner = Tuple{String, Int}
const _TagOwners = Dict{Int, Set{Union{Nothing, _PatchOwner}}}

function _boundary_owners(shape, used)
    owners = _TagOwners()
    patches = Dict{String, Vector{String}}()
    # Without a named mesh there are no names to resolve, including on Core versions without mesh types.
    opaque = !isempty(used) && _collect_boundary_owners!(owners, patches, used, shape, nothing)
    return owners, patches, opaque
end

function _boundary_owner_labels(owners, patches, opaque)
    labels = Dict{Int, String}()
    for (tag, sources) in owners
        names = String[]
        for source in sources
            source === nothing && continue
            surface, index = source
            patch = patches[surface][index]
            push!(names, "$surface/$(isempty(patch) ? index : patch)")
        end
        isempty(names) && continue
        nothing in sources && push!(names, "unnamed boundary")
        opaque && push!(names, "unverified ownership")
        label = join(sort!(unique!(names)), ", ")
        labels[tag] = length(sources) > 1 || opaque ? "ambiguous tag: $label" : label
    end
    return labels
end

function _collect_boundary_owners!(owners, patches, used, shape, override)
    HCC = HyperCloudCore
    record(tag, owner = nothing) =
        push!(get!(Set{Union{Nothing, _PatchOwner}}, owners, something(override, tag)), owner)
    if shape isa Union{HCC.UnionShape, HCC.IntersectionShape}
        opaque = false
        for child in shape.shapes
            opaque |= _collect_boundary_owners!(owners, patches, used, child, override)
        end
        return opaque
    elseif shape isa HCC.Tagged
        tag = something(override, shape.tag)
        tag isa Int || return true
        return _collect_boundary_owners!(owners, patches, used, shape.shape, tag)
    elseif shape isa Union{HCC.ComplementShape, HCC.Translated, HCC.Rotated, HCC.Moving, HCC.Posed, HCC.Extruded}
        if shape isa HCC.Extruded && isfinite(shape.lo)
            foreach(record, shape.cap_tags)
        end
        return _collect_boundary_owners!(owners, patches, used, shape.shape, override)
    elseif shape isa Union{HCC.TriangleSurface, HCC.PolylineShape}
        mesh = get(used, shape.tags, nothing)
        if mesh === nothing
            foreach(record, shape.tags)
        else
            length(shape.tags) == length(mesh.indices) || return true
            patches[mesh.name] = mesh.names
            for (tag, index) in zip(shape.tags, mesh.indices)
                record(tag, (mesh.name, Int(index)))
            end
        end
    elseif shape isa HCC.Cuboid
        for (axis, open) in enumerate(shape.open)
            open && continue
            record(2axis - 1)
            record(2axis)
        end
    elseif shape isa HCC.Cylinder
        foreach(record, 1:(shape.open ? 1 : 3))
    elseif shape isa Union{HCC.Ball, HCC.HalfSpace}
        record(1)
    elseif override !== nothing
        record(override)
    else
        return true
    end
    return false
end

# Integer tags win over patches, then whole surfaces. Equal-priority entries for the same tag are
# duplicates even when a higher-priority entry is also present.
function _resolve_bc_names(raw::AbstractDict, owners, patches, opaque)
    function available()
        names = String[]
        for (surface, pnames) in sort!(collect(patches); by = first)
            push!(names, surface)
            for (k, patch) in enumerate(pnames)
                isempty(patch) || push!(names, "$surface/$patch")
                push!(names, "$surface/$k")
            end
        end
        return isempty(names) ? "none in the final shape" : join(repr.(unique!(names)), ", ")
    end
    fail(msg) = throw(ArgumentError(":Grid_bc: $msg; names: $(available())"))

    function selection(key)
        key isa Integer && return (3, Int(key), nothing)
        key isa AbstractString || fail("a key must be an integer tag or a name, got $(repr(key))")
        tag = tryparse(Int, key)
        tag === nothing || return (3, tag, nothing)
        opaque && fail("cannot verify boundary ownership for $(repr(key)) with a custom shape or callable Tagged; use explicit tag keys")
        surface, patch = occursin('/', key) ? split(key, '/'; limit = 2) : (key, nothing)
        pnames = get(patches, surface, nothing)
        pnames === nothing && fail("no surface $(repr(String(surface))) in :Grid_shape")
        patch === nothing && return (1, nothing, (surface, nothing))
        isempty(patch) && fail("empty patch name in $(repr(String(key))); use a patch number for an unnamed patch")
        hits = findall(==(patch), pnames)
        if isempty(hits)
            k = tryparse(Int, patch)
            (k !== nothing && 1 <= k <= length(pnames)) ||
                fail("no patch $(repr(String(patch))) in the surface $(repr(String(surface)))")
            hits = [k]
        end
        length(hits) == 1 || fail("$(repr(String(key))) is ambiguous: the surface has $(length(hits)) patches named " *
            "$(repr(String(patch))) (patches $(join(hits, ", "))); name them by number")
        return (2, nothing, (surface, only(hits)))
    end
    matches(owner, sel) = owner !== nothing && owner[1] == sel[1] && (sel[2] === nothing || owner[2] == sel[2])
    given = Dict{Tuple{Int, Int}, Any}()
    winners = Dict{Int, Tuple{Int, Any, Any}}()
    for (key, bc) in sort!(collect(raw); by = p -> string(first(p)))
        level, tag, sel = selection(key)
        tags = if sel === nothing
            (tag,)
        else
            sort!([t for (t, group) in owners if any(owner -> matches(owner, sel), group)])
        end
        isempty(tags) && fail("$(repr(key)) has no boundary tags in the final shape")
        for t in tags
            haskey(given, (t, level)) && fail("the tag $t is given by $(repr(given[(t, level)])) and by $(repr(key))")
            given[(t, level)] = key
            if !haskey(winners, t) || winners[t][1] < level
                winners[t] = (level, bc, sel)
            end
        end
    end
    resolved = Dict{Int, Any}()
    for (t, (level, bc, sel)) in winners
        if sel !== nothing && !all(owner -> matches(owner, sel), owners[t])
            fail("the tag $t selected by $(repr(given[(t, level)])) is shared by other boundaries; " *
                 "give them distinct tags or use an explicit tag key")
        end
        resolved[t] = bc
    end
    return resolved
end
