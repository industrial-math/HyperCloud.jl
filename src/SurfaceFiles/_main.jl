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
move afterwards without changing what the run computes. Fields: `path` (absolute, for messages), `sha256` (hex),
`bytes`.
"""
struct SurfaceFile
    path::String
    sha256::String
    bytes::Vector{UInt8}
end
function SurfaceFile(path::AbstractString)
    p = abspath(path)
    isfile(p) || throw(ArgumentError("SurfaceFile: no file $(repr(String(path))) (looked for $p)"))
    bytes = read(p)
    return SurfaceFile(p, bytes2hex(SHA.sha256(bytes)), bytes)
end
Base.show(io::IO, f::SurfaceFile) = print(io, "SurfaceFile(", repr(f.path), "; sha256 = ", first(f.sha256, 12), "…)")

if isdefined(PDEStudioCore, :param_identity)
    # The content, not the path (see above)
    PDEStudioCore.param_identity(f::SurfaceFile) = (; sha256 = f.sha256, size = Int64(length(f.bytes)))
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
  `\$ElementNodeData` per corner) become per-vertex CAD normals (the normalised mean of the corner normals) and
  curvatures (the mean; in 3-D the matrix `κ₁ d₁ d₁' + κ₂ d₂ d₂'`, with `κ > 0` where the region is convex, as
  HyperCloudCore's `curvatures`). `cad_data = false` ignores the blocks. Refused: binary files, other versions,
  volume-only files, higher-order or quadrangle surface elements, elements in no or in two physical groups.
- **STL, ASCII or binary.** Every `solid name … endsolid` block is one patch named `name` (a binary file is one
  unnamed patch); facet normals are ignored (the corner order gives the orientation). Corners closer than `weld`
  times the diagonal of the bounding box are one vertex (`weld = 0`: only equal coordinates).

The result (`SurfaceMesh{D}`) has the fields `vertices`, `elements`, `patches` (the patch index of each element),
`patch_names`, `normals`, `curvatures`, `format`, `source`, and prints its patch table. It is not checked here:
[`surface_mesh`](@ref) builds the shape, whose constructor checks the mesh.
"""
read_surface_mesh(file::SurfaceFile; kwargs...) = _read_surface_bytes(file.bytes, file.path; kwargs...)
read_surface_mesh(path::AbstractString; kwargs...) = read_surface_mesh(SurfaceFile(path); kwargs...)

# --- The surfaces of the run being built ------------------------------------------------------------------------------
# While HyperCloud builds a run's domain, `surface_mesh(name)` looks the name up in the run's `:Grid_surfaces` (a scoped
# value, so concurrent runs on other tasks don't see each other's) and records the tags it gave every patch, for the
# names in `:Grid_bc`.
struct _SurfaceScope
    files::Dict{String, SurfaceFile}
    T::Type
    used::Vector{Tuple{String, Vector{String}, Vector{Int}}}   # (surface, patch names, tags) per `surface_mesh` call
end
const _SURFACE_SCOPE = Base.ScopedValues.ScopedValue{Union{Nothing, _SurfaceScope}}(nothing)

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
  and `T` is the run's precision. Outside a run (scripts), `name` is a path (or give a `SurfaceFile`) and `T` defaults
  to `Float64`. Paths are refused inside a run: the parameter hash would see the path, not the content.
- `scale` multiplies the coordinates (and divides CAD curvatures): the file's units are not guessed (`scale = 1e-3`
  for a file in millimetres and a run in metres).
- Tags: patch `k` (see [`read_surface_mesh`](@ref): the physical groups of an MSH file in the order of their tags, the
  solids of an STL file in file order) gets the tag `tag_offset + k`. Names in `:Grid_bc` refer to these tags; give
  the offset here rather than renumbering with `Tagged`, which the names don't see.
- `crease_angle`, `smooth_normals`: passed to the shape's constructor; `weld`, `cad_data`: to the reader.

The constructor checks the mesh (closed, consistently oriented, no degenerate or duplicate elements, positive tags)
and refuses a defective one with a `MeshDefectError` that names the file and its patches. Meshes are cached in the
session by the content of the file and the options.
"""
function surface_mesh(name::AbstractString; T::Union{Nothing, Type} = nothing, kwargs...)
    scope = _SURFACE_SCOPE[]
    if scope === nothing
        return surface_mesh(SurfaceFile(name); T = T === nothing ? Float64 : T, kwargs...)
    end
    haskey(scope.files, name) || throw(ArgumentError("surface_mesh: no surface $(repr(String(name))) in :Grid_surfaces" *
        (isempty(scope.files) ? " (the configuration names none)" : " (it names $(join(repr.(sort!(collect(keys(scope.files)))), ", ")))") *
        ". Inside a run, surface_mesh takes the name of a :Grid_surfaces entry, not a path"))
    shape, mesh = _surface_shape(scope.files[name], T === nothing ? scope.T : T; kwargs...)
    offset = get(kwargs, :tag_offset, 0)
    push!(scope.used, (String(name), mesh.patch_names, collect(offset .+ (1:length(mesh.patch_names)))))
    return shape
end
function surface_mesh(file::SurfaceFile; T::Type = Float64, kwargs...)
    scope = _SURFACE_SCOPE[]
    scope === nothing || throw(ArgumentError("surface_mesh: inside a run, name a :Grid_surfaces entry instead of a SurfaceFile"))
    return first(_surface_shape(file, T; kwargs...))
end

function _surface_shape(file::SurfaceFile, ::Type{T}; scale::Real = 1, tag_offset::Integer = 0, crease_angle::Real = 30,
                        smooth_normals::Bool = true, weld::Real = 1e-6, cad_data::Bool = true) where {T}
    isdefined(HyperCloudCore, :TriangleSurface) ||
        error("surface_mesh needs HyperCloudCore 0.12 or later (TriangleSurface, PolylineShape)")
    (isfinite(scale) && scale > 0) || throw(ArgumentError("surface_mesh: scale must be a positive finite number, got $scale"))
    tag_offset >= 0 || throw(ArgumentError("surface_mesh: tag_offset must be >= 0, got $tag_offset"))
    mesh = _cached((:mesh, file.sha256, Float64(weld), cad_data)) do
        read_surface_mesh(file; weld, cad_data)
    end
    key = (:shape, file.sha256, Float64(weld), cad_data, Float64(scale), Int(tag_offset), T, Float64(crease_angle), smooth_normals)
    shape = _cached(key) do
        _mesh_shape(mesh, T, scale, tag_offset, crease_angle, smooth_normals)
    end
    return shape, mesh
end

function _mesh_shape(mesh::SurfaceMesh{D}, ::Type{T}, scale, tag_offset, crease_angle, smooth_normals) where {D, T}
    s = Float64(scale)
    vertices = [SVector{D, T}(v * s) for v in mesh.vertices]
    curvatures = mesh.curvatures === nothing ? nothing : [T.(c / s) for c in mesh.curvatures]
    normals = mesh.normals === nothing ? nothing : [SVector{D, T}(n) for n in mesh.normals]
    tags = Int(tag_offset) .+ Int.(mesh.patches)
    Shape = D == 3 ? HyperCloudCore.TriangleSurface{T} : HyperCloudCore.PolylineShape{T}
    try
        return Shape(vertices, mesh.elements; tags, normals, curvatures, crease_angle, smooth_normals)
    catch e
        e isa HyperCloudCore.MeshDefectError || rethrow()
        patches = join(("$(tag_offset + k) $(isempty(n) ? "(unnamed)" : repr(n))" for (k, n) in enumerate(mesh.patch_names)), ", ")
        throw(HyperCloudCore.MeshDefectError("$(e.kind) read from $(mesh.source) ($(mesh.format); tags and patches: $patches; " *
                                             "coordinates scaled by $scale)", e.report))
    end
end

# --- Building a run's domain ------------------------------------------------------------------------------------------
# HyperCloudCore's `build_domain`, with the run's `:Grid_surfaces` in scope for `surface_mesh` and the names in
# `:Grid_bc` resolved to the tags the shape gave them. A configuration without either is built as before.
function _build_run_domain(grid_conf::Dict, context::Dict)
    bc_key = haskey(grid_conf, :bc) ? :bc : :bc_map
    raw = get(grid_conf, bc_key, nothing)
    named = raw isa AbstractDict && any(k -> !(k isa Integer), keys(raw))
    haskey(grid_conf, :surfaces) || named || return build_domain(grid_conf, context)

    scope = _SurfaceScope(_surface_files(get(grid_conf, :surfaces, Dict{String, SurfaceFile}())),
                          real_type(context), Tuple{String, Vector{String}, Vector{Int}}[])
    conf = grid_conf
    if named
        any(v -> v isa HyperCloudCore.GeometricDomain, values(grid_conf)) &&
            throw(ArgumentError(":Grid_bc names boundaries by name; names need a domain built from :Grid_shape, not a pre-built GeometricDomain"))
        conf = copy(grid_conf)
        conf[bc_key] = Dict{Int, AbstractBoundaryCondition}()
    end
    geom = Base.ScopedValues.with(() -> build_domain(conf, context), _SURFACE_SCOPE => scope)
    if named
        resolved = _resolve_bc_names(raw, scope.used)
        merge!(geom.bc_map, parse_bc(Dict{Symbol, Any}(:bc => resolved)))
    end
    return geom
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

# `:Grid_bc` with names: an integer (or the text of one, "3") is that tag; "bracket" every tag of the surface's patches,
# "bracket/inlet" the patch of that name, "bracket/3" the third patch (when no patch is named "3"). A tag named by an
# integer or a patch overrides a whole surface; two entries of the same kind for one tag are an error.
function _resolve_bc_names(raw::AbstractDict, used)
    available() = begin
        names = String[]
        for (s, pnames, _) in used
            push!(names, s)
            append!(names, ("$s/" * (isempty(p) ? string(k) : p) for (k, p) in enumerate(pnames)))
        end
        isempty(names) ? "none: no surface_mesh in :Grid_shape" : join(repr.(unique!(names)), ", ")
    end
    tags_of(key) = begin
        key isa Integer && return (Int(key), 2)
        key isa AbstractString || throw(ArgumentError(":Grid_bc: a key must be an integer tag or a name, got $(repr(key))"))
        t = tryparse(Int, key)
        t === nothing || return (t, 2)
        surface, patch = occursin('/', key) ? split(key, '/'; limit = 2) : (key, nothing)
        calls = filter(u -> u[1] == surface, used)
        isempty(calls) && throw(ArgumentError(":Grid_bc: no surface $(repr(String(surface))) in :Grid_shape; names: $(available())"))
        patch === nothing && return (sort!(unique!(reduce(vcat, (u[3] for u in calls)))), 1)
        pnames = calls[1][2]
        hits = findall(==(patch), pnames)
        if isempty(hits)
            k = tryparse(Int, patch)
            (k !== nothing && 1 <= k <= length(pnames)) ||
                throw(ArgumentError(":Grid_bc: no patch $(repr(String(patch))) in the surface $(repr(String(surface))); names: $(available())"))
            hits = [k]
        end
        length(hits) > 1 && throw(ArgumentError(":Grid_bc: the name $(repr(String(key))) is ambiguous: the surface has " *
            "$(length(hits)) patches named $(repr(String(patch))) (patches $(join(hits, ", "))); name them by number " *
            "($(join(("$surface/$h" for h in hits), ", ")))"))
        return (sort!(unique!([u[3][hits[1]] for u in calls])), 2)
    end
    resolved = Dict{Int, Any}()
    given = Dict{Int, Tuple{Int, Any}}()          # tag => (level, key)
    for (key, bc) in sort!(collect(raw); by = p -> string(first(p)))
        tags, level = tags_of(key)
        for t in tags
            if haskey(given, t)
                l, other = given[t]
                l == level && throw(ArgumentError(":Grid_bc: the tag $t is given by $(repr(other)) and by $(repr(key))"))
                l > level && continue
            end
            given[t] = (level, key)
            resolved[t] = bc
        end
    end
    return resolved
end
