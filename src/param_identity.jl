# ==============================================================================
# --- What identifies HyperCloud's values in a run's parameters ---
# ==============================================================================
# PDEStudioCore (from 0.9) stores and hashes a value of a custom type in a run's parameters by what its
# `param_identity` names, and refuses values of types that don't declare it, and functions. The types that can appear
# in a configuration (`:Grid_bc`, `:Grid_shape`, `:Grid_domain`) declare it here; the engine's other types (grids,
# schemes, steppers, movers, equations, initial conditions) are built inside a run from symbols and numbers and never
# appear in parameters. Earlier PDEStudioCore versions (allowed by `[compat]`) have no `param_identity`: nothing is
# declared there, and the parameters are hashed as before.
if isdefined(PDEStudioCore, :param_identity)
    # Plain data: every field (stored as `TypeName(field=value, …)`, a type without fields by its type with its
    # parameters, e.g. `ExtrapolationBC{1}`). A `Tagged` tag or a `Moving` motion that is a function is refused by
    # PDEStudioCore's check: give such a shape as a string (`:Grid_shape`), which is data.
    for T in (SlipWall,
              (getfield(HyperCloudCore, n) for n in (:FixedDirichlet, :OutflowBC, :ExtrapolationBC, :Cuboid, :Ball, :HalfSpace,
                                                     :UnionShape, :IntersectionShape, :ComplementShape, :Translated, :Rotated,
                                                     :RigidMotion, :Tagged, :Moving))...)
        @eval PDEStudioCore.@param_struct $T
    end

    # An unset field (`nothing`) is listed as the type `Nothing`: PDEStudioCore refuses `nothing` inside an identity
    # (it is written as the type there, so the two would be one value), and the stored form stays `velocity=Nothing`
    _unset(x) = x === nothing ? Nothing : x
    # (`conservative` only when set, so that the stored form of the walls before it stays as it was)
    function PDEStudioCore.param_identity(w::DiffuseWall)
        id = (; temperature = w.temperature, velocity = _unset(_constant_wall_velocity(w)), accommodation = w.accommodation)
        w.conservative && (id = (; id..., conservative = _mirror_handback(w) ? :mirror_handback : true))
        # (an explicit `conservative = :mirror_only`: the same wall as the default without `:Wall_conservation`, another
        # one with it, so it is named; the default `false` keeps its stored form)
        w.policy === _MirrorOnlyChosen && (id = (; id..., conservative = :mirror_only))
        field = HyperCloudCore.wall_velocity_field(w)
        return field === nothing ? id : (; id..., velocity_field = field)
    end

    PDEStudioCore.param_identity(r::RigidWallRotation) =
        r.axis === nothing ? (; r.center, r.omega) : (; r.center, r.axis, r.omega)

    if isdefined(HyperCloudCore, :GeometryOptions)
        function PDEStudioCore.param_identity(o::HyperCloudCore.GeometryOptions)
            thresholds = (; o.width_ratio, o.opposing_cosine, o.patch_ratio, o.radius_ratio, o.sag_ratio)
            return o.fit_degree === nothing ? thresholds : (; thresholds..., o.fit_degree)
        end
    end

    # The degree and boundedness of a `MirrorBC` are type parameters: listed when they differ from the defaults
    # (degree 1, bounded), so the stored form of a default condition stays `MirrorBC(op=…)`, as before 0.9
    PDEStudioCore.param_identity(bc::HyperCloudCore.MirrorBC{Q, F, B}) where {Q, F, B} =
        Q == 1 && B ? (; op = bc.op) : (; op = bc.op, degree = Q, bounded = B)

    # Shapes of HyperCloudCore 0.12. A cylinder by its stored fields (first endpoint, unit axis, length, radius, open
    # flag: they determine the second endpoint, which isn't stored), an extruded 2-D shape by the 2-D shape's identity,
    # axis, `lo`, `hi` and cap tags (all its fields)
    for n in (:Cylinder, :Extruded)
        isdefined(HyperCloudCore, n) && @eval PDEStudioCore.@param_struct HyperCloudCore.$n
    end
    # A mesh by a digest of its content (its stored, converted input: vertices, elements, tags, CAD normals and
    # curvatures, crease angle, `smooth_normals`, the precision), not by what the constructor derives from it (derived
    # facet and corner normals, adjacency, the tree, moments): a mesh written as data would be as large as the mesh.
    # See `_mesh_digest`.
    for n in (:PolylineShape, :TriangleSurface)
        isdefined(HyperCloudCore, n) || continue
        @eval PDEStudioCore.param_identity(m::HyperCloudCore.$n{T}) where {T} =
            (; precision = T, vertices = length(m.vertices), elements = length(_mesh_elements(m)), sha256 = _mesh_digest(m))
    end

    # A domain by its inputs: not by its functions (`is_interior`, `get_tag`, which follow from the shape, or for a
    # domain without one from its label) nor by what is derived (`volume`, `pieces`, `piece_of_tag`). A domain built
    # from functions needs a label of its own for every region.
    PDEStudioCore.param_identity(d::HyperCloudCore.GeometricDomain) =
        (; label = _unset(d.label), mins = d.mins, maxs = d.maxs, is_periodic = d.is_periodic, bc_map = d.bc_map,
           shape = _unset(d.shape))   # (a domain without a shape: `shape=Nothing`)
end

# --- Content digest of a mesh shape ----------------------------------------------------------------------------------
# SHA-256 (hex) of a canonical byte encoding of the mesh's stored input, the same in every session, on every machine and
# for every way the input was given (matrix, vector of tuples or of SVectors: the constructor converts it): a header
# with the format version, the type name and the precision, then each field in a fixed order, numbers as their
# little-endian bytes and every array behind its length (an optional array behind a flag), so no two different
# inputs share an encoding. Two meshes with the same digest are the same shape; a change in any vertex coordinate
# (also `0.0` against `-0.0`), index, tag, CAD value, option or the precision changes it. The derived fields follow
# from these and are left out. Exact for the supported input: precision Float32 or Float64 and a crease angle given as
# a Float64. Core stores the angle as a Float64 but derives the sharp edges from the angle as given (`cosd` before the
# narrowing), so a more precise angle (a BigFloat within 1e-20 of 90) can change the geometry at the same digest. A
# non-bits precision falls back to its text below, which is not a supported canonical form.
const _MESH_DIGEST_FORMAT = "HyperCloud mesh digest 1"
_mesh_elements(m) = hasproperty(m, :triangles) ? m.triangles : m.segments

_digest_write(io::IO, x::Union{Bool, Base.BitInteger, Base.IEEEFloat}) = write(io, htol(x))
_digest_write(io::IO, x::AbstractString) = (_digest_write(io, UInt64(ncodeunits(x))); write(io, codeunits(x)))
_digest_write(io::IO, x::Real) = _digest_write(io, string(x))     # (a non-bits precision, e.g. BigFloat: its full text)
_digest_write(io::IO, x::Union{Tuple, StaticArray}) = foreach(c -> _digest_write(io, c), x)   # (fixed size; column-major)
function _digest_write(io::IO, x::AbstractVector)
    _digest_write(io, UInt64(length(x)))
    foreach(c -> _digest_write(io, c), x)
end
function _digest_write(io::IO, x::Union{Nothing, AbstractVector}, ::Val{:optional})
    _digest_write(io, x !== nothing)
    x === nothing || _digest_write(io, x)
end

function _mesh_digest(m::HyperCloudCore.AbstractShape{D, T}) where {D, T}
    io = IOBuffer()
    _digest_write(io, _MESH_DIGEST_FORMAT)
    _digest_write(io, string(nameof(typeof(m))))
    _digest_write(io, string(T))
    _digest_write(io, UInt64(D))
    _digest_write(io, m.vertices)
    _digest_write(io, _mesh_elements(m))
    _digest_write(io, m.tags)
    _digest_write(io, m.normals, Val(:optional))
    _digest_write(io, m.curvatures, Val(:optional))
    _digest_write(io, Float64(m.crease_angle))
    _digest_write(io, m.smooth_normals)
    # Extend the byte stream only for shapes that use per-corner curvatures.
    if hasfield(typeof(m), :corner_curvatures) && m.corner_curvatures !== nothing
        _digest_write(io, m.corner_curvatures)
    end
    return bytes2hex(SHA.sha256(take!(io)))
end
