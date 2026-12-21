# Geometry from CAD Files

A region bounded by a surface mesh, typically exported from CAD, is a shape like the boxes and balls: a
[`TriangleSurface`](@extref HyperCloudCore HyperCloudCore.TriangleSurface) in 3-D, a
[`PolylineShape`](@extref HyperCloudCore HyperCloudCore.PolylineShape) in 2-D (HyperCloudCore 0.12, see its page
[Surface Meshes](@extref HyperCloudCore Surface-Meshes)). HyperCloud reads the mesh files, names them in the
configuration, and lets the boundary conditions refer to the mesh's patches by name.

```julia
params = Dict{Symbol, Any}(
    :Grid_domain   => :shape,
    :Grid_surfaces => Dict("bracket" => SurfaceFile("geometry/bracket.msh")),
    :Grid_shape    => "Cuboid((T(-0.06), T(-0.05), T(-0.02)), (T(0.06), T(0.05), T(0.07))) - " *
                      "surface_mesh(\"bracket\"; scale = 1e-3, tag_offset = 6)",
    :Grid_bc       => Dict("1" => inflow, "2" => outflow, "3" => wall, "4" => wall, "5" => wall, "6" => wall,
                           "bracket" => wall, "bracket/face7" => hot_wall),
    # … the other namespaces as usual
)
```

## Files

[`read_surface_mesh`](@ref) reads (standard library only; the format follows from the content):

| Format | What is read | Patches |
|:-------|:-------------|:--------|
| Gmsh MSH 2.2 or 4.1, ASCII | 3-node triangles (3-D); 2-node lines when every node lies in `z = 0` (2-D). Points, lines in 3-D and volume elements are skipped. | one per physical group of these elements, in the order of the group tags, named by `$PhysicalNames`; without physical groups one per geometric entity |
| STL, ASCII or binary | the facets; corners closer than `weld` (default `1e-6`) times the bounding-box diagonal are one vertex | one per `solid name … endsolid` block, in file order; a binary file is one unnamed patch |

The MSH reader rejects binary files, versions other than 2.2 and 4.1 (including 2.0 and 2.1), volume-only meshes,
and quadrangle or higher-order boundary elements. When any retained boundary element belongs to a physical group,
every retained boundary element must belong to exactly one. If an MSH 4.1 file supplies an `$Entities` section,
each node and element block must reference an entity in that section. Malformed MSH records give the file and line.

STL uses the corner order for orientation, outward from the region. The welding tolerance applies to the whole
mesh and can merge distinct close features. Use `weld = 0` to merge only equal coordinates.

The mesh must be what HyperCloudCore's constructors accept: closed, consistently oriented, without degenerate or
duplicate elements. Their check is the check at load; a defective mesh raises a `MeshDefectError` that names the
file, its format, the scale and the tags and names of its patches
([`MeshDefectError`](@extref HyperCloudCore HyperCloudCore.MeshDefectError)), with the counts and locations of the defects
(after scaling). Walls thinner than about five particle spacings are not resolved (the stencil reaches through them),
and every query runs on the host, as for every shape.

**CAD normals and curvatures** (MSH only, optional, `cad_data = false` ignores them): an `$ElementNodeData` block
named `"cad_normal"` with one normal per element corner (3 components), and a block named
`"cad_principal_curvatures"`: in 3-D `κ₁ κ₂ d₁ d₂` (8 components: the principal curvatures and directions), in 2-D
`κ` (1 component), as `$ElementData` (per element) or `$ElementNodeData` (per corner). Positive curvature means
the region is convex. In 3-D the reader forms the symmetric matrix `κ₁ d₁ d₁' + κ₂ d₂ d₂'` at each sample.
Curvatures without principal directions (2 components in 3-D) are refused.

With HyperCloudCore 0.12.2 or later, the shape interpolates CAD corner curvatures on each triangle or segment
independently. A flat face meeting a fillet tangentially stays flat up to the seam, while the fillet keeps its own
curvature. When either CAD normals or curvatures disagree at a shared vertex, the reader copies each 3-D
element's curvature to its own corners, including when the curvature is uniform. Older Core versions use
geometric curvature for conflicting 3-D curvature blocks. The reader keeps the original corner normals.
In 3-D, a vertex CAD normal is usable only if the unit corner normals agree with the first sample to a relative
tolerance of `1e-10`. When they disagree, Core
uses each fan's angle-weighted geometric normal at that vertex. The reader keeps the first normal when samples
differ only within the tolerance. In 2-D, shape construction still supplies the
normalised vertex means and Core applies its normal agreement rules.

For a 3-D mesh with both agreeing and conflicting CAD normals, rebuild the shape by calling
`surface_mesh` with the same `SurfaceFile` and options. The reader marks missing normals with zero vectors
and the shape stores NaN markers. Passing either vector of normals directly to Core's public `TriangleSurface`
constructor raises `MeshDefectError`.

**Units** are not guessed: `scale` multiplies the coordinates (and divides the curvatures), e.g. `scale = 1e-3` for
a file in millimetres in a run in metres.

## In a configuration

- `:Grid_surfaces` is a `Dict` of names to [`SurfaceFile`](@ref)s. A name is a non-empty `String` without `/` that is
  not a number. A relative path is relative to the current directory when the `SurfaceFile` is made
  (`joinpath(@__DIR__, "geometry/bracket.msh")` makes it relative to the configuration file).
- In the `:Grid_shape` string, [`surface_mesh`](@ref)`("bracket"; scale, tag_offset, crease_angle, smooth_normals)`
  is the shape of that file, in the run's precision `T`. It combines with every other shape: an obstacle
  `Cuboid(…) - surface_mesh(…)`, a fluid volume `surface_mesh(…)` itself (its inlet patch with `FixedDirichlet`),
  `Moving(surface_mesh(…), motion)`, `free_body(surface_mesh(…); density)`.
- Run `using HyperCloud` in `Main` before building a run from a shape string that calls `surface_mesh`.
  HyperCloudCore first evaluates the string in `Main`, so imports in the module that defines the configuration
  do not bring names into that evaluation scope.
- In standalone scripts, use `surface_mesh(SurfaceFile("geometry/bracket.msh"))` in `Float64` unless `T` is given.
  A prebuilt mesh shape in `:Grid_shape` is identified by the digest of the mesh it holds.
- Create `SurfaceFile` values before starting the run and register them under `:Grid_surfaces`.
  HyperCloud rejects direct CAD calls (`SurfaceFile(path)`, `read_surface_mesh` and `surface_mesh(file::SurfaceFile)`)
  across the Julia process while any HyperCloud run or domain build is active, even in unrelated tasks.
  This covers Polyester workers and runs without registered CAD files. Concurrent runs can each use their
  own registry. Finish active runs before using the standalone readers or preparing another CAD configuration.
- The registry is available from the domain build through time stepping in the run task. Julia child tasks
  spawned in that scope inherit the registry and can use those snapshots even after the parent returns.
  Polyester workers may lack the registry. Resolve meshes before entering batch loops and capture the resulting
  shape in callbacks, for example
  `"let mesh = surface_mesh(\"bracket\"); shift = length(mesh.tags); Tagged(mesh, t -> t + shift); end"`.
  Declare other external callback inputs in the parameters and capture their values.

### What identifies a run

A `SurfaceFile` reads the file when it is made and is identified in the parameters by the SHA-256 digest of the
file's bytes and their count. Files of identical content under different paths give the same parameter hash
and share sweep tasks, results and checkpoints. A file in which one vertex changed gives another hash.
The run builds its mesh from the captured bytes even if the file changes or moves after configuration. The reader options (`scale`, `tag_offset`, …) are part of
the `:Grid_shape` text, which the hash sees as it is. The HyperCloud domain builder requires `SurfaceFile` values
in `:Grid_surfaces`. The generic PDEStudioCore `calculate_hash` also accepts dictionaries with plain path strings
and hashes their text. Use `SurfaceFile` before hashing or submitting a run to a sweep. The data index records
each entry as `SurfaceFile(sha256="…", size=…)`.

A `SurfaceFile` digest already covers the CAD blocks in the captured bytes, including when `cad_data = false`.
When the parameters contain a constructed mesh shape, its digest includes the stored corner curvatures if present.
The digest uses the stored vertex normals, including the zero entries marking geometric fallback in a mixed
3-D mesh. The encoding is unchanged, so a constructed shape keeps its digest when its stored data is unchanged.
A `SurfaceFile` key still names the same bytes. Recompute cached file-based runs affected by the new 3-D normal
or curvature handling, or by the switch from vertex-averaged to per-corner curvature in Core 0.12.2.
Use a fresh checkpoint directory for those runs or move the old checkpoint aside. The old checkpoint still
matches the file-based hash and restores the old grid's wall data.

A `SurfaceFile` keeps an immutable snapshot. Its `bytes` property returns a copy. HyperCloud caches meshes and shapes
by digest and options and gives each caller its own copy of the shape.

### Restart from a checkpoint

A checkpoint ([`set_checkpointing!`](@ref)) is named by the parameter hash, which contains the digest. A resumed run
is rebuilt from its configuration, as every run is: the `SurfaceFile` must be made again from a file with the same
content, which may now be at another path, and the grid is the one the interrupted run had. A file with other
content gives another hash and starts a run of its own rather than resuming one that doesn't belong to it. The
checkpoint does not hold the mesh: a configuration whose file is gone can't be built (its identity needs the content).
A checkpoint of a file with corner curvature data written by an earlier HyperCloud release holds vertex-averaged
wall curvatures and is resumed all the same; see the upgrade note above.

## Boundary conditions by name

The tags of a surface are its patch numbers plus `tag_offset`: patch `k` has the tag `tag_offset + k`. The patch
numbers are the order of the physical groups' tags in an MSH file (not the group tags themselves) and the order of
the solids in an STL file; `read_surface_mesh(file)` prints the table. Choose `tag_offset` so that the mesh's tags
don't collide with those of the other pieces (a box has the tags 1 to `2D`). Keep offsets small and tags
compact. HyperCloudCore sizes its moving-piece arrays by the maximum tag, so sparse, high tags can use substantial memory.

`:Grid_bc` accepts a dictionary with `String` keys for named boundaries (PDEStudioCore wants the keys of one dictionary
to have one type). Supply the dictionary directly in the parameters.

| Key | Tags |
|:----|:-----|
| `"7"` | the tag 7 (an integer key works as before, in a `Dict` of integers) |
| `"bracket"` | every patch of the surface `bracket` |
| `"bracket/inlet"` | the patch named `inlet` |
| `"bracket/3"` | the third patch (when no patch is named `3`) |

An explicit tag overrides a patch, and a patch overrides a whole surface. Two keys of the same kind for one tag
are an error. Errors for unknown or ambiguous names list the available names. Use patch numbers for unnamed patches
or when several patches have the same name.

Names follow the final tags through CSG, motion and integer `Tagged` wrappers. A named condition can apply to a tag
only when every boundary with that tag belongs to the selection. For example, after `Tagged(surface_mesh("bracket"), 8)`,
`"bracket"` selects all of tag 8. To select a single patch of that mesh, preserve distinct patch tags with
`tag_offset`. When several shapes share a tag, use distinct offsets to assign different conditions, or an explicit tag
key to assign one condition to all of them. Use explicit tag keys with callable `Tagged` or custom shapes whose tag
ownership HyperCloud cannot determine.

## Converting CAD files: `cad2surf`

[cad2surf](https://github.com/industrial-math/cad2surf) is a separate command-line program (Python, run with
[uv](https://docs.astral.sh/uv/)) in its own repository. It turns a CAD solid (STEP, IGES, BREP, a build123d part
script) into a tagged MSH file for [`read_surface_mesh`](@ref) and `:Grid_surfaces`. HyperCloud never loads it, and
its Python dependencies are not Julia dependencies. Install it from the repository (it is to be published on PyPI
once released):

```bash
uvx --from git+https://github.com/industrial-math/cad2surf cad2surf part.step part.msh --h 2    # 3-D surface
uvx --from git+https://github.com/industrial-math/cad2surf cad2surf part.step part_2d.msh --h 1 --section z=0   # 2-D section
# or in a clone of the repository: uv run cad2surf …
```

The options (edge length, units, face names, sections, previews), the checks it runs and its limits are described
in the [cad2surf README](https://github.com/industrial-math/cad2surf#readme). The repository has two example parts
with their generated meshes:

- a channel `[0, 4] × [0, 1] × [-0.5, 0.5]` minus a cylinder of diameter 0.25 through `(1, 0.5)` along `z`, as the
  fluid region, with the faces `inlet`, `outlet`, `bottom`, `top`, `back`, `front`, `cylinder`
  (`cad2surf cylinder_channel.step cylinder_channel.msh --h 0.1` for the surface,
  `cad2surf cylinder_channel.step cylinder_channel_2d.msh --h 0.02 --section z=0` for the rectangle with a circular
  hole);
- a closed vessel (fluid inside) with torispherical heads, faces `shell`, `knuckle_left/right`,
  `crown_left/right` (`cad2surf vessel.step vessel.msh --h 0.05`).

```julia
params = Dict{Symbol, Any}(
    :Grid_domain   => :shape,
    :Grid_surfaces => Dict("channel" => SurfaceFile("cylinder_channel_2d.msh")),
    :Grid_shape    => "surface_mesh(\"channel\")",
    :Grid_Ns       => (160, 40),
    :Grid_bc       => Dict{String, AbstractBoundaryCondition}("channel/inlet" => FixedDirichlet(),
                          "channel/outlet" => ExtrapolationBC(1), "channel/top" => slip_wall(),
                          "channel/bottom" => slip_wall(), "channel/cylinder" => slip_wall()),
    # … the other namespaces as usual
)
```

### What HyperCloud relies on

HyperCloud reads only the MSH file, through the reader described above. Any tool that writes files with these
properties works; this is what cad2surf produces:

- **Format:** Gmsh MSH 2.2 or 4.1, ASCII (cad2surf writes 2.2). Surface elements only: 3-node triangles in 3-D,
  2-node lines in the plane `z = 0` in 2-D.
- **Patches:** one physical group per named CAD face, named in `$PhysicalNames`; every element belongs to exactly
  one group. The patch numbers (and with `tag_offset` the tags) follow the order of the group tags, so
  `"channel/inlet"` in `:Grid_bc` refers to the CAD face named `inlet`.
- **CAD data (optional):** the `$ElementNodeData` blocks `"cad_normal"` (3 components per element corner) and
  `"cad_principal_curvatures"` (`κ₁ κ₂ d₁ d₂`, 8 components, in 3-D; `κ`, 1 component, in 2-D), with `κ > 0` where
  the region is convex. Without them the mesh is used on its own.
- **The JSON sidecar** that cad2surf writes next to the mesh (units, settings, measures, checks) is for the user; HyperCloud
  does not read it.
- **Units:** the coordinates are in the file's units, nothing is guessed: `scale` in
  [`surface_mesh`](@ref)`(…; scale)` converts them to the run's units (e.g. `scale = 1e-3` for millimetres in a run
  in metres) and divides the curvatures.
- **Orientation:** the mesh bounds the region it describes, and the normals point out of it, i.e. out of the fluid
  when the solid is the fluid region. For flow around a body, either convert the fluid (the channel minus the body)
  or subtract a body mesh in `:Grid_shape`.
## Reference

```@docs
SurfaceFile
surface_mesh
read_surface_mesh
```
