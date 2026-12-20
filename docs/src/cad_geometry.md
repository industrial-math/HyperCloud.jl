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
`κ` (1 component), as `$ElementData` (per element) or `$ElementNodeData` (per corner). Every vertex gets the normalised
mean of its corner normals and the mean of its curvature samples (in 3-D the matrix `κ₁ d₁ d₁' + κ₂ d₂ d₂'`), with
`κ > 0` where the region is convex. HyperCloudCore uses them where they agree with the facets (see its page).
Curvatures without principal directions (2 components in 3-D) are refused.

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

A `SurfaceFile` keeps an immutable snapshot. Its `bytes` property returns a copy. HyperCloud caches meshes and shapes
by digest and options and gives each caller its own copy of the shape.

### Restart from a checkpoint

A checkpoint ([`set_checkpointing!`](@ref)) is named by the parameter hash, which contains the digest. A resumed run
is rebuilt from its configuration, as every run is: the `SurfaceFile` must be made again from a file with the same
content, which may now be at another path, and the grid is the one the interrupted run had. A file with other
content gives another hash and starts a run of its own rather than resuming one that doesn't belong to it. The
checkpoint does not hold the mesh: a configuration whose file is gone can't be built (its identity needs the content).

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

`tools/cad2surf/` in this repository is a separate command-line program (Python, run with
[uv](https://docs.astral.sh/uv/)) that turns a CAD solid into a tagged MSH file for [`read_surface_mesh`](@ref) and
`:Grid_surfaces`. HyperCloud never loads it, and its Python dependencies (build123d, cadquery-ocp, numpy, Pillow) are
not Julia dependencies. The CAD kernel is OpenCASCADE through cadquery-ocp; gmsh is not needed.

```bash
cd tools/cad2surf
uv run cad2surf part.step part.msh --h 2                      # 3-D: closed, outward triangle surface
uv run cad2surf part.step part_2d.msh --h 1 --section z=0     # 2-D: the cut with the plane z = 0, a closed polyline
uv run cad2surf part.brep part.msh --h 2 --units mm --names faces.json --preview part.png
uv run pytest                                                  # the converter's tests (offline)
```

**The default `--split curved` bounds edges touching curved faces.** Edges entirely on planar faces can be much
longer than `h`. The example channel at `h = 0.05` has planar edges about `82h` long. Use `--split all` to apply
the bound to every edge. The sidecar reports `checks.max_edge_by_face_type` in output units.

| Option | Meaning |
|:-------|:--------|
| input | STEP (`.step`, `.stp`), IGES (`.iges`, `.igs`), BREP (`.brep`), a build123d part script (`.py`, defines `part`, optionally `units` and `face_names`), or STL (`.stl`: one patch, no CAD data, checked but not remeshed) |
| `--h` | target edge length in the output units: edges on curved faces are split to at most `h` (new vertices on the CAD surface); the chordal deflection is `h/50` |
| `--deflection`, `--angle` | chordal deflection (default `h/50`) and angular deflection (default 18°) for 3-D tessellation and 2-D section sampling |
| `--split` | `curved` (default: edges touching a curved face), `all` (every edge, also on planes), `none` (BRepMesh as it is) |
| `--units` | the input's length unit. Required for BREP, STL and part scripts without `units`. For STEP and IGES, cad2surf reads the file's declaration and rejects a conflicting `--units` |
| `--out-units` | the unit of the written coordinates (default: the input's); the run's `scale` in [`surface_mesh`](@ref) then does the rest |
| `--names` | face names: a JSON object `{"1": "inlet", …}` (CAD face numbers from a 3-D sidecar) or `{"inlet": [x, y, z], "walls": [[…], […]]}` (a point in the interior of each face, in the input's units). Default: the face names of the STEP file (`ADVANCED_FACE('inlet', …)`), else `face<k>`. One patch (tag) per distinct name, numbered in the order of the CAD faces |
| `--section` | 2-D mode: `z=0`, `x=…`, `y=…` or `point=(x,y,z) normal=(a,b,c)`. The plane point uses input units. The cut becomes 2-node lines in `z = 0` (plane coordinates `(x, y)` for `z=c`, `(y, z)` for `x=c`, `(z, x)` for `y=c`), each segment tagged with the CAD face it comes from |
| `--preview` | a `.png` path for an image of the result (patches coloured, with the names) |
| `--no-cad-data`, `--digits` | omit the CAD blocks; positive number of significant digits for the CAD blocks (default 10) |

The output is MSH 2.2 ASCII with one physical group per name. The optional `"cad_normal"` and
`"cad_principal_curvatures"` blocks store the normal and curvature at each triangle corner in 3-D and each segment
endpoint in 2-D. Positive curvature indicates a convex boundary. Section curvature comes from the original face's
normal curvature along the section tangent, divided by the in-plane length of the unit CAD normal. At singular CAD
poles, the 3-D surface estimates the normal from incident facets. A section uses the one-sided section tangent for
the normal and samples the original CAD face on the incident segment for curvature.

Both JSON sidecars record the source and SHA-256, units and scale, meshing settings, bounding box, and CAD and mesh
measures. The 3-D CAD sidecar gives volumes, areas, and a numbered face table with names, tags, surface types, areas
and element counts. Its checks also report CAD normal diagnostics when CAD data are enabled, including pole
fallbacks in `checks.corner_normal_fallback`. The 2-D sidecar gives section areas, the distinct cut-face names
(`cut_faces`), and the mesh length per patch (`patch_lengths`). Run a 3-D conversion to look up CAD face numbers
for a `--names` mapping.

The converter refuses crossing section segments, section loops with incorrect orientation, intersections and
contacts between mesh shells or between nonadjacent facets of one shell, and nonmanifold edges and vertex fans. Outer shells must point outward, while cavity shells
must point into the cavity. A cut along a shared CAD edge requires the incident faces to have the same patch name.
Input CAD, mapping, MSH, sidecar and preview paths must refer to distinct files. All output files are staged before
replacing their destinations. Mapping points must select a single face and agree on its name. An explicit name can
be shared by several faces, but it cannot collide with an automatically generated name. Patch names must fit on
one line and may contain apostrophes. Double quotes are rejected.

The region is the solid itself, and the normals point out of it. For flow around a body, model the **fluid** as the
solid (the channel minus the body), or subtract a body mesh in `:Grid_shape`.

**Examples** (`tools/cad2surf/examples/`, regenerated by `make_examples.sh`; the scripts are build123d):

- `cylinder_channel.py`: the channel `[0, 4] × [0, 1] × [-0.5, 0.5]` minus a cylinder of diameter 0.25 through
  `(1, 0.5)` along `z`, as the fluid region, with the faces `inlet`, `outlet`, `bottom`, `top`, `back`, `front`,
  `cylinder`. The section `z=0` is the rectangle with a circular hole.
- `vessel.py`: a closed vessel (fluid inside) of radius 0.5 and straight length 1 with torispherical heads (crowns
  of radius 1, knuckles of radius 0.15 = 3 h at h = 0.05), faces `shell`, `knuckle_left/right`, `crown_left/right`.
- `check.jl` loads the meshes with the readers, builds particle grids with the named boundary conditions and runs a
  short 2-D Euler flow past the cylinder (`julia --project=<environment with HyperCloud> tools/cad2surf/examples/check.jl`).

```julia
params = Dict{Symbol, Any}(
    :Grid_domain   => :shape,
    :Grid_surfaces => Dict("channel" => SurfaceFile("tools/cad2surf/examples/cylinder_channel_2d.msh")),
    :Grid_shape    => "surface_mesh(\"channel\")",
    :Grid_Ns       => (160, 40),
    :Grid_bc       => Dict{String, AbstractBoundaryCondition}("channel/inlet" => FixedDirichlet(),
                          "channel/outlet" => ExtrapolationBC(1), "channel/top" => slip_wall(),
                          "channel/bottom" => slip_wall(), "channel/cylinder" => slip_wall()),
    # … the other namespaces as usual
)
```

**Limits.**

- One solid per file: no assemblies, no multi-body parts (fuse them in the CAD program); the solid must be valid
  (`BRepCheck_Analyzer`) and its faces must share their edges. Only faces belonging to that solid are converted.
- On a ball of radius `r`, the volume error is about `1.4 δ/r` for deflection `δ`. With the default `δ = h/50`,
  aiming below `5e-3` needs `h ≲ r/6` on doubly curved faces.
- The example helper `write_step` supports `mm`, `m`, `cm`, `um`, `in` and `ft`. OpenCASCADE's writer
  silently declares millimetres when asked for decimetres, so the helper rejects `dm`. The reader uses the unit
  declared by the file. If you know the intended unit, pass `--units` to check the declaration.
- HyperCloud's reader averages the per-corner CAD curvatures per vertex. At a tangent seam (a plane meeting a
  fillet) the vertex then gets the mean of both sides; HyperCloudCore 0.12.2's per-corner input
  (`corner_curvatures`) is not used by the reader yet.
- The 2-D section is the cut of the 3-D solid; faces lying in the plane are refused (move the plane).
- ASCII and binary STL facet coordinates are read directly and welded by exact coordinate equality. STL carries
  no units or CAD normals or curvatures. The converter keeps the original facets in a single patch.

## Reference

```@docs
SurfaceFile
surface_mesh
read_surface_mesh
```
