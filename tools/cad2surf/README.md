# cad2surf

CAD solid → tagged surface mesh (Gmsh MSH 2.2 ASCII + JSON sidecar) for HyperCloud.jl's `read_surface_mesh` and
`:Grid_surfaces`. A separate program: HyperCloud never loads it, and its Python dependencies are not Julia
dependencies. CAD kernel: OpenCASCADE through cadquery-ocp (build123d 0.14 for the part scripts; no gmsh).

```bash
uv run cad2surf examples/cylinder_channel.step out.msh --h 0.05                 # 3-D surface
uv run cad2surf examples/cylinder_channel.step out_2d.msh --h 0.02 --section z=0  # 2-D section polyline
uv run cad2surf --help
uv run pytest                                                                     # tests (offline once synced)
bash examples/make_examples.sh                                                    # regenerate the examples
julia --project=<env with HyperCloud> -t 4 examples/check.jl                      # load them in HyperCloud
```

CI: the workflow `Python (cad2surf)` (`.github/workflows/python.yml`) runs `uv sync --locked` and `uv run pytest -q`
on Ubuntu when `tools/cad2surf/` changes, and regenerates the examples in an informational job that warns when the
meshes are no longer byte-identical to the committed ones.

Python API: `from cad2surf import convert, load, write_step`; `convert(src, out, h, *, units, out_units, names,
section, deflection, angle, split, cad_data, preview)` returns the sidecar as a dict and raises `Cad2SurfError` for
refused inputs and failed checks. `write_step(part, path, face_names, units)` writes a build123d part with face
names (`ADVANCED_FACE('inlet', …)`), which cad2surf reads back.

Options, the output format, the examples and the limits are documented on the page "Geometry from CAD Files" of
HyperCloud's documentation (`docs/src/cad_geometry.md`).

| File | |
|:--|:--|
| `src/cad2surf/geometry.py` | reading STEP/IGES/BREP/scripts/STL, units, face names, `write_step` |
| `src/cad2surf/surface.py` | 3-D: BRepMesh, exact welding, split of curved-face edges to `h` with Delaunay flips, CAD data per corner, checks |
| `src/cad2surf/section.py` | 2-D: plane section, discretisation, orientation, CAD data per segment end, checks |
| `src/cad2surf/msh.py`, `preview.py`, `convert.py`, `cli.py` | the writer, the PNG preview, the conversion, the command line |
| `examples/` | `cylinder_channel.py`, `vessel.py` (build123d), their STEP files and meshes, `make_examples.sh`, `check.jl` |
