"""Command line: ``uv run cad2surf part.step part.msh --h 2`` (see ``--help``)."""

from __future__ import annotations

import argparse
import sys

from .geometry import UNITS, Cad2SurfError

EPILOG = """
examples:
  cad2surf channel.step channel.msh --h 0.05                 # 3-D surface, units from the STEP file
  cad2surf channel.step channel_2d.msh --h 0.02 --section z=0  # 2-D section polyline (plane coordinates x, y)
  cad2surf part.brep part.msh --h 1 --units mm --names faces.json --preview part.png
  cad2surf cylinder_channel.py channel.msh --h 0.05           # a build123d part script (defines `part`)

The output is Gmsh MSH 2.2 ASCII (one physical group per face name) for HyperCloud's read_surface_mesh /
:Grid_surfaces, plus a JSON sidecar (same name, .json) with units, settings, CAD and mesh volumes and areas, and the
checks. The conversion fails with an error if the mesh is not closed, consistently oriented and outward.
"""


def main(argv=None):
    ap = argparse.ArgumentParser(prog="cad2surf", description="CAD solid -> tagged surface mesh (MSH) for HyperCloud",
                                 epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="STEP (.step/.stp), IGES (.iges/.igs), BREP (.brep), build123d part script (.py) "
                                  "or STL (.stl)")
    ap.add_argument("output", help="output MSH file; the sidecar is written next to it (.json)")
    ap.add_argument("--h", type=float, required=True, help="target edge length (output units): edges on curved "
                    "faces are split to <= h, the chordal deflection defaults to h/50")
    ap.add_argument("--units", choices=sorted(UNITS), help="unit of the input; required for BREP, STL and part "
                    "scripts without `units`; read from STEP and IGES (must agree if given)")
    ap.add_argument("--out-units", choices=sorted(UNITS), help="unit of the output coordinates (default: the input's)")
    ap.add_argument("--names", help="JSON mapping of face names: {\"1\": \"inlet\", ...} by CAD face number, or "
                    "{\"inlet\": [x, y, z], ...} by a point on the face (input units). Default: STEP face names, "
                    "else face<k>")
    ap.add_argument("--section", help="2-D mode: cut with a plane, 'z=0' (x=c, y=c) or "
                    "'point=(x,y,z) normal=(a,b,c)'; writes a closed polyline of 2-node lines in z = 0")
    ap.add_argument("--deflection", type=float, help="chordal deflection (output units; default h/50)")
    ap.add_argument("--angle", type=float, default=18.0, help="angular deflection in degrees (default 18)")
    ap.add_argument("--split", choices=("curved", "all", "none"), default="curved",
                    help="which edges are split to <= h: those touching a curved face (default), all, none")
    ap.add_argument("--no-cad-data", action="store_true", help="omit the cad_normal / cad_principal_curvatures blocks")
    ap.add_argument("--preview", help="write a PNG preview to this path")
    ap.add_argument("--digits", type=int, default=10, help="positive number of significant digits for the CAD data blocks (default 10)")
    a = ap.parse_args(argv)
    from .convert import convert

    try:
        meta = convert(a.input, a.output, a.h, units=a.units, out_units=a.out_units, names=a.names,
                       section=a.section, deflection=a.deflection, angle=a.angle, split=a.split,
                       cad_data=not a.no_cad_data, preview=a.preview, digits=a.digits)
    except Cad2SurfError as e:
        print(f"cad2surf: error: {e}", file=sys.stderr)
        return 2
    c = meta["checks"]
    pts = ", ".join(f"{t} {n}" for t, n in meta["patches"].items())
    if meta["mode"] == "3d":
        print(f"{a.output}: {c['n_triangles']} triangles, {c['n_vertices']} vertices, closed and outward; "
              f"volume {meta['mesh_volume']:.6g} {meta['units']['output']}^3"
              + (f" (CAD {meta['cad_volume']:.6g}, rel. err {c['volume_rel_err']:.1e})" if "cad_volume" in meta else "")
              + f"; patches: {pts}")
    else:
        print(f"{a.output}: {c['n_segments']} segments in {c['loops']} loop(s), area {c['area']:.6g} "
              f"(CAD {meta['cad_section_area']:.6g}, rel. err {c['area_rel_err']:.1e}); patches: {pts}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
