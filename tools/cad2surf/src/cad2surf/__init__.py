"""cad2surf: CAD solids (STEP, IGES, BREP, build123d part scripts; STL) -> tagged surface meshes (Gmsh MSH 2.2 ASCII)
for HyperCloud.jl's `read_surface_mesh` / `:Grid_surfaces`, with OpenCASCADE (cadquery-ocp) as the only CAD kernel.

    from cad2surf import convert
    meta = convert("channel.step", "channel.msh", h=0.05)                 # 3-D surface
    meta = convert("channel.step", "channel_2d.msh", h=0.02, section="z=0")  # 2-D section polyline
"""

__version__ = "0.1.0"

from .geometry import Cad2SurfError, load, write_step  # noqa: E402
from .convert import convert  # noqa: E402

__all__ = ["Cad2SurfError", "convert", "load", "write_step", "__version__"]
