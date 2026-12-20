"""Cylinder in a channel, as the FLUID region: the channel [0, 4] x [0, 1] x [-0.5, 0.5] minus a cylinder of
diameter 0.25 with its axis along z through (1, 0.5). The surface is the boundary of the fluid, outward = out of
the fluid (into the cylinder on its wall). Named faces: inlet (x = 0), outlet (x = 4), bottom (y = 0), top (y = 1),
back (z = -0.5), front (z = 0.5), cylinder. The section z = 0 is the 2-D case: the rectangle with a circular hole.

    uv run python examples/cylinder_channel.py            # writes examples/cylinder_channel.step
    uv run cad2surf examples/cylinder_channel.py out.msh --h 0.05   # or convert the script directly
"""

import os

from build123d import Align, Box, Cylinder, Location

L, H, W = 4.0, 1.0, 1.0          # length (x), height (y), depth (z)
D, XC, YC = 0.25, 1.0, 0.5        # cylinder diameter and centre
units = "m"                       # nondimensional in HyperCloud (scale = 1)

channel = Box(L, H, W, align=(Align.MIN, Align.MIN, Align.CENTER))
cylinder = Cylinder(D / 2, W).moved(Location((XC, YC, 0)))
part = channel - cylinder

# one point on each face (cad2surf.write_step names the faces in the STEP file; cad2surf reads them back)
face_names = {
    "inlet": [0, H / 2, 0.1], "outlet": [L, H / 2, 0.1], "bottom": [L / 2, 0, 0.1], "top": [L / 2, H, 0.1],
    "back": [L / 2, H / 4, -W / 2], "front": [L / 2, H / 4, W / 2], "cylinder": [XC - D / 2, YC, 0],
}

if __name__ == "__main__":
    from cad2surf import write_step

    assert part.is_valid and len(part.solids()) == 1
    write_step(part, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cylinder_channel.step"),
               face_names, units=units)
