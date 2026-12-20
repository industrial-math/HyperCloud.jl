"""Closed vessel, as the FLUID region (inside): a cylindrical shell of radius 0.5 and straight length 1 along x with
torispherical (domed) heads: spherical crowns of radius 1 joined to the shell by knuckles (tori) of radius 0.15
(>= 3 h for h <= 0.05). Every face is curved and the seams shell/knuckle/crown are tangent: the case where the CAD
curvature per triangle corner matters. Named faces: shell, knuckle_left, knuckle_right, crown_left, crown_right.
The section z = 0 is the 2-D case: the vessel's profile.

Why domed ends and not two chambers joined by an orifice: the domed vessel exercises tangent seams between three
surface types with a known volume, and has no thin feature; an orifice would have to be >= ~5 particle spacings
wide to be resolved at all (HyperCloud's thin-wall limit), which makes a coarse example misleading.

    uv run python examples/vessel.py                      # writes examples/vessel.step
"""

import math
import os

from build123d import Axis, BuildLine, BuildSketch, Line, Plane, ThreePointArc, make_face, revolve

R, LS = 0.5, 1.0          # shell radius and straight length
RC, RK = 1.0, 0.15        # crown radius and knuckle radius
units = "m"

# The meridian profile in the plane z = 0 (x along the axis, y the radius), revolved about the x axis. Right head:
# knuckle centre K = (LS/2, R - RK), crown centre C = (XC, 0) with |K - C| = RC - RK (tangent arcs).
XC = LS / 2 - math.sqrt((RC - RK) ** 2 - (R - RK) ** 2)
K = (LS / 2, R - RK)
_d = math.hypot(K[0] - XC, K[1])
T = (XC + RC * (K[0] - XC) / _d, RC * K[1] / _d)          # tangent point knuckle / crown
APEX = XC + RC


def _mid(c, r, p, q):
    """The point of the circle (centre c, radius r) halfway (in angle) between p and q."""
    a = math.atan2(p[1] - c[1], p[0] - c[0])
    b = math.atan2(q[1] - c[1], q[0] - c[0])
    m = (a + b) / 2
    return (c[0] + r * math.cos(m), c[1] + r * math.sin(m))


def _mirror(p):
    return (-p[0], p[1])


with BuildSketch(Plane.XY) as profile:
    with BuildLine():
        Line((-APEX, 0), (APEX, 0))
        ThreePointArc((APEX, 0), _mid((XC, 0), RC, (APEX, 0), T), T)
        ThreePointArc(T, _mid(K, RK, T, (LS / 2, R)), (LS / 2, R))
        Line((LS / 2, R), (-LS / 2, R))
        ThreePointArc((-LS / 2, R), _mirror(_mid(K, RK, T, (LS / 2, R))), _mirror(T))
        ThreePointArc(_mirror(T), _mirror(_mid((XC, 0), RC, (APEX, 0), T)), (-APEX, 0))
    make_face()
part = revolve(profile.sketch, Axis.X, 360)

# a point on each face
_kn = _mid(K, RK, T, (LS / 2, R))
face_names = {"shell": [0, 0, R], "crown_right": [APEX, 0, 0], "crown_left": [-APEX, 0, 0],
              "knuckle_right": [_kn[0], 0, _kn[1]], "knuckle_left": [-_kn[0], 0, _kn[1]]}

if __name__ == "__main__":
    from cad2surf import write_step

    assert part.is_valid and len(part.solids()) == 1
    write_step(part, os.path.join(os.path.dirname(os.path.abspath(__file__)), "vessel.step"), face_names,
               units=units)
