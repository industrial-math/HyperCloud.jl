"""2-D: the cut of the solid by a plane -> closed, tagged polyline (outward normal on the right, outer loops
counter-clockwise, holes clockwise) in the plane's own coordinates, with CAD normals and curvatures per segment end.

Each section edge comes from one CAD face (its ancestor), whose tag it keeps. Edges are discretised to at most h,
with the chordal deflection and the turning angle per segment bounded as in 3-D.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from itertools import product

import numpy as np

from .geometry import Cad2SurfError, Model
from .surface import _Faces


@dataclass
class Polyline:
    X: np.ndarray                 # (n, 2) vertices in the plane coordinates (model units)
    segs: np.ndarray              # (m, 2)
    face: np.ndarray              # (m,) CAD face index (0-based)
    normals: np.ndarray           # (m, 2, 2) outward in-plane unit normal at both ends
    curv: np.ndarray              # (m, 2) curvature at both ends (> 0 where the region is convex)
    plane: dict = field(default_factory=dict)
    info: dict = field(default_factory=dict)


def parse_plane(text: str, to_model: float = 1.0):
    """'z=0', 'x=1.5', 'y=-2' or 'point=(px,py,pz) normal=(nx,ny,nz)'; coordinates in the units of the input (scaled to
    model units by `to_model`). Returns (origin, normal, xdir) of a right-handed plane frame. For 'z=c' the plane
    coordinates are (x, y); for 'x=c' (y, z); for 'y=c' (z, x)."""
    s = text.replace(" ", "")
    m = re.fullmatch(r"([xyz])=(.+)", s)
    if m:
        ax, value = m.groups()
        try:
            c = float(value) * to_model
        except ValueError:
            c = np.nan
        if not np.isfinite(c):
            raise Cad2SurfError(f"--section {text!r}: plane coordinate must be a finite number")
        i = "xyz".index(ax)
        o = np.zeros(3)
        o[i] = c
        n = np.eye(3)[i]
        xd = np.eye(3)[(i + 1) % 3]
        return o, n, xd
    m = re.fullmatch(r"point=\(([^)]*)\),?normal=\(([^)]*)\)", s)
    if m:
        error = f"--section {text!r}: point and normal need three finite numbers each and a nonzero normal"
        try:
            o = np.array([float(v) * to_model for v in m.group(1).split(",")])
            n = np.array([float(v) for v in m.group(2).split(",")])
        except ValueError:
            raise Cad2SurfError(error) from None
        if o.shape != (3,) or n.shape != (3,) or not np.isfinite(o).all() or not np.isfinite(n).all():
            raise Cad2SurfError(error)
        scale = np.abs(n).max()
        if scale == 0:
            raise Cad2SurfError(error)
        n /= scale
        n /= np.linalg.norm(n)
        a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
        xd = a - (a @ n) * n
        return o, n, xd / np.linalg.norm(xd)
    raise Cad2SurfError(f"--section {text!r}: expected 'z=0' (or x=…, y=…) or 'point=(x,y,z) normal=(a,b,c)'")


def cut(model: Model, origin, normal, xdir, h: float, deflection: float, angle_deg: float = 18.0) -> tuple[Polyline, _Faces]:
    from OCP.BRep import BRep_Tool
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.BRepLProp import BRepLProp_CLProps
    from OCP.GCPnts import GCPnts_AbscissaPoint, GCPnts_TangentialDeflection, GCPnts_UniformAbscissa
    from OCP.Precision import Precision
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopoDS import TopoDS, TopoDS_Shape
    from OCP.gp import gp_Ax3, gp_Dir, gp_Pln, gp_Pnt

    from .geometry import bbox_diagonal, unique_subshapes

    origin, normal, xdir = (np.asarray(v, float) for v in (origin, normal, xdir))
    ydir = np.cross(normal, xdir)
    pln = gp_Pln(gp_Ax3(gp_Pnt(*origin), gp_Dir(*normal), gp_Dir(*xdir)))
    fd = _Faces(model.faces)
    for k, plane_face in enumerate(fd.planar):
        if plane_face:
            p = fd.adaptors[k].Plane()
            if (p.Axis().Direction().IsParallel(pln.Axis().Direction(), Precision.Angular_s())
                    and p.Distance(gp_Pnt(*origin)) <= Precision.Confusion_s()):
                raise Cad2SurfError(f"the section plane contains the CAD face {k + 1} ({model.face_names[k]}); "
                                    "move the plane off the face")
    sec = BRepAlgoAPI_Section(model.shape, pln, False)
    sec.ComputePCurveOn1(True)
    sec.Approximation(False)
    sec.Build()
    if not sec.IsDone():
        raise Cad2SurfError("the section failed (BRepAlgoAPI_Section)")
    edges = [TopoDS.Edge(e) for e in unique_subshapes(sec.Shape(), TopAbs_EDGE)]
    edges = [e for e in edges if not BRep_Tool.Degenerated_s(e)]
    if not edges:
        raise Cad2SurfError("the plane does not cut the solid")
    diag = bbox_diagonal(model.shape)
    weld_tol = 1e-9 * diag
    to2 = lambda x: np.array([(x - origin) @ xdir, (x - origin) @ ydir])   # noqa: E731

    def section_props(k, point):
        uv, _ = fd.project(k, point)
        n3, principal = fd.props(k, uv) if uv is not None else (None, None)
        face = f"CAD face {k + 1} ({model.face_names[k]})"
        if n3 is None or principal is None or not np.isfinite(principal).all():
            raise Cad2SurfError(f"cannot evaluate section curvature on {face}")
        n2 = np.array([n3 @ xdir, n3 @ ydir])
        length = np.linalg.norm(n2)
        if length < 1e-9:
            raise Cad2SurfError(f"the {face} is tangent to the section plane")
        # Euler's formula on the original CAD face. The section tangent is
        # perpendicular to both normals, independent of the OCC section approximation.
        tangent = np.cross(normal, n3) / length
        kap = principal[:2] @ (principal[2:].reshape(2, 3) @ tangent) ** 2 / length
        if not np.isfinite(kap) or (kap == 0 and np.all(principal[:2] > 0)):
            raise Cad2SurfError(f"cannot evaluate section curvature on {face}")
        return n2 / length, kap

    face_edges = None
    pts, segs, faces, nrm, crv = [], [], [], [], []
    for e in edges:
        ancestor = TopoDS_Shape()
        k = None
        if sec.HasAncestorFaceOn1(e, ancestor):
            k = next((i for i, f in enumerate(model.faces) if f.IsSame(ancestor)), None)
        if k is None:
            # An edge already on the solid can survive the section as-is or be split
            # by OCC. Recover all of its incident faces, including a seam on one face.
            if face_edges is None:
                face_edges = []
                for f in model.faces:
                    originals = unique_subshapes(f, TopAbs_EDGE)
                    face_edges.append(originals + [new for old in originals for new in sec.Modified(old)])
            incident = [i for i, candidates in enumerate(face_edges) if any(e.IsSame(old) for old in candidates)]
            if not incident:
                raise Cad2SurfError("a section edge belongs to no face of the solid")
            if len({model.face_names[i] for i in incident}) > 1:
                labels = ", ".join(f"{i + 1} ({model.face_names[i]})" for i in incident)
                raise Cad2SurfError(f"ambiguous section edge along CAD faces {labels}; move the section plane "
                                    "off the shared edge or give the incident faces the same patch name")
            k = incident[0]
        c = BRepAdaptor_Curve(e)
        u0, u1 = c.FirstParameter(), c.LastParameter()
        L = GCPnts_AbscissaPoint.Length_s(c, u0, u1)
        if L <= weld_tol:
            raise Cad2SurfError(f"a section edge is shorter than the welding tolerance on CAD face "
                                f"{k + 1} ({model.face_names[k]})")
        # OCC's angular test compares two half-chords. Use half the total turning budget and
        # retain its adaptive breakpoints when imposing the arc-length limit.
        td = GCPnts_TangentialDeflection(c, u0, u1, np.radians(angle_deg) / 2, deflection, 2)
        params = [td.Parameter(i) for i in range(1, td.NbPoints() + 1)]
        us = [params[0]]
        for a, b in zip(params, params[1:]):
            length = GCPnts_AbscissaPoint.Length_s(c, a, b)
            n = int(np.ceil(length / h - 1e-9))
            if n > 1:
                ua = GCPnts_UniformAbscissa(c, n + 1, a, b, 1e-12)
                if not ua.IsDone() or ua.NbPoints() != n + 1:
                    raise Cad2SurfError("discretising a section edge failed")
                us.extend(ua.Parameter(i) for i in range(2, n + 1))
            us.append(b)
        P, N, K, tangents = [], [], [], []
        poles = list(fd.poles(k))
        for u in us:
            x = np.array(c.Value(u).Coord())
            at_pole = any(np.linalg.norm(x - point) <= tol for point, tol in poles)
            tangent = None
            if at_pole:
                n2, kap = None, None
                props = BRepLProp_CLProps(c, u, 1, 1e-12)
                if props.IsTangentDefined():
                    direction = gp_Dir()
                    props.Tangent(direction)
                    t3 = np.array(direction.Coord())
                    tangent = np.array([t3 @ xdir, t3 @ ydir])
            else:
                n2, kap = section_props(k, x)
            P.append(to2(x))
            N.append(n2)
            K.append(kap)
            tangents.append(tangent)
        for i, (a, b) in enumerate(zip(P, P[1:])):
            d = b - a
            right = np.array([d[1], -d[0]])
            ends = (i, i + 1)
            known = [N[j] for j in ends if N[j] is not None]
            dot = right @ sum(known) if known else 0.0
            if dot == 0:
                x = np.array(c.Value((us[i] + us[i + 1]) / 2).Coord())
                mid, _ = section_props(k, x)
                dot = right @ mid
                if dot == 0:
                    raise Cad2SurfError(f"cannot orient a section segment on CAD face {k + 1}: no outward normal")
            if dot < 0:
                ends = ends[::-1]
            normals, curvatures = [], []
            for j in ends:
                n2, kap = N[j], K[j]
                if n2 is None:
                    # At a parametric pole use the one-sided tangent for orientation
                    # and sample the original face just inside this segment for curvature.
                    tangent = tangents[j] if tangents[j] is not None else d
                    n2 = np.array([tangent[1], -tangent[0]]) * np.sign(dot)
                    length = np.linalg.norm(n2)
                    if length == 0:
                        raise Cad2SurfError(f"the CAD face {k + 1} has an undefined section tangent at an endpoint")
                    n2 /= length
                    other = 2 * i + 1 - j
                    for fraction in (1e-4, 1e-3, 1e-2, 0.1, 0.5):
                        u = us[j] + fraction * (us[other] - us[j])
                        x = np.array(c.Value(u).Coord())
                        if all(np.linalg.norm(x - point) > tol for point, tol in poles):
                            _, kap = section_props(k, x)
                            break
                    if kap is None:
                        raise Cad2SurfError(f"cannot evaluate one-sided section curvature on CAD face {k + 1}")
                normals.append(n2)
                curvatures.append(kap)
            segs.append(tuple(len(pts) + j for j in ends))
            nrm.append(normals)
            crv.append(curvatures)
            faces.append(k)
        pts.extend(P)
    X, segs = _weld2(np.array(pts), np.array(segs), weld_tol)
    collapsed = np.flatnonzero(segs[:, 0] == segs[:, 1])
    if len(collapsed):
        k = faces[collapsed[0]]
        raise Cad2SurfError(f"a section segment collapsed during welding on CAD face {k + 1} ({model.face_names[k]})")
    pl = Polyline(X, segs, np.array(faces), np.array(nrm), np.array(crv),
                  plane=dict(origin=origin.tolist(), normal=normal.tolist(), xdir=xdir.tolist(), ydir=ydir.tolist()))
    return pl, fd


def _weld2(X, segs, tol):
    """Merges vertices within tol (the ends of adjacent section edges)."""
    out, index = [], np.empty(len(X), dtype=np.int64)
    cell = {}
    for i, x in enumerate(X):
        key = tuple(np.floor(x / tol).astype(np.int64)) if tol > 0 else tuple(x)
        found = -1
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for j in cell.get((key[0] + dx, key[1] + dy), ()):
                    if np.linalg.norm(out[j] - x) <= tol:
                        found = j
                        break
        if found < 0:
            found = len(out)
            out.append(x)
            cell.setdefault(key, []).append(found)
        index[i] = found
    return np.array(out), index[segs]


def check_polyline(X, segs, source="section"):
    """Check for closed, noncrossing loops with orientation alternating at each nesting depth."""
    n = len(X)
    if not np.isfinite(X).all():
        raise Cad2SurfError(f"{source}: section coordinates must be finite")
    if len(np.unique(X, axis=0)) != n:
        raise Cad2SurfError(f"{source}: section has duplicate vertices")
    starts = np.bincount(segs[:, 0], minlength=n)
    ends = np.bincount(segs[:, 1], minlength=n)
    bad = int(np.sum((starts != 1) | (ends != 1)))
    if bad:
        raise Cad2SurfError(f"{source}: not a set of closed, consistently oriented loops ({bad} vertices do not start "
                            "and end exactly one segment)")
    _check_segment_intersections(X, segs, source)
    loops = _loops(segs, n)
    polygons = [X[loop] for loop in loops]
    bounds = [(poly.min(0), poly.max(0)) for poly in polygons]
    for i, (lo, hi) in enumerate(bounds):
        poly = polygons[i]
        depth = sum(_inside_loop(poly[0], parent) for j, parent in enumerate(polygons)
                    if i != j and (bounds[j][0] <= lo).all() and (hi <= bounds[j][1]).all())
        edges = np.c_[np.arange(len(poly)), np.roll(np.arange(len(poly)), -1)]
        signed_area = polyline_area(poly, edges)
        if not np.isfinite(signed_area):
            raise Cad2SurfError(f"{source}: loop {i + 1} has non-finite area")
        if (depth % 2 == 0 and signed_area <= 0) or (depth % 2 == 1 and signed_area >= 0):
            direction = "clockwise" if depth % 2 else "counter-clockwise"
            raise Cad2SurfError(f"{source}: loop {i + 1} at nesting depth {depth} must run {direction} "
                                f"(signed area {signed_area:g})")
    area = polyline_area(X, segs)
    if not np.isfinite(area):
        raise Cad2SurfError(f"{source}: the polyline has non-finite area")
    if area <= 0:
        raise Cad2SurfError(f"{source}: the polyline points inward (area {area:g} <= 0)")
    return dict(n_vertices=int(n), n_segments=int(len(segs)), area=float(area), loops=len(loops), closed=True,
                oriented=True, outward=True)


def polyline_area(X, segs):
    a, b = X[segs[:, 0]] - X[0], X[segs[:, 1]] - X[0]
    return 0.5 * float(np.sum(a[:, 0] * b[:, 1] - b[:, 0] * a[:, 1]))


def _check_segment_intersections(X, segs, source):
    a, b = X[segs[:, 0]], X[segs[:, 1]]
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    mid = a + (b - a) / 2
    delta = b - a

    def tree(ids):
        lower, upper = lo[ids].min(0), hi[ids].max(0)
        if len(ids) <= 8:
            return lower, upper, ids, ()
        axis = np.argmax(np.ptp(mid[ids], axis=0))
        order = ids[np.argsort(mid[ids, axis])]
        half = len(ids) // 2
        return lower, upper, (), (tree(order[:half]), tree(order[half:]))

    def orient(d, v):
        return d[0] * v[1] - d[1] * v[0]

    root = tree(np.arange(len(segs)))
    for i in range(len(segs)):
        stack = [root]
        while stack:
            lower, upper, ids, children = stack.pop()
            if (hi[i] < lower).any() or (upper < lo[i]).any():
                continue
            stack.extend(children)
            for j in ids:
                if j <= i or (hi[i] < lo[j]).any() or (hi[j] < lo[i]).any():
                    continue
                p = orient(delta[i], a[j] - a[i])
                q = orient(delta[i], b[j] - a[i])
                r = orient(delta[j], a[i] - a[j])
                s = orient(delta[j], b[i] - a[j])
                if max(p, q) < 0 or min(p, q) > 0 or max(r, s) < 0 or min(r, s) > 0:
                    continue
                if set(segs[i]) & set(segs[j]):
                    # Adjacent edges may meet at their shared endpoint, but cannot double back.
                    if (p, q, r, s) != (0, 0, 0, 0) or not (np.minimum(hi[i], hi[j]) > np.maximum(lo[i], lo[j])).any():
                        continue
                raise Cad2SurfError(f"{source}: section segments {i + 1} and {j + 1} cross, touch or overlap")


def _loops(segs, n):
    nxt = -np.ones(n, dtype=np.int64)
    nxt[segs[:, 0]] = segs[:, 1]
    seen = np.zeros(n, bool)
    loops = []
    for v in segs[:, 0]:
        if seen[v]:
            continue
        loop = []
        while not seen[v]:
            loop.append(v)
            seen[v] = True
            v = nxt[v]
        loops.append(loop)
    return loops


def _inside_loop(point, polygon):
    # With intersections ruled out, a single vertex determines containment.
    # Count ray crossings using a half-open y interval to count shared corners once.
    a = polygon - point
    b = np.roll(a, -1, axis=0)
    crosses = (a[:, 1] > 0) != (b[:, 1] > 0)
    a, b = a[crosses], b[crosses]
    x = a[:, 0] - a[:, 1] * (b[:, 0] - a[:, 0]) / (b[:, 1] - a[:, 1])
    return np.count_nonzero(x > 0) % 2


def cad_section_area(model: Model, origin, normal, xdir):
    """Area of the plane's face inside the solid, computed independently of the polyline."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.gp import gp_Ax3, gp_Dir, gp_Pln, gp_Pnt

    from .geometry import bbox

    lo, hi = bbox(model.shape)
    center = lo + (hi - lo) / 2
    center -= ((center - origin) @ normal) * normal
    corners = np.array(list(product(*zip(lo, hi)))) - center
    xy = corners @ np.array([xdir, np.cross(normal, xdir)]).T
    margin = np.linalg.norm(hi - lo)
    xmin, ymin = xy.min(0) - margin
    xmax, ymax = xy.max(0) + margin
    pln = gp_Pln(gp_Ax3(gp_Pnt(*center), gp_Dir(*normal), gp_Dir(*xdir)))
    face = BRepBuilderAPI_MakeFace(pln, xmin, xmax, ymin, ymax).Face()
    com = BRepAlgoAPI_Common(face, model.shape)
    if not com.IsDone() or com.Shape().IsNull():
        raise Cad2SurfError(f"{model.source}: failed to intersect the reference plane with the CAD solid")
    g = GProp_GProps()
    BRepGProp.SurfaceProperties_s(com.Shape(), g)
    area = g.Mass()
    if not np.isfinite(area) or area <= 0:
        raise Cad2SurfError(f"{model.source}: the reference CAD section has no positive area")
    return area
