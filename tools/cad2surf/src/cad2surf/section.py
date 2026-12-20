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
    m = re.fullmatch(r"([xyz])=([-+0-9.eE]+)", s)
    if m:
        ax, c = m.group(1), float(m.group(2)) * to_model
        i = "xyz".index(ax)
        o = np.zeros(3)
        o[i] = c
        n = np.eye(3)[i]
        xd = np.eye(3)[(i + 1) % 3]
        return o, n, xd
    m = re.fullmatch(r"point=\(([^)]*)\),?normal=\(([^)]*)\)", s)
    if m:
        o = np.array([float(v) for v in m.group(1).split(",")]) * to_model
        n = np.array([float(v) for v in m.group(2).split(",")])
        if o.shape != (3,) or n.shape != (3,) or np.linalg.norm(n) == 0:
            raise Cad2SurfError(f"--section {text!r}: point and normal need three numbers each")
        n = n / np.linalg.norm(n)
        a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
        xd = a - (a @ n) * n
        return o, n, xd / np.linalg.norm(xd)
    raise Cad2SurfError(f"--section {text!r}: expected 'z=0' (or x=…, y=…) or 'point=(x,y,z) normal=(a,b,c)'")


def cut(model: Model, origin, normal, xdir, h: float, deflection: float, angle_deg: float = 18.0) -> Polyline:
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.BRepLProp import BRepLProp_CLProps
    from OCP.GCPnts import GCPnts_AbscissaPoint, GCPnts_TangentialDeflection, GCPnts_UniformAbscissa
    from OCP.Precision import Precision
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopoDS import TopoDS, TopoDS_Shape
    from OCP.gp import gp_Ax3, gp_Dir, gp_Pln, gp_Pnt

    from .geometry import bbox_diagonal, nearest_face, unique_subshapes
    from .surface import _Faces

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
    if not edges:
        raise Cad2SurfError("the plane does not cut the solid")
    diag = bbox_diagonal(model.shape)
    to2 = lambda x: np.array([(x - origin) @ xdir, (x - origin) @ ydir])   # noqa: E731

    pts, segs, faces, nrm, crv = [], [], [], [], []
    for e in edges:
        F = TopoDS_Shape()
        k = None
        if sec.HasAncestorFaceOn1(e, F):
            k = next((i for i, f in enumerate(model.faces) if f.IsSame(F)), None)
        if k is None:
            # the edge is an edge of the solid lying in the plane (e.g. the seam of a revolved face): the face whose
            # surface contains its midpoint
            c = BRepAdaptor_Curve(e)
            pm = c.Value((c.FirstParameter() + c.LastParameter()) / 2)
            k, d = nearest_face(model.faces, (pm.X(), pm.Y(), pm.Z()))
            if k is None or d > 1e-7 * diag:
                raise Cad2SurfError("a section edge belongs to no face of the solid")
        c = BRepAdaptor_Curve(e)
        u0, u1 = c.FirstParameter(), c.LastParameter()
        L = GCPnts_AbscissaPoint.Length_s(c, u0, u1)
        if L <= 1e-12 * diag:
            continue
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
        P, N, K = [], [], []
        for u in us:
            props = BRepLProp_CLProps(c, u, 2, 1e-12)
            p = props.Value()
            x = np.array([p.X(), p.Y(), p.Z()])
            uv, _ = fd.project(k, x)
            n3, _ = fd.props(k, uv)
            n2 = np.array([n3 @ xdir, n3 @ ydir])
            if np.linalg.norm(n2) < 1e-9:
                raise Cad2SurfError(f"the CAD face {k + 1} is tangent to the section plane")
            n2 /= np.linalg.norm(n2)
            kap = 0.0
            if props.IsTangentDefined():
                kk = props.Curvature()
                if kk > 1e-12:
                    cc = gp_Pnt()
                    props.CentreOfCurvature(cc)
                    offset = np.array([cc.X(), cc.Y(), cc.Z()]) - x
                    toc = np.array([offset @ xdir, offset @ ydir])
                    kap = kk if toc @ n2 < 0 else -kk      # centre on the inner side: convex region
            P.append(to2(x))
            N.append(n2)
            K.append(kap)
        for i in range(len(us) - 1):
            a, b = P[i], P[i + 1]
            d = b - a
            right = np.array([d[1], -d[0]])
            nm = N[i] + N[i + 1]
            ia, ib = len(pts) + i, len(pts) + i + 1
            if right @ nm >= 0:
                segs.append((ia, ib))
                nrm.append((N[i], N[i + 1]))
                crv.append((K[i], K[i + 1]))
            else:
                segs.append((ib, ia))
                nrm.append((N[i + 1], N[i]))
                crv.append((K[i + 1], K[i]))
            faces.append(k)
        pts.extend(P)
    X, segs = _weld2(np.array(pts), np.array(segs), 1e-9 * diag)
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
    s = index[segs]
    keep = s[:, 0] != s[:, 1]
    if not keep.all():
        raise Cad2SurfError("a section segment is shorter than the welding tolerance")
    return np.array(out), s


def check_polyline(X, segs, source="section"):
    """Check that the segments form closed, noncrossing loops with positive total area."""
    n = len(X)
    starts = np.bincount(segs[:, 0], minlength=n)
    ends = np.bincount(segs[:, 1], minlength=n)
    bad = int(np.sum((starts != 1) | (ends != 1)))
    if bad:
        raise Cad2SurfError(f"{source}: not a set of closed, consistently oriented loops ({bad} vertices do not start "
                            "and end exactly one segment)")
    _check_segment_intersections(X, segs, source)
    area = polyline_area(X, segs)
    if area <= 0:
        raise Cad2SurfError(f"{source}: the polyline points inward (area {area:g} <= 0)")
    loops = _count_loops(segs, n)
    return dict(n_vertices=int(n), n_segments=int(len(segs)), area=float(area), loops=loops, closed=True,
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


def _count_loops(segs, n):
    nxt = -np.ones(n, dtype=np.int64)
    nxt[segs[:, 0]] = segs[:, 1]
    seen = np.zeros(n, bool)
    loops = 0
    for s in segs[:, 0]:
        if seen[s]:
            continue
        loops += 1
        v = s
        while not seen[v]:
            seen[v] = True
            v = nxt[v]
    return loops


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
