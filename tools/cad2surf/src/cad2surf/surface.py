"""3-D: B-rep -> closed, outward, tagged triangle mesh with CAD normals and curvatures per triangle corner.

Route B of hyperclouddev-T72: OpenCASCADE's BRepMesh with an absolute chordal deflection and an angular deflection,
the per-face triangulations welded exactly (BRepMesh shares the edge discretisation between faces), then a conforming
longest-edge split to the target size h on curved faces (new vertices projected onto the CAD surface; "B2").
"""

from __future__ import annotations

import heapq
from dataclasses import dataclass, field

import numpy as np

from .geometry import Cad2SurfError, Model


@dataclass
class TriMesh:
    X: np.ndarray                 # (n, 3) vertices, model units
    tris: np.ndarray              # (m, 3) vertex indices, outward (counter-clockwise seen from outside)
    face: np.ndarray              # (m,) CAD face index (0-based) of each triangle
    normals: np.ndarray | None = None      # (m, 3, 3) CAD outward unit normal at each corner
    curv: np.ndarray | None = None         # (m, 3, 8) kappa1 kappa2 d1 d2 at each corner (kappa > 0: convex)
    n_split: int = 0
    info: dict = field(default_factory=dict)


class _Faces:
    """CAD face data: adaptors, orientation, surface type, projections and differential properties."""

    def __init__(self, faces):
        from OCP.BRepAdaptor import BRepAdaptor_Surface
        from OCP.TopAbs import TopAbs_REVERSED
        from OCP.GeomAbs import GeomAbs_SurfaceType
        from OCP.BRep import BRep_Tool

        names = {getattr(GeomAbs_SurfaceType, n): n.replace("GeomAbs_", "") for n in dir(GeomAbs_SurfaceType)
                 if n.startswith("GeomAbs_")}
        self.faces = faces
        self.adaptors = [BRepAdaptor_Surface(f) for f in faces]
        self.reversed = [f.Orientation() == TopAbs_REVERSED for f in faces]
        self.types = [names.get(a.GetType(), str(a.GetType())) for a in self.adaptors]
        self.surfaces = [BRep_Tool.Surface_s(f) for f in faces]
        self.planar = [t == "Plane" for t in self.types]

    def project(self, k, x):
        """(u, v) and the point of the CAD surface of face k nearest to x."""
        from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
        from OCP.gp import gp_Pnt

        pr = GeomAPI_ProjectPointOnSurf(gp_Pnt(*map(float, x)), self.surfaces[k])
        if pr.NbPoints() == 0:
            return None, None
        u, v = pr.LowerDistanceParameters()
        q = pr.NearestPoint()
        return (u, v), np.array([q.X(), q.Y(), q.Z()])

    def props(self, k, uv):
        """Outward unit normal and (kappa1, kappa2, d1, d2) with kappa > 0 where the solid is convex, i.e. the Hessian
        of the signed distance is kappa1 d1 d1' + kappa2 d2 d2' (HyperCloudCore's convention)."""
        from OCP.BRepLProp import BRepLProp_SLProps
        from OCP.gp import gp_Dir

        sl = BRepLProp_SLProps(self.adaptors[k], uv[0], uv[1], 2, 1e-9)
        if not sl.IsNormalDefined():
            return None, None
        s = -1.0 if self.reversed[k] else 1.0
        nd = sl.Normal()
        n = s * np.array([nd.X(), nd.Y(), nd.Z()])
        if self.planar[k]:
            t = _tangents(n)
            return n, np.concatenate([[0.0, 0.0], t[0], t[1]])
        if not sl.IsCurvatureDefined():         # singular point (a pole): the caller takes another corner's value
            return n, None
        k1, k2 = sl.MaxCurvature(), sl.MinCurvature()
        if sl.IsUmbilic():
            d1, d2 = _tangents(n)
        else:
            a, b = gp_Dir(), gp_Dir()
            sl.CurvatureDirections(a, b)
            d1, d2 = np.array([a.X(), a.Y(), a.Z()]), np.array([b.X(), b.Y(), b.Z()])
        # OCC's curvature is positive where the surface bends towards its (parametric) normal: a ball with the outward
        # normal has negative curvature there. Signed-distance convention: kappa = -s * k_occ.
        return n, np.concatenate([[-s * k1, -s * k2], d1, d2])


def _tangents(n):
    a = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    t1 = np.cross(n, a)
    t1 /= np.linalg.norm(t1)
    return t1, np.cross(n, t1)


def tessellate(model: Model, h: float, deflection: float, angle_deg: float = 18.0, split: str = "curved",
               cad_data: bool = True) -> TriMesh:
    """Triangulates the solid of `model`. `h`, `deflection` in model units. `split`: "curved" (edges touching a
    non-planar face are split to <= h), "all" (every edge), "none"."""
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.IMeshTools import IMeshTools_Parameters
    from OCP.BRep import BRep_Tool
    from OCP.BRepTools import BRepTools
    from OCP.TopLoc import TopLoc_Location

    if split not in ("curved", "all", "none"):
        raise Cad2SurfError(f"split must be curved, all or none, got {split!r}")
    if not (h > 0 and deflection > 0):
        raise Cad2SurfError("h and the deflection must be positive")
    shape = model.shape
    BRepTools.Clean_s(shape)
    p = IMeshTools_Parameters()
    p.Deflection = deflection
    p.Angle = np.radians(angle_deg)
    p.DeflectionInterior = deflection
    p.AngleInterior = np.radians(angle_deg)
    p.Relative = False
    p.InParallel = False
    p.ControlSurfaceDeflection = True
    BRepMesh_IncrementalMesh(shape, p)
    fd = _Faces(model.faces)

    X, key2v, tris, tags, uvcache = [], {}, [], [], {}
    for k, f in enumerate(model.faces):
        loc = TopLoc_Location()
        tri = BRep_Tool.Triangulation_s(f, loc)
        if tri is None:
            raise Cad2SurfError(f"face {k + 1}: BRepMesh gave no triangulation")
        trsf = loc.Transformation()
        vid = []
        for i in range(1, tri.NbNodes() + 1):
            q = tri.Node(i).Transformed(trsf)
            key = (q.X() + 0.0, q.Y() + 0.0, q.Z() + 0.0)         # (+0.0: -0.0 and 0.0 are one vertex)
            v = key2v.get(key)
            if v is None:
                v = len(X)
                key2v[key] = v
                X.append(key)
            vid.append(v)
            if tri.HasUVNodes():
                uv = tri.UVNode(i)
                uvcache[(v, k)] = (uv.X(), uv.Y())
        for j in range(1, tri.NbTriangles() + 1):
            a, b, c = tri.Triangle(j).Get()
            t = (vid[a - 1], vid[b - 1], vid[c - 1])
            if fd.reversed[k]:
                t = (t[0], t[2], t[1])
            if len(set(t)) == 3:
                tris.append(t)
                tags.append(k)
    X = np.array(X, dtype=float)
    n_split = 0
    if split != "none":
        X, tris, tags, n_split = _split(X, tris, tags, fd, h, split == "curved", uvcache)
    tris = np.array(tris, dtype=np.int64)
    tags = np.array(tags, dtype=np.int64)
    mesh = TriMesh(X, tris, tags, n_split=n_split)
    if cad_data:
        _cad_corner_data(mesh, fd, uvcache)
    mesh.info["face_types"] = fd.types
    return mesh, fd


def _split(X, tris, tags, fd, hmax, curved_only, uvcache):
    """Conforming longest-edge bisection until every (eligible) edge is <= hmax. A midpoint inside a CAD face is
    projected onto its surface; one on a CAD edge is projected alternately onto both faces (it converges to the edge)."""
    X = [np.asarray(x) for x in X]
    tris = [list(t) for t in tris]
    tags = list(tags)
    edge_tris = {}
    for ti, t in enumerate(tris):
        for e in range(3):
            edge_tris.setdefault(frozenset((t[e], t[(e + 1) % 3])), []).append(ti)
    bad = [e for e, ts in edge_tris.items() if len(ts) != 2]
    if bad:
        raise Cad2SurfError(f"the BRepMesh triangulation is not closed ({len(bad)} edges without exactly two "
                            "triangles); the solid's faces do not share their edges (sew the model in the CAD program)")
    heap = [(-np.linalg.norm(X[i] - X[j]), i, j) for e in edge_tris for i, j in [tuple(e)]]
    heapq.heapify(heap)
    n_split = 0
    while heap:
        L, i, j = heapq.heappop(heap)
        if -L <= hmax:
            break
        e = frozenset((i, j))
        ts = edge_tris.get(e)
        if ts is None:
            continue
        if curved_only and all(fd.planar[tags[t]] for t in ts):
            continue
        m = (X[i] + X[j]) / 2
        ks = sorted({tags[t] for t in ts})
        w = len(X)
        if len(ks) == 1:
            uv, q = fd.project(ks[0], m)
            if q is not None:
                m = q
                uvcache[(w, ks[0])] = uv
        else:
            for _ in range(8):
                for k in ks:
                    q = fd.project(k, m)[1]
                    if q is not None:
                        m = q
        X.append(m)
        n_split += 1
        del edge_tris[e]
        stack = []
        for t in ts:
            tri = tris[t]
            c = 0
            while {tri[c], tri[(c + 1) % 3]} != {i, j}:
                c += 1
            a0, b0, o = tri[c], tri[(c + 1) % 3], tri[(c + 2) % 3]
            tris[t] = [a0, w, o]
            tn = len(tris)
            tris.append([w, b0, o])
            tags.append(tags[t])
            lst = edge_tris[frozenset((b0, o))]
            lst[lst.index(t)] = tn
            edge_tris.setdefault(frozenset((a0, w)), []).append(t)
            edge_tris.setdefault(frozenset((w, b0)), []).append(tn)
            edge_tris.setdefault(frozenset((w, o)), []).extend([t, tn])
            heapq.heappush(heap, (-np.linalg.norm(X[w] - X[o]), w, o))
            stack += [frozenset((o, a0)), frozenset((b0, o))]
        heapq.heappush(heap, (-np.linalg.norm(X[i] - X[w]), i, w))
        heapq.heappush(heap, (-np.linalg.norm(X[w] - X[j]), w, j))
        # Lawson flips around the new vertex: keeps the triangles of a face (locally) Delaunay, so that splitting the
        # long diagonals of BRepMesh's slivers does not refine the short direction too
        while stack:
            f = _flip(stack.pop(), X, tris, tags, edge_tris)
            if f is not None:
                rs, outer = f
                heapq.heappush(heap, (-np.linalg.norm(X[min(rs)] - X[max(rs)]), *sorted(rs)))
                stack += outer
    return np.array(X), tris, tags, n_split


def _flip(e, X, tris, tags, edge_tris):
    """Flips the edge e (two triangles of one CAD face) if the angles opposite to it sum to more than pi and the
    flipped triangles keep the orientation. Returns (new edge, the four outer edges) or None."""
    ts = edge_tris.get(e)
    if ts is None or len(ts) != 2 or tags[ts[0]] != tags[ts[1]]:
        return None
    t1, t2 = ts
    p, q = tuple(e)
    A = tris[t1]
    c = A.index(p)
    if A[(c + 1) % 3] != q:
        p, q = q, p
        c = A.index(p)
    r = A[(c + 2) % 3]                                  # t1 = (p, q, r)
    B = tris[t2]
    s = next(v for v in B if v != p and v != q)          # t2 = (q, p, s)
    if r == s or frozenset((r, s)) in edge_tris:
        return None

    def ang(v, a, b):
        x, y = X[a] - X[v], X[b] - X[v]
        return np.arctan2(np.linalg.norm(np.cross(x, y)), x @ y)

    before = ang(r, p, q) + ang(s, q, p)
    if before <= np.pi + 1e-9 or ang(p, s, r) + ang(q, r, s) >= before - 1e-9:     # (strictly better only: no cycles)
        return None
    u = [np.cross(X[q] - X[p], X[r] - X[p]), np.cross(X[p] - X[q], X[s] - X[q]),
         np.cross(X[p] - X[r], X[s] - X[r]), np.cross(X[q] - X[s], X[r] - X[s])]
    lens = [np.linalg.norm(v) for v in u]
    l2 = max(np.sum((X[r] - X[s]) ** 2), np.sum((X[p] - X[q]) ** 2))
    if min(lens[2:]) <= 1e-6 * l2:              # near-degenerate result (a vertex on the new diagonal)
        return None
    u = [v / n for v, n in zip(u, lens)]
    # only nearly flat quads (5 degrees: the angle criterion means nothing across a fold, and flips across a curved
    # face would coarsen it), and keep the orientation
    cmin = np.cos(np.radians(5))
    if u[0] @ u[1] < cmin or min(u[i] @ u[j] for i in (2, 3) for j in (0, 1)) < cmin:
        return None
    tris[t1] = [r, p, s]
    tris[t2] = [s, q, r]
    del edge_tris[e]
    edge_tris[frozenset((r, s))] = [t1, t2]
    lst = edge_tris[frozenset((p, s))]
    lst[lst.index(t2)] = t1
    lst = edge_tris[frozenset((q, r))]
    lst[lst.index(t1)] = t2
    return frozenset((r, s)), [frozenset((r, p)), frozenset((p, s)), frozenset((s, q)), frozenset((q, r))]


def _cad_corner_data(mesh: TriMesh, fd: _Faces, uvcache):
    """CAD normal and curvature at every triangle corner, evaluated on the triangle's own CAD face."""
    cache = {}
    m = len(mesh.tris)
    N = np.zeros((m, 3, 3))
    K = np.zeros((m, 3, 8))
    for t in range(m):
        k = int(mesh.face[t])
        for c in range(3):
            v = int(mesh.tris[t, c])
            r = cache.get((v, k))
            if r is None:
                uv = uvcache.get((v, k))
                if uv is None:
                    uv, _ = fd.project(k, mesh.X[v])
                r = fd.props(k, uv) if uv is not None else (None, None)
                cache[(v, k)] = r
            N[t, c] = np.nan if r[0] is None else r[0]
            K[t, c] = np.nan if r[1] is None else r[1]
    # undefined corner normals (cone apex): the facet normal; undefined curvature (poles): another corner's value
    fn = facet_normals(mesh.X, mesh.tris)
    for t, c in zip(*np.nonzero(np.isnan(N[:, :, 0]))):
        N[t, c] = fn[t]
    for t, c in zip(*np.nonzero(np.isnan(K[:, :, 0]))):
        ok = ~np.isnan(K[t, :, 0])
        if ok.any():
            K[t, c] = K[t, np.argmax(ok)]
        else:
            K[t, c] = np.concatenate([[0.0, 0.0], *_tangents(N[t, c])])
    mesh.normals, mesh.curv = N, K


def facet_normals(X, tris, unit=True):
    a, b, c = X[tris[:, 0]], X[tris[:, 1]], X[tris[:, 2]]
    n = np.cross(b - a, c - a)
    if unit:
        n = n / np.linalg.norm(n, axis=1)[:, None]
    return n


# --- checks -------------------------------------------------------------------------------------------------------
def check_closed_outward(X, tris, source="mesh"):
    """Watertight (every edge has two triangles, one in each direction), no degenerate triangles, outward (signed
    volume > 0). Returns a dict of the counts; raises Cad2SurfError with the defects otherwise."""
    tris = np.asarray(tris)
    m = len(tris)
    e = np.stack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]], axis=1).reshape(-1, 2)
    und = np.sort(e, axis=1)
    keys, inv, counts = np.unique(und, axis=0, return_inverse=True, return_counts=True)
    inv = inv.reshape(-1)
    forward = (e[:, 0] < e[:, 1]).astype(int)
    nfw = np.bincount(inv, weights=forward, minlength=len(keys))
    open_ = int(np.sum(counts == 1))
    nonmanifold = int(np.sum(counts > 2))
    misoriented = int(np.sum((counts == 2) & (nfw != 1)))
    area2 = np.linalg.norm(facet_normals(X, tris, unit=False), axis=1)
    diag = float(np.linalg.norm(X.max(0) - X.min(0)))
    degenerate = int(np.sum(area2 <= 1e-14 * diag ** 2))
    used = np.zeros(len(X), bool)
    used[tris.ravel()] = True
    unused = int(np.sum(~used))
    vol = float(signed_volume(X, tris))
    # duplicate vertices (welding): equal coordinates under two indices
    dup = len(X) - len(np.unique(X, axis=0))
    rep = dict(n_vertices=int(len(X)), n_triangles=int(m), open_edges=open_, nonmanifold_edges=nonmanifold,
               misoriented_edges=misoriented, degenerate_triangles=degenerate, unused_vertices=unused,
               duplicate_vertices=int(dup), signed_volume=vol)
    problems = []
    if open_ or nonmanifold:
        bad = keys[(counts != 2)][:5]
        problems.append(f"not watertight: {open_} open and {nonmanifold} non-manifold edges (e.g. between vertices "
                        f"{[X[a].tolist() for a in bad[0]] if len(bad) else ''})")
    if misoriented:
        problems.append(f"{misoriented} edges are used twice in the same direction (inconsistent orientation)")
    if degenerate:
        problems.append(f"{degenerate} degenerate triangles")
    if dup:
        problems.append(f"{dup} duplicate vertices (not welded)")
    if not problems and vol <= 0:
        problems.append(f"the mesh points inward (signed volume {vol:g} <= 0)")
    rep["closed"] = not (open_ or nonmanifold)
    rep["oriented"] = misoriented == 0
    rep["outward"] = vol > 0
    if problems:
        raise Cad2SurfError(f"{source}: " + "; ".join(problems))
    return rep


def signed_volume(X, tris):
    a, b, c = X[tris[:, 0]], X[tris[:, 1]], X[tris[:, 2]]
    return np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0


def triangle_areas(X, tris):
    return 0.5 * np.linalg.norm(facet_normals(X, tris, unit=False), axis=1)


def cad_face_areas(faces):
    from OCP.GProp import GProp_GProps
    from OCP.BRepGProp import BRepGProp

    out = []
    for f in faces:
        g = GProp_GProps()
        BRepGProp.SurfaceProperties_s(f, g)
        out.append(g.Mass())
    return np.array(out)


def cad_volume(shape):
    from OCP.GProp import GProp_GProps
    from OCP.BRepGProp import BRepGProp

    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, g)
    return g.Mass()


def normal_errors(mesh: TriMesh, fd: _Faces, max_triangles=4000, seed=1):
    """Angles (degrees) against the exact CAD normal at points of the triangles: (a) the corner normals interpolated
    linearly at random points (what the solver uses on smooth patches), (b) the facet normal at the centroid.
    Points are projected onto the triangle's CAD face for the reference."""
    rng = np.random.default_rng(seed)
    m = len(mesh.tris)
    idx = np.arange(m) if m <= max_triangles else rng.choice(m, max_triangles, replace=False)
    fn = facet_normals(mesh.X, mesh.tris)
    interp, facet = [], []
    for t in idx:
        k = int(mesh.face[t])
        P = mesh.X[mesh.tris[t]]
        w = rng.dirichlet([1, 1, 1])
        x = w @ P
        uv, _ = fd.project(k, x)
        if uv is None:
            continue
        n_ref, _ = fd.props(k, uv)
        if n_ref is None:
            continue
        ni = w @ mesh.normals[t]
        ni /= np.linalg.norm(ni)
        interp.append(np.degrees(np.arccos(np.clip(ni @ n_ref, -1, 1))))
        uvc, _ = fd.project(k, P.mean(0))
        nc, _ = fd.props(k, uvc) if uvc is not None else (None, None)
        if nc is not None:
            facet.append(np.degrees(np.arccos(np.clip(fn[t] @ nc, -1, 1))))
    return np.array(interp), np.array(facet)
