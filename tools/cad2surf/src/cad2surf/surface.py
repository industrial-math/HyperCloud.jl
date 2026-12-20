"""3-D: B-rep -> closed, outward, tagged triangle mesh with CAD normals and curvatures per triangle corner.

Route B of hyperclouddev-T72: OpenCASCADE's BRepMesh with an absolute chordal deflection and an angular deflection,
the per-face triangulations welded exactly (BRepMesh shares the edge discretisation between faces), then a conforming
longest-edge split to the target size h on curved faces (new vertices projected onto the CAD surface; "B2").
"""

from __future__ import annotations

import heapq
import math
from dataclasses import dataclass, field
from itertools import combinations_with_replacement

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

    def poles(self, k):
        """Points and tolerances of degenerate edges at parametric poles."""
        from OCP.BRep import BRep_Tool
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_VERTEX
        from OCP.TopoDS import TopoDS

        from .geometry import unique_subshapes

        for edge in unique_subshapes(self.faces[k], TopAbs_EDGE):
            if BRep_Tool.Degenerated_s(TopoDS.Edge(edge)):
                for v in unique_subshapes(edge, TopAbs_VERTEX):
                    vertex = TopoDS.Vertex(v)
                    yield BRep_Tool.Pnt_s(vertex).Coord(), BRep_Tool.Tolerance_s(vertex)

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
    for edge, (t1, t2) in edge_tris.items():
        a, b = edge
        A, B = tris[t1], tris[t2]
        forward_a = A[(A.index(a) + 1) % 3] == b
        forward_b = B[(B.index(a) + 1) % 3] == b
        if forward_a == forward_b:
            raise Cad2SurfError(f"the BRepMesh triangulation has inconsistent orientation at edge {a + 1}–{b + 1}")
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
    c = B.index(q)
    if B[(c + 1) % 3] != p:
        return None
    s = B[(c + 2) % 3]                                 # t2 = (q, p, s)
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
    # A degenerate CAD edge collapses to a vertex at a parametric pole. OCC can return
    # a defined, inward normal there (e.g. on a revolved face).
    singular = np.isnan(N[:, :, 0])
    for k in range(len(fd.faces)):
        for point, tol in fd.poles(k):
            rows = mesh.face == k
            singular[rows] |= np.linalg.norm(mesh.X[mesh.tris[rows]] - point, axis=2) <= tol
    raw_facet = facet_normals(mesh.X, mesh.tris, unit=False)
    fn = raw_facet / np.linalg.norm(raw_facet, axis=1)[:, None]
    raw_dot = np.einsum("ij,icj->ic", fn, N)
    defined_at_poles = raw_dot[singular & np.isfinite(raw_dot)]
    mesh.info["corner_normal_fallback"] = {
        "method": "area-weighted incident facets on the same CAD face (individual facet if needed)",
        "n_corners": int(singular.sum()),
        "n_vertices": int(len(np.unique(mesh.tris[singular]))),
        "n_raw_opposing_corners": int(np.count_nonzero(singular & (raw_dot <= 0))),
        "raw_max_angle_deg_against_facet": (float(np.degrees(np.arccos(np.clip(defined_at_poles.min(), -1, 1))))
                                            if len(defined_at_poles) else None),
    }
    fans = {}
    for t, c in zip(*np.nonzero(singular)):
        fans.setdefault((mesh.tris[t, c], mesh.face[t]), []).append((t, c))
    for corners in fans.values():
        rows, cols = zip(*corners)
        estimate = raw_facet[list(rows)].sum(0)
        length = np.linalg.norm(estimate)
        for t, c in corners:
            N[t, c] = estimate / length if length > 0 and estimate @ fn[t] > 0 else fn[t]
    missing_curvature = singular | np.isnan(K[:, :, 0])
    for t, c in zip(*np.nonzero(missing_curvature)):
        ok = ~missing_curvature[t]
        if ok.any():
            K[t, c] = K[t, np.argmax(ok)]
        else:
            K[t, c] = np.concatenate([[0.0, 0.0], *_tangents(N[t, c])])
        d1 = K[t, c, 2:5]
        tangent = d1 - (d1 @ N[t, c]) * N[t, c]
        length = np.linalg.norm(tangent)
        if length > 1e-9:
            tangent /= length
            K[t, c, 2:5] = tangent
            K[t, c, 5:8] = np.cross(N[t, c], tangent)
        else:
            K[t, c, 2:5], K[t, c, 5:8] = _tangents(N[t, c])
    mesh.normals, mesh.curv = N, K


def facet_normals(X, tris, unit=True):
    a, b, c = X[tris[:, 0]], X[tris[:, 1]], X[tris[:, 2]]
    n = np.cross(b - a, c - a)
    if unit:
        n = n / np.linalg.norm(n, axis=1)[:, None]
    return n


# --- checks -------------------------------------------------------------------------------------------------------
def check_closed_outward(X, tris, source="mesh"):
    """Check edge incidences, vertex links, shell intersections and shell orientation."""
    tris = np.asarray(tris)
    m = len(tris)
    if not m:
        raise Cad2SurfError(f"{source}: the mesh has no triangles")
    if not np.isfinite(X).all():
        raise Cad2SurfError(f"{source}: mesh coordinates must be finite")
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
    # duplicate vertices (welding): equal coordinates under two indices
    dup = len(X) - len(np.unique(X, axis=0))
    rep = dict(n_vertices=int(len(X)), n_triangles=int(m), open_edges=open_, nonmanifold_edges=nonmanifold,
               misoriented_edges=misoriented, degenerate_triangles=degenerate, unused_vertices=unused,
               duplicate_vertices=int(dup))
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
    if problems:
        raise Cad2SurfError(f"{source}: " + "; ".join(problems))

    # Each directed edge has exactly one opposite use. Cross that edge and rotate
    # to the next corner in its triangle to stay at the same vertex.
    pairs = np.argsort(inv).reshape(-1, 2)
    opposite = np.empty(3 * m, dtype=np.int64)
    opposite[pairs[:, 0]], opposite[pairs[:, 1]] = pairs[:, 1], pairs[:, 0]
    next_corner = opposite - opposite % 3 + (opposite + 1) % 3
    _check_vertex_fans(X, tris.ravel(), next_corner, source)
    shells = _shells((opposite // 3).reshape(-1, 3))
    _check_shell_intersections(X, tris, shells, source)
    volumes = _check_shell_orientation(X, tris, shells, source)
    rep.update(closed=True, oriented=True, outward=True, n_shells=len(shells), signed_volume=math.fsum(volumes))
    return rep


def _check_vertex_fans(X, vertices, next_corner, source):
    seen = np.zeros(len(vertices), bool)
    visited_vertices = np.zeros(len(X), bool)
    for start, v in enumerate(vertices):
        if seen[start]:
            continue
        if visited_vertices[v]:
            raise Cad2SurfError(f"{source}: pinched vertex at {X[v].tolist()} has a disconnected triangle fan")
        visited_vertices[v] = True
        corner = start
        while not seen[corner]:
            seen[corner] = True
            corner = next_corner[corner]


def _shells(neighbours):
    seen = np.zeros(len(neighbours), bool)
    shells = []
    for seed in range(len(neighbours)):
        if seen[seed]:
            continue
        shell = [seed]
        seen[seed] = True
        for t in shell:
            for adj in neighbours[t]:
                if not seen[adj]:
                    seen[adj] = True
                    shell.append(adj)
        shells.append(shell)
    return shells


def _triangle_tree(lo, hi, centers, ids):
    lower, upper = lo[ids].min(0), hi[ids].max(0)
    if len(ids) <= 8:
        return lower, upper, ids, ()
    axis = np.argmax(np.ptp(centers[ids], axis=0))
    mid = len(ids) // 2
    order = ids[np.argpartition(centers[ids, axis], mid)]
    children = (_triangle_tree(lo, hi, centers, order[:mid]), _triangle_tree(lo, hi, centers, order[mid:]))
    return lower, upper, ids, children


def _check_shell_intersections(X, tris, shells, source):
    triangles = X[tris]
    lo, hi = triangles.min(1), triangles.max(1)
    centers = lo + (hi - lo) / 2
    trees = [_triangle_tree(lo, hi, centers, np.asarray(shell)) for shell in shells]
    for i, j in combinations_with_replacement(range(len(trees)), 2):
        stack = [(trees[i], trees[j])]
        while stack:
            a, b = stack.pop()
            alo, ahi, ai, ac = a
            blo, bhi, bi, bc = b
            if (ahi < blo).any() or (bhi < alo).any():
                continue
            if a is b and ac:
                left, right = ac
                stack.extend(((left, left), (left, right), (right, right)))
            elif ac and (not bc or (ahi - alo).max() >= (bhi - blo).max()):
                stack.extend((child, b) for child in ac)
            elif bc:
                stack.extend((a, child) for child in bc)
            else:
                overlaps = ((lo[ai, None] <= hi[bi]).all(2) & (lo[bi] <= hi[ai, None]).all(2))
                if a is b:
                    overlaps = np.triu(overlaps, k=1)
                rows, cols = np.nonzero(overlaps)
                ta, tb = ai[rows], bi[cols]
                if len(ta):
                    shared = tris[ta, :, None] == tris[tb, None, :]
                    hits = _triangles_intersect_beyond_shared(triangles[ta], triangles[tb], shared)
                    if hits.any():
                        k = np.argmax(hits)
                        pair = f"triangles {ta[k] + 1} and {tb[k] + 1}"
                        where = f"shell {i + 1} self-intersects or touches" if i == j else (
                            f"shells {i + 1} and {j + 1} intersect or touch")
                        raise Cad2SurfError(f"{source}: {where} ({pair}). Try a finer deflection or repair the geometry")


def _triangles_intersect_beyond_shared(a, b, shared):
    a_shared, b_shared = shared.any(2), shared.any(1)
    count = a_shared.sum(1)
    # Three shared vertices mean coincident triangles.
    hits = count == 3
    separate = count == 0
    if separate.any():
        hits[separate] = _triangles_intersect(a[separate], b[separate])

    tol = 32 * np.finfo(float).eps
    at_edge = count == 2
    if at_edge.any():
        av, bv = a[at_edge], b[at_edge]
        sa, sb = a_shared[at_edge], b_shared[at_edge]
        start, end = av[sa].reshape(-1, 2, 3).transpose(1, 0, 2)
        edge = end - start
        na = _unit_vectors(np.cross(edge, av[~sa] - start))
        nb = _unit_vectors(np.cross(edge, bv[~sb] - start))
        # Distinct planes through the shared edge meet only on its line.
        # Coplanar triangles overlap if their opposite corners are on the same side.
        hits[at_edge] = (np.linalg.norm(np.cross(na, nb), axis=1) <= tol) & (np.sum(na * nb, axis=1) > 0)

    at_vertex = count == 1
    if at_vertex.any():
        av, bv = a[at_vertex], b[at_vertex]
        sa, sb = a_shared[at_vertex], b_shared[at_vertex]
        origin = av[sa][:, None, :]
        ea = _unit_vectors(av[~sa].reshape(-1, 2, 3) - origin)
        eb = _unit_vectors(bv[~sb].reshape(-1, 2, 3) - origin)
        hits[at_vertex] = _vertex_cones_overlap(ea, eb, tol)
    return hits


def _unit_vectors(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _vertex_cones_overlap(a, b, tol):
    # With one shared vertex, both triangles contain a nonzero common segment
    # exactly when their cones of rays from that vertex share a direction.
    na, nb = (_unit_vectors(np.cross(e[:, 0], e[:, 1])) for e in (a, b))
    line = np.cross(na, nb)
    length = np.linalg.norm(line, axis=1)
    coplanar = length <= tol
    hits = np.zeros(len(a), dtype=bool)
    if coplanar.any():
        # Overlapping planar wedges contain a bounding ray of one or the other.
        c = coplanar
        hits[c] = (_in_cone(a[c], b[c], nb[c], tol) | _in_cone(b[c], a[c], na[c], tol)).any(1)
    if (~coplanar).any():
        # The two plane normals define the only two candidate directions.
        c = ~coplanar
        direction = line[c] / length[c, None]
        rays = np.stack((direction, -direction), axis=1)
        hits[c] = (_in_cone(rays, a[c], na[c], tol) & _in_cone(rays, b[c], nb[c], tol)).any(1)
    return hits


def _in_cone(rays, edges, normal, tol):
    left = np.cross(edges[:, :1], rays)
    right = np.cross(rays, edges[:, 1:])
    return (np.einsum("ijk,ik->ij", left, normal) >= -tol) & (np.einsum("ijk,ik->ij", right, normal) >= -tol)


def _triangles_intersect(a, b):
    # Separating-axis test for pairs of triangles. Face normals and all pairs of
    # edge cross products handle noncoplanar triangles. The in-plane edge normals
    # also give separating axes for coplanar triangles.
    origin = a[:, :1]
    a, b = a - origin, b - origin
    ea, eb = (np.roll(p, -1, axis=1) - p for p in (a, b))
    na, nb = (np.cross(e[:, 0], e[:, 1])[:, None, :] for e in (ea, eb))
    cross_edges = np.cross(ea[:, :, None], eb[:, None, :]).reshape(-1, 9, 3)
    axes = np.concatenate((na, nb, cross_edges, np.cross(na, ea), np.cross(nb, eb)), axis=1)
    pa, pb = (p @ axes.transpose(0, 2, 1) for p in (a, b))
    scale = np.maximum(np.abs(a).max(axis=(1, 2)), np.abs(b).max(axis=(1, 2)))
    tol = 32 * np.finfo(float).eps * scale[:, None] * np.linalg.norm(axes, axis=2)
    separated = (pa.max(1) + tol < pb.min(1)) | (pb.max(1) + tol < pa.min(1))
    return ~separated.any(1)


def _check_shell_orientation(X, tris, shells, source):
    components = [tris[ids] for ids in shells]
    volumes = [signed_volume(X, faces) for faces in components]
    if len(components) > 1:
        points = [X[faces] for faces in components]
        bounds = [(pts.min(axis=(0, 1)), pts.max(axis=(0, 1))) for pts in points]
    for i, vol in enumerate(volumes):
        depth = 0
        if len(components) > 1:
            lo, hi = bounds[i]
            for j, (outer_lo, outer_hi) in enumerate(bounds):
                if i != j and (outer_lo <= lo).all() and (hi <= outer_hi).all():
                    # Disjoint shells cannot straddle one another. One vertex suffices
                    # for the containment test, even when the candidate parent is concave.
                    depth += _inside_shell(points[i][0, 0], points[j], source)
        if not math.isfinite(vol):
            raise Cad2SurfError(f"{source}: shell {i + 1} has non-finite signed volume")
        if (depth % 2 == 0 and vol <= 0) or (depth % 2 == 1 and vol >= 0):
            issue = "points inward or has zero volume" if depth % 2 == 0 else "must point inward around a cavity"
            raise Cad2SurfError(f"{source}: shell {i + 1} at nesting depth {depth} {issue} (signed volume {vol:g})")
    return volumes


def _inside_shell(point, triangles, source):
    """Classify a point by the sum of the oriented triangle solid angles."""
    a, b, c = (triangles - point).transpose(1, 0, 2)
    la, lb, lc = (np.linalg.norm(v, axis=1) for v in (a, b, c))
    dot = lambda x, y: np.einsum("ij,ij->i", x, y)   # noqa: E731
    numerator = dot(a, np.cross(b, c))
    denominator = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb
    winding = abs(float(np.arctan2(numerator, denominator).sum())) / (2 * np.pi)
    if winding < 1e-6:
        return False
    if abs(winding - 1) < 1e-6:
        return True
    raise Cad2SurfError(f"{source}: ambiguous shell nesting (shells may touch or intersect)")


def signed_volume(X, tris):
    origin = X[tris[0, 0]]
    a, b, c = (X[tris] - origin).transpose(1, 0, 2)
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
