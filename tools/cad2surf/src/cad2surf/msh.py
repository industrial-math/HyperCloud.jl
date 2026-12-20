"""Gmsh MSH 2.2 ASCII writer for HyperCloud's reader (`read_surface_mesh`): 3-node triangles (3-D) or 2-node lines in
the plane z = 0 (2-D), one physical group per patch with its name, and the optional blocks "cad_normal"
($ElementNodeData, 3 components per corner) and "cad_principal_curvatures" ($ElementNodeData per corner: 8 components
kappa1 kappa2 d1 d2 in 3-D, 1 component kappa in 2-D; kappa > 0 where the region is convex)."""

from __future__ import annotations

from numbers import Integral

import numpy as np

from .geometry import Cad2SurfError


def validate_digits(digits):
    if isinstance(digits, bool) or not isinstance(digits, Integral) or digits < 1:
        raise Cad2SurfError("--digits must be a positive integer")


def _fmt(v, digits):
    return " ".join("0" if x == 0 else f"{x:.{digits}g}" for x in v)


def write_msh(path, X, elems, tags, names, normals=None, curv=None, digits=10):
    """X: (n, 3) coordinates (output units); elems: (m, 3) triangles or (m, 2) lines (0-based); tags: (m,) physical tag
    per element; names: {tag: name}; normals: (m, c, 3) or None; curv: (m, c, w) or None (already in output units)."""
    validate_digits(digits)
    # Binary64 values have exact decimal expansions within this precision.
    digits = min(digits, 1074)
    X = np.asarray(X, float)
    elems = np.asarray(elems)
    m, c = elems.shape
    dim, etype = (2, 2) if c == 3 else (1, 1)
    for n in names.values():
        if not isinstance(n, str) or '"' in n or n.splitlines() != [n]:
            raise Cad2SurfError(f"invalid MSH patch name {n!r}: use a nonempty string without double quotes or newlines")
    with open(path, "w", newline="\n") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        f.write(f"$PhysicalNames\n{len(names)}\n")
        for t in sorted(names):
            f.write(f'{dim} {t} "{names[t]}"\n')
        f.write("$EndPhysicalNames\n")
        f.write(f"$Nodes\n{len(X)}\n")
        for i, x in enumerate(X):
            f.write(f"{i + 1} {x[0] + 0.0:.17g} {x[1] + 0.0:.17g} {x[2] + 0.0:.17g}\n")
        f.write("$EndNodes\n")
        f.write(f"$Elements\n{m}\n")
        for e in range(m):
            f.write(f"{e + 1} {etype} 2 {tags[e]} {tags[e]} " + " ".join(str(int(v) + 1) for v in elems[e]) + "\n")
        f.write("$EndElements\n")
        if normals is not None:
            _block(f, "cad_normal", np.asarray(normals).reshape(m, c, -1), digits)
        if curv is not None:
            _block(f, "cad_principal_curvatures", np.asarray(curv).reshape(m, c, -1), digits)


def _block(f, name, data, digits):
    m, c, w = data.shape
    f.write(f'$ElementNodeData\n1\n"{name}"\n1\n0.0\n3\n0\n{w}\n{m}\n')
    for e in range(m):
        f.write(f"{e + 1} {c} {_fmt(data[e].ravel(), digits)}\n")
    f.write("$EndElementNodeData\n")


def read_msh(path):
    """Minimal reader of what `write_msh` writes (for the tests): nodes, elements, tags, names, data blocks."""
    lines = open(path).read().split("\n")
    i = 0
    out = dict(names={}, data={})
    while i < len(lines):
        s = lines[i].strip()
        if s == "$PhysicalNames":
            n = int(lines[i + 1])
            for j in range(n):
                d, t, nm = lines[i + 2 + j].split(maxsplit=2)
                out["names"][int(t)] = nm.strip('"')
            i += n + 2
        elif s == "$Nodes":
            n = int(lines[i + 1])
            out["X"] = np.array([[float(v) for v in lines[i + 2 + j].split()[1:]] for j in range(n)])
            i += n + 2
        elif s == "$Elements":
            n = int(lines[i + 1])
            rows = [lines[i + 2 + j].split() for j in range(n)]
            out["tags"] = np.array([int(r[3]) for r in rows])
            out["elems"] = np.array([[int(v) - 1 for v in r[5:]] for r in rows])
            i += n + 2
        elif s == "$ElementNodeData":
            name = lines[i + 2].strip('"')
            w = int(lines[i + 7])
            n = int(lines[i + 8])
            rows = [lines[i + 9 + j].split() for j in range(n)]
            out["data"][name] = np.array([[float(v) for v in r[2:]] for r in rows]).reshape(n, int(rows[0][1]), w)
            i += n + 9
        else:
            i += 1
    return out
